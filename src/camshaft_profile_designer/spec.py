"""The specification a lobe is designed from, and the report on it.

Both are plain dictionaries of numbers, text and lists, so they pass through
JSON unchanged. The README lists every field.
"""
import math
from dataclasses import dataclass

import numpy as np

from . import dynamics, follower as fol, loads
from .errors import CamError
from .lift import NAMES, LiftCurve, Side, duration_at, solve

DEG = math.pi / 180
FORMAT = 1                 # of the report; raised when a field changes meaning or goes

# name: (needed, lowest value, whether the lowest value itself is allowed)
TOP = {"lift_mm": (True, 0, False), "base_radius_mm": (True, 0, False), "reference_lift_mm": (True, 0, False),
       "duration_deg": (True, 0, False)}
SIDE = {"ramp_blend_deg": (True, 0, False), "ramp_hold_deg": (True, 0, True), "ramp_velocity_mm_per_deg": (True, 0, True),
        "rise_share": (True, 0, False), "hold_share": (True, 0, True), "fall_share": (True, 0, False),
        "nose_build_share": (False, 0, False)}
FLAT = {"radius_mm": (False, 0, False)}
ROLLER = {"radius_mm": (True, 0, False), "max_pressure_angle_deg": (False, 0, False)}
RUNNING = {"moving_mass_kg": (True, 0, False), "spring_margin": (True, 1, True), "clearance_mm": (True, 0, True),
           "lobe_width_mm": (True, 0, False), "e_star_gpa": (False, 0, False),
           "spring_force_shut_n": (False, 0, False), "spring_rate_n_per_mm": (False, 0, True),
           "contact_stress_limit_mpa": (False, 0, False)}
GRINDING = {"wheel_radius_mm": (False, 0, False), "table_step_deg": (False, 0, False)}
GRINDING_TEXT = ("material", "heat_treatment", "tolerances", "viewed_from")      # copied to the job sheet as given
LIMITS = {"least_convex_radius_mm": (False, 0, False), "seating_velocity_m_s": (False, 0, False),
          "greatest_clearance_mm": (False, 0, True), "deflection_mm": (False, 0, True)}
SEARCH = 1.5               # contact is searched for up to this many times the highest speed given
SEARCH_STEPS = 60


@dataclass(frozen=True)
class Design:
    curve: LiftCurve
    contact: fol.Contact
    outline: np.ndarray    # closed loop, turned to suit the cam's rotation
    report: dict
    motions: tuple = ()    # with flexible valve gear: (stiffness N/mm, damping, cam rpm, dynamics.Motion) for each case and speed

    @property
    def ok(self):
        return all(c["ok"] for c in self.report["checks"])


def _numbers(where, given, fields, others=()):
    if not isinstance(given, dict):
        raise CamError("%s must be an object" % where)
    unknown = [k for k in given if k not in fields and k not in others and not k.startswith("_")]
    if unknown:
        raise CamError("%s has a field this version does not know: %s" % (where, ", ".join(sorted(unknown))))
    out = {}
    for name, (needed, low, equal) in fields.items():
        if name not in given:
            if needed:
                raise CamError("%s needs %s" % (where, name))
            continue
        out[name] = _number("%s: %s" % (where, name), given[name], low, equal)
    return out


def _number(what, x, low, equal):
    if isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x):
        raise CamError("%s must be a number" % what)
    if x < low or (x == low and not equal):
        raise CamError("%s must be %s %g" % (what, "at least" if equal else "more than", low))
    return float(x)


def _choice(what, x, allowed):
    if x not in allowed:
        raise CamError("%s must be one of: %s" % (what, ", ".join(allowed)))
    return x


def _side(where, given, reference_lift):
    v = _numbers(where, given, SIDE)
    if v["rise_share"] + v["hold_share"] + max(v["fall_share"], v.get("nose_build_share", 0)) >= 1:
        raise CamError("%s: rise_share, hold_share and the larger of fall_share and nose_build_share must add up to less than 1, to leave room for the nose" % where)
    side = Side(v["ramp_blend_deg"] * DEG, v["ramp_hold_deg"] * DEG, v["ramp_velocity_mm_per_deg"] / DEG,
                v["rise_share"], v["hold_share"], v["fall_share"], v.get("nose_build_share"))
    if side.ramp_height >= reference_lift:
        raise CamError("%s: the ramp is %.3f mm high, which is not below the reference lift" % (where, side.ramp_height))
    return side


def design(spec):
    """Design a lobe from a specification. Raises CamError if the specification is wrong or cannot be met.

    A lobe that can be drawn but breaks a limit is returned with the limit
    marked as failed in report["checks"]; look at Design.ok.
    """
    v = _numbers("the specification", spec, TOP, ("opening", "closing", "follower", "rotation", "running", "grinding", "limits"))
    lift, rb, ref = v["lift_mm"], v["base_radius_mm"], v["reference_lift_mm"]
    if ref >= lift:
        raise CamError("reference_lift_mm must be less than lift_mm")
    for name in ("opening", "follower"):
        if name not in spec:
            raise CamError("the specification needs %s" % name)
    opening = _side("opening", spec["opening"], ref)
    closing = _side("closing", spec["closing"], ref) if spec.get("closing") is not None else opening
    rotation = _choice("rotation", spec.get("rotation", "clockwise"), ("clockwise", "anticlockwise"))
    given = spec["follower"]
    if not isinstance(given, dict):
        raise CamError("follower must be an object")
    kind = _choice("follower: type", given.get("type"), ("flat", "roller"))
    size = _numbers("follower", given, FLAT if kind == "flat" else ROLLER, ("type",))
    running = _running(spec["running"], lift) if spec.get("running") is not None else None
    grinding = _grinding(spec["grinding"]) if spec.get("grinding") is not None else {}
    wanted = _limits(spec["limits"], running) if spec.get("limits") is not None else {}

    curve = solve(lift, ref, v["duration_deg"] * DEG, opening, closing)
    th, f = curve.theta, curve.f
    if th[-1] - th[0] >= 2 * math.pi:
        raise CamError("the lobe and its ramps take up more than a whole turn")
    contact = fol.flat(th, f, rb) if kind == "flat" else fol.roller(th, f, rb, size["radius_mm"])
    outline = fol.closed_outline(th, contact, rb, anticlockwise=rotation == "anticlockwise")

    convex, hollow = contact.curvature[contact.curvature > 1e-9], contact.curvature[contact.curvature < -1e-9]
    limits = {"contact_travel_mm": float(np.abs(contact.offset).max()),
              "max_pressure_angle_deg": float(np.abs(contact.angle).max() / DEG),
              # neither radius means anything on a lobe that cannot exist
              "least_convex_radius_mm": None if contact.undercut else float(1 / convex.max()),
              "least_hollow_radius_mm": None if contact.undercut or not hollow.size else float(-1 / hollow.min())}
    checks = [{"name": "lobe exists", "ok": not contact.undercut,
               "detail": "the follower can follow the whole curve" if not contact.undercut else
               "the lobe would cross itself: lengthen the duration, lower the lift, enlarge the base circle or make the roller smaller"}]
    if kind == "flat" and "radius_mm" in size:
        checks.append({"name": "contact stays on the follower", "ok": limits["contact_travel_mm"] < size["radius_mm"],
                       "detail": "travels %.2f mm from the centre of a %.2f mm radius face" % (limits["contact_travel_mm"], size["radius_mm"])})
    if "max_pressure_angle_deg" in size:
        checks.append({"name": "pressure angle", "ok": limits["max_pressure_angle_deg"] <= size["max_pressure_angle_deg"],
                       "detail": "%.1f deg against a limit of %.1f" % (limits["max_pressure_angle_deg"], size["max_pressure_angle_deg"])})
    if "wheel_radius_mm" in grinding:
        checks.append(_wheel_check(contact.undercut, limits["least_hollow_radius_mm"], grinding["wheel_radius_mm"]))
    if "least_convex_radius_mm" in wanted:
        checks.append(_radius_check(contact, th, wanted["least_convex_radius_mm"]))
    if "deflection_mm" in wanted:
        checks.append(_ramp_check(opening, closing, wanted["greatest_clearance_mm"], wanted["deflection_mm"]))

    report = {
        "format": FORMAT,
        "shape": {"lift_mm": float(f[0].max()), "duration_deg": duration_at(th, f[0], ref) / DEG, "reference_lift_mm": ref,
                  "opening_angle_deg": float(-th[0] / DEG), "closing_angle_deg": float(th[-1] / DEG),
                  "opening_ramp_height_mm": opening.ramp_height, "closing_ramp_height_mm": closing.ramp_height,
                  "opening_main_angle_deg": curve.opening_main / DEG, "closing_main_angle_deg": curve.closing_main / DEG},
        "peaks_per_deg": {name: float(np.abs(f[k]).max() * DEG ** k) for k, name in enumerate(NAMES)},
        "limits": limits,
        "checks": checks,
    }
    if running:
        roller_radius = size["radius_mm"] if kind == "roller" else None
        report["running"] = _at_speed(running, curve, contact, roller_radius)
        if "seating_velocity_m_s" in wanted:
            checks.append(_seating_check(report["running"], wanted["seating_velocity_m_s"]))
        if "spring_rate_n_per_mm" in running:
            report["contact_stress"] = _with_spring(running, curve, contact, roller_radius, report["running"])
            checks.append(_spring_check(report["running"], running["spring_margin"]))
        if "contact_stress_limit_mpa" in running:
            checks.append(_stress_check(report["contact_stress"], report["running"], running["contact_stress_limit_mpa"]))
    motions = ()
    if running and "valve_gear" in running:
        report["flexible_valve_gear"], motions = _flexible(running, curve, opening, ref)
        checks.append(_contact_check(report["flexible_valve_gear"], ref))
    report["not_checked"] = _not_checked({c["name"] for c in checks}, kind, limits["least_hollow_radius_mm"] is not None)
    return Design(curve, contact, outline, report, motions)


def _not_checked(done, kind, hollow):
    """The checks that need a figure nobody gave, each under the name it would have had."""
    spring = "running: spring_force_shut_n and spring_rate_n_per_mm"
    every = [("contact stays on the follower", "follower: radius_mm", kind == "flat"),
             ("pressure angle", "follower: max_pressure_angle_deg", kind == "roller"),
             ("grinding wheel fits the hollow", "grinding: wheel_radius_mm", hollow),
             ("sharpest radius", "limits: least_convex_radius_mm", True),
             ("ramps cover clearance and deflection", "limits: greatest_clearance_mm and deflection_mm", True),
             ("seating velocity", "limits: seating_velocity_m_s, with running", True),
             ("spring holds the follower", spring, True),
             ("contact stress", "running: contact_stress_limit_mpa, with a spring", True),
             ("contact with flexible valve gear", "running: valve_gear, with a spring", True)]
    return [{"name": name, "needs": needs} for name, needs, applies in every if applies and name not in done]


def _running(given, lift):
    v = _numbers("running", given, RUNNING, ("cam_rpm", "valve_gear"))
    speeds = given.get("cam_rpm")
    if not isinstance(speeds, list) or not speeds:
        raise CamError("running: cam_rpm must be a list of camshaft speeds")
    v["cam_rpm"] = [_number("running: cam_rpm", s, 0, False) for s in speeds]
    if v["clearance_mm"] >= lift:
        raise CamError("running: clearance_mm must be less than lift_mm")
    if ("spring_force_shut_n" in v) != ("spring_rate_n_per_mm" in v):
        raise CamError("running: a spring needs both spring_force_shut_n and spring_rate_n_per_mm")
    if "contact_stress_limit_mpa" in v and "spring_rate_n_per_mm" not in v:
        raise CamError("running: contact_stress_limit_mpa needs a spring: give spring_force_shut_n and spring_rate_n_per_mm")
    if given.get("valve_gear") is not None:
        if "spring_rate_n_per_mm" not in v:
            raise CamError("running: valve_gear needs a spring: give spring_force_shut_n and spring_rate_n_per_mm")
        v["valve_gear"] = _valve_gear(given["valve_gear"])
    return v


def _valve_gear(given):
    _numbers("running: valve_gear", given, {}, ("stiffness_n_per_mm", "damping"))
    out = {}
    for name in ("stiffness_n_per_mm", "damping"):
        if not isinstance(given.get(name), list) or not given[name]:
            raise CamError("running: valve_gear: %s must be a list, to cover the range it might have" % name)
        out[name] = [_number("running: valve_gear: " + name, x, 0, name == "damping") for x in given[name]]
    if max(out["damping"]) >= 1:
        raise CamError("running: valve_gear: damping must be less than 1, as a share of critical")
    return out


def _grinding(given):
    v = _numbers("grinding", given, GRINDING, GRINDING_TEXT)
    turn = 360 / v.get("table_step_deg", 1.0)
    if not 36 <= turn <= 36000 or abs(turn - round(turn)) > 1e-6:
        raise CamError("grinding: table_step_deg must be from 0.01 to 10 and divide a full turn exactly")
    for name in GRINDING_TEXT:
        if name in given and not (isinstance(given[name], str) and given[name].strip() and given[name].isprintable()):
            raise CamError("grinding: %s must be one line of text" % name)
    return v


def _limits(given, running):
    v = _numbers("limits", given, LIMITS)
    if ("greatest_clearance_mm" in v) != ("deflection_mm" in v):
        raise CamError("limits: the ramps' check needs both greatest_clearance_mm and deflection_mm")
    if "seating_velocity_m_s" in v and not running:
        raise CamError("limits: seating_velocity_m_s needs running, for the speeds and the clearance")
    if running and v.get("greatest_clearance_mm", math.inf) < running["clearance_mm"]:
        raise CamError("limits: greatest_clearance_mm is less than running: clearance_mm")
    return v


def _radius_check(contact, theta, least):
    if contact.undercut:
        return {"name": "sharpest radius", "ok": False, "detail": "not worked out, because the lobe would cross itself"}
    i = int(np.argmax(contact.curvature))
    radius = 1 / contact.curvature[i]
    return {"name": "sharpest radius", "ok": bool(radius >= least),
            "detail": "%.2f mm against a limit of %.2f, %s" % (radius, least, from_nose(theta[i] / DEG))}


def _ramp_check(opening, closing, clearance, deflection):
    height, name = min((opening.ramp_height, "opening"), (closing.ramp_height, "closing"))
    return {"name": "ramps cover clearance and deflection", "ok": height > clearance + deflection,
            "detail": "%s ramp %.3f mm high, against %.3f mm of clearance and %.3f mm of deflection" % (name, height, clearance, deflection)}


def _seating_check(rows, limit):
    r = max(rows, key=lambda r: r["seating_velocity_m_s"])
    return {"name": "seating velocity", "ok": r["seating_velocity_m_s"] <= limit,
            "detail": "%.3f m/s against a limit of %.3f, at %g cam rpm" % (r["seating_velocity_m_s"], limit, r["cam_rpm"])}


def _wheel_check(undercut, hollow, wheel):
    ok = not undercut and (hollow is None or hollow > wheel)
    return {"name": "grinding wheel fits the hollow", "ok": ok,
            "detail": "not worked out, because the lobe would cross itself" if undercut else
            "there is no hollow" if hollow is None else
            "tightest hollow radius %.2f mm, wheel radius %.2f mm%s" % (hollow, wheel, "" if ok else "; the hollow must be the larger")}


def _at_speed(v, curve, contact, roller_radius):
    f = curve.f
    top = int(np.argmax(f[0]))
    bend = contact.curvature[top] + (1 / roller_radius if roller_radius else 0.0)
    open_ = np.flatnonzero(f[0] > v["clearance_mm"])
    rows = []
    for rpm in v["cam_rpm"]:
        w = loads.cam_speed(rpm)
        force = loads.holding_force(v["moving_mass_kg"], curve.nose, w, v["spring_margin"])
        pressing = float(loads.spring_force(f[0][top], v["spring_force_shut_n"], v["spring_rate_n_per_mm"], v["clearance_mm"])) if "spring_rate_n_per_mm" in v else force
        rows.append({"cam_rpm": rpm,
                     "peak_acceleration_m_s2": float(f[2].max() / 1000 * w * w),
                     "nose_deceleration_m_s2": float(curve.nose / 1000 * w * w),
                     "spring_force_at_nose_n": force,
                     "opening_velocity_m_s": float(abs(f[1][open_[0]]) / 1000 * w),
                     "seating_velocity_m_s": float(abs(f[1][open_[-1]]) / 1000 * w),
                     # slow running is the worse case: no inertia relieves the spring. Under the spring given, or else the least that holds
                     "nose_stress_when_slow_mpa": None if contact.undercut else loads.hertz_line(pressing, 1 / bend, v["lobe_width_mm"], _e_star(v))})
    return rows


def _with_spring(v, curve, contact, roller_radius, rows):
    """Add each speed's least spring margin and greatest contact stress to its row. Returns the stress when running slowly."""
    lift, acceleration = curve.f[0], curve.f[2]
    gear = v["moving_mass_kg"], v["spring_force_shut_n"], v["spring_rate_n_per_mm"], v["clearance_mm"]

    def place(name, i):
        return {name + "_angle_deg": float(curve.theta[i] / DEG), name + "_lift_mm": float(lift[i])}

    def peak(name, w, known):
        if not known:
            return {name + "_mpa": None, name + "_angle_deg": None, name + "_lift_mm": None}
        force = loads.contact_force(lift, acceleration, w, *gear, angle=contact.angle)
        stress = loads.contact_stress(force, contact.curvature, v["lobe_width_mm"], _e_star(v), roller_radius)
        i = int(np.argmax(stress))
        return {name + "_mpa": float(stress[i]), **place(name, i)}

    for row in rows:
        w = loads.cam_speed(row["cam_rpm"])
        margin = loads.spring_margin(lift, acceleration, w, *gear)
        i = int(np.argmin(margin))
        # once the follower has left the cam, its landing decides the stress, and this model cannot give that
        row.update(least_spring_margin=float(margin[i]), **place("least_spring_margin", i),
                   **peak("peak_stress", w, margin[i] > 1 and not contact.undercut))
    loaded = curve.theta[lift > v["clearance_mm"]] / DEG
    return {"loaded_from_deg": float(loaded[0]), "loaded_to_deg": float(loaded[-1]), **peak("slow_peak", 0.0, not contact.undercut)}


def _e_star(v):
    return v["e_star_gpa"] * 1e9 if "e_star_gpa" in v else loads.STEEL_ON_STEEL


def _spring_check(rows, wanted):
    r = min(rows, key=lambda r: r["least_spring_margin"])
    return {"name": "spring holds the follower", "ok": r["least_spring_margin"] >= wanted,
            "detail": "least margin %.2f against %.2f, at %g cam rpm, %s at %.2f mm lift"
            % (r["least_spring_margin"], wanted, r["cam_rpm"], from_nose(r["least_spring_margin_angle_deg"]), r["least_spring_margin_lift_mm"])}


def _stress_check(slow, rows, limit):
    known = [(slow["slow_peak_mpa"], slow["slow_peak_angle_deg"], "when running slowly")]
    known += [(r["peak_stress_mpa"], r["peak_stress_angle_deg"], "at %g cam rpm" % r["cam_rpm"]) for r in rows if r["peak_stress_mpa"] is not None]
    if known[0][0] is None:
        return {"name": "contact stress", "ok": False, "detail": "not worked out, because the lobe would cross itself"}
    most, angle, when = max(known)
    return {"name": "contact stress", "ok": most <= limit, "detail": "up to %.0f MPa against a limit of %.0f, %s, %s" % (most, limit, when, from_nose(angle))}


def from_nose(angle_deg):
    return "%.1f deg %s the nose" % (abs(angle_deg), "before" if angle_deg < 0 else "after")


def _flexible(v, curve, opening, above):
    """One row for each stiffness and damping, and the motion at each speed."""
    rows, motions = [], []
    top = SEARCH * max(v["cam_rpm"])
    for stiffness in v["valve_gear"]["stiffness_n_per_mm"]:
        frequency = dynamics.natural_frequency(v["moving_mass_kg"], stiffness, v["spring_rate_n_per_mm"])
        for damping in v["valve_gear"]["damping"]:
            gear = v["moving_mass_kg"], stiffness, damping, v["spring_force_shut_n"], v["spring_rate_n_per_mm"], v["clearance_mm"]
            speeds = []
            for rpm in v["cam_rpm"]:
                w = loads.cam_speed(rpm)
                m = dynamics.valve_motion(curve.theta, curve.f, w, *gear)
                motions.append((stiffness, damping, rpm, m))
                main, below = dynamics.least_force(m, curve.theta, curve.f, above)
                if main is None:
                    raise CamError("running: valve_gear: with %g N/mm the valve never opens beyond the reference lift" % stiffness)
                least, angle = main
                speeds.append({"cam_rpm": rpm, "least_contact_force_n": least, "least_contact_force_angle_deg": angle / DEG,
                               "greatest_contact_force_n": float(m.force.max()),
                               "least_contact_force_near_seat_n": below[0] if below else None,
                               "opening_build_up_periods": opening.rise_share * curve.opening_main / w * frequency})
            rows.append({"stiffness_n_per_mm": stiffness, "damping": damping, "natural_frequency_hz": frequency, "speeds": speeds,
                         "contact_lost_from_cam_rpm": dynamics.contact_loss_rpm(curve.theta, curve.f, top, top / SEARCH_STEPS, above, *gear),
                         "searched_to_cam_rpm": top})
    return rows, tuple(motions)


def _contact_check(rows, above):
    row, s = min(((r, s) for r in rows for s in r["speeds"]), key=lambda pair: pair[1]["least_contact_force_n"])
    return {"name": "contact with flexible valve gear", "ok": s["least_contact_force_n"] > 0,
            "detail": "least force %.0f N above %g mm lift, at %g cam rpm, %s, with %g N/mm and damping %g. A screen: only as good as those two figures"
            % (s["least_contact_force_n"], above, s["cam_rpm"], from_nose(s["least_contact_force_angle_deg"]), row["stiffness_n_per_mm"], row["damping"])}
