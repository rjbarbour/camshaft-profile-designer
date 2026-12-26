"""CSV, DXF and job sheet text. Each function returns a string, so a program can use it without touching a disk."""
import math

import numpy as np

from .lift import NAMES


def lift_csv(theta, f, step_deg=0.5):
    """Lift and its six derivatives, per cam degree, at round angles from the nose."""
    deg = math.pi / 180
    grid = np.arange(math.ceil(theta[0] / deg / step_deg), math.floor(theta[-1] / deg / step_deg) + 1) * step_deg
    rows = [grid] + [np.interp(grid * deg, theta, f[k]) * deg ** k for k in range(7)]
    head = ["cam_angle_deg", "lift_mm", "velocity_mm_per_deg"] + ["%s_mm_per_deg%d" % (NAMES[k], k) for k in range(2, 7)]
    return "\n".join([",".join(head)] + [",".join("%.9g" % x for x in row) for row in zip(*rows)]) + "\n"


def lift_table(theta, f, step_deg=1.0):
    """Lift alone against cam angle for one full turn, base circle included. -180 deg is there and 180, the same place, is not."""
    n = round(360 / step_deg)
    grid = np.arange(n) * 360 / n - 180
    lift = np.interp(np.radians(grid), theta, f[0], period=2 * math.pi)
    return "\n".join(["cam_angle_deg,lift_mm"] + ["%.9g,%.6f" % (a, abs(s)) for a, s in zip(grid, lift)]) + "\n"


def motion_csv(motions, step_deg=0.5):
    """Valve lift and contact force with flexible valve gear, while the valve is off its seat, for every case and speed."""
    deg = math.pi / 180
    out = ["stiffness_n_per_mm,damping,cam_rpm,cam_angle_deg,valve_lift_mm,contact_force_n"]
    for stiffness, damping, rpm, m in motions:
        for a in np.arange(math.ceil(m.theta[0] / deg / step_deg), math.floor(m.theta[-1] / deg / step_deg) + 1) * step_deg:
            out.append("%g,%g,%g,%g,%.6f,%.2f" % (stiffness, damping, rpm, a, np.interp(a * deg, m.theta, m.lift), np.interp(a * deg, m.theta, m.force)))
    return "\n".join(out) + "\n"


def outline_csv(points):
    return "\n".join(["x_mm,y_mm"] + ["%.6f,%.6f" % tuple(p) for p in points]) + "\n"


def outline_dxf(points, layer="LOBE"):
    """The closed outline as one polyline, in DXF release 12. That release has no field for units; they are millimetres."""
    pairs = [(999, "Cam lobe outline, millimetres"), (0, "SECTION"), (2, "HEADER"), (9, "$ACADVER"), (1, "AC1009"), (0, "ENDSEC"),
             (0, "SECTION"), (2, "ENTITIES"),
             (0, "POLYLINE"), (8, layer), (66, 1), (10, "0.0"), (20, "0.0"), (30, "0.0"), (70, 1)]
    for x, y in points:
        pairs += [(0, "VERTEX"), (8, layer), (10, "%.6f" % x), (20, "%.6f" % y), (30, "0.0")]
    pairs += [(0, "SEQEND"), (8, layer), (0, "ENDSEC"), (0, "EOF")]
    return "".join("%3d\n%s\n" % p for p in pairs)


def job_sheet(spec, report):
    """One page that says which lobe the files describe. Takes the specification and the report on it, and states nothing that is in neither."""
    shape, limits, follower = report["shape"], report["limits"], spec["follower"]
    grinding, running = spec.get("grinding") or {}, spec.get("running") or {}
    flat, clockwise = follower["type"] == "flat", spec.get("rotation", "clockwise") == "clockwise"
    failed = [c for c in report["checks"] if not c["ok"]]

    def mm(x):
        return "not stated" if x is None else "%.3f mm" % x

    lines = ["CAM LOBE JOB SHEET", "",
             "One lobe, designed by calculation with camshaft-profile-designer. It is not a whole camshaft: the position of",
             "this lobe on the shaft, the journals and the drive must be given separately."]
    if failed:
        lines += ["", "DO NOT GRIND. This lobe failed %d of its checks:" % len(failed)] + ["- %s: %s" % (c["name"], c["detail"]) for c in failed]
    lines += ["", "UNITS AND ANGLES",
              "Lengths: millimetres",
              "Angles: degrees of cam rotation, not crank degrees",
              "Zero angle: the nose, at greatest lift",
              "Direction: negative angles are the opening side, before the nose; positive angles are the closing side, after it",
              "", "LOBE",
              "Base circle radius: %s" % mm(spec["base_radius_mm"]),
              "Greatest lift: %s" % mm(shape["lift_mm"]),
              "Lift reference: movement of the follower below, from the base circle; no valve clearance is taken off",
              "Duration: %.2f deg at %g mm lift" % (shape["duration_deg"], shape["reference_lift_mm"]),
              "Leaves the base circle: %.2f deg before the nose" % shape["opening_angle_deg"],
              "Returns to it: %.2f deg after the nose" % shape["closing_angle_deg"],
              "Least convex radius: %s" % mm(limits["least_convex_radius_mm"]),
              "Tightest hollow radius: %s" % ("no hollow" if limits["least_hollow_radius_mm"] is None else mm(limits["least_hollow_radius_mm"])),
              "Lobe width: %s" % mm(running.get("lobe_width_mm")),
              "", "FOLLOWER",
              "Follower: %s, moving in a straight line through the cam's centre" % ("flat face, square to its line of travel" if flat else "roller, or a curved pad centred on its line of travel"),
              "Follower radius: %s%s" % (mm(follower.get("radius_mm")), ", of the face's edge" if flat and "radius_mm" in follower else ""),
              "", "ROTATION",
              "Rotation: %s" % ("clockwise" if clockwise else "anticlockwise"),
              "Rotation seen: as the outline files are drawn, x to the right and y up, nose to the right, opening flank %s it" % ("below" if clockwise else "above"),
              "End of the shaft it is seen from: %s" % grinding.get("viewed_from", "not stated"),
              "", "GRINDING",
              "Grinding wheel radius: %s" % mm(grinding.get("wheel_radius_mm")),
              "Material: %s" % grinding.get("material", "not stated"),
              "Heat treatment: %s" % grinding.get("heat_treatment", "not stated"),
              "Tolerances: %s" % grinding.get("tolerances", "not stated"),
              "", "FILES",
              "lift-table.csv: cam angle and lift for one full turn, every %g deg" % grinding.get("table_step_deg", 1.0),
              "lift.csv: lift and its six derivatives, every 0.5 deg, off the base circle only",
              "outline.csv and outline.dxf: the finished lobe, cam centre at 0, 0, in millimetres",
              "", "TO CONFIRM WITH THE GRINDER BEFORE CUTTING",
              "- That the follower type and radius, base circle and lobe width above match the parts.",
              "- Which end of the shaft the rotation is seen from.",
              "- That the lift table's step, zero and direction suit the machine.",
              "- The largest radius of wheel that will be used. It must be smaller than the tightest hollow radius, if there is one.",
              "- Material, heat treatment, and whether any allowance for finishing or coating is needed.",
              "- Tolerances, and how the finished lobe will be measured."]
    return "\n".join(lines) + "\n"
