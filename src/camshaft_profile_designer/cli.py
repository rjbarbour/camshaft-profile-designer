"""Command line.

Exit codes: 0 the lobe passes its checks; 1 it breaks a limit; 2 the
specification or a file is wrong, so there is no result; 141 whatever was
reading standard output stopped before the end, as head does.
"""
import argparse
import json
import os
import sys
from pathlib import Path

from . import __version__, export
from .errors import CamError
from .spec import design, from_nose

CUT_SHORT = 141            # what a shell reports for a program stopped by a closed pipe

EXAMPLE = {
    "lift_mm": 9.0, "base_radius_mm": 17.0, "reference_lift_mm": 1.0, "duration_deg": 120.0, "rotation": "clockwise",
    "opening": {"ramp_blend_deg": 10.0, "ramp_hold_deg": 10.0, "ramp_velocity_mm_per_deg": 0.012,
                "rise_share": 0.15, "hold_share": 0.05, "fall_share": 0.2},
    "closing": {"ramp_blend_deg": 10.0, "ramp_hold_deg": 15.0, "ramp_velocity_mm_per_deg": 0.010,
                "rise_share": 0.18, "hold_share": 0.05, "fall_share": 0.22},
    "follower": {"type": "flat", "radius_mm": 16.0},
    "running": {"cam_rpm": [1000, 3000], "moving_mass_kg": 0.1, "spring_margin": 1.3, "clearance_mm": 0.15, "lobe_width_mm": 14.0},
}


def summary(report):
    s, m = report["shape"], report["limits"]
    out = ["Lift %.3f mm, open %.1f deg at %g mm (cam degrees)" % (s["lift_mm"], s["duration_deg"], s["reference_lift_mm"]),
           "Off the base circle %.1f deg before the nose to %.1f after, ramps included" % (s["opening_angle_deg"], s["closing_angle_deg"]),
           "Contact moves %.2f mm from the follower's centre; pressure angle up to %.1f deg" % (m["contact_travel_mm"], m["max_pressure_angle_deg"])]
    if m["least_convex_radius_mm"] is not None:
        out.append("Sharpest convex radius %.2f mm; %s" % (m["least_convex_radius_mm"], "no hollow" if m["least_hollow_radius_mm"] is None
                                                             else "tightest hollow radius %.2f mm" % m["least_hollow_radius_mm"]))
    slow = report.get("contact_stress")
    if slow and slow["slow_peak_mpa"] is not None:
        out.append("Contact stress up to %.0f MPa when running slowly, %s at %.2f mm lift" % (slow["slow_peak_mpa"], from_nose(slow["slow_peak_angle_deg"]), slow["slow_peak_lift_mm"]))
    for r in report.get("running", []):
        out.append("At %g cam rpm: spring at least %.0f N at the nose, valve seats at %.2f m/s" % (r["cam_rpm"], r["spring_force_at_nose_n"], r["seating_velocity_m_s"])
                   + (", contact stress up to %.0f MPa" % r["peak_stress_mpa"] if r.get("peak_stress_mpa") is not None else ""))
    for r in report.get("flexible_valve_gear", []):
        lost = r["contact_lost_from_cam_rpm"]
        out.append("With %g N/mm valve gear, damping %g: %s" % (r["stiffness_n_per_mm"], r["damping"], "contact kept to %.0f cam rpm" % r["searched_to_cam_rpm"]
                                                                if lost is None else "contact first lost near %.0f cam rpm" % lost))
    out += ["%s  %s: %s" % ("pass" if c["ok"] else "FAIL", c["name"], c["detail"]) for c in report["checks"]]
    if report["not_checked"]:
        out.append("Not checked, for want of a figure from you:")
        out += ["  %s (%s)" % (n["name"], n["needs"]) for n in report["not_checked"]]
    return "\n".join(out)


def _say(text, stream):
    """Print, and return whether it was read. False, quietly, if the reader has gone, as when output is piped to head."""
    try:
        print(text, file=stream, flush=True)
        return True
    except BrokenPipeError:                # what is left must go somewhere, or Python complains again as it exits
        nowhere = os.open(os.devnull, os.O_WRONLY)
        os.dup2(nowhere, stream.fileno())
        os.close(nowhere)
        return False


def main(argv=None):
    ap = argparse.ArgumentParser(prog="camshaft-profile-designer", description="Design and check a cam lobe from a JSON specification.")
    ap.add_argument("--version", action="version", version=__version__)
    sub = ap.add_subparsers(dest="command", required=True)
    sub.add_parser("example", help="print an example specification")
    d = sub.add_parser("design", help="design the lobe and check it")
    d.add_argument("spec", help="specification file, or - to read it from standard input")
    d.add_argument("-o", "--out", metavar="FOLDER", help="write the report, lift, outline and job sheet files here")
    d.add_argument("--json", action="store_true", help="print the report as JSON instead of a summary")
    args = ap.parse_args(argv)
    if args.command == "example":
        return 0 if _say(json.dumps(EXAMPLE, indent=2), sys.stdout) else CUT_SHORT
    try:
        text = sys.stdin.read() if args.spec == "-" else Path(args.spec).read_text(encoding="utf-8")
        given = json.loads(text)
        result = design(given)
        report = json.dumps(result.report, indent=2, allow_nan=False)
        if args.out:
            folder = Path(args.out)
            folder.mkdir(parents=True, exist_ok=True)
            files = {"report.json": report + "\n", "lift.csv": export.lift_csv(result.curve.theta, result.curve.f)}
            if result.motions:
                files["valve_motion.csv"] = export.motion_csv(result.motions)
            else:
                (folder / "valve_motion.csv").unlink(missing_ok=True)
            outlines = {"outline.csv": export.outline_csv(result.outline), "outline.dxf": export.outline_dxf(result.outline),
                        "lift-table.csv": export.lift_table(result.curve.theta, result.curve.f, (given.get("grinding") or {}).get("table_step_deg", 1.0)),
                        "job-sheet.txt": export.job_sheet(given, result.report)}
            if result.report["checks"][0]["ok"]:
                files.update(outlines)
            else:                          # do not leave an earlier lobe's outline beside this report
                for name in outlines:
                    (folder / name).unlink(missing_ok=True)
                _say("camshaft-profile-designer: no outline written, because the lobe would cross itself", sys.stderr)
            for name, content in files.items():
                (folder / name).write_text(content, encoding="utf-8")
    except (CamError, OSError, UnicodeDecodeError, json.JSONDecodeError) as e:
        _say("camshaft-profile-designer: %s" % e, sys.stderr)
        return 2
    if not _say(report if args.json else summary(result.report), sys.stdout):
        return CUT_SHORT
    return 0 if result.ok else 1
