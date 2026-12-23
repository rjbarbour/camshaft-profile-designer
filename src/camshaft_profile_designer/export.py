"""CSV and DXF text. Each function returns a string, so a program can use it without touching a disk."""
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
