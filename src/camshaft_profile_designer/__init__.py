"""Design and check a cam lobe.

    from camshaft_profile_designer import design
    result = design(spec)        # spec is a dict, as in examples/flat.json

The modules below can also be used on their own:

    lift      lift curves and their first six derivatives
    follower  what a flat or round follower does with a lift curve
    loads     spring force, seating velocity and contact stress
    export    CSV and DXF files
    spec      the JSON specification, and design()

Rigid kinematics only. Lengths are millimetres. Angles are radians inside
the library and degrees in specifications, reports and files.
"""
from .errors import CamError
from .lift import LiftCurve, Side, duration_at, solve
from .spec import Design, design

__all__ = ["CamError", "Design", "LiftCurve", "Side", "design", "duration_at", "solve"]
__version__ = "0.1.0"
