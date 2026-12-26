"""The functions other programs rely on. README.md, "Supported interface", describes them.

If a test here fails, the change affects those programs: put it in CHANGELOG.md under "Interface and results".
"""
import inspect
import math
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import camshaft_profile_designer as package  # noqa: E402
from camshaft_profile_designer import lift, loads  # noqa: E402

DEG = math.pi / 180
NOSE, PEAK, MAIN, LIFT = 15.6459, 46.3417, 74.999, 5.1872
NEEDED = inspect.Parameter.empty
ARGUMENTS = {
    lift.solve: {"lift": NEEDED, "reference_lift": NEEDED, "duration": NEEDED, "opening": NEEDED, "closing": None},
    lift.Side: {"ramp_blend": NEEDED, "ramp_hold": NEEDED, "ramp_velocity": NEEDED, "rise_share": NEEDED, "hold_share": NEEDED,
                "fall_share": NEEDED, "nose_build_share": None},
    lift.three_arc: {"theta": NEEDED, "base_radius": NEEDED, "flank_radius": NEEDED, "nose_radius": NEEDED, "lift": NEEDED},
    lift.duration_at: {"theta": NEEDED, "lift": NEEDED, "level": NEEDED},
    loads.hertz_line: {"force": NEEDED, "radius_mm": NEEDED, "width_mm": NEEDED, "e_star": 115e9},
    loads.cam_speed: {"rpm": NEEDED},
}


class SupportedInterface(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        side = lift.Side(10 * DEG, 10 * DEG, 0.012 / DEG, 0.15, 0.05, 0.2)
        cls.curve = lift.solve(9.0, 1.0, 120 * DEG, side)

    def test_arguments(self):
        """New arguments may be added at the end if they have a default."""
        for function, want in ARGUMENTS.items():
            with self.subTest(function.__name__):
                got = list(inspect.signature(function).parameters.items())
                self.assertEqual({name: p.default for name, p in got[:len(want)]}, want)
                self.assertEqual([name for name, _ in got[:len(want)]], list(want))
                for name, p in got[len(want):]:
                    self.assertIsNot(p.default, NEEDED, name)

    def test_layout_of_a_lift_curve(self):
        c = self.curve
        self.assertEqual(c.f.shape, (7, c.theta.size))
        self.assertTrue((np.diff(c.theta) > 0).all())
        self.assertAlmostEqual(c.theta[np.argmax(c.f[0])], 0, places=6)
        self.assertGreater(c.f[1][c.theta < -30 * DEG].max(), 0)          # opening first, so velocity starts positive
        for name in ("opening_main", "closing_main", "peak_opening", "peak_closing", "nose"):
            with self.subTest(name):
                self.assertGreater(getattr(c, name), 0)

    def test_figures_of_a_solved_curve(self):
        """Recorded from version 0.1.0. The tolerance covers its duration, which was up to 0.05 degrees out."""
        c = self.curve
        for name, got, recorded in (("nose, mm/rad2", c.nose, NOSE), ("peak opening, mm/rad2", c.peak_opening, PEAK),
                                    ("main angle, deg", c.opening_main / DEG, MAIN), ("lift 40 deg before the nose, mm", np.interp(-40 * DEG, c.theta, c.f[0]), LIFT)):
            with self.subTest(name):
                self.assertAlmostEqual(got / recorded, 1, delta=2e-3)

    def test_duration_is_a_plain_number_in_radians(self):
        theta = np.linspace(-1, 1, 20001)
        got = lift.duration_at(theta, 1 - np.abs(theta), 0.25)            # a triangle, open for 1.5 at a quarter of its height
        self.assertIsInstance(got, float)
        self.assertAlmostEqual(got, 1.5, delta=2.1e-4)
        self.assertEqual(lift.duration_at(theta, 1 - np.abs(theta), 2), 0)

    def test_three_arc(self):
        f, half, nose = lift.three_arc(np.linspace(-2, 2, 4001), 16.0, 45.0, 4.0, 8.0)
        self.assertEqual(f.shape, (7, 4001))
        self.assertAlmostEqual(f[0].max(), 8, places=9)
        self.assertTrue(0 < nose < half < math.pi)
        # the nose and flank arcs touch, so their centres are 45 - 4 apart; sides 29 and 20 about the cam centre
        self.assertAlmostEqual(math.cos(math.pi - half), (29 ** 2 + 20 ** 2 - 41 ** 2) / (2 * 29 * 20))

    def test_loads(self):
        self.assertAlmostEqual(loads.cam_speed(3000), 100 * math.pi)
        # 1 kN on 10 mm of width and a 10 mm radius: sqrt(1e5 N/m x 115e9 Pa / (pi x 0.01 m)) = 605.0 MPa
        self.assertAlmostEqual(loads.hertz_line(1000, 10, 10), 605.0, delta=0.1)

    def test_the_changelog_has_this_version(self):
        self.assertIn("## %s" % package.__version__, (ROOT / "CHANGELOG.md").read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
