"""Published cams. README.md, "Compared with published cams", names the sources."""
import math
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from camshaft_profile_designer import design, follower, lift  # noqa: E402

DEG = math.pi / 180


def ball_cam(theta):
    """Lift of the cam in Ball's thesis and its first two derivatives: a four-power polynomial between ramps of constant velocity."""
    base, coefficients, powers = 9.4, (-11.6918407, 2.8498942, -0.5894568, 0.5314033), (2, 9, 78, 80)
    half, ramp_angle, ramp = 60 * DEG, 25 * DEG, 0.5
    main = np.abs(theta) <= half
    x = np.where(main, np.abs(theta) / half, 0)
    f = np.array([sum(c * math.perm(p, n) * x ** (p - n) for c, p in zip(coefficients, powers)) / half ** n for n in range(3)])
    f[0] = np.where(main, base + f[0], np.clip(ramp * (1 - (np.abs(theta) - half) / ramp_angle), 0, None))
    f[1] = np.sign(theta) * np.where(main, f[1], -ramp / ramp_angle)
    f[2] = np.where(main, f[2], 0)
    return f


class TextbookLobes(unittest.TestCase):
    """Theory of Machines, chapter 20. The book rounds its angles and radii, so 0.5% is allowed."""

    def near(self, got, published):
        self.assertLess(abs(got / published - 1), 5e-3, "%.4g against the published %.4g" % (got, published))

    def test_three_arc_lobes_on_a_flat_follower(self):
        # base, flank and nose radius, lift, rpm; then half angle; then what the book gives of: speed m/s, and acceleration m/s2 at
        # the start of lift, the end of the flank, the start of the nose and the top
        lobes = {"20.15": ((30, 82.4, 5, 20, 600), 75, (None, 206.93, 171.13, -134.52, -177.7)),
                 "20.16": ((25, 79.4, 12, 8, 500), 60, (0.77, 149.2, None, None, None)),
                 "20.17": ((16, 52.43, 3.2, 12.2, 600), 75, (None, None, 125.33, -69.11, None)),
                 "20.18": ((15, 35.7, 9.6, 6, 1250), 75, (None, 355.23, None, None, -195.64))}
        for name, ((base, flank, nose, height, rpm), angle, published) in lobes.items():
            theta = np.linspace(-1.6, 1.6, 320001)
            f, half, gamma = lift.three_arc(theta, base, flank, nose, height)
            t, w = np.abs(theta), rpm * 2 * math.pi / 60
            on_flank, on_nose = f[2][(t > gamma) & (t < half)], f[2][t <= gamma]
            got = [np.abs(f[1]).max() * w / 1000] + [a * w * w / 1000 for a in (on_flank[0], on_flank[len(on_flank) // 2 - 1], on_nose[0], on_nose[len(on_nose) // 2])]
            with self.subTest(name):
                self.near(half / DEG, angle)
                for a, b in zip(got, published):
                    if b is not None:
                        self.near(a, b)

    def test_tangent_lobes_on_a_roller(self):
        """The book gives the lift of a lobe with straight flanks. The outline worked back from that lift must have them."""
        lobes = {"20.13": ((30, 17.5, 23.88, 600, 75), (187.6, 303.8, 146.53)), "20.14": ((45, 20, 10, 120, 45), (None, 18.5, 20.73))}
        for name, ((base, roller, nose, rpm, half), published) in lobes.items():
            half *= DEG
            d = (base - nose) / math.cos(half)                    # nose centre from the cam's
            r, reach = base + roller, roller + nose
            turn = math.atan(d * math.sin(half) / r)              # from the start of lift to the end of the flank
            a = np.linspace(0, turn, 5001)
            flank = np.array([r * (1 / np.cos(a) - 1), r * np.sin(a) / np.cos(a) ** 2, r * (1 + np.sin(a) ** 2) / np.cos(a) ** 3])
            x = half - np.linspace(turn, half, 5001)
            q = np.sqrt(reach ** 2 - (d * np.sin(x)) ** 2)
            top = np.array([d * np.cos(x) + q - r, d * np.sin(x) + d * d * np.sin(x) * np.cos(x) / q,
                            -d * np.cos(x) - d * d * np.cos(2 * x) / q - (d * d * np.sin(x) * np.cos(x)) ** 2 / q ** 3])
            k = (rpm * 2 * math.pi / 60) ** 2 / 1000
            with self.subTest(name):
                self.assertLess(np.abs(follower.roller(a, flank, base, roller).curvature).max(), 1e-12)
                self.assertLess(np.abs(1 / follower.roller(half - x, top, base, roller).curvature - nose).max(), 1e-9)
                for got, want in zip((flank[2][0] * k, flank[2][-1] * k, -top[2][-1] * k), published):
                    if want is not None:
                        self.near(got, want)


class Undercutting(unittest.TestCase):
    def test_least_base_circle_for_a_flat_follower(self):
        """Hoorfar and others: 4.30 in diameter, for unit lift over 70 deg at constant acceleration then deceleration."""
        u = np.arange(71) / 70                                    # every degree
        turn, early = 70 * DEG, u <= 0.5
        f = np.array([np.where(early, 2 * u * u, 1 - 2 * (1 - u) ** 2), np.where(early, 4 * u, 4 * (1 - u)) / turn, np.where(early, 4, -4) / turn ** 2])
        self.assertTrue(follower.flat(u * turn, f, 4.29 / 2).undercut)
        self.assertFalse(follower.flat(u * turn, f, 4.31 / 2).undercut)

    def test_least_base_circle_for_a_roller(self):
        """The same paper: 5.56 for a 4.0 roller, on a simple harmonic rise of 2.5 over 50 deg. That limits hollows in the path of the
        roller's centre too. The library does not, since the lobe's own hollow is wider than the path's by the roller's radius."""
        turn, x = 50 * DEG, np.linspace(0, math.pi, 5001)
        f = np.array([1.25 * (1 - np.cos(x)), 1.25 * math.pi / turn * np.sin(x), 1.25 * (math.pi / turn) ** 2 * np.cos(x)])

        def path_hollow(base, roller):                            # a very small roller on the same path shows the path itself
            c = follower.roller(x / math.pi * turn, f, base + roller - 1e-9, 1e-9).curvature
            return -1 / c.min()

        self.assertAlmostEqual(path_hollow(5.56 / 2, 2), 2, delta=0.005)
        self.assertAlmostEqual(2 * path_hollow(0.5, 0.015), 0.03, delta=0.005)
        c = follower.roller(x / math.pi * turn, f, 5.56 / 2, 2).curvature
        self.assertAlmostEqual(-1 / c.min(), path_hollow(5.56 / 2, 2) + 2, places=6)
        self.assertTrue(follower.roller(x / math.pi * turn, f, 4.55 / 2, 2).undercut)
        self.assertFalse(follower.roller(x / math.pi * turn, f, 4.57 / 2, 2).undercut)


class EngineCam(unittest.TestCase):
    """Ball's cam: 18 mm base circle, 9.4 mm lift, flat follower."""

    def test_published_coefficients_were_copied_correctly(self):
        f = ball_cam(np.array([0, 60 * DEG]))
        self.assertAlmostEqual(f[0][0], 9.4)
        self.assertAlmostEqual(f[0][1], 0.5, places=6)                       # meets the ramp's height
        self.assertAlmostEqual(f[1][1] * DEG, -0.5 / 25, places=6)           # and its velocity

    def test_the_library_matches_its_sharpness(self):
        """The figures in the table in README.md."""
        theta = np.linspace(-85, 85, 34001) * DEG
        f = ball_cam(theta)
        published = follower.flat(theta, f, 18)
        self.assertAlmostEqual(1 / published.curvature.max(), 4.41, delta=0.01)
        self.assertAlmostEqual(np.abs(published.offset).max(), 14.33, delta=0.01)
        ramp = {"ramp_blend_deg": 10, "ramp_hold_deg": 20, "ramp_velocity_mm_per_deg": 0.02}
        for shares, radius, travel in (({"rise_share": 0.06, "hold_share": 0, "fall_share": 0.16, "nose_build_share": 0.6}, 4.40, 14.14),
                                       ({"rise_share": 0.057, "hold_share": 0.018, "fall_share": 0.354}, 2.03, 15.34)):
            with self.subTest(radius):
                limits = design({"lift_mm": 9.4, "base_radius_mm": 18, "reference_lift_mm": 1, "duration_deg": lift.duration_at(theta, f[0], 1) / DEG,
                                 "opening": {**ramp, **shares}, "follower": {"type": "flat"}}).report["limits"]
                self.assertAlmostEqual(limits["least_convex_radius_mm"], radius, delta=0.01)
                self.assertAlmostEqual(limits["contact_travel_mm"], travel, delta=0.01)


if __name__ == "__main__":
    unittest.main()
