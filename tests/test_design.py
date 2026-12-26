"""Run from the repository root: python3 -m unittest discover -s tests"""
import contextlib
import copy
import io
import json
import math
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from camshaft_profile_designer import CamError, design, export, follower, lift, loads  # noqa: E402
from camshaft_profile_designer.cli import EXAMPLE, main  # noqa: E402

DEG = math.pi / 180
ROLLER = {"type": "roller", "radius_mm": 9.0}


def spec(**changes):
    out = copy.deepcopy(EXAMPLE)
    out.update(changes)
    return out


def curvature_of(points):
    """Signed curvature of an outline from its points alone."""
    d1 = np.gradient(points, axis=0)
    d2 = np.gradient(d1, axis=0)
    return (d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]) / np.linalg.norm(d1, axis=1) ** 3


def follow_flat(points, angles):
    """Height of a flat face resting on the outline, at each cam angle."""
    return (points @ np.stack([np.cos(angles), np.sin(angles)])).max(axis=0)


def follow_round(points, angles, radius):
    """Height of a roller's centre resting on the outline, at each cam angle."""
    out = []
    for a in angles:
        along = points @ [math.cos(a), math.sin(a)]
        across = points @ [-math.sin(a), math.cos(a)]
        near = np.abs(across) < radius
        out.append((along[near] + np.sqrt(radius ** 2 - across[near] ** 2)).max())
    return np.array(out)


class LiftCurves(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.made = {"symmetrical": design(spec(closing=None)), "two-sided": design(EXAMPLE)}

    def test_meets_the_specification(self):
        for name, d in self.made.items():
            with self.subTest(name):
                th, f = d.curve.theta, d.curve.f
                self.assertAlmostEqual(f[0].max(), 9.0, places=6)
                self.assertAlmostEqual(th[np.argmax(f[0])], 0, places=6)
                self.assertAlmostEqual(lift.duration_at(th, f[0], 1.0) / DEG, 120, delta=1e-3)
                self.assertAlmostEqual(f[0][-1], 0, places=9)
                self.assertTrue((f[0] >= -1e-9).all())

    def test_short_and_long_durations(self):
        for want in (100, 160):
            with self.subTest(want):
                self.assertAlmostEqual(design(spec(duration_deg=want)).report["shape"]["duration_deg"], want, delta=1e-3)

    def test_duration_is_measured_between_the_samples(self):
        th = np.linspace(-4, 4, 9)                                # a parabola, with only nine samples
        curve = 10 - th ** 2 / 2
        self.assertEqual(lift.duration_at(th, curve, 5.5), 6)     # crosses on a sample, at 3 each side
        self.assertAlmostEqual(lift.duration_at(th, curve, 7.0), 4.8)        # 8 at 2 and 5.5 at 3, so 7 is 0.4 of the way
        self.assertIs(type(lift.duration_at(th, curve, 7.0)), float)
        self.assertEqual(lift.duration_at(th, curve, 10.0), 0)    # touches it at the top
        self.assertEqual(lift.duration_at(th, curve, 11.0), 0)    # never reaches it
        self.assertEqual(lift.duration_at(th, curve, 1.0), 8)     # above it from end to end
        self.assertAlmostEqual(lift.duration_at(th[4:], curve[4:], 7.0), 2.4)              # starts above it
        self.assertAlmostEqual(lift.duration_at(th[:5], curve[:5], 7.0), 2.4)              # ends above it

    def test_duration_is_the_one_asked_for(self):
        """Counted on samples about 0.0002 deg apart, far closer than those the lobe was solved with."""
        def side(blend, hold, velocity, *shares):
            return lift.Side(blend * DEG, hold * DEG, velocity / DEG, *shares)
        rng = np.random.default_rng(1)
        lobes = [(120, 9.0, side(10, 10, 0.012, 0.15, 0.05, 0.2), side(10, 15, 0.010, 0.18, 0.05, 0.22))]       # the example
        for _ in range(4):
            one, two = (side(rng.uniform(6, 14), rng.uniform(5, 15), rng.uniform(0.008, 0.013), rng.uniform(0.13, 0.19), 0.05, rng.uniform(0.18, 0.25)) for _ in "ab")
            lobes.append((rng.uniform(100, 150), rng.uniform(6, 11), one, two))
        for want, height, *sides in lobes:
            with self.subTest(want):
                curve = lift.solve(height, 1.0, want * DEG, *sides)
                got = 0
                for one, main in zip(sides, (curve.opening_main, curve.closing_main)):
                    x, f, *_ = lift.build_side(one, height, main, 400001)
                    got += x[-1] - x[f[0] >= 1.0][0]
                self.assertAlmostEqual(got / DEG, want, delta=1e-3)

    def test_each_row_is_the_slope_of_the_one_before(self):
        for name, d in self.made.items():
            for k in range(6):
                with self.subTest(name, row=k + 1):
                    slope = np.gradient(d.curve.f[k], d.curve.theta)[2:-2]
                    want = d.curve.f[k + 1][2:-2]
                    self.assertLess(np.abs(slope - want).max(), 2e-3 * np.abs(want).max())

    def test_every_row_is_continuous(self):
        """The largest jump between neighbouring samples halves when the samples are twice as close. A step would stay."""
        side = lift.Side(10 * DEG, 12 * DEG, 0.011 / DEG, 0.2, 0.06, 0.25, 0.5)
        coarse, fine = (lift.build_side(side, 8.0, 70 * DEG, n)[1] for n in (20001, 40001))
        for k in range(7):
            with self.subTest(row=k):
                self.assertAlmostEqual(np.abs(np.diff(coarse[k])).max() / np.abs(np.diff(fine[k])).max(), 2, delta=0.05)

    def test_no_step_where_the_sides_meet(self):
        d = self.made["two-sided"]
        top = int(np.argmin(np.abs(d.curve.theta)))
        for k in range(2, 7):
            with self.subTest(row=k):
                near = d.curve.f[k][top - 2:top + 3]
                self.assertLess(np.ptp(near), 1e-5 * np.abs(d.curve.f[k]).max())

    def test_exact_heights_match_the_integrated_curve(self):
        for build in (None, 0.5):
            side = lift.Side(10 * DEG, 12 * DEG, 0.011 / DEG, 0.2, 0.06, 0.25, build)
            built = lift.build_side(side, 8.0, 70 * DEG)
            for exact, summed in zip(lift._heights(side, 8.0, 70 * DEG), built[2:]):
                self.assertAlmostEqual(exact / summed, 1, places=6)

    def test_deceleration_builds_over_its_own_share(self):
        same = design(spec(opening={**EXAMPLE["opening"], "nose_build_share": EXAMPLE["opening"]["fall_share"]}))
        self.assertTrue(np.array_equal(same.curve.f, self.made["two-sided"].curve.f))
        slow = {**EXAMPLE["opening"], "nose_build_share": 0.55}
        eased = design(spec(opening=slow, closing=slow))
        self.assertGreater(eased.report["limits"]["least_convex_radius_mm"], self.made["symmetrical"].report["limits"]["least_convex_radius_mm"] + 1)

    def test_swapping_the_sides_mirrors_the_curve(self):
        d = self.made["two-sided"]
        e = design(spec(opening=EXAMPLE["closing"], closing=EXAMPLE["opening"]))
        at = np.linspace(-90, 90, 181) * DEG
        self.assertLess(np.abs(np.interp(at, d.curve.theta, d.curve.f[0]) - np.interp(-at, e.curve.theta, e.curve.f[0])).max(), 2e-3)


class Followers(unittest.TestCase):
    def test_outline_gives_back_the_lift(self):
        at = np.linspace(-100, 100, 81) * DEG
        for f, rest in (({"type": "flat"}, 17.0), (ROLLER, 26.0)):
            with self.subTest(f["type"]):
                d = design(spec(follower=f))
                pts = follower.closed_outline(d.curve.theta, d.contact, 17.0, spacing=0.02 * DEG)
                got = follow_flat(pts, at) if f["type"] == "flat" else follow_round(pts, at, 9.0)
                want = np.interp(at, d.curve.theta, d.curve.f[0], left=0, right=0)
                self.assertLess(np.abs(got - rest - want).max(), 1e-3)

    def test_curvature_matches_the_outline(self):
        for f in ({"type": "flat"}, ROLLER):
            with self.subTest(f["type"]):
                c = design(spec(follower=f, closing=None)).contact      # one side mirrored, so evenly spaced samples
                part = slice(50, -50, 10)
                pts = c.outline[part]
                self.assertLess(np.abs(curvature_of(pts) - c.curvature[part])[3:-3].max(), 2e-3)

    def test_round_cam_off_centre(self):
        """A circle turning about a point off its centre has an exact lift for both followers."""
        R, e, r = 20.0, 4.0, 7.0
        th = np.linspace(-math.pi, math.pi, 7201)
        c, s = np.cos(th), np.sin(th)
        f = np.array([e * (1 + c), -e * s, -e * c])
        flat = follower.flat(th, f, R - e)
        self.assertLess(np.abs(np.hypot(flat.outline[:, 0] - e, flat.outline[:, 1]) - R).max(), 1e-9)
        self.assertLess(np.abs(flat.curvature - 1 / R).max(), 1e-12)
        q = np.sqrt((R + r) ** 2 - (e * s) ** 2)
        g = np.array([e * c + q - (R + r - e), -e * s - e * e * s * c / q,
                      -e * c - e * e * (c * c - s * s) / q - (e * e * s * c) ** 2 / q ** 3])
        rolled = follower.roller(th, g, R - e, r)
        self.assertLess(np.abs(np.hypot(rolled.outline[:, 0] - e, rolled.outline[:, 1]) - R).max(), 1e-9)
        self.assertLess(np.abs(rolled.curvature - 1 / R).max(), 1e-9)
        self.assertLess(np.abs(np.sin(rolled.angle) + e * s / (R + r)).max(), 1e-9)

    def test_three_arc_lobe_has_its_own_radii(self):
        th = np.linspace(-1.5, 1.5, 3001)
        f, half, nose = lift.three_arc(th, 16.0, 45.0, 4.0, 8.0)
        rho = 1 / follower.flat(th, f, 16.0).curvature
        t = np.abs(th)
        self.assertLess(np.abs(rho[t < nose - 0.01] - 4).max(), 1e-9)
        self.assertLess(np.abs(rho[(t > nose + 0.01) & (t < half - 0.01)] - 45).max(), 1e-9)

    def test_a_hollow_flank_is_reported(self):
        d = design(spec(follower=ROLLER, base_radius_mm=14.0))
        self.assertGreater(d.report["limits"]["least_hollow_radius_mm"], 0)
        self.assertIsNone(design(spec()).report["limits"]["least_hollow_radius_mm"])

    def test_a_lobe_that_cannot_exist_fails(self):
        for f in ({"type": "flat"}, {"type": "roller", "radius_mm": 40.0}):
            with self.subTest(f["type"]):
                d = design(spec(follower=f, base_radius_mm=8.0, duration_deg=100.0))
                self.assertFalse(d.ok)
                self.assertFalse(d.report["checks"][0]["ok"])
                json.dumps(d.report, allow_nan=False)

    def test_other_limits(self):
        self.assertFalse(design(spec(follower={"type": "flat", "radius_mm": 10.0})).ok)
        self.assertFalse(design(spec(follower={**ROLLER, "max_pressure_angle_deg": 5.0})).ok)
        self.assertTrue(design(spec(follower={**ROLLER, "max_pressure_angle_deg": 60.0})).ok)

    def test_rotation_mirrors_the_outline(self):
        a, b = design(EXAMPLE).outline, design(spec(rotation="anticlockwise")).outline
        self.assertTrue(np.allclose(a * [1, -1], b[::-1]))
        area = lambda p: np.sum(p[:, 0] * np.roll(p[:, 1], -1) - p[:, 1] * np.roll(p[:, 0], -1)) / 2
        self.assertGreater(area(a), 0)
        self.assertGreater(area(b), 0)


class Loads(unittest.TestCase):
    def test_seating_on_the_ramp(self):
        row = design(EXAMPLE).report["running"][1]
        per_second = 3000 / 60 * 360                              # degrees
        self.assertAlmostEqual(row["opening_velocity_m_s"], 0.012 * per_second / 1000, places=6)
        self.assertAlmostEqual(row["seating_velocity_m_s"], 0.010 * per_second / 1000, places=6)

    def test_line_contact(self):
        # p = sqrt(load per metre x E* / (pi R)): 100 kN/m on a 10 mm radius
        self.assertAlmostEqual(loads.hertz_line(1000, 10, 10, 115e9), math.sqrt(1e5 * 115e9 / (math.pi * 0.01)) / 1e6)


class Springs(unittest.TestCase):
    def test_nose_stress_uses_the_spring_given(self):
        """By hand: 200 N with the valve shut and 20 N/mm over 9 - 0.15 mm of lift is 377 N at the nose, at any speed."""
        def nose(**spring):
            d = design(spec(running={**EXAMPLE["running"], **spring}))
            top = int(np.argmax(d.curve.f[0]))
            return d.report["running"], 1 / d.contact.curvature[top]
        rows, radius = nose(spring_force_shut_n=200.0, spring_rate_n_per_mm=20.0)
        for row in rows:
            self.assertAlmostEqual(row["nose_stress_when_slow_mpa"], loads.hertz_line(377.0, radius, 14.0), delta=0.01)
        stronger, _ = nose(spring_force_shut_n=400.0, spring_rate_n_per_mm=20.0)
        self.assertGreater(stronger[0]["nose_stress_when_slow_mpa"], rows[0]["nose_stress_when_slow_mpa"])
        plain, _ = nose()                  # with no spring given it is as before: under the least force that holds the follower
        for row in plain:
            self.assertAlmostEqual(row["nose_stress_when_slow_mpa"], loads.hertz_line(row["spring_force_at_nose_n"], radius, 14.0), places=6)

    def test_margin_by_hand(self):
        """0.1 kg at 300 radians a second, on a spring of 100 N and 10 N/mm. The lift is 5 + 5 cos(angle) mm.

        Top:    lift 10,  spring 100 + 100 = 200 N, inertia 0.1 x 0.005  x 90000 = 45 N,   margin 4.444
        60 deg: lift 7.5, spring 100 + 75  = 175 N, inertia 0.1 x 0.0025 x 90000 = 22.5 N, margin 7.778
        120:    lift 2.5, but the acceleration is upward, so the spring is not needed
        """
        lifts, accelerations = np.array([10, 7.5, 2.5]), np.array([-5, -2.5, 2.5])
        got = loads.spring_margin(lifts, accelerations, 300.0, 0.1, 100.0, 10.0)
        self.assertAlmostEqual(got[0], 200 / 45)
        self.assertAlmostEqual(got[1], 175 / 22.5)
        self.assertEqual(got[2], math.inf)
        # 0.5 mm of clearance is taken up before the spring is compressed: 195 N at the top
        self.assertAlmostEqual(loads.spring_margin(lifts, accelerations, 300.0, 0.1, 100.0, 10.0, 0.5)[0], 195 / 45)
        # with the valve still shut the spring presses on its seat, not on the follower, so there is no margin to give
        self.assertEqual(loads.spring_margin(lifts, accelerations, 300.0, 0.1, 100.0, 10.0, 8.0)[1], math.inf)

    def test_least_margin_is_not_always_at_the_nose(self):
        """Constant deceleration, 40 mm per radian squared: 360 N at 0.1 kg and 300 radians a second. The spring is weakest at the least lift."""
        th = np.linspace(-0.5, 0.5, 101)
        got = loads.spring_margin(10 - 20 * th ** 2, np.full(101, -40.0), 300.0, 0.1, 100.0, 10.0)
        self.assertEqual(int(np.argmin(got)) % 100, 0)
        self.assertAlmostEqual(got.min(), 150 / 360)
        self.assertAlmostEqual(got[50], 200 / 360)

    def sprung(self, force=200.0, rate=20.0, **changes):
        return design(spec(running={**EXAMPLE["running"], "cam_rpm": [1000, 3500], "spring_force_shut_n": force, "spring_rate_n_per_mm": rate, **changes}))

    def test_report_against_the_lift_alone(self):
        """The least margin worked again from the table of lift, with acceleration by differences and force point by point."""
        d = self.sprung()
        at = np.arange(-90, 90.05, 0.1)
        s = np.interp(at * DEG, d.curve.theta, d.curve.f[0])
        for row in d.report["running"]:
            step_time = 0.1 / (row["cam_rpm"] * 6)                    # seconds for 0.1 deg
            least = min(((200 + 20 * (s[i] - 0.15)) / (-0.1 * a), at[i], s[i]) for i in range(1, len(at) - 1)
                        if s[i] > 0.15 and (a := (s[i + 1] - 2 * s[i] + s[i - 1]) / 1000 / step_time ** 2) < -1)
            self.assertAlmostEqual(row["least_spring_margin"] / least[0], 1, delta=2e-3)
            self.assertAlmostEqual(row["least_spring_margin_angle_deg"], least[1], delta=0.5)
            self.assertAlmostEqual(row["least_spring_margin_lift_mm"], least[2], delta=0.1)

    def test_a_spring_can_pass_at_the_nose_and_fail_before_it(self):
        d = self.sprung()
        row, check = d.report["running"][1], d.report["checks"][-1]
        self.assertGreater((200 + 20 * 8.85) / (row["spring_force_at_nose_n"] / 1.3), 1.3)
        self.assertLess(row["least_spring_margin"], 1.3)
        self.assertEqual((check["name"], check["ok"], d.ok), ("spring holds the follower", False, False))
        self.assertTrue(self.sprung(force=210.0).ok)
        self.assertTrue(self.sprung(cam_rpm=[3400]).ok)

    def test_reports_without_a_spring_are_as_before(self):
        d = design(EXAMPLE)
        self.assertEqual(set(d.report["running"][0]), {"cam_rpm", "peak_acceleration_m_s2", "nose_deceleration_m_s2", "spring_force_at_nose_n",
                                                       "opening_velocity_m_s", "seating_velocity_m_s", "nose_stress_when_slow_mpa"})
        self.assertEqual(len(d.report["checks"]), 2)

    def test_force_and_rate_go_together(self):
        for name in ("spring_force_shut_n", "spring_rate_n_per_mm"):
            with self.subTest(name), self.assertRaisesRegex(CamError, "both"):
                design(spec(running={**EXAMPLE["running"], name: 100.0}))


class LobeStress(unittest.TestCase):
    SPRING = {"spring_force_shut_n": 200.0, "spring_rate_n_per_mm": 20.0}

    def sprung(self, follower_spec=None, **running):
        return design(spec(follower=follower_spec or EXAMPLE["follower"], running={**EXAMPLE["running"], **self.SPRING, **running}))

    def test_flat_follower_by_hand(self):
        """A round cam, 20 mm in radius and 4 mm off centre, 60 deg from its nose: lift 4 + 4 cos 60 = 6 mm, acceleration -2 mm per radian squared.

        The spring gives 100 + 10 x 6 = 160 N. At 300 radians a second, 0.1 kg takes 0.1 x 0.002 x 90000 = 18 N of it.
        On 10 mm of width, slow pressure = sqrt(16000 N/m x 115e9 / (pi x 0.020 m)) = 171.1 MPa.
        """
        slow = loads.contact_force(np.array([6.0]), np.array([-2.0]), 0.0, 0.1, 100.0, 10.0)
        fast = loads.contact_force(np.array([6.0]), np.array([-2.0]), 300.0, 0.1, 100.0, 10.0)
        self.assertAlmostEqual(slow[0], 160)
        self.assertAlmostEqual(fast[0], 142)
        self.assertAlmostEqual(loads.contact_stress(slow, np.array([1 / 20]), 10.0)[0], 171.1, delta=0.05)

    def test_roller_on_a_hollow_flank_by_hand(self):
        """Roller of 10 mm, its centre 40 mm from the cam's, velocity 30 and acceleration 110, per radian.

        The centre's path has curvature (40^2 + 2 x 30^2 - 40 x 110) / 50^3 = -1/125, so the lobe is hollow at 125 + 10 = 135 mm.
        Combined with the roller: 1 / (1/10 - 1/135) = 10.8 mm. The pressure angle's cosine is 40/50, so 160 N along
        the line of travel is 200 N at the contact. On 10 mm of width that is sqrt(20000 x 115e9 / (pi x 0.0108)) = 260.4 MPa.
        """
        c = follower.roller(np.zeros(1), np.array([[6.0], [30.0], [110.0]]), 24.0, 10.0)
        self.assertAlmostEqual(c.curvature[0], -1 / 135)
        slow = loads.contact_force(np.array([6.0]), np.array([110.0]), 0.0, 0.1, 100.0, 10.0, angle=c.angle)
        self.assertAlmostEqual(slow[0], 200)
        self.assertAlmostEqual(loads.contact_stress(slow, c.curvature, 10.0, roller_radius=10.0)[0], 260.4, delta=0.05)

    def test_report_against_the_outline_alone(self):
        """The greatest slow stress worked again from the outline's points and the lift."""
        for f, r in ((EXAMPLE["follower"], None), (ROLLER, 9.0)):
            with self.subTest(f["type"]):
                d = design(spec(follower=f, closing=None, running={**EXAMPLE["running"], **self.SPRING}))    # evenly spaced samples
                part = slice(50, -50, 10)
                points, lifts, angles = d.contact.outline[part], d.curve.f[0][part], d.curve.theta[part]
                bend = curvature_of(points) + (1 / r if r else 0)
                force = 200 + 20 * (lifts - 0.15)
                if r:                                             # the contact normal, from the outline's own direction
                    along = np.gradient(points, axis=0)
                    along /= np.linalg.norm(along, axis=1)[:, None]
                    force = force / (along[:, 1] * np.cos(angles) - along[:, 0] * np.sin(angles))
                want = np.sqrt(np.where(lifts > 0.15, force * bend, 0)[3:-3] / 0.014 * 115e9 / (math.pi * 0.001)) / 1e6
                got = d.report["contact_stress"]
                self.assertAlmostEqual(got["slow_peak_mpa"] / want.max(), 1, delta=2e-3)
                self.assertAlmostEqual(abs(got["slow_peak_angle_deg"]), abs(angles[3:-3][np.argmax(want)] / DEG), delta=0.5)

    def test_sharpest_place_can_be_worse_than_the_nose(self):
        d = self.sprung()
        got = d.report["contact_stress"]
        top = int(np.argmax(d.curve.f[0]))
        nose = loads.hertz_line(200 + 20 * 8.85, 1 / d.contact.curvature[top], 14.0)
        self.assertGreater(got["slow_peak_mpa"], 1.1 * nose)
        self.assertAlmostEqual(got["slow_peak_angle_deg"], -46, delta=1)
        loaded = np.interp(np.array([got["loaded_from_deg"], got["loaded_to_deg"]]) * DEG, d.curve.theta, d.curve.f[0])
        self.assertTrue(np.allclose(loaded, 0.15, atol=1e-3))     # where the clearance is taken up
        # the nose's own figure is under the same spring, so the two can be compared
        for r in d.report["running"]:
            self.assertAlmostEqual(r["nose_stress_when_slow_mpa"], nose, places=6)

    def test_inertia_relieves_the_sharp_place(self):
        slow, fast = self.sprung().report["running"]
        self.assertLess(fast["peak_stress_mpa"], slow["peak_stress_mpa"])
        self.assertLess(slow["peak_stress_mpa"], self.sprung().report["contact_stress"]["slow_peak_mpa"])

    def test_no_figure_where_contact_is_lost_or_there_is_no_lobe(self):
        lost = self.sprung(cam_rpm=[1000, 5000]).report["running"]
        self.assertLess(lost[1]["least_spring_margin"], 1)
        self.assertIsNotNone(lost[0]["peak_stress_mpa"])
        self.assertIsNone(lost[1]["peak_stress_mpa"])
        d = design(spec(base_radius_mm=8.0, duration_deg=100.0, running={**EXAMPLE["running"], **self.SPRING, "contact_stress_limit_mpa": 5000}))
        self.assertIsNone(d.report["contact_stress"]["slow_peak_mpa"])
        self.assertFalse(d.report["checks"][-1]["ok"])
        json.dumps(d.report, allow_nan=False)

    def test_limit_is_the_users_own(self):
        peak = self.sprung().report["contact_stress"]["slow_peak_mpa"]
        self.assertTrue(self.sprung(contact_stress_limit_mpa=peak + 1).ok)
        d = self.sprung(contact_stress_limit_mpa=peak - 1)
        self.assertEqual((d.ok, d.report["checks"][-1]["name"]), (False, "contact stress"))
        self.assertNotIn("contact stress", [c["name"] for c in self.sprung().report["checks"]])
        with self.assertRaisesRegex(CamError, "spring"):
            design(spec(running={**EXAMPLE["running"], "contact_stress_limit_mpa": 500}))


def fine(points, parts=40):
    """A closed outline with points added along its straight pieces."""
    along = np.arange(parts)[:, None, None] / parts
    return (points + along * (np.roll(points, -1, axis=0) - points)).transpose(1, 0, 2).reshape(-1, 2)


class JobSheet(unittest.TestCase):
    def files(self, given, code=0):
        with tempfile.TemporaryDirectory() as folder:
            (Path(folder) / "spec.json").write_text(json.dumps(given))
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(main(["design", folder + "/spec.json", "-o", folder + "/out"]), code)
            return {p.name: p.read_text(encoding="utf-8") for p in (Path(folder) / "out").iterdir()}

    def fields(self, sheet):
        return dict(line.split(": ", 1) for line in sheet.splitlines() if ": " in line and not line.startswith("-"))

    def test_lobe_rebuilt_from_the_written_files(self):
        """As a grinder would, from the sheet, the table and the DXF only: run the stated follower round and get the designed lift back."""
        at = np.linspace(-179.9, 179.9, 171)                      # mostly between the table's own angles
        for f, turn in ((EXAMPLE["follower"], "clockwise"), (ROLLER, "clockwise"), (ROLLER, "anticlockwise")):
            given = spec(follower=f, rotation=turn, grinding={"table_step_deg": 0.5})
            files, d = self.files(given), design(given)
            sheet = self.fields(files["job-sheet.txt"])
            base = float(sheet["Base circle radius"].split()[0])
            table = np.loadtxt(io.StringIO(files["lift-table.csv"]), delimiter=",", skiprows=1)
            angle, height = np.radians(table[:, 0]), table[:, 1] + base
            u = np.stack([np.cos(angle), np.sin(angle)], axis=-1)
            v = np.roll(u, -1, axis=0)
            if sheet["Follower"].startswith("flat"):              # each corner is where two neighbouring faces cross
                roller = 0
                corners = np.linalg.solve(np.stack([u, v], axis=1), np.stack([height, np.roll(height, -1)], axis=-1)[..., None])[..., 0]
            else:                                                 # or the inner crossing of two neighbouring rollers
                roller = float(sheet["Follower radius"].split()[0])
                one, two = (height + roller)[:, None] * u, np.roll(height + roller, -1)[:, None] * v
                half = (two - one) / 2
                size = np.linalg.norm(half, axis=1)
                corners = (one + two) / 2 + (np.sqrt(roller ** 2 - size ** 2) / size)[:, None] * np.stack([-half[:, 1], half[:, 0]], axis=-1)
            codes = files["outline.dxf"].split("VERTEX")[1:]
            drawn = np.array([[float(c.split()[k]) for k in (3, 5)] for c in codes])
            if "opening flank above" in sheet["Rotation seen"]:
                drawn = drawn * [1, -1]
            want = np.interp(at * DEG, d.curve.theta, d.curve.f[0], left=0, right=0)
            for name, points in (("table", corners), ("dxf", drawn)):
                with self.subTest(name, follower=f["type"], turn=turn):
                    got = follow_round(fine(points), at * DEG, roller) - roller if roller else follow_flat(points, at * DEG)
                    self.assertLess(np.abs(got - base - want).max(), 2e-3)

    def test_table_covers_a_full_turn(self):
        rows = self.files(EXAMPLE)["lift-table.csv"].splitlines()
        self.assertEqual((rows[0], rows[1], rows[181], rows[-1], len(rows)), ("cam_angle_deg,lift_mm", "-180,0.000000", "0,9.000000", "179,0.000000", 361))

    def test_sheet_says_what_was_given_and_what_was_not(self):
        plain = self.fields(self.files(EXAMPLE)["job-sheet.txt"])
        for name in ("Material", "Heat treatment", "Tolerances", "End of the shaft it is seen from", "Grinding wheel radius"):
            self.assertEqual(plain[name], "not stated")
        self.assertEqual(plain["Lobe width"], "14.000 mm")
        self.assertRegex(plain["Duration"], r"^120\.0\d deg at 1 mm lift$")
        self.assertEqual(plain["Tightest hollow radius"], "no hollow")
        self.assertEqual(plain["Rotation"], "clockwise")
        given = spec(grinding={"material": "steel, as agreed", "tolerances": "see drawing 7", "wheel_radius_mm": 200, "viewed_from": "drive end"})
        del given["running"]
        full = self.fields(self.files(given)["job-sheet.txt"])
        self.assertEqual([full[k] for k in ("Material", "Tolerances", "Grinding wheel radius", "End of the shaft it is seen from", "Lobe width")],
                         ["steel, as agreed", "see drawing 7", "200.000 mm", "drive end", "not stated"])

    def test_wheel_must_fit_the_hollow(self):
        hollow = design(spec(follower=ROLLER)).report["limits"]["least_hollow_radius_mm"]
        for wheel, ok in ((hollow - 0.01, True), (hollow, False), (hollow + 0.01, False)):
            with self.subTest(wheel):
                d = design(spec(follower=ROLLER, grinding={"wheel_radius_mm": wheel}))
                self.assertEqual((d.ok, d.report["checks"][-1]["ok"]), (ok, ok))
        self.assertTrue(design(spec(grinding={"wheel_radius_mm": 1000})).ok)              # a flat follower's lobe has no hollow
        self.assertIn("DO NOT GRIND", self.files(spec(follower=ROLLER, grinding={"wheel_radius_mm": 500}), code=1)["job-sheet.txt"])
        self.assertNotIn("DO NOT GRIND", self.files(EXAMPLE)["job-sheet.txt"])

    def test_no_sheet_for_a_lobe_that_cannot_exist(self):
        self.assertEqual(set(self.files(spec(base_radius_mm=8.0, duration_deg=100.0, grinding={"wheel_radius_mm": 50}), code=1)), {"report.json", "lift.csv"})

    def test_mistakes_are_named(self):
        for given in ([], {"wheel": 3}, {"wheel_radius_mm": 0}, {"table_step_deg": 0.7}, {"table_step_deg": 0.001}, {"table_step_deg": 90}, {"material": 7},
                      {"material": "two\nlines"}):
            with self.subTest(given), self.assertRaises(CamError):
                design(spec(grinding=given))


class UserLimits(unittest.TestCase):
    def check(self, name, given):
        d = design(given)
        found = [c for c in d.report["checks"] if c["name"] == name]
        self.assertEqual(len(found), 1, name)
        self.assertEqual(d.ok, all(c["ok"] for c in d.report["checks"]))
        return found[0]

    def test_sharpest_radius(self):
        sharp = design(EXAMPLE).report["limits"]["least_convex_radius_mm"]
        self.assertTrue(self.check("sharpest radius", spec(limits={"min_convex_radius_mm": sharp - 0.01}))["ok"])
        c = self.check("sharpest radius", spec(limits={"min_convex_radius_mm": 6}))
        self.assertFalse(c["ok"])
        self.assertRegex(c["detail"], r"^5\.0\d mm against a limit of 6\.00, 46\.\d deg before the nose$")
        crossed = self.check("sharpest radius", spec(base_radius_mm=8.0, duration_deg=100.0, limits={"min_convex_radius_mm": 1}))
        self.assertFalse(crossed["ok"])

    def test_seating_velocity_by_hand(self):
        """The example shuts on a ramp of 0.010 mm per degree. At 3000 cam rpm, 18000 degrees a second, that is 0.18 m/s."""
        self.assertTrue(self.check("seating velocity", spec(limits={"max_seating_velocity_m_s": 0.1801}))["ok"])
        c = self.check("seating velocity", spec(limits={"max_seating_velocity_m_s": 0.1799}))
        self.assertFalse(c["ok"])
        self.assertIn("at 3000 cam rpm", c["detail"])
        without = spec(limits={"max_seating_velocity_m_s": 0.2})
        del without["running"]
        with self.assertRaisesRegex(CamError, "running"):
            design(without)

    def test_ramp_height_by_hand(self):
        """Opening ramp 0.012 x (10/2 + 10) = 0.18 mm; closing 0.010 x (10/2 + 15) = 0.20 mm. The lower one decides."""
        for deflection, ok in ((0.02, True), (0.04, False)):
            with self.subTest(deflection):
                c = self.check("ramps cover clearance and deflection", spec(limits={"max_clearance_mm": 0.15, "deflection_mm": deflection}))
                self.assertEqual(c["ok"], ok)
                self.assertIn("opening ramp", c["detail"])

    def test_what_was_not_checked_is_listed(self):
        def missing(given):
            return {n["name"] for n in design(given).report["not_checked"]}
        always = {"sharpest radius", "seating velocity", "ramps cover clearance and deflection"}
        self.assertEqual(missing(EXAMPLE), always | {"spring holds the follower", "contact stress", "contact with flexible valve gear"})
        bare = {k: v for k, v in EXAMPLE.items() if k != "running"}
        self.assertEqual(missing({**bare, "follower": {"type": "roller", "radius_mm": 9.0}, "base_radius_mm": 20.0}),
                         missing(EXAMPLE) | {"pressure angle", "grinding wheel fits the hollow"})
        self.assertIn("contact stays on the follower", missing({**bare, "follower": {"type": "flat"}}))
        full = json.loads((ROOT / "examples/flexible.json").read_text(encoding="utf-8"))
        full["running"]["contact_stress_limit_mpa"] = 5000
        full["limits"] = {"min_convex_radius_mm": 1, "max_seating_velocity_m_s": 1, "max_clearance_mm": 0.15, "deflection_mm": 0}
        self.assertEqual(missing(full), set())

    def test_every_missing_limit_can_be_supplied(self):
        """A name in not_checked is the name of the check that takes its place, and "needs" names the fields."""
        d = design(EXAMPLE).report
        self.assertFalse({n["name"] for n in d["not_checked"]} & {c["name"] for c in d["checks"]})
        for n in d["not_checked"]:
            self.assertTrue(n["needs"])

    def test_no_limits_changes_no_verdict(self):
        for name in ("flat", "roller", "undercut", "weak-spring", "flexible"):
            path = ROOT / "examples" / (name + ".json")
            if path.exists():
                with self.subTest(name):
                    self.assertEqual(design(json.loads(path.read_text(encoding="utf-8"))).ok, name in ("flat", "roller"))

    def test_mistakes_are_named(self):
        for given in ([], {"least_radius": 3}, {"min_convex_radius_mm": 0}, {"max_seating_velocity_m_s": 0}, {"max_clearance_mm": 0.2}, {"deflection_mm": 0.1},
                      {"max_clearance_mm": 0.1, "deflection_mm": 0}):
            with self.subTest(given), self.assertRaisesRegex(CamError, "limits"):
                design(spec(limits=given))


class Specifications(unittest.TestCase):
    def test_mistakes_are_named(self):
        bad = {"lift_mm": [-1, True, "9", float("nan"), None], "duration_deg": [10, 500], "reference_lift_mm": [9.0, 0.1],
               "follower": [None, {}, {"type": "rocker"}, {"type": "roller"}, {"type": "flat", "raduis_mm": 3}],
               "opening": [{}, {**EXAMPLE["opening"], "rise_share": 0.8}, {**EXAMPLE["opening"], "nose_build_share": 0.85}, {**EXAMPLE["opening"], "ramp_hold_deg": -1}],
               "rotation": ["left"], "liftmm": [3], "running": [{}, {**EXAMPLE["running"], "cam_rpm": []}]}
        for field, values in bad.items():
            for value in values:
                with self.subTest(field, value=value), self.assertRaises(CamError):
                    design(spec(**{field: value}))
        for field in ("lift_mm", "opening", "follower"):
            with self.subTest(missing=field), self.assertRaises(CamError):
                design({k: v for k, v in EXAMPLE.items() if k != field})
        with self.assertRaises(CamError):
            design([])


class CommandLine(unittest.TestCase):
    def run_it(self, *args, given=""):
        out, err = io.StringIO(), io.StringIO()
        old, sys.stdin = sys.stdin, io.StringIO(given)
        try:
            with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
                code = main(list(args))
        finally:
            sys.stdin = old
        return code, out.getvalue(), err.getvalue()

    def test_too_sharp_example_fails_as_the_readme_says(self):
        self.fails_as_shown("examples/too-sharp.json", 2)

    def test_weak_spring_example_fails_as_the_readme_says(self):
        self.fails_as_shown("examples/weak-spring.json", 1)

    def fails_as_shown(self, example, failures):
        code, out, _ = self.run_it("design", str(ROOT / example))
        self.assertEqual(code, 1)
        shown = (ROOT / "README.md").read_text(encoding="utf-8")
        failed = [line for line in out.splitlines() if line.startswith("FAIL")]
        self.assertEqual(len(failed), failures)
        for line in failed:
            self.assertIn(line, shown)

    def test_example_is_the_file_and_passes(self):
        code, out, _ = self.run_it("example")
        self.assertEqual((code, out), (0, (ROOT / "examples/flat.json").read_text()))
        code, report, _ = self.run_it("design", "-", "--json", given=out)
        self.assertEqual((code, json.loads(report)["format"]), (0, 1))

    def test_files(self):
        with tempfile.TemporaryDirectory() as folder:
            code, *_ = self.run_it("design", str(ROOT / "examples/roller.json"), "-o", folder)
            self.assertEqual(code, 0)
            self.assertEqual({p.name for p in Path(folder).iterdir()}, {"report.json", "lift.csv", "outline.csv", "outline.dxf", "lift-table.csv", "job-sheet.txt"})
            table = np.loadtxt(Path(folder) / "lift.csv", delimiter=",", skiprows=1)
            self.assertEqual(table.shape[1], 8)
            points = np.loadtxt(Path(folder) / "outline.csv", delimiter=",", skiprows=1)
            self.assertEqual((Path(folder) / "outline.dxf").read_text().count("VERTEX"), len(points))
            # the same folder, now with a lobe that cannot exist: the old outline must go
            code, _, err = self.run_it("design", "-", "-o", folder, given=json.dumps(spec(base_radius_mm=8.0, duration_deg=100.0)))
            self.assertEqual(code, 1)
            self.assertIn("cross itself", err)
            self.assertEqual({p.name for p in Path(folder).iterdir()}, {"report.json", "lift.csv"})

    def test_bad_input_gives_code_2(self):
        for given in ("{", "{}", "[]"):
            code, out, err = self.run_it("design", "-", given=given)
            self.assertEqual((code, out), (2, ""))
            self.assertTrue(err.startswith("camshaft-profile-designer: "))
        self.assertEqual(self.run_it("design", "no-such-file.json")[0], 2)

    def test_stops_quietly_when_nothing_reads_the_output(self):
        """As when piped to head."""
        flat = str(ROOT / "examples/flat.json")
        for args in (["example"], ["design", flat], ["design", flat, "--json"]):
            with self.subTest(args):
                done = self.with_closed_pipe(args, "stdout")
                self.assertEqual((done.returncode, done.stderr), (141, b""))

    def test_files_are_complete_when_nothing_reads_the_output(self):
        with tempfile.TemporaryDirectory() as whole, tempfile.TemporaryDirectory() as cut:
            args = ["design", str(ROOT / "examples/flat.json"), "--json", "-o"]
            self.assertEqual(self.run_it(*args, whole)[0], 0)
            self.assertEqual(self.with_closed_pipe([*args, cut], "stdout").returncode, 141)
            contents = [{p.name: p.read_text() for p in Path(folder).iterdir()} for folder in (whole, cut)]
            self.assertIn("outline.dxf", contents[0])
            self.assertEqual(*contents)

    def test_files_are_written_when_nothing_reads_the_messages(self):
        """The report itself was read, so the exit code still says whether the lobe passed."""
        with tempfile.TemporaryDirectory() as folder:
            done = self.with_closed_pipe(["design", str(ROOT / "examples/too-sharp.json"), "-o", folder], "stderr")
            self.assertEqual(done.returncode, 1)
            self.assertEqual({p.name for p in Path(folder).iterdir()}, {"report.json", "lift.csv"})

    def with_closed_pipe(self, args, stream):
        """Run the command in its own process, with one of its outputs a pipe whose reader has gone."""
        read, write = os.pipe()
        os.close(read)
        try:
            return subprocess.run([sys.executable, "-m", "camshaft_profile_designer", *args], env={**os.environ, "PYTHONPATH": str(ROOT / "src")},
                                  **{"stdout": subprocess.PIPE, "stderr": subprocess.PIPE, stream: write})
        finally:
            os.close(write)


if __name__ == "__main__":
    unittest.main()
