"""Flexible valve gear, against exact answers and a separate step-by-step solution."""
import math
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from camshaft_profile_designer import CamError, design, dynamics, loads  # noqa: E402
from camshaft_profile_designer.cli import EXAMPLE  # noqa: E402

MASS, SEAT, RATE = 0.1, 250.0, 40.0        # kg, N, N/mm
ABOVE = 1.0                                # mm: the example's reference lift, clear of its ramps


def step_by_step(y, dy, t, mass, k, zeta, seat, rate):
    """Fourth-order Runge-Kutta from the first moment the valve is pushed off its seat. Returns lift and contact force."""
    c = 2 * zeta * math.sqrt((k + rate) * 1000 * mass) / 1000
    h = 2 * (t[1] - t[0])                  # y is wanted at the middle of each step
    def rate_of(x, v, i):
        return v, (k * (y[i] - x) + c * (dy[i] - v) - seat - rate * x) / mass * 1000
    x = v = 0.0
    i = int(np.flatnonzero(k * y + c * dy > seat)[0])
    out = []
    while i + 2 < len(t):
        out.append((i, x, k * (y[i] - x) + c * (dy[i] - v)))
        a = rate_of(x, v, i)
        b = rate_of(x + h / 2 * a[0], v + h / 2 * a[1], i + 1)
        d = rate_of(x + h / 2 * b[0], v + h / 2 * b[1], i + 1)
        e = rate_of(x + h * d[0], v + h * d[1], i + 2)
        x, v, i = x + h / 6 * (a[0] + 2 * b[0] + 2 * d[0] + e[0]), v + h / 6 * (a[1] + 2 * b[1] + 2 * d[1] + e[1]), i + 2
        if x <= 0:
            break
    return np.array(out)


class FlexibleValveGear(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.curve = design(EXAMPLE).curve

    def test_a_steady_push_rings_exactly(self):
        """Cam side jumps to a fixed lift: the mass overshoots about its rest point as a damped cosine."""
        theta, k, zeta, omega = np.linspace(0, 1, 11), 5000.0, 0.05, 50.0
        f = np.array([np.full(11, 2.0), np.zeros(11)])
        m = dynamics.valve_motion(theta, f, omega, MASS, k, zeta, SEAT, RATE)
        t = m.theta / omega
        wn = math.sqrt((k + RATE) * 1000 / MASS)
        wd, rest = wn * math.sqrt(1 - zeta ** 2), (k * 2 - SEAT) / (k + RATE)
        want = rest * (1 - np.exp(-zeta * wn * t) * (np.cos(wd * t) + zeta * wn / wd * np.sin(wd * t)))
        self.assertLess(np.abs(m.lift - want).max(), 1e-9)

    def test_very_stiff_gear_gives_the_rigid_answer(self):
        th, f = self.curve.theta, self.curve.f
        w = loads.cam_speed(3000)
        m = dynamics.valve_motion(th, f, w, MASS, 5e6, 0.1, SEAT, RATE, 0.15)
        rigid = SEAT + RATE * (np.interp(m.theta, th, f[0]) - 0.15) + MASS * np.interp(m.theta, th, f[2]) / 1000 * w * w
        inside = (m.lift > 0.2)            # clear of the jolts as the valve leaves and meets its seat
        self.assertLess(abs(m.force[inside].min() / rigid[inside].min() - 1), 0.01)
        self.assertLess(abs(m.force[inside].max() / rigid[inside].max() - 1), 0.01)

    def test_agrees_with_a_separate_solution(self):
        th, f = self.curve.theta, self.curve.f
        for k, rpm in ((20000.0, 3000), (50000.0, 4000)):
            with self.subTest(k):
                w = loads.cam_speed(rpm)
                m = dynamics.valve_motion(th, f, w, MASS, k, 0.05, SEAT, RATE, 0.15)
                at = np.linspace(th[0], th[-1], 40001)
                y, dy = np.interp(at, th, f[0]) - 0.15, np.interp(at, th, f[1]) * w
                other = step_by_step(np.maximum(y, 0), np.where(y > 0, dy, 0), at / w, MASS, k, 0.05, SEAT, RATE)
                self.assertAlmostEqual(m.force.min(), other[:, 2].min(), delta=0.5)
                self.assertAlmostEqual(m.force.max(), other[:, 2].max(), delta=0.5)

    def test_closer_points_do_not_move_the_answer(self):
        gear = (MASS, 20000.0, 0.05, SEAT, RATE, 0.15)
        got = [dynamics.contact_loss_rpm(self.curve.theta, self.curve.f, 6000, 50, ABOVE, *gear, points=n) for n in (20001, 40001)]
        self.assertIsNotNone(got[0])
        self.assertLessEqual(abs(got[0] - got[1]), 50)

    def test_softer_gear_loses_contact_sooner(self):
        stiff, soft = (dynamics.contact_loss_rpm(self.curve.theta, self.curve.f, 6000, 50, ABOVE, MASS, k, 0.05, SEAT, RATE, 0.15) for k in (200000.0, 10000.0))
        self.assertGreater(stiff, soft)

    def test_the_jolt_on_the_ramp_is_kept_apart(self):
        """The cam side meets a mass at rest at the ramp's speed v, so the force first swings by v sqrt(k m) about the seat force."""
        th, f, k, w = self.curve.theta, self.curve.f, 200000.0, loads.cam_speed(1000)
        m = dynamics.valve_motion(th, f, w, MASS, k, 0.0, SEAT, RATE, 0.15)
        first = m.theta < m.theta[0] + 0.5 * math.pi / 180
        v = 0.012 * 6000 / 1000            # m/s: mm per degree x degrees a second
        self.assertAlmostEqual(m.force[first].max() / (SEAT + v * math.sqrt(k * 1000 * MASS)), 1, delta=0.03)
        main, below = dynamics.least_force(dynamics.valve_motion(th, f, w, MASS, k, 0.05, SEAT, RATE, 0.15), th, f, ABOVE)
        self.assertLess(below[0], 0)
        self.assertGreater(main[0], SEAT)

    def test_the_speed_does_not_hang_on_the_lift_chosen(self):
        got = {dynamics.contact_loss_rpm(self.curve.theta, self.curve.f, 6000, 50, lift, MASS, 50000.0, 0.05, SEAT, RATE, 0.15) for lift in (0.5, 1.0, 2.0)}
        self.assertEqual(len(got), 1)

    def test_no_loss_within_the_speeds_asked_for(self):
        self.assertIsNone(dynamics.contact_loss_rpm(self.curve.theta, self.curve.f, 500, 100, ABOVE, MASS, 50000.0, 0.05, SEAT, RATE, 0.15))

    def test_what_cannot_be_worked_out(self):
        for k, zeta in ((10.0, 0.05), (20000.0, 1.0), (20000.0, -0.1)):
            with self.subTest(k=k, zeta=zeta), self.assertRaises(CamError):
                dynamics.valve_motion(self.curve.theta, self.curve.f, 100.0, MASS, k, zeta, SEAT, RATE)


if __name__ == "__main__":
    unittest.main()
