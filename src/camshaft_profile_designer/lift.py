"""Lift curves, and their first six derivatives against cam angle.

A side of the lobe is built from the base circle to the nose in three parts:
a clearance ramp at constant velocity, one pulse of positive acceleration, and
a deceleration that builds up to a constant value over the nose. Every change follows a smooth step, so
the acceleration and its first four derivatives are continuous everywhere.

Angles are radians of cam rotation from the nose, negative on the opening
side. A derivative array has seven rows: lift, velocity, acceleration, jerk,
snap, crackle and pop, each per radian to the row's power.
"""
import math
from dataclasses import dataclass

import numpy as np

from .errors import CamError

NAMES = ("lift", "velocity", "acceleration", "jerk", "snap", "crackle", "pop")

S9 = np.polynomial.Polynomial([0, 0, 0, 0, 0, 126, -420, 540, -315, 70])   # smooth step, four zero derivatives at each end
S11 = np.polynomial.Polynomial([0, 0, 0, 0, 0, 0, 462, -1980, 3465, -3080, 1386, -252])   # five zero derivatives at each end

HALF_MIN, HALF_MAX = math.radians(20), math.radians(150)  # range searched for a side's main angle
COARSE, FINE = 8001, 40001                                # points a side while solving, and in the result


@dataclass(frozen=True)
class Side:
    """The shape of one side of the lobe. Angles in radians."""
    ramp_blend: float      # angle over which the ramp's velocity builds from rest
    ramp_hold: float       # angle at constant ramp velocity
    ramp_velocity: float   # mm per radian
    rise_share: float      # shares of the side's main angle over which acceleration builds,
    hold_share: float      # holds at its peak,
    fall_share: float      # and falls away
    nose_build_share: float | None = None   # share over which the deceleration builds, from the same point; the fall's share if None

    @property
    def ramp_angle(self):
        return self.ramp_blend + self.ramp_hold

    @property
    def build_share(self):
        return self.fall_share if self.nose_build_share is None else self.nose_build_share

    @property
    def ramp_height(self):
        return self.ramp_velocity * (self.ramp_blend / 2 + self.ramp_hold)


@dataclass(frozen=True)
class LiftCurve:
    theta: np.ndarray      # cam angle from the nose
    f: np.ndarray          # seven rows, lift to pop
    opening_main: float    # the main angle solved for each side
    closing_main: float
    peak_opening: float    # height of each side's positive acceleration pulse, mm per radian squared
    peak_closing: float
    nose: float            # deceleration over the nose, as a positive number


def step(x, n=0, poly=S9):
    """n-th derivative of the smooth step, 0 below x=0 and (for n=0) 1 above x=1."""
    p = poly.deriv(n) if n else poly
    y = p(np.clip(x, 0, 1))
    if n:
        y = np.where((x <= 0) | (x >= 1), 0.0, y)
    return y


def cumint(y, dx):
    """Running integral by the trapezium rule."""
    return np.concatenate([[0.0], np.cumsum((y[1:] + y[:-1]) * dx / 2)])


def _shapes(x, side, main):
    """Unit shapes of the ramp pulse, the positive pulse and the nose plateau, each with four derivatives."""
    r1 = side.ramp_blend
    w1, h1, w2 = side.rise_share * main, side.hold_share * main, side.fall_share * main
    x0 = side.ramp_angle                   # main event starts
    x1 = x0 + w1 + h1                      # positive pulse starts to fall, and the deceleration to build
    w3 = side.build_share * main
    ramp = [step(x / r1, n + 1, S11) / r1 ** (n + 1) for n in range(5)]       # derivatives of a velocity step; one order higher, since it is used through its derivative
    pos = [(step((x - x0) / w1, n) / w1 ** n) - (step((x - x1) / w2, n) / w2 ** n) for n in range(5)]
    neg = [step((x - x1) / w3, n) / w3 ** n for n in range(5)]
    return ramp, pos, neg


def build_side(side, lift, main, n=FINE):
    """One side from base circle to nose: x, seven rows, pulse height and nose deceleration."""
    x_end = side.ramp_angle + main
    x = np.linspace(0, x_end, n)
    dx = x[1] - x[0]
    ramp, pos, neg = _shapes(x, side, main)
    vr = side.ramp_velocity
    # two conditions fix the two heights: zero velocity and full lift at the nose
    v_r, v_p, v_n = cumint(ramp[0], dx) * vr, cumint(pos[0], dx), cumint(neg[0], dx)
    s_r, s_p, s_n = cumint(v_r, dx)[-1], cumint(v_p, dx)[-1], cumint(v_n, dx)[-1]
    M = np.array([[v_p[-1], -v_n[-1]], [s_p, -s_n]])
    peak, nose = np.linalg.solve(M, np.array([-v_r[-1], lift - s_r]))
    acc = [vr * ramp[k] + peak * pos[k] - nose * neg[k] for k in range(5)]
    vel = cumint(acc[0], dx)
    return x, np.vstack([cumint(vel, dx), vel] + acc), peak, nose


def _join(opening, closing):
    """Put the closing side, built from its own base circle, after the opening side."""
    (xo, fo, *_), (xc, fc, *_) = opening, closing
    theta = np.concatenate([xo - xo[-1], (xc[-1] - xc)[::-1][1:]])
    back = np.array([(1 if k % 2 == 0 else -1) * fc[k][::-1][1:] for k in range(7)])   # odd derivatives change sign
    return theta, np.hstack([fo, back])


def duration_at(theta, lift, level):
    """Angle between the first and last crossings of a lift, in radians, on straight lines between the samples.

    A curve that is already at or above the level at either end is counted
    from that end. One that never reaches it gives 0.
    """
    above = np.flatnonzero(lift >= level)
    if not above.size:
        return 0.0
    first, last = above[0], above[-1]
    start, end = theta[first], theta[last]
    if first > 0:
        start = np.interp(level, lift[first - 1:first + 1], theta[first - 1:first + 1])
    if last < len(theta) - 1:
        end = np.interp(level, lift[last:last + 2][::-1], theta[last:last + 2][::-1])
    return float(end - start)


def _bisect(too_small, lo, hi, turns=40):
    for _ in range(turns):
        mid = (lo + hi) / 2
        if too_small(mid):
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def _heights(side, lift, main):
    """Pulse height and nose deceleration of a side, from the exact integrals of its smooth steps."""
    def step_integrals(start, width):      # once and twice integrated to the nose, for a step from 0 to 1
        rest = side.ramp_angle + main - start - width
        return width / 2 + rest, width ** 2 * S9.integ(2)(1) + width / 2 * rest + rest ** 2 / 2
    x0 = side.ramp_angle
    x1 = x0 + (side.rise_share + side.hold_share) * main
    v_up, s_up = step_integrals(x0, side.rise_share * main)
    v_down, s_down = step_integrals(x1, side.fall_share * main)
    v_n, s_n = step_integrals(x1, side.build_share * main)
    v_p, s_p = v_up - v_down, s_up - s_down
    s_r = side.ramp_velocity * (side.ramp_blend / 2 + side.ramp_hold + main)
    peak, nose = np.linalg.solve([[v_p, -v_n], [s_p, -s_n]], [-side.ramp_velocity, lift - s_r])
    return float(peak), float(nose)


def _matching_main(side, lift, nose):
    """Main angle at which this side has the given nose deceleration, or None. A longer side needs less."""
    at = lambda main: _heights(side, lift, main)[1]
    if not at(HALF_MAX) < nose < at(HALF_MIN):
        return None
    return _bisect(lambda main: at(main) > nose, HALF_MIN, HALF_MAX)


def solve(lift, reference_lift, duration, opening, closing=None):
    """Lift curve with the given duration, in radians, at the reference lift.

    With no closing side, or an identical one, the lobe is symmetrical. With a
    different one, the split of the duration between the sides is chosen so
    that both have the same deceleration at the nose. Any other split would
    leave a step in acceleration there.
    """
    closing = closing or opening
    match = lambda main: _matching_main(closing, lift, _heights(opening, lift, main)[1])
    if closing == opening:
        def sides(main, n):
            one = build_side(opening, lift, main, n)
            return (one, one), main
    else:
        def sides(main, n):
            other = match(main)
            return (build_side(opening, lift, main, n), build_side(closing, lift, other, n)), other

    def period(main):
        pair, _ = sides(main, COARSE)
        theta, f = _join(*pair)
        return duration_at(theta, f[0], reference_lift)

    lo, hi = HALF_MIN, HALF_MAX
    if closing != opening:                 # keep to the angles at which the other side can match
        usable = [m for m in np.linspace(lo, hi, 131) if match(m) is not None]
        if not usable:
            raise CamError("the two sides cannot be given the same deceleration at the nose; make their shapes more alike")
        lo, hi = usable[0], usable[-1]
    reach = period(lo), period(hi)
    if not reach[0] < duration < reach[1]:
        raise CamError("a duration of %.1f deg is outside what this construction can reach at the reference lift (%.1f to %.1f)"
                       % tuple(math.degrees(a) for a in (duration, *reach)))
    main = _bisect(lambda m: period(m) < duration, lo, hi)
    pair, other = sides(main, FINE)
    theta, f = _join(*pair)
    got = duration_at(theta, f[0], reference_lift)
    if abs(got - duration) > math.radians(0.001):
        raise CamError("the duration at the reference lift came out at %.4f deg, not %.4f" % (math.degrees(got), math.degrees(duration)))
    for name, (_, half, peak, nose) in zip(("opening", "closing"), pair):
        if peak <= 0 or nose <= 0 or half[1].min() < -1e-9 * half[1].max():
            raise CamError("the %s side does not rise steadily to the nose; the ramp is too high or too fast for this lift and duration" % name)
    return LiftCurve(theta, f, main, other, *(float(h) for h in (pair[0][2], pair[1][2], pair[0][3])))


def three_arc(theta, base_radius, flank_radius, nose_radius, lift):
    """Lift and derivatives of a lobe made of three arcs, on a flat follower.

    The classic simple lobe, for comparison: its acceleration steps where the
    arcs meet. On each arc the lift is a sinusoid, so every derivative is
    exact. Returns (seven rows, half angle, half angle of the nose arc).
    """
    A = flank_radius - base_radius         # flank centre from the cam centre
    d = base_radius + lift - nose_radius   # nose centre from the cam centre
    # the flank meets the nose where the two arcs share a normal
    beta = math.acos((A * A + d * d - (flank_radius - nose_radius) ** 2) / (2 * A * d))   # angle at the cam centre between the two centres
    half = math.pi - beta                  # base circle meets flank this far from the nose
    gamma = math.asin(A * math.sin(beta) / (flank_radius - nose_radius))                # nose arc half-angle
    out = np.zeros((7, theta.size))
    t = np.abs(theta)
    sign = np.sign(theta)
    on_nose = t <= gamma
    on_flank = (t > gamma) & (t < half)
    psi = half - t                         # flank angle from the base-circle tangent point
    for n in range(7):
        # nose: s = d cos(t) + nose_r - rb ; flank: s = A (1 - cos(psi))
        nose = d * np.cos(t + n * math.pi / 2)
        flank = -A * np.cos(psi + n * math.pi / 2) * (-1) ** n
        if n == 0:
            nose = nose + nose_radius - base_radius
            flank = flank + A
        odd = sign if n % 2 else 1.0       # odd derivatives change sign across the nose
        out[n] = np.where(on_nose, nose * odd, np.where(on_flank, flank * odd, 0.0))
    return out, half, gamma
