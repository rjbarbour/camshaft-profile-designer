"""Contact force when the valve gear is flexible: one moving mass, driven by the cam through a spring and damper.

The cam side follows the lift curve less the clearance. The mass stays on its
seat until the valve gear has wound up enough to beat the valve spring, moves
until it is back on the seat, and is held to the cam throughout. A contact
force below zero therefore means that the real parts would separate, and by
then the motion is no longer true. Spring surge, the seat's own bounce and
every other flexing part are left out.

The result is only as good as the stiffness and damping given, which are
seldom known. Use a range. SI units except where named.
"""
import math
from dataclasses import dataclass

import numpy as np

from .errors import CamError
from .loads import cam_speed

POINTS = 20001             # over the lift curve


@dataclass(frozen=True)
class Motion:
    theta: np.ndarray      # cam angle from the nose, radians, while the valve is off its seat
    lift: np.ndarray       # of the valve, mm
    force: np.ndarray      # at the contact, N


def natural_frequency(mass_kg, stiffness, spring_rate=0.0):
    """Hz, for the mass between the valve gear and the valve spring. Both in N/mm."""
    return math.sqrt((stiffness + spring_rate) * 1000 / mass_kg) / (2 * math.pi)


def valve_motion(theta, f, omega, mass_kg, stiffness, damping, spring_seat, spring_rate, clearance=0.0, points=POINTS):
    """Motion of the valve and its contact force at one cam speed.

    theta, f            lift curve: radians, and at least lift and velocity in mm and mm per radian
    omega               cam speed, radians a second
    stiffness           of the valve gear, N/mm
    damping             share of critical, from 0 to less than 1
    spring_seat, _rate  valve spring's force with the valve shut, N, and its rate, N/mm
    clearance           mm

    The mass's equation is linear, so each step is exact for a drive that
    changes in a straight line between points, and the steps are summed by
    convolution.
    """
    if not 0 <= damping < 1:
        raise CamError("damping must be from 0 to less than 1, as a share of critical")
    at = np.linspace(theta[0], theta[-1], points)
    y, dy = np.interp(at, theta, f[0]) - clearance, np.interp(at, theta, f[1]) * omega       # mm, mm/s
    wn = 2 * math.pi * natural_frequency(mass_kg, stiffness, spring_rate)
    c = 2 * damping * mass_kg * wn / 1000                                                   # N s/mm
    push = np.where(y > 0, stiffness * y + c * dy, 0.0) - spring_seat
    moving = np.flatnonzero(push > 0)
    if not moving.size:
        raise CamError("the valve gear is too soft to open the valve against its spring")
    start = moving[0]
    y, dy, w = y[start:], dy[start:], push[start:] / mass_kg * 1000                          # mm/s2
    h = (at[1] - at[0]) / omega
    s = complex(-damping * wn, wn * math.sqrt(1 - damping ** 2))
    grow = np.exp(s * h)
    p, q = (grow * (s * h - 1) + 1) / (s * s * h), (grow - 1 - s * h) / (s * s * h)
    feed = np.concatenate([[0], p * w[:-1] + q * w[1:]])
    size = 2 ** math.ceil(math.log2(2 * w.size))
    z = np.fft.ifft(np.fft.fft(feed, size) * np.fft.fft(np.exp(s * h * np.arange(w.size)), size))[:w.size]
    x, dx = z.imag / s.imag, (s * z).imag / s.imag
    force = stiffness * (y - x) + c * (dy - dx)
    shut = np.flatnonzero(x[1:] <= 0)      # the first point is on the seat
    end = shut[0] + 1 if shut.size else w.size
    return Motion(at[start:start + end], x[:end], force[:end])


def least_force(motion, theta, f, above_lift):
    """Least contact force, N, and its cam angle: where the cam's lift is above the one given, then below it.

    They are kept apart because they mean different things. Stiff valve gear
    rings as the valve leaves its seat on the clearance ramp, and in this
    model it can part there at speeds far below those at which the valve
    floats. The model exaggerates that, because its seat is rigid. Give a lift
    well clear of the ramps, such as the reference lift, 1 mm. A part that the
    valve is never off its seat for gives None.
    """
    main = np.interp(motion.theta, theta, f[0]) > above_lift
    return tuple(_least(motion, part) for part in (main, ~main))


def _least(motion, part):
    if not part.any():
        return None
    at = int(np.argmin(np.where(part, motion.force, np.inf)))
    return float(motion.force[at]), float(motion.theta[at])


def contact_loss_rpm(theta, f, up_to_rpm, step_rpm, above_lift, *valve_gear, **options):
    """Lowest cam speed, in steps, at which contact is lost above the given lift, or None. The other arguments are valve_motion's, after omega."""
    for n in range(1, int(up_to_rpm / step_rpm + 1e-9) + 1):
        main, _ = least_force(valve_motion(theta, f, cam_speed(n * step_rpm), *valve_gear, **options), theta, f, above_lift)
        if main and main[0] <= 0:
            return n * step_rpm
    return None
