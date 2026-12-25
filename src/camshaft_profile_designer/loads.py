"""First sums on force and contact stress, with the valve gear taken as rigid. SI units except where named."""
import math

import numpy as np

STEEL_ON_STEEL = 115e9     # Pa: 1 / ((1 - 0.3**2) / 210e9 + (1 - 0.3**2) / 210e9), rounded down


def cam_speed(rpm):
    """Radians a second. rpm is the camshaft's, not the crankshaft's."""
    return rpm * 2 * math.pi / 60


def holding_force(mass_kg, nose_deceleration, omega, margin=1.0):
    """Spring force, N, that keeps the follower on the cam over the nose. Deceleration in mm per radian squared."""
    return mass_kg * nose_deceleration / 1000 * omega * omega * margin


def spring_force(lift, force_shut, rate, clearance=0.0):
    """Spring force on the follower, N, at each lift. It is 0 until the lift has taken up the clearance, because the valve is still on its seat.

    Lifts and clearance in mm, force with the valve shut in N, rate in N/mm.
    """
    lift = np.asarray(lift, float)
    return np.where(lift > clearance, force_shut + rate * (lift - clearance), 0.0)


def spring_margin(lift, acceleration, omega, mass_kg, force_shut, rate, clearance=0.0):
    """Spring force over the force needed to hold the follower on the cam, at each point of any lift curve.

    Lift in mm, acceleration in mm per radian squared, omega in radians a
    second. The spring is needed only where the valve is open and the
    acceleration is towards the cam (negative). Elsewhere the cam pushes the
    follower, or the valve is shut, and the margin is infinite.
    """
    force = spring_force(lift, force_shut, rate, clearance)
    needed = -mass_kg * np.asarray(acceleration, float) / 1000 * omega * omega
    out = np.full(force.shape, math.inf)
    np.divide(force, needed, out=out, where=(force > 0) & (needed > 0))
    return out


def contact_force(lift, acceleration, omega, mass_kg, force_shut, rate, clearance=0.0, angle=0.0):
    """Force between lobe and follower, N, at each point of any lift curve, without friction.

    Units as for spring_margin; angle is the pressure angle in radians. It is
    0 where the valve is shut. A negative force means that contact is lost.
    """
    spring = spring_force(lift, force_shut, rate, clearance)
    inertia = mass_kg * np.asarray(acceleration, float) / 1000 * omega * omega
    return np.where(spring > 0, spring + inertia, 0.0) / np.cos(angle)


def contact_stress(force, curvature, width_mm, e_star=STEEL_ON_STEEL, roller_radius=None):
    """Peak pressure, MPa, at each point of the lobe: hertz_line for arrays, 0 where nothing presses.

    curvature is the lobe's, per mm, negative where hollow. A roller's own is added to it.
    """
    bend = curvature + (1 / roller_radius if roller_radius else 0.0)
    return hertz_line(1.0, 1.0, width_mm, e_star) * np.sqrt(np.clip(force * bend, 0, None))


def hertz_line(force, radius_mm, width_mm, e_star=STEEL_ON_STEEL):
    """Peak pressure, MPa, of a line contact. radius_mm is the combined radius of the two surfaces."""
    return math.sqrt(force / (width_mm / 1000) * e_star / (math.pi * radius_mm / 1000)) / 1e6
