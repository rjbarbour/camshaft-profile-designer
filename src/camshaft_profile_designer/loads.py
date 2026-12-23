"""First sums on force and contact stress, with the valve gear taken as rigid. SI units except where named."""
import math

STEEL_ON_STEEL = 115e9     # Pa: 1 / ((1 - 0.3**2) / 210e9 + (1 - 0.3**2) / 210e9), rounded down


def cam_speed(rpm):
    """Radians a second. rpm is the camshaft's, not the crankshaft's."""
    return rpm * 2 * math.pi / 60


def holding_force(mass_kg, nose_deceleration, omega, margin=1.0):
    """Spring force, N, that keeps the follower on the cam over the nose. Deceleration in mm per radian squared."""
    return mass_kg * nose_deceleration / 1000 * omega * omega * margin


def hertz_line(force, radius_mm, width_mm, e_star=STEEL_ON_STEEL):
    """Peak pressure, MPa, of a line contact. radius_mm is the combined radius of the two surfaces."""
    return math.sqrt(force / (width_mm / 1000) * e_star / (math.pi * radius_mm / 1000)) / 1e6
