"""What a follower does with a lift curve: where it touches, and the lobe that gives it that lift.

Both followers move in a straight line through the cam's centre. The flat one
is square to that line. The round one is a roller, or a curved pad whose arc is
centred on the line.

Outlines are in the cam's own axes, with the nose on +x and cam angle measured
anticlockwise. The cam must then turn clockwise for the opening side to arrive
first; mirror the outline in y for a cam that turns the other way.
"""
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Contact:
    outline: np.ndarray       # n by 2, mm
    curvature: np.ndarray     # of the lobe, per mm: positive where convex, negative where hollow
    offset: np.ndarray        # contact point's distance from the follower's line of travel, mm
    angle: np.ndarray         # pressure angle, radians: between the contact normal and the line of travel
    undercut: bool            # the lobe that would give this lift crosses itself, so none exists


def flat(theta, f, base_radius):
    s, ds, dds = f[:3]
    c, n = np.cos(theta), np.sin(theta)
    outline = np.stack([(base_radius + s) * c - ds * n, (base_radius + s) * n + ds * c], axis=-1)
    rho = base_radius + s + dds
    undercut = bool(rho.min() <= 0)
    with np.errstate(divide="ignore"):
        curvature = 1 / rho
    return Contact(outline, curvature, ds, np.zeros_like(theta), undercut)


def roller(theta, f, base_radius, roller_radius):
    s, ds, dds = f[:3]
    r = base_radius + roller_radius + s                       # roller's centre from the cam's
    q = np.hypot(r, ds)
    c, n = np.cos(theta), np.sin(theta)
    tangent = np.stack([ds * c - r * n, ds * n + r * c], axis=-1) / q[:, None]
    normal = np.stack([tangent[:, 1], -tangent[:, 0]], axis=-1)      # outward
    outline = r[:, None] * np.stack([c, n], axis=-1) - roller_radius * normal
    path = (r * r + 2 * ds * ds - r * dds) / q ** 3           # curvature of the roller centre's path round the cam
    room = 1 - path * roller_radius
    undercut = bool(room.min() <= 0)
    with np.errstate(divide="ignore"):
        curvature = path / room
    angle = np.arctan2(ds, r)
    return Contact(outline, curvature, roller_radius * np.sin(angle), angle, undercut)


def closed_outline(theta, contact, base_radius, spacing=np.radians(0.5), anticlockwise=False):
    """The whole lobe as one closed loop: the lift curve's part, then the base circle. The first point is not repeated."""
    n = max(int(np.ceil((theta[-1] - theta[0]) / spacing)), 8)
    at = np.linspace(theta[0], theta[-1], n + 1)
    lobe = np.stack([np.interp(at, theta, contact.outline[:, k]) for k in (0, 1)], axis=-1)
    gap = 2 * np.pi - (theta[-1] - theta[0])
    m = max(int(np.ceil(gap / spacing)), 1)
    back = theta[-1] + gap * np.arange(1, m) / m
    loop = np.vstack([lobe, base_radius * np.stack([np.cos(back), np.sin(back)], axis=-1)])
    return (loop * [1, -1])[::-1] if anticlockwise else loop
