# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic), ChatGPT (OpenAI)
"""Geometric screening for the assignment simulation. Overlap is not dose."""
from math import acos, pi, sqrt
import numpy as np
from scipy.integrate import quad
from dose_tables import RADIUS_MM

OAR_CENTER = (0.,50.,20.)
OAR_RADIUS = 15.
BEAM_RADIUS = RADIUS_MM[2]  # half-maximum convention
SUPPORT_RADIUS = RADIUS_MM[-1]


def disk_area(a, b, d):
    """Calculate the intersection area of two disks in mm²."""

    # No overlap
    if d >= a + b:
        return 0.0

    # One disk is completely contained within the other
    if d <= abs(a - b):
        return pi * min(a, b)**2

    # Partial overlap: calculate the two sector angles
    cos_a = (d**2 + a**2 - b**2) / (2 * d * a)
    cos_b = (d**2 + b**2 - a**2) / (2 * d * b)

    # Clamp cosine values to account for floating-point errors
    angle_a = acos(max(-1.0, min(1.0, cos_a)))
    angle_b = acos(max(-1.0, min(1.0, cos_b)))

    # Areas of the two circular sectors
    sector_a = a**2 * angle_a
    sector_b = b**2 * angle_b

    # Combined area of the triangular portions
    q = (-d + a + b) * (d + a - b) * (d - a + b) * (d + a + b)
    triangles = 0.5 * sqrt(max(0.0, q))

    return sector_a + sector_b - triangles


def overlap(d, r=BEAM_RADIUS, R=OAR_RADIUS):
    """Calculate the intersection volume of a cylinder and sphere in mm³."""

    if not np.isfinite([d, r, R]).all() or min(d, r, R) < 0:
        raise ValueError("Expected finite nonnegative dimensions")

    # No intersection
    if d >= r + R or min(r, R) == 0:
        return 0.0

    # Entire sphere is contained within the beam
    if r >= d + R:
        return 4 * pi * R**3 / 3

    # Analytical solution for a centred cylinder
    if d == 0:
        return 4 * pi / 3 * (R**3 - (R**2 - r**2)**1.5)

    # Restrict integration to slices with possible overlap
    z_max = sqrt(R**2 - max(0.0, d - r)**2)

    def slice_area(z):
        radius = sqrt(max(0.0, R**2 - z**2))
        return disk_area(radius, r, d)

    # Breakpoints where the circle intersection changes regime
    cuts = [
        sqrt(R**2 - radius**2)
        for radius in (abs(d - r), d + r)
        if 0 < radius < R
    ]
    cuts = sorted(z for z in cuts if 0 < z < z_max)

    volume, error = quad(
        slice_area, 0, z_max,
        points=cuts, epsabs=1e-8, epsrel=1e-10
    )

    if error > 1e-6:
        raise ArithmeticError("Overlap integration did not converge")

    # Exploit symmetry about the sphere's centre
    return 2 * volume

def rank_beams(sources, directions, center=OAR_CENTER,
               R=OAR_RADIUS, r=BEAM_RADIUS):
    """Rank beams by their geometric intersection with the OAR."""

    sources = np.asarray(sources, dtype=float)
    directions = np.asarray(directions, dtype=float)
    center = np.asarray(center, dtype=float)

    # Normalize beam directions
    norms = np.linalg.norm(directions, axis=1, keepdims=True)

    if np.any(norms == 0):
        raise ValueError("Zero beam direction")

    unit_dirs = directions / norms

    # Displacement from each source to the OAR centre
    displacement = center - sources

    # Project displacement onto each beam axis
    axial = np.sum(displacement * unit_dirs, axis=1)
    parallel = axial[:, None] * unit_dirs

    # Shortest distance from each beam axis to the OAR centre
    perpendicular = displacement - parallel
    distances = np.linalg.norm(perpendicular, axis=1)

    # Calculate cylinder-sphere intersection volumes
    volumes = np.array([overlap(d, r, R) for d in distances])

    # Initially activate only beams that do not intersect the OAR
    active = distances >= R + r

    # Rank blocked beams from smallest to largest intersection
    blocked = np.flatnonzero(~active)
    order = blocked[np.argsort(volumes[blocked], kind="stable")]

    return distances, volumes, active, order
