# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic), ChatGPT (OpenAI)
"""Point coordinates relative to a beam axis in the assignment's MRI frame."""
import numpy as np


def _project(point, origin, direction):
    """Calculate displacement, unit direction and signed axial depth."""

    point = np.asarray(point, dtype=float)
    origin = np.asarray(origin, dtype=float)
    direction = np.asarray(direction, dtype=float)

    # Validate input coordinates
    for vector in (point, origin, direction):
        if vector.shape[-1:] != (3,) or not np.isfinite(vector).all():
            raise ValueError("Expected finite 3D vectors")

    # Normalize the beam direction
    norm = np.linalg.norm(direction, axis=-1, keepdims=True)

    if np.any(norm == 0) or not np.isfinite(norm).all():
        raise ValueError("Direction must have finite nonzero length")

    unit_direction = direction / norm

    # Displacement relative to the reference point
    displacement = point - origin

    # Signed distance projected onto the beam axis
    depth = np.sum(displacement * unit_direction, axis=-1)

    return displacement, unit_direction, depth


def beam_coordinates(point, entry, direction):
    """Return radial distance and signed beam depth in mm."""

    displacement, unit_direction, depth = _project(
        point, entry, direction
    )

    # Cross product magnitude gives the perpendicular distance
    radial = np.linalg.norm(
        np.cross(displacement, unit_direction), axis=-1
    )

    return radial, depth


def radial_distance(point, axis_point, direction):
    """Calculate the shortest distance from a point to the beam axis."""

    return beam_coordinates(point, axis_point, direction)[0]


def beam_depth(point, entry, direction):
    """Calculate signed depth along the beam axis from skin entry."""

    return _project(point, entry, direction)[2]
