# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
"""Point coordinates relative to a beam axis in the assignment's MRI frame."""
import numpy as np


def _project(point, origin, direction):
    """Accept broadcastable arrays with final dimension 3. Units are mm."""
    p, e, v = (np.asarray(x, dtype=float) for x in (point, origin, direction))
    for x in (p, e, v):
        if x.shape[-1:] != (3,) or not np.isfinite(x).all():
            raise ValueError("Expected finite 3D vectors")
    norm = np.linalg.norm(v, axis=-1, keepdims=True)
    if np.any(norm == 0) or not np.isfinite(norm).all():
        raise ValueError("Direction must have finite nonzero length")
    u = v / norm
    delta = p - e
    depth = np.einsum('...i,...i->...', delta, u)
    return delta, u, depth


def beam_coordinates(point, entry, direction):
    """Return (radial distance, signed depth) in mm for inward directions."""
    delta, u, depth = _project(point, entry, direction)
    # Direct residual avoids subtracting nearly equal squared lengths near the axis.
    radial = np.linalg.norm(delta - depth[..., None]*u, axis=-1)
    return radial, depth


def radial_distance(point, axis_point, direction):
    """Shortest distance to the infinite line through source or entry."""
    return beam_coordinates(point, axis_point, direction)[0]


def beam_depth(point, entry, direction):
    """Depth along the central axis. Upstream projections give negative values."""
    return _project(point, entry, direction)[2]
