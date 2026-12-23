# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic), ChatGPT (OpenAI)
"""Classroom geometry in MRI RAS, positions in mm. See docs/geometry.md."""
import numpy as np

ISO = (-30.,60.,0.)
AXES = (80.,100.,80.)
DISTANCE = 401.
# Ring, elevation, source longitude of the first slot, pitch and unoccupied
# one-based slots. Values follow the course's 201-beam direction table
# (Gamma_Knife_201_Beam_Directions_Longitude_Latitude.xlsx).
RINGS = (
    ('A',6.,273.75,7.5,(7,18,31,42)),
    ('B',13.5,274.,8.,(7,)),
    ('C',21.,279.,9.,(6,)),
    ('D',28.5,284.5,9.,(6,)),
    ('E',36.,280.,10.,(5,)),
)


def beams(isocenter=ISO, rings=RINGS, distance=DISTANCE):
    """Calculate source positions and inward unit beam directions in MRI RAS."""

    iso = np.asarray(isocenter, dtype=float)

    # Validate the isocenter and source distance
    if iso.shape != (3,) or not np.all(np.isfinite(iso)):
        raise ValueError("Invalid isocenter")

    if not np.isfinite(distance) or distance <= 0:
        raise ValueError("Invalid source distance")

    labels = []
    sources = []
    directions = []

    for ring, elevation, first, pitch, missing in rings:

        latitude = np.deg2rad(elevation)
        num_slots = round(360 / pitch)
        beam_number = 0

        for slot in range(1, num_slots + 1):

            # Skip unoccupied source positions
            if slot in missing:
                continue

            beam_number += 1

            # Calculate the longitude of the current source
            longitude = np.deg2rad(first + (slot - 1) * pitch)

            # Convert spherical angles to an outward unit vector
            outward = np.array([
                np.cos(latitude) * np.cos(longitude),
                np.cos(latitude) * np.sin(longitude),
                np.sin(latitude)
            ])

            # Source position relative to the isocenter
            source = iso + distance * outward

            # Radiation travels from the source toward the isocenter
            direction = -outward

            labels.append(f"{ring}{beam_number:02d}")
            sources.append(source)
            directions.append(direction)

    return np.array(labels), np.array(sources), np.array(directions)


def skin_entry(sources, directions, axes=AXES, center=(0., 0., 0.)):
    """Calculate the first intersection of each beam with the head ellipsoid."""

    sources = np.asarray(sources, dtype=float)
    directions = np.asarray(directions, dtype=float)
    axes = np.asarray(axes, dtype=float)
    center = np.asarray(center, dtype=float)

    # Support individual rays and also arrays of rays
    sources, directions = np.broadcast_arrays(sources, directions)

    # Validate geometry
    if sources.shape[-1:] != (3,) or axes.shape != (3,) or center.shape != (3,):
        raise ValueError("Expected 3D coordinates")

    if np.any(axes <= 0):
        raise ValueError("Ellipsoid axes must be positive")

    if not all(np.isfinite(v).all() for v in (sources, directions, axes, center)):
        raise ValueError("Nonfinite geometry")

    # Normalize beam directions
    norms = np.linalg.norm(directions, axis=-1, keepdims=True)

    if np.any(norms == 0):
        raise ValueError("Zero direction")

    directions = directions / norms

    # Express the rays in ellipsoid-scaled coordinates
    s = (sources - center) / axes
    d = directions / axes

    # Quadratic coefficients: A*t^2 + B*t + C = 0
    A = np.sum(d**2, axis=-1)
    B = 2 * np.sum(s * d, axis=-1)
    C = np.sum(s**2, axis=-1) - 1

    discriminant = B**2 - 4 * A * C

    # Allow for small floating-point rounding errors
    tolerance = 64 * np.finfo(float).eps

    if np.any(C < -tolerance):
        raise ValueError("Source inside head")

    if np.any(discriminant < -tolerance * (B**2 + np.abs(4 * A * C))):
        raise ValueError("Beam does not intersect head")

    if np.any(B > 0):
        raise ValueError("No forward entry")

    # The smaller root gives the first intersection
    t_entry = (-B - np.sqrt(np.maximum(discriminant, 0))) / (2 * A)
    t_entry = np.maximum(t_entry, 0)

    # Convert intersection distances into 3D positions
    return sources + t_entry[..., None] * directions