# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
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
    """Return labels, sources and inward unit vectors in the aligned MRI frame."""
    iso = np.asarray(isocenter,float)
    if iso.shape!=(3,) or not np.isfinite(iso).all() or not np.isfinite(distance) or distance<=0:
        raise ValueError('Invalid isocenter or source distance')
    labels, outward = [], []
    for ring,elevation,first,pitch,missing in rings:
        e = np.deg2rad(elevation)
        k = 0
        for i in range(1,round(360/pitch)+1):
            if i in missing:
                continue
            k += 1
            # Source longitude, measured in the MRI XY plane from +X (patient right)
            # toward +Y (anterior); elevation e is the source latitude above the
            # axial plane. Beams are numbered consecutively within each ring, as in
            # the course table (A01 ... E35); see material/beam_directions.csv.
            p = np.deg2rad(first+(i-1)*pitch)
            outward.append([np.cos(e)*np.cos(p), np.cos(e)*np.sin(p), np.sin(e)])
            labels.append(f'{ring}{k:02d}')
    outward = np.asarray(outward)
    return np.array(labels), iso+distance*outward, -outward


def skin_entry(sources, directions, axes=AXES, center=(0.,0.,0.)):
    """First forward contact for exterior rays. Accept (3,) or (...,3) inputs."""
    s, u = np.broadcast_arrays(np.asarray(sources,float),np.asarray(directions,float))
    a, c = np.asarray(axes,float), np.asarray(center,float)
    if s.shape[-1:]!=(3,) or a.shape!=(3,) or c.shape!=(3,) or np.any(a<=0):
        raise ValueError('Require 3D rays and three positive semiaxes')
    if not all(np.isfinite(v).all() for v in (s,u,a,c)):
        raise ValueError('Nonfinite geometry')
    norm = np.linalg.norm(u,axis=-1,keepdims=True)
    if np.any(norm==0):
        raise ValueError('Zero direction')
    u = u/norm
    q, w = (s-c)/a, u/a
    A = np.sum(w*w,axis=-1)
    B = np.sum(q*w,axis=-1)
    C = np.sum(q*q,axis=-1)-1
    # A t^2 + 2 B t + C = 0. Reject interior sources to avoid reporting exits.
    det = B*B-A*C
    eps = 64*np.finfo(float).eps
    if np.any(C < -eps):
        raise ValueError('Source inside head')
    if np.any(det < -eps*(B*B+abs(A*C))) or np.any(B>0):
        raise ValueError('No forward entry')
    t = (-B-np.sqrt(np.maximum(det,0)))/A
    return s+np.maximum(t,0)[...,None]*u
