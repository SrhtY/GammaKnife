# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
"""Geometric screening for the assignment simulation. Overlap is not dose."""
from math import acos, pi, sqrt
import numpy as np
from scipy.integrate import quad
from dose_tables import RADIUS_MM

OAR_CENTER = (0.,50.,20.)
OAR_RADIUS = 15.
BEAM_RADIUS = RADIUS_MM[2]  # half-maximum convention
SUPPORT_RADIUS = RADIUS_MM[-1]


def disk_area(a,b,d):
    """Area shared by two disks with radii a,b and center separation d."""
    if d >= a+b:
        return 0.
    if d <= abs(a-b):
        return pi*min(a,b)**2
    x = (d*d+a*a-b*b)/(2*d)
    def cap(r,h):
        return r*r*acos(max(-1.,min(1.,h/r)))-h*sqrt(max(0.,r*r-h*h))
    return cap(a,x)+cap(b,d-x)


def overlap(d, r=BEAM_RADIUS, R=OAR_RADIUS):
    """Cylinder/sphere volume in mm³ for a line offset by d from sphere center."""
    if not np.isfinite([d,r,R]).all() or min(d,r,R)<0:
        raise ValueError('Expected finite nonnegative dimensions')
    if d>=r+R or min(r,R)==0:
        return 0.
    if r>=d+R:
        return 4*pi*R**3/3
    if d==0:
        return 4*pi/3*(R**3-(R*R-r*r)**1.5)
    # The circular slice changes regime at radius |d-r| or d+r.
    cuts = [sqrt(R*R-a*a) for a in (abs(d-r),d+r) if 0<a<R]
    value,error = quad(lambda z: disk_area(sqrt(max(0.,R*R-z*z)),r,d),
                       0,R,points=cuts,epsabs=1e-8,epsrel=1e-10)
    if error>1e-6:
        raise ArithmeticError('Overlap integration did not converge')
    return 2*value


def rank_beams(sources,directions,center=OAR_CENTER,R=OAR_RADIUS,r=BEAM_RADIUS):
    """Outputs in input order, followed by indices to reconsider first."""
    u = np.asarray(directions,float)
    norms = np.linalg.norm(u,axis=1)
    if np.any(norms==0):
        raise ValueError('Zero beam direction')
    d = np.linalg.norm(np.cross(np.asarray(center)-sources,u/norms[:,None]),axis=1)
    volumes = np.array([overlap(x,r,R) for x in d])
    active = d>=R+r
    blocked = np.flatnonzero(~active)
    order = blocked[np.argsort(volumes[blocked],kind='stable')]
    return d,volumes,active,order
