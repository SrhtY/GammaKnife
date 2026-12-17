# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
"""CISC 330 simulated absorbed dose (Gy). For coursework only."""
import numpy as np
from beam_geometry import AXES
from beam_distances import beam_coordinates
from dose_tables import effective_rate, daf_table, rdf_table, lookup

DEFAULT_TABLES = (daf_table(), rdf_table())
RATE = effective_rate()


def contributions(points, entries, directions, active, minutes=1., *,
                  rate=RATE, tables=DEFAULT_TABLES, axes=AXES, chunk=2048):
    """Yield point-by-active-beam arrays of Gy in flattened point order."""
    p, e, u, a = (np.asarray(x,float) for x in (points,entries,directions,axes))
    mask = np.asarray(active)
    if e.ndim!=2 or e.shape[1]!=3 or u.shape!=e.shape:
        raise ValueError('Expected matching (n,3) entries and directions')
    if mask.dtype.kind!='b' or mask.shape!=(len(e),):
        raise ValueError('Supply one Boolean per beam')
    if p.shape[-1:]!=(3,) or a.shape!=(3,) or np.any(a<=0):
        raise ValueError('Expected 3D coordinates and positive head semiaxes')
    if not all(np.isfinite(x).all() for x in (p,e,u,a)) or np.any(~u.any(axis=1)):
        raise ValueError('Invalid geometry')
    if not all(np.isscalar(x) and np.isfinite(x) and x>=0 for x in (minutes,rate)):
        raise ValueError('Time and rate must be finite and nonnegative')
    if not isinstance(chunk,int) or chunk<1:
        raise ValueError('Chunk size must be a positive integer')
    e,u = e[mask],u[mask]
    flat = p.reshape(-1,3)
    for start in range(0,len(flat),chunk):
        block = flat[start:start+chunk]
        # Depth alone cannot exclude a point beyond the exit or outside the scalp.
        inside = np.sum((block/a)**2,axis=1)<=1+1e-12
        result = np.zeros((len(block),len(e)))
        if len(e) and minutes and rate and inside.any():
            r,h = beam_coordinates(block[inside,None,:],e,u)
            h[np.abs(h)<1e-10] = 0.  # Entry-plane roundoff in mm
            result[inside] = rate*minutes*lookup(tables[0],h)*lookup(tables[1],r)
        yield result


def point_dose(points, entries, directions, active, minutes=1., **kwargs):
    """Sum over active beams while retaining the input point grid shape."""
    out = np.empty(np.shape(points)[:-1],float)
    index = 0
    for block in contributions(points,entries,directions,active,minutes,**kwargs):
        out.flat[index:index+len(block)] = block.sum(axis=1)
        index += len(block)
    return out[()] if out.ndim==0 else out


def single_beam_dose(points, entry, direction, minutes=1., active=True, **kwargs):
    """Dose in Gy from one beam, zero if blocked."""
    return point_dose(points,[entry],[direction],[active],minutes,**kwargs)
