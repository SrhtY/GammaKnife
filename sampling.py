# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
"""Spatial sampling and convergence for the CISC 330 model, millimetres."""
from pathlib import Path
import csv
from time import perf_counter
import numpy as np
from beam_geometry import ISO, AXES, beams, skin_entry
from beam_safety import OAR_CENTER, OAR_RADIUS, rank_beams
from point_dose import DEFAULT_TABLES, RATE
from dose_tables import lookup

PTV_RADIUS = 15.
MARGIN = 20.
OUT = Path(__file__).resolve().parent/'results'


def inside_head(p):
    return np.sum((p/AXES)**2,axis=-1)<=1+1e-12


def grid(step,roi_only=False):
    """Isocenter-anchored Cartesian nodes, clipped to tissue, returned as (N,3)."""
    if not np.isfinite(step) or step<=0:
        raise ValueError('Spacing must be positive and finite')
    origin = np.array(ISO)
    radius = PTV_RADIUS if roi_only else PTV_RADIUS+MARGIN
    lo = np.minimum(origin-radius,np.subtract(OAR_CENTER,OAR_RADIUS))
    hi = np.maximum(origin+radius,np.add(OAR_CENTER,OAR_RADIUS))
    axes = [c+step*np.arange(np.floor((a-c)/step),np.ceil((b-c)/step)+1)
            for a,b,c in zip(lo,hi,origin)]
    x,y,z = np.meshgrid(*axes,indexing='ij',sparse=True)
    if roi_only:
        def sphere(c,r):
            return (x-c[0])**2+(y-c[1])**2+(z-c[2])**2<=r*r+1e-10
        keep = sphere(ISO,PTV_RADIUS)|sphere(OAR_CENTER,OAR_RADIUS)
    else:
        keep = (x/AXES[0])**2+(y/AXES[1])**2+(z/AXES[2])**2<=1+1e-12
    return np.column_stack([a[i] for a,i in zip(axes,np.nonzero(keep))])


def surface(center,radius,step):
    """Map a nested cube grid to the sphere. Shared edges occur only once."""
    if not np.isfinite(step) or step<=0 or radius<=0:
        raise ValueError('Positive radius and spacing required')
    n = int(2**np.ceil(np.log2(max(1,radius/step))))
    v = np.arange(-n,n+1)
    pieces = []
    for k in range(3):
        coords = [([-n,n] if i==k else v[1:-1] if i<k else v) for i in range(3)]
        pieces.append(np.stack(np.meshgrid(*coords,indexing='ij'),axis=-1).reshape(-1,3))
    q = np.vstack(pieces)
    return np.asarray(center)+radius*q/np.linalg.norm(q,axis=1)[:,None]


class FocusField:
    """Reuse a common focus and axial entry distances. One minute per evaluation."""
    def __init__(self,entries,directions,active,focus=ISO,tables=DEFAULT_TABLES,rate=RATE):
        self.focus = np.asarray(focus,float)
        self.u = np.asarray(directions,float)[active]
        delta = self.focus-np.asarray(entries,float)[active]
        self.depth = np.sum(delta*self.u,axis=1)
        if not np.allclose(np.linalg.norm(self.u,axis=1),1,atol=1e-12,rtol=0):
            raise ValueError('Unit directions required')
        if not np.allclose(delta,self.depth[:,None]*self.u,atol=1e-9,rtol=0):
            raise ValueError('Beam axes must pass through the focus')
        self.tables,self.rate = tables,rate

    def __call__(self,points,chunk=4096):
        p = np.asarray(points,float)
        if p.ndim!=2 or p.shape[1]!=3 or not np.isfinite(p).all() or chunk<=0:
            raise ValueError('Expected finite (n,3) points and positive chunk size')
        out = np.zeros(len(p))
        for i in range(0,len(p),chunk):
            block = p[i:i+chunk]
            keep = inside_head(block)
            q = block[keep]-self.focus
            proj = np.einsum('ij,kj->ik',q,self.u)
            r2 = np.sum(q*q,axis=1)[:,None]-proj**2
            r = np.sqrt(np.maximum(r2,0.,out=r2),out=r2)
            radial = lookup(self.tables[1],r)
            proj += self.depth
            # Protect the nonzero DAF at the entry plane from cancellation.
            proj[np.abs(proj)<1e-10] = 0.
            radial *= lookup(self.tables[0],proj)
            out[i:i+len(block)][keep] = self.rate*radial.sum(axis=1)
        return out


def evaluate(field,step,roi_only=False):
    start = perf_counter()
    p = grid(step,roi_only)
    dose = field(p)
    record = dict(step_mm=step,domain='PTV+OAR' if roi_only else 'box',nodes=len(p))
    for name,c,r,extreme in [('ptv',ISO,PTV_RADIUS,np.min),('oar',OAR_CENTER,OAR_RADIUS,np.max),
                             ('shell',ISO,PTV_RADIUS+MARGIN,np.max)]:
        if name!='shell':
            mask = np.sum((p-c)**2,axis=1)<=r*r+1e-10
            record[name+'_nodes'] = int(mask.sum())
            record[name+'_grid'] = extreme(dose[mask])
            record[name+'_mean'] = dose[mask].mean()
        xyz = surface(c,r,step)
        on = inside_head(xyz)
        record[name+'_surface_count'] = int(on.sum())
        record[name+'_outside_count'] = int((~on).sum())
        record[name+'_surface'] = extreme(field(xyz[on]))
        record[name+'_check'] = extreme([record.get(name+'_grid',record[name+'_surface']),
                                        record[name+'_surface']])
    record['seconds'] = perf_counter()-start
    return record


def generate(output=OUT):
    output = Path(output)
    output.mkdir(exist_ok=True,parents=True)
    _,s,u = beams()
    active = rank_beams(s,u)[2]
    field = FocusField(skin_entry(s,u),u,active)
    rows = []
    for step in (4.,2.,1.,.5):
        row = evaluate(field,step)
        rows.append(row)
        print(row,flush=True)
    with (output/'convergence.csv').open('w',newline='') as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return rows


if __name__=='__main__':
    generate()
