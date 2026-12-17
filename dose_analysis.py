# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
"""Baseline dosimetry for the simplified course simulation only."""
import csv
import json
from pathlib import Path
import numpy as np
from beam_geometry import ISO, beams, skin_entry
from beam_safety import OAR_CENTER, OAR_RADIUS, rank_beams
from sampling import grid, surface, inside_head, FocusField, PTV_RADIUS, MARGIN, OUT

RX = 40.
REGIONS = [('ptv',ISO,PTV_RADIUS), ('oar',OAR_CENTER,OAR_RADIUS),
           ('shell',ISO,PTV_RADIUS+MARGIN)]


def baseline():
    ids,s,u = beams()
    active = rank_beams(s,u)[2]
    return ids,active,FocusField(skin_entry(s,u),u,active)


def volume(field,step,output):
    pts = grid(step)
    axes = [np.unique(x) for x in pts.T]
    idx = tuple(np.searchsorted(a,x) for a,x in zip(axes,pts.T))
    cube = np.full(tuple(map(len,axes)),np.nan)
    cube[idx] = field(pts)
    np.savez_compressed(output,x=axes[0],y=axes[1],z=axes[2],rate=cube)


def dvh(values,thresholds):
    ordered = np.sort(values)
    return 100*(len(ordered)-np.searchsorted(ordered,thresholds,side='left'))/len(ordered)


def boundary(field,center,radius,step,minimum):
    pts = surface(center,radius,step)
    pts = pts[inside_head(pts)]
    sign = 1 if minimum else -1
    values = field(pts)
    # Refine around the best sampled directions with projected 3D neighbours.
    best = pts[np.argsort(sign*values)[:32]]
    shifts = np.indices((3,3,3)).reshape(3,-1).T-1
    for j in range(1,10):
        q = best[:,None,:]-center+shifts*(step/2**j)
        q = center+radius*q/np.linalg.norm(q,axis=2,keepdims=True)
        scores = sign*field(q.reshape(-1,3)).reshape(q.shape[:2])
        scores[~inside_head(q)] = np.inf
        best = q[np.arange(len(q)),scores.argmin(axis=1)]
    points = np.vstack((pts[values.argmin() if minimum else values.argmax()],best))
    rates = field(points)
    i = (sign*rates).argmin()
    return points[i],rates[i],len(pts)


def analyze(field,archive,step,output,rx=RX):
    output = Path(output)
    with np.load(archive) as data:
        x,y,z = (data[k] for k in 'xyz')
        cube = data['rate']
    axes = (x,y,z)
    samples,report = {},{}
    for name,c,r in REGIONS:
        minimum = name=='ptv'
        pt,rate,count = boundary(field,c,r,step,minimum)
        if name!='shell':
            mask = ((x[:,None,None]-c[0])**2+(y[None,:,None]-c[1])**2+
                    (z[None,None,:]-c[2])**2<=r*r+1e-10)
            vals = cube[mask]
            if not np.isfinite(vals).all():
                raise ValueError('ROI outside sampled tissue')
            samples[name] = vals
            i = vals.argmin() if minimum else vals.argmax()
            if (minimum and vals[i]<rate) or (not minimum and vals[i]>rate):
                rate = vals[i]
                pt = np.array([a[j[i]] for a,j in zip(axes,np.nonzero(mask))])
        report[name] = dict(point_mm=pt.tolist(),rate_Gy_min=float(rate),surface_nodes=count)
    minutes = rx/report['ptv']['rate_Gy_min']
    report['minutes'] = minutes
    report['rx_Gy'] = rx
    report['step_mm'] = step
    report['nodes'] = int(np.isfinite(cube).sum())
    report['isocenter_Gy'] = float(field(np.array([ISO]))[0]*minutes)
    for name,limit in zip(('ptv','oar','shell'),(rx,.4*rx,.5*rx)):
        item = report[name]
        item['dose_Gy'] = item['rate_Gy_min']*minutes
        item['limit_Gy'] = limit
        item['margin_Gy'] = (item['dose_Gy']-limit)*(1 if name=='ptv' else -1)
        item['passes'] = bool(item['margin_Gy']>=-1e-10)
    levels = np.arange(0,np.ceil(np.nanmax(cube)*minutes)+1,.1)
    curves = []
    for name,vals in samples.items():
        v = vals*minutes
        report[name].update(volume_nodes=len(v),mean_Gy=float(v.mean()),
                            grid_max_Gy=float(v.max()),D95_Gy=float(np.percentile(v,5)),
                            V40_percent=float(dvh(v,[40.])[0]))
        curves.append(dvh(v,levels))
    np.savetxt(output/'dvh.csv',np.column_stack([levels,*curves]),delimiter=',',
               header='dose_Gy,ptv_percent,oar_percent',comments='',fmt='%.10g')
    (output/'metrics.json').write_text(json.dumps(report,indent=2)+'\n')
    return report


def generate(output=OUT/'baseline',step=.5):
    output = Path(output)
    output.mkdir(exist_ok=True,parents=True)
    ids,active,field = baseline()
    with (output/'mask.csv').open('w',newline='') as f:
        w = csv.writer(f)
        w.writerow(['id','active'])
        w.writerows(zip(ids,active.astype(int)))
    archive = output/'field.npz'
    volume(field,step,archive)
    return analyze(field,archive,step,output)


if __name__=='__main__':
    print(json.dumps(generate(),indent=2))
