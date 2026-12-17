# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
"""Compare full widths at half maximum for the simplified classroom case."""
import csv
import json
from pathlib import Path
import numpy as np
from beam_geometry import ISO, beams, skin_entry
from beam_safety import rank_beams
from dose_tables import daf_table, rdf_table, lookup, effective_rate, RADIUS_MM
from dose_analysis import REGIONS, RX, OUT, volume, analyze, boundary
from sampling import grid, surface, inside_head, FocusField
from authorship import AUTHORS, AI_ASSISTANCE

FOLDER=OUT/'diameters'
WIDTHS=range(2,141,2)
# The installed collimator: 30 mm full width at half maximum (RDF = 0.5 at 15 mm).
NOMINAL=int(2*RADIUS_MM[2])


def geometry(d):
    ids,s,u=beams()
    _,_,mask,order=rank_beams(s,u,r=d/2)
    return ids,skin_entry(s,u),u,mask,order


def candidate(d,k):
    ids,e,u,mask,order=geometry(d)
    if k<0 or k>len(order):
        raise ValueError('Invalid reopening count')
    mask[order[:k]]=True
    if not mask.any():
        raise ValueError('No active beams')
    return ids,mask,FocusField(e,u,mask,tables=(daf_table(),rdf_table(diameter_mm=d)))


def components(points,e,u):
    delta=points-ISO
    proj=np.einsum('ij,kj->ik',delta,u)
    h=proj+np.sum((ISO-e)*u,axis=1)
    h[abs(h)<1e-10]=0
    r=np.sqrt(np.maximum(np.sum(delta**2,axis=1)[:,None]-proj**2,0.))
    return r,lookup(daf_table(),h)*effective_rate()


def cumulative(r,factor,d,mask,order):
    # Exact piecewise-linear RDF with slope breakpoints at d/4 and 3d/4.
    vals=np.clip(1.5-(2/d)*r,0.,1.)
    vals*=factor
    a=np.empty((len(r),len(order)+1))
    a[:,0]=vals[:,mask].sum(axis=1)
    a[:,1:]=vals[:,order]
    return np.cumsum(a,axis=1,out=a)


def points_for(step):
    pts=grid(step,True)
    for name,c,r in REGIONS:
        if name!='shell':
            yield name,pts[np.sum((pts-c)**2,axis=1)<=r*r+1e-10]
        xyz=surface(c,r,step)
        yield name+'_surface',xyz[inside_head(xyz)]


def screen(widths=WIDTHS,step=2.):
    layouts={d:geometry(d) for d in widths}
    stats={d:{} for d in layouts}
    _,e,u,_,_=next(iter(layouts.values()))
    for region,pts in points_for(step):
        for i in range(0,len(pts),1024):
            r,f=components(pts[i:i+1024],e,u)
            for d,(_,_,_,mask,order) in layouts.items():
                a=cumulative(r,f,d,mask,order)
                rec=stats[d]
                if region.startswith('ptv'):
                    rec['low']=np.minimum(rec.get('low',np.inf),a.min(axis=0))
                    rec['high']=np.maximum(rec.get('high',0.),a.max(axis=0))
                    if region=='ptv':
                        rec['mean']=rec.get('mean',0.)+a.sum(axis=0)/len(pts)
                else:
                    key=region.split('_')[0]
                    rec[key]=np.maximum(rec.get(key,0.),a.max(axis=0))
    rows=[]
    for d,rec in stats.items():
        ids,_,_,mask,order=layouts[d]
        for k,low in enumerate(rec['low']):
            t=RX/low if low>0 else np.nan
            oar=t*rec['oar'][k]
            shell=t*rec['shell'][k]
            rows.append(dict(diameter=d,reopened=k,active=int(mask.sum())+k,
                             added=ids[order[k-1]] if k else 'base',minutes=t,
                             ptv_mean=t*rec['mean'][k],ptv_max=t*rec['high'][k],
                             oar_max=oar,shell_max=shell,
                             passes=int(low>0 and oar<=RX*.4 and shell<=RX*.5)))
    return rows


def save(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def refine(row,step=.5):
    """Use the same Cartesian means, refining each limiting surface independently."""
    _,_,field=candidate(row['diameter'],row['reopened'])
    extrema=[boundary(field,c,r,step,name=='ptv')[1] for name,c,r in REGIONS]
    t=max(row['minutes'],RX/extrema[0])
    ratio=t/row['minutes']
    oar=max(row['oar_max']*ratio,t*extrema[1])
    shell=max(row['shell_max']*ratio,t*extrema[2])
    return dict(row,minutes=t,ptv_mean=row['ptv_mean']*ratio,ptv_max=row['ptv_max']*ratio,
                oar_max=oar,shell_max=shell,passes=int(oar<=.4*RX and shell<=.5*RX))


def shortlist(fine,folder):
    checked=[]
    best=[]
    for d in sorted(set(row['diameter'] for row in fine),reverse=True):
        optimal=None
        feasible=[r for r in fine if r['diameter']==d and r['passes']]
        for row in sorted(feasible,key=lambda x:x['ptv_mean']):
            # Adding samples can only increase the covering time for this mask.
            if optimal and row['ptv_mean']>optimal['ptv_mean']:
                break
            result=refine(row)
            checked.append(result)
            print(result,flush=True)
            if result['passes'] and (not optimal or result['ptv_mean']<optimal['ptv_mean']):
                optimal=result
        if optimal:
            best.append(optimal)
    save(folder/'refinement.csv',checked)
    save(folder/'by_diameter.csv',best)
    return choose(best)


def choose(best,nominal=NOMINAL):
    """Follow the assignment's priority order: time and blocking come first and a
    different collimator is the costliest measure. Keep the nominal width whenever
    one of its ranked masks passes. Otherwise step away from it in 2 mm increments
    and take the closest passing width (lower mean target dose breaks a tie)."""
    if not best:
        raise ValueError('No qualifying diameters')
    return min(best,key=lambda x:(abs(x['diameter']-nominal),x['ptv_mean'],x['oar_max']))


def finalize(winner,folder):
    ids,mask,field=candidate(winner['diameter'],winner['reopened'])
    archive=folder/'field.npz'
    volume(field,.5,archive)
    m=analyze(field,archive,.5,folder)
    for name in ('ptv','oar','shell'):
        if not m[name]['passes']:
            raise ValueError('Final check failed')
    np.testing.assert_allclose([m['minutes'],m['ptv']['mean_Gy'],m['oar']['dose_Gy'],m['shell']['dose_Gy']],
                               [winner[k] for k in ('minutes','ptv_mean','oar_max','shell_max')],rtol=1e-10)
    save(folder/'mask.csv',[dict(id=a,active=int(b)) for a,b in zip(ids,mask)])
    nominal=winner['diameter']==NOMINAL
    plan=dict(model='CISC 330 coursework simulation only',authors=list(AUTHORS),ai_assistance=AI_ASSISTANCE,
              isocenter_mm=list(ISO),segments=1,
              diameter_at_half_max_mm=winner['diameter'],nominal_diameter_mm=NOMINAL,
              reopened=winner['reopened'],
              minutes=m['minutes'],active_ids=ids[mask].tolist(),blocked_ids=ids[~mask].tolist(),
              metrics=m,selection=('Nominal collimator kept: irradiation time and beam blocking meet every '
                                   'limit, so no costlier measure is needed. Lowest mean target dose among '
                                   'passing ranked masks after refinement.') if nominal else
                                  ('The nominal collimator has no passing ranked mask. Closest passing width '
                                   'in 2 mm steps, lowest mean target dose among its passing ranked masks.'))
    (folder/'selected.json').write_text(json.dumps(plan,indent=2)+'\n')


def sensitivity(folder,winner):
    """Compare the selected mask and its predecessor on a denser target-only grid."""
    c=np.asarray(ISO)
    r=REGIONS[0][2]
    step=.25
    x=np.arange(-r,r+step,step)
    q=np.column_stack(np.nonzero(x[:,None,None]**2+x[None,:,None]**2+x[None,None,:]**2<=r*r))
    pts=c+x[q]
    records=[]
    d,k0=winner['diameter'],winner['reopened']
    for k in sorted({max(k0-1,0),k0}):
        _,_,field=candidate(d,k)
        vals=field(pts)
        low=min(vals.min(),boundary(field,c,r,step,True)[1])
        records.append(dict(diameter=d,reopened=k,step=step,nodes=len(pts),
                            ptv_mean=vals.mean()*RX/low,minutes=RX/low))
    save(folder/'sensitivity.csv',records)


def chart(folder,rows):
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,2,figsize=(10,3.8),layout='constrained')
    x=[int(z['diameter']) for z in rows]
    def line(a,key,label,color):
        a.plot(x,[float(z[key]) for z in rows],marker='o',lw=2,label=label,color=color)
    line(ax[0],'ptv_mean','Mean','#00766a')
    line(ax[0],'ptv_max','Peak','#1d4875')
    line(ax[1],'oar_max','Organ at risk','#a63b12')
    line(ax[1],'shell_max','Fall-off shell','#1d4875')
    ax[1].axhline(16,ls='--',color='#a63b12',lw=1)
    ax[1].axhline(20,ls='--',color='#1d4875',lw=1)
    ax[1].set_ylim(13,21)
    for a,title in zip(ax,['Target dose','Maxima and assignment limits']):
        a.set(xlabel='Half-maximum diameter (mm)',ylabel='Dose (Gy)',xticks=x)
        a.set_title(title,loc='left',weight='bold')
        a.spines[['right','top']].set_visible(False)
        a.grid(axis='y',alpha=.2)
        a.legend(frameon=False,loc='upper right' if a is ax[0] else 'upper left',ncol=2,fontsize=9)
    fig.savefig(folder/'comparison.png',dpi=165)
    plt.close(fig)


def figures(folder):
    from dose_figures import generate as draw
    width=json.loads((folder/'selected.json').read_text())['diameter_at_half_max_mm']
    draw(folder,label=f'Selected {width} mm')
    with (folder/'by_diameter.csv').open() as f:
        chart(folder,list(csv.DictReader(f)))


def generate(folder=FOLDER):
    folder.mkdir(exist_ok=True,parents=True)
    coarse=screen()
    save(folder/'screen.csv',coarse)
    sizes=sorted({row['diameter'] for row in coarse if row['passes']})
    if not sizes:
        raise ValueError('No qualifying diameters')
    fine=screen(sizes,.5)
    save(folder/'fine.csv',fine)
    winner=shortlist(fine,folder)
    finalize(winner,folder)
    sensitivity(folder,winner)
    figures(folder)


if __name__=='__main__':
    generate()
