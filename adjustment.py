# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
"""Ranked mask comparison for the simplified CISC 330 exercise only."""
import csv
import json
from pathlib import Path
import numpy as np
from beam_geometry import beams, skin_entry, ISO
from beam_safety import rank_beams, BEAM_RADIUS
from point_dose import contributions
from dose_analysis import REGIONS, RX, OUT, volume, analyze
from sampling import grid, surface, inside_head, FocusField
from authorship import AUTHORS, AI_ASSISTANCE


def prefix_rates(points,e,u,active,order):
    """Column k sums the baseline plus the first k reconsidered beams."""
    for block in contributions(points,e,u,np.ones(len(e),bool)):
        rates = np.empty((len(block),len(order)+1))
        rates[:,0] = block[:,active].sum(axis=1)
        rates[:,1:] = block[:,order]
        yield np.cumsum(rates,axis=1,out=rates)


def sweep(step=.5,output=OUT/'adjustment'):
    output = Path(output)
    output.mkdir(parents=True,exist_ok=True)
    ids,s,u = beams()
    e = skin_entry(s,u)
    _,_,active,order = rank_beams(s,u)
    n = len(order)+1
    pts = grid(step,True)
    stats = {}
    for name,c,r in REGIONS:
        xyz = surface(c,r,step)
        sets = [xyz[inside_head(xyz)]]
        if name!='shell':
            sets.insert(0,pts[np.sum((pts-c)**2,axis=1)<=r*r+1e-10])
        low,high,total = np.full(n,np.inf),np.zeros(n),np.zeros(n)
        for i,points in enumerate(sets):
            for block in prefix_rates(points,e,u,active,order):
                low = np.minimum(low,block.min(axis=0))
                high = np.maximum(high,block.max(axis=0))
                if i==0 and name=='ptv':
                    total += block.sum(axis=0)
        stats[name] = low if name=='ptv' else high
        if name=='ptv':
            mean = total/len(sets[0])
            peak = high
    t = RX/stats['ptv']
    oar,shell = t*stats['oar'],t*stats['shell']
    feasible = (oar<=.4*RX)&(shell<=.5*RX)
    data = dict(unblocked=np.arange(n),active=active.sum()+np.arange(n),
                minutes=t,ptv_min=t*stats['ptv'],ptv_mean=t*mean,ptv_max=t*peak,
                oar_max=oar,shell_max=shell,passes=feasible.astype(int))
    with (output/'sweep.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow([*data,'added_beam'])
        w.writerows(zip(*data.values(),['base',*ids[order]]))
    return data


def configuration(k):
    ids,s,u = beams()
    _,_,mask,order = rank_beams(s,u)
    if not 0<=k<=len(order):
        raise ValueError('Invalid number of reopened beams')
    mask[order[:k]] = True
    return ids,mask,FocusField(skin_entry(s,u),u,mask)


def verify(k,output,step=.5,full=False):
    from dose_analysis import boundary
    ids,mask,field = configuration(k)
    if full:
        folder=output/f'candidate_{k}'
        folder.mkdir(parents=True,exist_ok=True)
        archive=folder/'field.npz'
        volume(field,step,archive)
        m=analyze(field,archive,step,folder)
        archive.unlink()  # Keep the intermediate metrics and DVH only.
        with (folder/'mask.csv').open('w',newline='') as f:
            w=csv.writer(f)
            w.writerow(['id','active'])
            w.writerows(zip(ids,mask.astype(int)))
        return m
    pts=grid(step,True)
    vals=field(pts)
    rates=[]
    for name,c,r in REGIONS:
        _,rate,_=boundary(field,c,r,step,name=='ptv')
        if name!='shell':
            grid_values=vals[np.sum((pts-c)**2,axis=1)<=r*r+1e-10]
            if name=='ptv':
                rate=min(rate,grid_values.min())
                mean=grid_values.mean()
            else:
                rate=max(rate,grid_values.max())
        rates.append(rate)
    t=RX/rates[0]
    return dict(minutes=t,ptv=dict(dose_Gy=RX,mean_Gy=mean*t),
                oar=dict(dose_Gy=rates[1]*t),shell=dict(dose_Gy=rates[2]*t))


def compare(data,output=OUT/'adjustment'):
    ok=np.flatnonzero(data['passes'])
    best=int(ok[np.argmin(data['ptv_mean'][ok])])
    edge=int(ok[-1])
    base=json.loads((output.parent/'baseline'/'metrics.json').read_text())
    checks={0:base}
    for k in sorted({best,edge,min(edge+1,len(data['passes'])-1)}-{0}):
        checks[k]=verify(k,output,full=k==best)
    with (output/'refined.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['unblocked','minutes','ptv_min','ptv_mean','oar_max','shell_max'])
        for k,m in checks.items():
            w.writerow([k,m['minutes'],m['ptv']['dose_Gy'],m['ptv']['mean_Gy'],
                        m['oar']['dose_Gy'],m['shell']['dose_Gy']])
    return checks


def summary(data,output=OUT/'adjustment',show=False):
    import matplotlib.pyplot as plt
    base=json.loads((output.parent/'baseline'/'metrics.json').read_text())
    ids,mask,_=configuration(0)
    if not all(base[k]['passes'] for k in ['ptv','oar','shell']):
        raise ValueError('Review required: baseline does not pass')
    final=dict(model='CISC 330 simplified simulation only',authors=list(AUTHORS),
               ai_assistance=AI_ASSISTANCE,isocenter_mm=list(ISO),
               segments=1,diameter_at_half_max_mm=2*BEAM_RADIUS,
               minutes=base['minutes'],active_ids=ids[mask].tolist(),blocked_ids=ids[~mask].tolist(),
               metrics=base,selection='Reference only. See results/diameters/selected.json for the final model.')
    (output/'fixed_width.json').write_text(json.dumps(final,indent=2)+'\n')
    with (output/'time_check.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['minutes','ptv_min','oar_max','shell_max'])
        for t in (RX/base['isocenter_Gy']*base['minutes'],base['minutes'],
                  .5*RX/base['shell']['rate_Gy_min']):
            w.writerow([t,*[t*base[k]['rate_Gy_min'] for k in ('ptv','oar','shell')]])
    fig,axs=plt.subplots(1,2,figsize=(10,4.1),layout='constrained')
    x=data['unblocked']
    for ax in axs:
        ax.axvspan(x[data['passes']==0].min()-.5,x.max(),color='#f6e6dc')
        ax.set(xlim=(-1,x.max()),xlabel='Beams reopened in overlap order',ylabel='Dose (Gy)')
        ax.spines[['top','right']].set_visible(False)
        ax.grid(axis='y',alpha=.18)
    axs[0].plot(x,data['ptv_mean'],color='#164875',lw=2)
    axs[0].set_title('Mean target dose',loc='left',weight='bold')
    for key,color,limit,label in [('shell_max','#00766a',20,'Fall-off'),('oar_max','#aa441f',16,'Organ at risk')]:
        axs[1].plot(x,data[key],color=color,label=label,lw=2)
        axs[1].axhline(limit,ls='--',color=color,lw=1)
    axs[1].set_title('Sampled maxima and limits',loc='left',weight='bold')
    axs[1].legend(loc='lower right',frameon=False)
    fig.suptitle('Target minimum fixed at 40 Gy    /    Shading marks OAR violations',fontsize=12)
    fig.savefig(output/'tradeoff.png',dpi=160)
    if show:
        plt.show()
    plt.close(fig)


def generate():
    data=sweep()
    compare(data)
    summary(data)


if __name__=='__main__':
    generate()
