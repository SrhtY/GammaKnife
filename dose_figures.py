# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
"""Orthogonal MRI-coordinate sections and cumulative volume curves."""
import json
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from dose_analysis import REGIONS, OUT

COLORS = ['#56ffdb','#66bcff','#ffffff']


def generate(output=OUT/'baseline',show=False,label='Baseline'):
    m = json.loads((output/'metrics.json').read_text())
    with np.load(output/'field.npz') as f:
        axes = [f[k] for k in 'xyz']
        cube = f['rate']*m['minutes']
    fig,axs = plt.subplots(2,2,figsize=(9,8.6))
    fig.subplots_adjust(left=.085,right=.865,bottom=.11,top=.9,hspace=.35,wspace=.23)
    fig.suptitle(f'{label} dose through the target and organ at risk',fontsize=16,weight='bold')
    for ax,(k,level,title) in zip(axs.flat,[(2,0,'Axial'),(2,20,'Axial'),(0,-30,'Sagittal'),(1,60,'Coronal')]):
        i,j = [n for n in range(3) if n!=k]
        x,y = axes[i],axes[j]
        index = np.argmin(abs(axes[k]-level))
        level = axes[k][index]
        mat = np.take(cube,index,axis=k).T
        im = ax.pcolormesh(x,y,mat,cmap='inferno',vmin=0,vmax=80,shading='nearest')
        ax.set_facecolor('#e9edf2')
        for (_,center,r),color,style in zip(REGIONS,COLORS,['-','-','--']):
            r2 = r*r-(level-center[k])**2
            if r2>0:
                theta = np.linspace(0,2*np.pi,601)
                xx,yy = center[i]+np.sqrt(r2)*np.cos(theta),center[j]+np.sqrt(r2)*np.sin(theta)
                ax.plot(xx,yy,color=color,ls=style,lw=1.5)
        ax.set(xlim=(x.min(),x.max()),ylim=(y.min(),y.max()),aspect='equal',
               xlabel='XYZ'[i]+' (mm)',ylabel='XYZ'[j]+' (mm)')
        ax.set_title(f'{title}   /   {"XYZ"[k]} = {level:g} mm',loc='left',fontsize=11)
    fig.colorbar(im,cax=fig.add_axes([.89,.17,.023,.66]),label='Simulated dose (Gy)')
    fig.legend([Line2D([],[],color=c,ls=l,lw=2) for c,l in zip(COLORS,['-','-','--'])],
               ['Target','Organ at risk','20 mm beyond target'],loc='lower center',ncol=3,
               facecolor='#182334',labelcolor='white',framealpha=1)
    fig.savefig(output/'slices.png',dpi=160)
    t,p,o = np.loadtxt(output/'dvh.csv',skiprows=1,delimiter=',').T
    f,panels = plt.subplots(1,2,figsize=(10,4),layout='constrained')
    for ax,v,c,title,limit,xmax in zip(panels,[p,o],['#00766a','#ac4625'],
                                      ['Target','Organ at risk'],[40,16],[80,18]):
        ax.step(t,v,where='post',color=c,lw=2)
        ax.axvline(limit,ls='--',color='#425166')
        ax.text(limit-.025*xmax,92,f'{limit} Gy',ha='right')
        ax.set(xlim=(0,xmax),ylim=(-2,104),xlabel='Dose threshold (Gy)',
               ylabel='Volume at or above threshold (%)')
        ax.set_title(title,loc='left',weight='bold')
        ax.grid(alpha=.2)
        ax.spines[['top','right']].set_visible(False)
    f.suptitle(f'Cumulative dose–volume histograms   /   0.5 mm {label.lower()} grid',fontsize=14)
    f.savefig(output/'dvh.png',dpi=160)
    if show:
        plt.show()
    plt.close(fig)
    plt.close(f)


if __name__=='__main__':
    generate(show=True)
