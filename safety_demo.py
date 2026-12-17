# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
"""Export the geometric mask and show the cross-section used in integration."""
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from beam_geometry import beams
from beam_safety import rank_beams, SUPPORT_RADIUS, BEAM_RADIUS, OAR_RADIUS

OUT = Path(__file__).resolve().parent/'results'


def generate(show=False,output=OUT):
    output = Path(output)
    output.mkdir(exist_ok=True,parents=True)
    ids,s,u = beams()
    d,v,active,order = rank_beams(s,u)
    _,full,mask,_ = rank_beams(s,u,r=SUPPORT_RADIUS)
    rank = np.zeros(len(ids),int)
    rank[order] = np.arange(1,len(order)+1)
    with (output/'beam_safety.csv').open('w',newline='') as f:
        w = csv.writer(f)
        w.writerow(['beam','offset_mm','overlap_mm3','initial_active','reconsider_rank','support_overlap_mm3'])
        for i in np.argsort(rank,kind='stable'):
            w.writerow([ids[i],d[i],v[i],int(active[i]),rank[i] or '',full[i]])
    print('Active, blocked, full-support active:',active.sum(),len(order),mask.sum())
    fig,(a,b) = plt.subplots(1,2,figsize=(10,4.2),layout='constrained')
    blue,red,ink = '#007678','#be451b','#192e47'
    a.set_title('Cross-section through the OAR center',color=ink)
    # An illustrative partial intersection, viewed along the beam.
    offset = 18
    left=Circle((0,0),OAR_RADIUS,fc='#dcf3f1',ec=blue,lw=2)
    right=Circle((offset,0),BEAM_RADIUS,fc='#ffede4',ec=red,lw=2)
    a.add_patch(left)
    a.add_patch(right)
    lens=Circle((0,0),OAR_RADIUS,fc='#e7ab49')
    a.add_patch(lens)
    lens.set_clip_path(right)
    a.plot([0,offset],[0,0],'o-',color=ink,ms=4)
    a.text(9,1,'d',ha='center',weight='bold')
    a.text(-3,-4,'OAR',ha='center',color=blue)
    a.text(22,-4,'Beam',ha='center',color=red)
    a.text(9,-19,'Gold area integrated along the beam axis',ha='center',fontsize=9)
    a.set(xlim=(-17,35),ylim=(-21,18),aspect='equal')
    a.axis('off')
    b.set_title('Overlap by beam axis distance',color=ink)
    b.scatter(d,full/1000,s=14,color='#9daac2',label='22.5 mm radius')
    b.scatter(d[~active],v[~active]/1000,s=16,color=red,label='15 mm · blocked')
    b.scatter(d[active],v[active]/1000,s=16,color=blue,label='15 mm · active')
    b.axvline(30,ls=':',color=ink,lw=1)
    b.set(xlabel='Distance from OAR center (mm)',ylabel='Overlap volume (cm³)',ylim=(-.6,15))
    b.legend(frameon=False,fontsize=9)
    b.spines[['right','top']].set_visible(False)
    fig.savefig(output/'beam_safety.png',dpi=170)
    if show:
        plt.show()
    plt.close(fig)


if __name__=='__main__':
    generate(show=True)
