# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
"""Export Stage 3 geometry and two rotatable views."""
import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Line3DCollection
from beam_geometry import ISO, AXES, DISTANCE, RINGS, beams, skin_entry

OUT = Path(__file__).resolve().parent/'results'


def generate(show=False,output=OUT):
    output = Path(output)
    output.mkdir(exist_ok=True,parents=True)
    ids,s,u = beams()
    p = skin_entry(s,u)
    depths = np.linalg.norm(p-ISO,axis=1)
    with (output/'beams.csv').open('w',newline='') as f:
        w = csv.writer(f)
        w.writerow(['id','sx_mm','sy_mm','sz_mm','ux','uy','uz','ex_mm','ey_mm','ez_mm','depth_to_iso_mm'])
        for k,row in zip(ids,np.column_stack((s,u,p,depths))):
            w.writerow([k,*row])
    print('Maximum norm error',max(abs(np.linalg.norm(u,axis=1)-1)))
    print('Maximum convergence error (mm)',max(np.linalg.norm(s+DISTANCE*u-ISO,axis=1)))
    print('Maximum surface residual',max(abs(np.sum((p/AXES)**2,axis=1)-1)))
    for i in [depths.argmin(),depths.argmax(),np.where(ids=='E08')[0][0]]:
        print(ids[i],p[i],depths[i])
    fig = plt.figure(figsize=(11,5.6))
    palette = ['#bd4028','#7842ad','#007f97','#46823d','#da8910']
    for j,(points,title) in enumerate([(s,'201 sources and their axes'),(p,'Entry points on the scalp')]):
        ax = fig.add_subplot(1,2,j+1,projection='3d')
        ax.set_title(title,weight='bold',color='#19384a',pad=0)
        if j:
            a,b = np.mgrid[0:2*np.pi:37j,0:np.pi:23j]
            ax.plot_wireframe(AXES[0]*np.sin(b)*np.cos(a),AXES[1]*np.sin(b)*np.sin(a),
                              AXES[2]*np.cos(b),color='#526b7e',linewidth=.55,alpha=.28)
        for color,(name,*_) in zip(palette,RINGS):
            group = points[np.char.startswith(ids,name)]
            ax.scatter(*group.T,s=16,color=color,depthshade=False,label=f'{name}  ({len(group)})')
            if not j:
                ax.add_collection3d(Line3DCollection(np.stack((group,np.broadcast_to(ISO,group.shape)),axis=1),
                                        colors=color,linewidths=.5,alpha=.32))
        ax.scatter(*ISO,marker='*',color='#122738',s=120,label='Isocenter')
        ax.set(xlabel='X (mm)',ylabel='Y (mm)',zlabel='Z (mm)')
        ax.view_init(22,-64 if not j else 32)
        ax.set_box_aspect((8,8,3) if not j else (8,10,8),zoom=.88)
        ax.tick_params(labelsize=8)
    fig.legend(*ax.get_legend_handles_labels(),loc='lower center',ncol=6,frameon=False)
    fig.subplots_adjust(left=.015,right=.97,bottom=.09,top=.91,wspace=.06)
    fig.savefig(output/'geometry.png',dpi=160)
    if show:
        plt.show()
    plt.close(fig)


if __name__=='__main__':
    generate(show=True)
