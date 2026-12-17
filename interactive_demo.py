# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
"""Guided calculations and exploration of the saved simulation."""
import csv
import json
from pathlib import Path
import numpy as np
from beam_geometry import beams, skin_entry, ISO
from beam_safety import rank_beams, OAR_CENTER
from beam_distances import beam_coordinates
from dose_tables import effective_rate, lookup, daf_table, rdf_table
from point_dose import point_dose
from registration import MRI, register, predict

OUT = Path(__file__).resolve().parent/'results'


def ask(label,default='',convert=str):
    while True:
        raw=input(f'{label} [{default}] ' if default!='' else label+' ').strip()
        if raw.lower() in ('q','quit'):
            raise EOFError
        try:
            return convert(raw or str(default))
        except (ValueError,KeyError,IndexError):
            print('Invalid value. Try again or enter q.')


def vector(text):
    v=np.array([float(x) for x in text.replace(',',' ').split()])
    if v.shape!=(3,) or not np.isfinite(v).all():
        raise ValueError
    return v


def rows(path):
    with (OUT/path).open(newline='') as f:
        return list(csv.DictReader(f))


def display(path,enabled):
    if not enabled:
        return
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(11,6))
    ax.imshow(plt.imread(OUT/path))
    ax.axis('off')
    fig.tight_layout(pad=0)
    plt.show()
    plt.close(fig)


def slice_view(folder=OUT/'baseline'):
    import matplotlib.pyplot as plt
    from matplotlib.widgets import Slider, RadioButtons
    from dose_analysis import REGIONS
    time=json.loads((folder/'metrics.json').read_text())['minutes']
    with np.load(folder/'field.npz') as f:
        axes=[f[k] for k in 'xyz']
        cube=f['rate']*time
    fig,ax=plt.subplots(figsize=(9,6))
    fig.subplots_adjust(left=.10,bottom=.23,right=.78)
    names=['Sagittal','Coronal','Axial']
    radio=RadioButtons(fig.add_axes([.79,.61,.2,.22]),names,active=2)
    slider=Slider(fig.add_axes([.19,.08,.56,.04]),'Offset (mm)',-35,35,valinit=0,valstep=.5)
    colors=['#55ffe0','#66bcff','white']

    def draw(_):
        ax.clear()
        k=names.index(radio.value_selected)
        i,j=[n for n in range(3) if n!=k]
        ix=np.argmin(abs(axes[k]-ISO[k]-slider.val))
        pos=axes[k][ix]
        x,y=axes[i],axes[j]
        im=ax.pcolormesh(x,y,np.take(cube,ix,axis=k).T,cmap='inferno',vmin=0,vmax=80)
        for (name,c,r),color in zip(REGIONS,colors):
            r2=r*r-(pos-c[k])**2
            if r2>0:
                ax.add_patch(plt.Circle((c[i],c[j]),np.sqrt(r2),fill=False,ec=color,
                                        ls='--' if name=='shell' else '-'))
        ax.set(aspect='equal',xlim=(x.min(),x.max()),ylim=(y.min(),y.max()),
               xlabel='XYZ'[i]+' (mm)',ylabel='XYZ'[j]+' (mm)',
               title=f'{names[k]}   |   {"XYZ"[k]} = {pos:.1f} mm')
        fig.canvas.draw_idle()
        return im
    fig.colorbar(draw(None),ax=ax,label='Simulated dose (Gy)')
    fig.text(.79,.49,'Cyan: target\nBlue: organ at risk\nDashed: fall-off',fontsize=9)
    radio.on_clicked(draw)
    slider.on_changed(draw)
    plt.show()
    plt.close(fig)


def walkthrough(plots=True):
    print('CISC 330 | Gamma Knife classroom simulation')
    print('Enter accepts a default. Type q to exit. Close each plot to continue.')
    if plots:
        import matplotlib.pyplot as plt
        if plt.get_backend().lower()=='agg':
            print('Headless display. Saved plots are under results/.')
    ids,s,u=beams()
    e=skin_entry(s,u)
    offsets,vol,active,order=rank_beams(s,u)
    labels={name:i for i,name in enumerate(ids)}
    def stage(n,title):
        print(f'\n{n}/9   {title}')
        ask('Press Enter to begin')
    stage(1,'MRI registration')
    T=register(MRI)
    print(np.array2string(T,precision=6,suppress_small=True))
    print('X rotation %.5f degrees. Maximum residual %.6f mm.' %
          (np.degrees(np.arctan2(T[2,1],T[2,2])),np.linalg.norm(predict(T)-MRI,axis=-1).max()))
    print('The planning scan uses aligned frames.')
    stage(2,'Decay and 30 mm baseline profiles')
    depth,radius,_=ask('Depth and radial offset in mm, e.g. 20 15','20 15',
                       lambda t:vector(t+' 0'))
    print('Rate %.9f Gy/min | DAF %.4f | RDF %.4f' %
          (effective_rate(),lookup(daf_table(),depth),lookup(rdf_table(),abs(radius))))
    display('dose_profiles.png',plots)
    stage(3,'Source directions and skin entry')
    i=ask('Inspect beam by ID','A01',lambda t:labels[t.upper()])
    print(ids[i],'direction',u[i],'entry (mm)',e[i])
    if plots:
        from geometry_demo import generate
        import tempfile
        with tempfile.TemporaryDirectory() as folder:
            generate(show=True,output=folder)
    stage(4,'Geometric screening')
    print(f'{ids[i]}: offset {offsets[i]:.3f} mm, overlap {vol[i]:.3f} mm^3')
    print('Active:',active.sum(),'Blocked:',len(order),'First reconsidered:',ids[order[0]])
    display('beam_safety.png',plots)
    stage(5,'Point coordinates')
    point=ask('MRI x y z in mm','-30 60 0',vector)
    r,h=beam_coordinates(point,e[i],u[i])
    print(f'{ids[i]}: radius {r:.4f} mm, signed depth {h:.4f} mm')
    stage(6,'One-minute point dose')
    for label,mask in [('Selected beam',active & (ids==ids[i])),('All active',active)]:
        print(f'{label}: {point_dose(point,e,u,mask):.8f} Gy')
    stage(7,'Sampling convergence')
    print('Spacing   Nodes      PTV min     OAR max    Shell max  (Gy in one minute)')
    for row in rows('convergence.csv'):
        print('%5s mm %8s %11.6f %11.6f %11.6f' %
              (row['step_mm'],row['nodes'],*[float(row[k+'_check']) for k in ('ptv','oar','shell')]))
    stage(8,'Saved baseline field and cumulative histograms')
    m=json.loads((OUT/'baseline/metrics.json').read_text())
    for key in ('ptv','oar','shell'):
        print(f"{key.upper()}: {m[key]['dose_Gy']:.3f} Gy | limit {m[key]['limit_Gy']} Gy")
    if plots:
        print('Change plane or move the offset slider. Close the viewer to see the histograms.')
        slice_view()
    display('baseline/dvh.png',plots)
    stage(9,'Reopen beams at 30 mm, then check whether a diameter change is needed')
    plan=json.loads((OUT/'diameters/selected.json').read_text())
    records={r['unblocked']:r for r in rows('adjustment/sweep.csv')}
    best=plan['reopened'] if plan['diameter_at_half_max_mm']==plan.get('nominal_diameter_mm',30) else 0
    rec=ask(f'Number reopened in the saved mesh comparison (0 to {len(records)-1})',str(best),
            lambda t:records[t])
    print('Active:',rec['active'],' Sampled OAR / shell maxima: %.3f / %.3f Gy' %
          (float(rec['oar_max']),float(rec['shell_max'])))
    display('adjustment/tradeoff.png',plots)
    options={r['diameter']:r for r in rows('diameters/by_diameter.csv')}
    print('Best qualifying ranked masks | 40 Gy target minimum')
    print('Width (mm)   Active    Mean target    Max OAR    Max shell (Gy)')
    for d in sorted(options,key=int):
        r=options[d]
        print('%8s %9s %14.3f %10.3f %11.3f' %
              (d,r['active'],float(r['ptv_mean']),float(r['oar_max']),float(r['shell_max'])))
    chosen=plan['diameter_at_half_max_mm']
    r=ask('Inspect qualifying width (mm)',str(chosen),lambda t:options[t])
    print(f"{r['diameter']} mm: {r['reopened']} reopened, {r['active']} active. "
          f"Target peak {float(r['ptv_max']):.3f} Gy.")
    print(f'Selected {chosen} mm. {plan["selection"]}')
    display('diameters/comparison.png',plots)
    if plots:
        print('Selected field. Close the window to see the final histograms.')
        slice_view(OUT/'diameters')
    display('diameters/dvh.png',plots)
    print('Walkthrough complete. See FINAL_REPORT.pdf for assumptions and limitations.')
