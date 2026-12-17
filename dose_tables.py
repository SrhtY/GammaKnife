# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
"""CISC 330 classroom model, HW-Gamma-Knife pp. 5-7. Not for clinical use."""
from pathlib import Path
import argparse
import numpy as np

HALF_LIFE_Y = 5.2714  # IAEA TECDOC-1340, Co-60
NOMINAL_GY_MIN = 0.01
SERVICE_Y = 2.1
# Continue the stated attenuation slope through the longest head chord
# (200 mm) to its zero crossing at 220 mm.
DEPTH_MM = [0.,20.,120.,220.]
DAF = [.5,1.,.5,0.]
RADIUS_MM = [0.,7.5,15.,22.5]
RDF = [1.,1.,.5,0.]
OUT = Path(__file__).resolve().parent / 'results'


def effective_rate(nominal=NOMINAL_GY_MIN, years=SERVICE_Y, half_life=HALF_LIFE_Y):
    """Per-beam reference rate in Gy/min, with both times in years."""
    if not np.isfinite([nominal,years,half_life]).all() or min(nominal,years)<0 or half_life<=0:
        raise ValueError('Require nonnegative rate and age, and positive half-life')
    return nominal * 2**(-years/half_life)


def _table(knots, values, step_mm):
    if not np.isfinite(step_mm) or step_mm<=0:
        raise ValueError('Spacing must be positive and finite')
    # Preserve slope changes even for steps that skip the exact knot.
    x = np.union1d(np.arange(0.,knots[-1],step_mm),knots)
    return x, np.interp(x,knots,values)


def daf_table(step_mm=1.):
    return _table(DEPTH_MM,DAF,step_mm)


def rdf_table(step_mm=1., diameter_mm=30.):
    """Assume proportional scaling if a different half-maximum diameter is used."""
    if not np.isfinite(diameter_mm) or diameter_mm<=0:
        raise ValueError('Expected positive finite diameter')
    return _table(np.array(RADIUS_MM)*(diameter_mm/30.),RDF,step_mm)


def lookup(table, mm):
    """Use signed depth for DAF and nonnegative radius for RDF."""
    return np.interp(mm,*table,left=0.,right=0.)


def generate(step_mm=1., output=OUT):
    import matplotlib.pyplot as plt
    output = Path(output)
    output.mkdir(parents=True,exist_ok=True)
    rate = effective_rate()
    print(f'Per beam: {rate:.10f} Gy/min ({100*rate/NOMINAL_GY_MIN:.4f}% remaining)')
    fig, axes = plt.subplots(1,2,figsize=(10,3.6),layout='constrained')
    for ax, name, table, label, color in zip(
            axes,['DAF','RDF'],[daf_table(step_mm),rdf_table(step_mm)],
            ['Depth from skin (mm)','Signed offset from beam axis (mm)'],
            ['#145582','#00786b']):
        x,y = table
        heading = ('depth_mm' if name=='DAF' else 'radius_mm')+','+name
        np.savetxt(output/(name+'.csv'),np.column_stack(table),delimiter=',',
                   header=heading,comments='',fmt='%.14g')
        print(heading)
        for a,b in zip(x,y):
            print(f'{a:g},{b:.9f}')
        if name=='DAF':
            z = np.linspace(0,220,2201)
            ax.plot(z,lookup(table,z),color=color,lw=2.4)
            ax.scatter([0,20,120],[.5,1,.5],color='#c75a21',zorder=4)
            ax.axvspan(170,220,color='#eee',zorder=0)
            ax.text(195,.8,'Extended\nslope',ha='center',fontsize=9)
            ax.set_xticks([0,20,60,100,120,160,200,220])
            ax.set_title('Depth response (DAF)',loc='left')
        else:
            z = np.linspace(-26,26,2081)
            ax.plot(z,lookup(table,abs(z)),color=color,lw=2.4)
            ticks = [-22.5,-15,-7.5,0,7.5,15,22.5]
            ax.scatter(ticks,[0,.5,1,1,1,.5,0],color='#c75a21',zorder=4)
            ax.set_xticks(ticks)
            ax.set_title('Radial response (RDF)',loc='left')
        ax.set(xlabel=label,ylabel='Relative dose factor',ylim=(-.05,1.12))
        ax.grid(alpha=.2)
        ax.spines[['top','right']].set_visible(False)
    fig.savefig(output/'dose_profiles.png',dpi=180)
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--step-mm',type=float,default=1.)
    generate(parser.parse_args().step_mm)
