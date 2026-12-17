# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
"""One-minute point checks for the simplified course simulation."""
from pathlib import Path
import csv
import numpy as np
from beam_geometry import beams, ISO, skin_entry
from beam_safety import rank_beams, OAR_CENTER
from point_dose import point_dose, contributions, RATE


def generate(output=Path(__file__).resolve().parent/'results'):
    output=Path(output)
    output.mkdir(exist_ok=True,parents=True)
    labels,s,u = beams()
    e = skin_entry(s,u)
    active = rank_beams(s,u)[2]
    names = ['isocenter','oar_center','head_center','ptv_plus_x']
    points = np.array([ISO,OAR_CENTER,[0,0,0],np.add(ISO,[15,0,0])])
    raw = np.vstack(list(contributions(points,e,u,np.ones(len(e),bool))))
    total = point_dose(points,e,u,active)
    np.testing.assert_allclose(raw[:,active].sum(axis=1),total,atol=1e-13,rtol=0)
    # All focus depths are on the linear attenuation branch.
    lengths = np.linalg.norm(e[active]-ISO,axis=1)
    assert np.all((lengths>=20)&(lengths<=200))
    check = RATE*(1.1*active.sum()-lengths.sum()/200)
    np.testing.assert_allclose(check,total[0],rtol=0,atol=1e-13)
    with (output/'point_contributions.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['beam','active']+[k+'_Gy' for k in names])
        for label,on,vals in zip(labels,active,raw.T):
            w.writerow([label,int(on),*(vals*on)])
    print('Simulated dose in Gy for one minute,',active.sum(),'active beams')
    for name,value in zip(names,total):
        print(name,format(value,'.12g'))
    print('Independent focus sum',check)
    print('Hand checks (single on-axis, off-axis, two):',RATE*np.array([.7,.35,1.3]))


if __name__=='__main__':
    generate()
