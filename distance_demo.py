# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
"""Reproduce Stage 5 checks for every beam and export the measured distances."""
import csv
from pathlib import Path
import numpy as np
from beam_geometry import beams, skin_entry, ISO
from beam_safety import OAR_CENTER
from beam_distances import beam_coordinates


def generate(output=Path(__file__).resolve().parent/'results'):
    output = Path(output)
    output.mkdir(exist_ok=True, parents=True)
    ids,s,u = beams()
    e = skin_entry(s,u)
    rs,hs = beam_coordinates(e,e,u)
    ri,hi = beam_coordinates(ISO,e,u)
    ro,ho = beam_coordinates(OAR_CENTER,e,u)
    with (output/'beam_distances.csv').open('w',newline='') as f:
        w = csv.writer(f)
        w.writerow(['id','skin_r_mm','skin_depth_mm','iso_r_mm','iso_depth_mm',
                    'oar_center_r_mm','oar_center_depth_mm'])
        w.writerows(zip(ids,rs,hs,ri,hi,ro,ho))
    print('Skin maximum radial and absolute axial (mm)',rs.max(),abs(hs).max())
    print('Isocenter maximum radial (mm)',ri.max())
    print('Maximum depth discrepancy (mm)',abs(hi-np.linalg.norm(ISO-e,axis=1)).max())
    for i in [hi.argmin(),hi.argmax()]:
        print(ids[i],'isocenter depth (mm)',hi[i])


if __name__=='__main__':
    generate()
