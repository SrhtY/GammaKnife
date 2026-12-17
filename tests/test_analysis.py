# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
import unittest
import numpy as np
import tempfile
from pathlib import Path
from dose_analysis import dvh,baseline,volume,analyze,REGIONS
from beam_geometry import beams,skin_entry
from point_dose import point_dose


class AnalysisTests(unittest.TestCase):
    def test_cumulative(self):
        np.testing.assert_allclose(dvh([0,2,2,4],[0,1,2,3,4,5]),[100,75,75,25,25,0])

    def test_baseline(self):
        _,active,field = baseline()
        _,s,u = beams()
        with tempfile.TemporaryDirectory() as d:
            file = Path(d)/'field.npz'
            volume(field,2,file)
            m = analyze(field,file,2,d)
            for k,c,r in REGIONS:
                p = m[k]['point_mm']
                self.assertLessEqual(np.linalg.norm(np.subtract(p,c)),r+1e-8)
                actual = point_dose(p,skin_entry(s,u),u,active,m['minutes'])
                self.assertAlmostEqual(actual,m[k]['dose_Gy'],10)
            self.assertEqual(m['ptv']['V40_percent'],100.)
            self.assertAlmostEqual(m['ptv']['dose_Gy'],40.)
            self.assertGreater(m['oar']['dose_Gy'],m['oar']['grid_max_Gy'])
