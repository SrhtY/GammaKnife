# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
import unittest
import numpy as np
from dose_tables import effective_rate, daf_table, rdf_table, lookup


class DoseTests(unittest.TestCase):
    def test_decay(self):
        self.assertEqual(effective_rate(years=0),.01)
        self.assertEqual(effective_rate(years=5.2714),.005)
        self.assertAlmostEqual(effective_rate(),.01*np.exp(-np.log(2)*2.1/5.2714),14)

    def test_depth(self):
        np.testing.assert_allclose(lookup(daf_table(),[-1,0,10,20,70,120,170,200,220,230]),
                                   [0,.5,.75,1,.75,.5,.25,.1,0,0])

    def test_radius(self):
        np.testing.assert_allclose(lookup(rdf_table(),[0,7.5,10.5,15,18.75,22.5,30]),
                                   [1,1,.8,.5,.25,0,0])

    def test_interpolation(self):
        d = np.linspace(0,220,22001)
        r = np.linspace(0,25,2501)
        for step in [.25,1,2.3,8]:
            a,b = daf_table(step),rdf_table(step)
            for x,_ in (a,b):
                self.assertTrue(np.all(np.diff(x)>0))
                self.assertLessEqual(np.diff(x).max(),step+1e-12)
            np.testing.assert_allclose(lookup(a,d),np.where(d<=20,.5+d/40,1.1-d/200),atol=1e-14)
            np.testing.assert_allclose(lookup(b,r),np.clip(1.5-r/15,0,1),atol=1e-14)

    def test_invalid_inputs(self):
        for v in (0,-1,np.nan,np.inf):
            self.assertRaises(ValueError,daf_table,v)
            self.assertRaises(ValueError,rdf_table,v)
            self.assertRaises(ValueError,effective_rate,half_life=v)
