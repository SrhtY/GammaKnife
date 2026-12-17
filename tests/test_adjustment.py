# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
import unittest
import numpy as np
from adjustment import configuration,prefix_rates
from beam_geometry import ISO,beams,skin_entry
from beam_safety import rank_beams,OAR_CENTER


class AdjustmentTests(unittest.TestCase):
    def test_order_and_sums(self):
        ids,s,u=beams()
        _,_,active,order=rank_beams(s,u)
        points=np.array([ISO,OAR_CENTER,[-51,34,10],[-11,54,11]])
        rates=np.vstack(list(prefix_rates(points,skin_entry(s,u),u,active,order)))
        self.assertTrue((np.diff(rates,axis=1)>=0).all())
        for k in (0,1,46,47,48,83):
            _,mask,field=configuration(k)
            self.assertEqual(mask.sum(),118+k)
            self.assertTrue(mask[order[:k]].all())
            self.assertFalse(mask[order[k:]].any())
            np.testing.assert_allclose(rates[:,k],field(points),atol=1e-12,rtol=0)

    def test_bounds(self):
        for k in (-1,84):
            self.assertRaises(ValueError,configuration,k)
