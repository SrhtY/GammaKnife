# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
import unittest
import numpy as np
from sampling import grid, surface, inside_head, FocusField, evaluate
from beam_geometry import ISO,beams,skin_entry
from beam_safety import rank_beams
from point_dose import point_dose


class SamplingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        _,s,cls.u = beams()
        cls.active = rank_beams(s,cls.u)[2]
        cls.e = skin_entry(s,cls.u)
        cls.field = FocusField(cls.e,cls.u,cls.active)

    def test_fast_path(self):
        p = np.vstack((grid(4)[::7],self.e,ISO,[0,0,101]))
        ref = point_dose(p,self.e,self.u,self.active)
        np.testing.assert_allclose(self.field(p,chunk=113),ref,atol=1e-12,rtol=0)

    def test_surface(self):
        coarse = surface(ISO,35,4)
        fine = surface(ISO,35,2)
        self.assertTrue(set(map(tuple,coarse.round(8)))<=set(map(tuple,fine.round(8))))
        self.assertEqual(len(np.unique(coarse,axis=0)),len(coarse))
        np.testing.assert_allclose(np.linalg.norm(coarse-ISO,axis=1),35)
        self.assertTrue(inside_head(coarse).any())
        self.assertFalse(inside_head(coarse).all())

    def test_grid(self):
        g = grid(2)
        self.assertTrue(inside_head(g).all())
        self.assertTrue(np.any(np.all(g==ISO,axis=1)))
        self.assertTrue(np.any(np.all(g==[0,50,20],axis=1)))
        self.assertTrue(np.all((g-ISO)%2==0))
        self.assertRaises(ValueError,grid,0)

    def test_reduced_domain(self):
        a = evaluate(self.field,4)
        b = evaluate(self.field,4,True)
        for key in ('ptv_check','oar_check','shell_check','ptv_mean','oar_mean'):
            self.assertAlmostEqual(a[key],b[key],12)

    def test_wrong_focus(self):
        self.assertRaises(ValueError,FocusField,self.e,self.u,self.active,focus=(0,0,0))
