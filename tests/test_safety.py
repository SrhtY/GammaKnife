# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
import unittest
from math import pi, sqrt, acos
import numpy as np
from scipy.integrate import quad
from beam_geometry import beams
from beam_safety import overlap, rank_beams, SUPPORT_RADIUS


class SafetyTests(unittest.TestCase):
    def test_hand(self):
        self.assertEqual(overlap(31),0)
        self.assertEqual(overlap(30),0)
        self.assertAlmostEqual(overlap(0),4500*pi)
        self.assertAlmostEqual(overlap(0,9,15),2196*pi)
        # Cylinder radius R/2, axis offset R/2: Viviani's solid.
        self.assertAlmostEqual(overlap(7.5,7.5,15),15**3*(2*pi/3-8/9),places=6)

    def test_independent_shells(self):
        # Integrate annuli about the projected sphere center instead of disks.
        for d in (2.55,10.,15.,22.,29.99):
            def shell(t):
                angle = acos(np.clip((t*t+d*d-225)/(2*t*d),-1,1))
                return 4*t*angle*sqrt(225-t*t)
            expected = quad(shell,0,15,points=[abs(15-d)],epsabs=1e-9,epsrel=1e-10)[0]
            self.assertAlmostEqual(overlap(d),expected,places=6)

    def test_ranking(self):
        ids,s,u = beams()
        d,v,active,order = rank_beams(s,u)
        self.assertEqual(active.sum(),118)
        self.assertTrue(np.all(v[active]==0))
        self.assertTrue(np.all(v[order]>0))
        self.assertTrue(np.all(np.diff(v[order])>=0))
        self.assertTrue(np.all(np.diff(d[order])<=1e-9))
        self.assertEqual(set(order),set(np.flatnonzero(~active)))
        self.assertEqual(ids[order[0]],'A20')
        self.assertEqual(ids[order[-1]],'E29')
        self.assertFalse(rank_beams(s,u,r=SUPPORT_RADIUS)[2].any())

    def test_invalid(self):
        self.assertRaises(ValueError,overlap,-1)
