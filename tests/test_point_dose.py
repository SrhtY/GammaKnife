# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
import unittest
import math
import numpy as np
from beam_geometry import ISO, beams, skin_entry
from beam_safety import OAR_CENTER, rank_beams
from point_dose import point_dose, single_beam_dose

RATE = .01 * math.exp(-math.log(2)*2.1/5.2714)
E = [[80,0,0],[0,100,0]]
U = [[-1,0,0],[0,-1,0]]


class DoseChecks(unittest.TestCase):
    def test_one(self):
        for p,factor in [([0,0,0],.7),([0,15,0],.35),([60,0,0],1),
                         ([80,0,0],.5),([0,22.5,0],0),([0,20,0],.7/6),
                         ([81,0,0],0),([-81,0,0],0)]:
            self.assertAlmostEqual(single_beam_dose(p,E[0],U[0]),RATE*factor,14)
        self.assertEqual(single_beam_dose(ISO,E[0],U[0],active=False),0)
        self.assertEqual(single_beam_dose([0,0,0],E[0],U[0],active=False),0)

    def test_masks(self):
        for mask,factor in [([True,False],.7),([False,True],.6),
                            ([True,True],1.3),([False,False],0)]:
            self.assertAlmostEqual(point_dose([0,0,0],E,U,mask),RATE*factor,14)

    def test_all(self):
        _,s,u = beams()
        e = skin_entry(s,u)
        mask = rank_beams(s,u)[2]
        points = np.array([ISO,OAR_CENTER,[0,0,0],[-15,60,0]])
        actual = point_dose(points,e,u,mask,chunk=2)
        # Independent scalar oracle uses source-based cross products and no LUT.
        for p,value in zip(points,actual):
            terms = []
            for src,entry,v in zip(s[mask],e[mask],u[mask]):
                h = np.dot(p-src,v)-math.dist(src,entry)
                r = np.linalg.norm(np.cross(p-src,v))
                depth = 0 if h<0 else min(.5+h/40,max(0,1.1-h/200))
                terms.append(RATE*depth*max(0,min(1,1.5-r/15)))
            self.assertAlmostEqual(value,math.fsum(terms),12)
        grid = points.reshape(2,2,3)
        np.testing.assert_allclose(point_dose(grid,e,u,mask,3,chunk=1),3*actual.reshape(2,2))
        np.testing.assert_array_equal(point_dose(points,e,u,mask,0),np.zeros(4))

    def test_invalid(self):
        for mask,t in [([True],1),([1,0],1),([True,True],-1),([True,True],np.nan)]:
            self.assertRaises(ValueError,point_dose,ISO,E,U,mask,t)
