# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic), ChatGPT (OpenAI)
import unittest
from math import pi, sqrt, acos
import numpy as np
from scipy.integrate import quad
from beam_geometry import beams
from beam_safety import disk_area, overlap, rank_beams, SUPPORT_RADIUS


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
        self.assertEqual(active.sum(),122)
        self.assertTrue(np.all(v[active]==0))
        self.assertTrue(np.all(v[order]>0))
        self.assertTrue(np.all(np.diff(v[order])>=0))
        self.assertTrue(np.all(np.diff(d[order])<=1e-9))
        self.assertEqual(set(order),set(np.flatnonzero(~active)))
        self.assertEqual(ids[order[0]],'A27')
        self.assertEqual(ids[order[-1]],'E06')
        self.assertFalse(rank_beams(s,u,r=SUPPORT_RADIUS)[2].any())

    def test_invalid(self):
        self.assertRaises(ValueError,overlap,-1)

    def test_disk_area(self):
        # Disjoint disks
        self.assertEqual(disk_area(5, 5, 12), 0)

        # Complete containment
        self.assertAlmostEqual(disk_area(10, 5, 2), 25 * pi)

        # Equal disks separated by one radius
        expected = 50 * pi / 3 - 25 * sqrt(3) / 2
        self.assertAlmostEqual(disk_area(5, 5, 5), expected)

        # External tangency
        self.assertEqual(disk_area(5, 5, 10), 0)

        # Identical disks
        self.assertAlmostEqual(disk_area(5, 5, 0), 25 * pi)

    def test_synthetic_ranking(self):
        # Four parallel beams with known offsets from the OAR
        sources = np.array([
            [-100, 0, 0],
            [-100, 20, 0],
            [-100, 35, 0],
            [-100, 25, 0]
        ])

        directions = np.array([
            [1, 0, 0],
            [1, 0, 0],
            [1, 0, 0],
            [1, 0, 0]
        ])

        distances, volumes, active, order = rank_beams(
            sources, directions, center=(0, 0, 0), R=15, r=15
        )

        np.testing.assert_allclose(distances, [0, 20, 35, 25])
        np.testing.assert_array_equal(
            active, [False, False, True, False]
        )
        np.testing.assert_array_equal(order, [3, 1, 0])

        self.assertAlmostEqual(volumes[0], 4500 * pi)
        self.assertEqual(volumes[2], 0)
        self.assertTrue(volumes[0] > volumes[1] > volumes[3] > 0)