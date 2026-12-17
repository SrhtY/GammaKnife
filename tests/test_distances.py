# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
import unittest
import numpy as np
from beam_geometry import beams, skin_entry, ISO
from beam_distances import beam_coordinates, radial_distance, beam_depth


class DistanceTests(unittest.TestCase):
    def test_skin_and_upstream(self):
        entry = [80, 0, 0]
        for point, expected in [(entry,(0,0)), ([80,3,4],(5,0)),
                                ([90,3,4],(5,-10)), ([60,0,0],(0,20)),
                                ([60,3,4],(5,20))]:
            np.testing.assert_allclose(beam_coordinates(point,entry,[-1,0,0]),expected)

    def test_oblique(self):
        # 10 mm along (-3,0,-4)/5 plus a perpendicular (4,0,-3).
        p, e, v = [46,0,53], [48,0,64], [-3,0,-4]
        self.assertAlmostEqual(radial_distance(p,[120,0,160],v),5)
        self.assertAlmostEqual(beam_depth(p,e,v),10)
        np.testing.assert_allclose(beam_coordinates(p,e,[3,0,4]),[5,-10])

    def test_all_beams(self):
        _,s,u = beams()
        e = skin_entry(s,u)
        np.testing.assert_array_equal(beam_coordinates(e,e,u),np.zeros((2,len(e))))
        r,h = beam_coordinates(ISO,e,u)
        np.testing.assert_allclose(r,0,atol=1e-10)
        np.testing.assert_allclose(h,np.linalg.norm(ISO-e,axis=1),rtol=0,atol=1e-10)
        self.assertTrue(np.all(h>0))

    def test_many_points_and_beams(self):
        _,s,u = beams()
        e = skin_entry(s,u)
        p = np.array([ISO,[0,50,20],[0,0,0],[13,-11,6]])[:,None,:]
        r,h = beam_coordinates(p,e,u)
        self.assertEqual(r.shape,(4,201))
        np.testing.assert_allclose(r,np.linalg.norm(np.cross(p-s,u),axis=-1),atol=1e-10)
        np.testing.assert_allclose(r*r+h*h,np.sum((p-e)**2,axis=-1),rtol=1e-12)

    def test_invalid(self):
        for v in ([0,0,0],[1,0],[np.inf,0,0],[0,np.nan,0]):
            self.assertRaises(ValueError,beam_coordinates,ISO,ISO,v)
