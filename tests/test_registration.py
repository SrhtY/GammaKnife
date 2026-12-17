# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
import unittest
import numpy as np
from registration import register, predict, transform, MRI


class RegistrationTests(unittest.TestCase):
    def test_identity(self):
        np.testing.assert_allclose(register(predict(np.eye(4))),np.eye(4),atol=1e-10)

    def test_known_pose(self):
        T = np.eye(4)
        T[:3,:3] = [[0,-1,0],[1,0,0],[0,0,1]]
        T[:3,3] = [3,4,5]
        np.testing.assert_allclose(register(predict(T)),T,atol=1e-10)
        np.testing.assert_allclose(transform(T,[1,0,0]),[3,5,5])
        np.testing.assert_allclose(transform(T,[1,0,0],True),[0,1,0])

    def test_exam(self):
        T = register(MRI)
        self.assertAlmostEqual(np.linalg.det(T[:3,:3]),1)
        self.assertLess(np.linalg.norm(T[:3,3]),0.01)
        self.assertAlmostEqual(np.degrees(np.arctan2(T[2,1],T[2,2])),10,delta=.005)
        self.assertLess(np.linalg.norm(predict(T)-MRI,axis=-1).max(),.01)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            register(np.zeros_like(MRI))
