# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
import unittest
from pathlib import Path
import numpy as np
from beam_geometry import beams, skin_entry, AXES, ISO, DISTANCE

MATERIAL = Path(__file__).resolve().parents[1]/'material'


class GeometryTests(unittest.TestCase):
    def test_directions(self):
        # Artificial ring at longitudes 180, 270, 0, 90 places sources on -X, -Y, +X, +Y.
        ids,s,u = beams((0,0,0),[('T',0,180,90,())],200)
        self.assertEqual(ids.tolist(),['T01','T02','T03','T04'])
        np.testing.assert_allclose(u,[[1,0,0],[0,1,0],[-1,0,0],[0,-1,0]],atol=1e-14)
        np.testing.assert_allclose(s,-200*u)

    def test_course_table(self):
        # IDs, angles and unit directions from the course's 201-beam direction table.
        rows = [l.split(',') for l in (MATERIAL/'beam_directions.csv').read_text().splitlines()
                if not l.startswith('#')][1:]
        ids,_,u = beams()
        self.assertEqual(ids.tolist(),[r[0] for r in rows])
        ref = np.array([r[3:] for r in rows],float)
        np.testing.assert_allclose(u,ref[:,3:],atol=1e-12)
        lon = np.degrees(np.arctan2(-u[:,1],-u[:,0]))
        # Compare longitudes modulo 360 degrees (E08 sits at 0).
        np.testing.assert_allclose((lon-ref[:,0]+180)%360-180,0,atol=1e-9)
        np.testing.assert_allclose(np.degrees(np.arccos(-u[:,2])),ref[:,2],atol=1e-9)

    def test_layout(self):
        ids,s,u = beams()
        self.assertEqual(len(set(ids)),201)
        self.assertEqual([sum(k[0]==r for k in ids) for r in 'ABCDE'],[44,44,39,39,35])
        self.assertEqual(len(np.unique(u.round(10),axis=0)),201)
        np.testing.assert_allclose(np.linalg.norm(u,axis=1),1,atol=1e-14,rtol=0)
        np.testing.assert_allclose(s+DISTANCE*u-ISO,0,atol=1e-12)
        np.testing.assert_allclose(u[ids=='E08'][0],[-0.8090169944,0,-0.5877852523],atol=1e-9)
        np.testing.assert_allclose(u[ids=='E17'][0],[0,-0.8090169944,-0.5877852523],atol=1e-9)
        p = skin_entry(s,u)
        np.testing.assert_allclose(np.sum((p/AXES)**2,axis=1),1,atol=1e-12,rtol=0)
        self.assertTrue(np.all(np.sum(p/np.square(AXES)*u,axis=1)<0))
        self.assertTrue(np.all(np.sum((ISO-p)*u,axis=1)>0))

    def test_entries(self):
        for s,u,p in [([200,0,0],[-1,0,0],[80,0,0]),([0,-200,0],[0,1,0],[0,-100,0]),
                      ([0,0,200],[0,0,-1],[0,0,80]),([120,0,160],[-3,0,-4],[48,0,64]),
                      ([200,100,0],[-1,0,0],[0,100,0])]:
            np.testing.assert_allclose(skin_entry(s,u),p,atol=1e-10)

    def test_invalid(self):
        for s,u in [([200,101,0],[-1,0,0]),([200,0,0],[1,0,0]),
                    ([200,0,0],[0,0,0]),([0,0,0],[1,0,0])]:
            self.assertRaises(ValueError,skin_entry,s,u)
