# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
import unittest
import json
import numpy as np
from diameter import (FOLDER, NOMINAL, candidate, choose, components, cumulative,
                      geometry, screen, ISO, rdf_table, lookup)
from point_dose import point_dose
from adjustment import configuration


class DiameterTests(unittest.TestCase):
    def test_knots(self):
        for d in (2,24,30,32,140):
            np.testing.assert_allclose(lookup(rdf_table(diameter_mm=d),
                                              np.array([0,.25,.5,.75,1])*d),[1,1,.5,0,0])

    def test_ranked_sums(self):
        p=np.array([ISO,[0,50,20],[-35,63,-13],[-11,54,11],[-52,35,9]])
        for d in (24,30,32,34):
            _,e,u,mask,order=geometry(d)
            r,f=components(p,e,u)
            rates=cumulative(r,f,d,mask,order)
            for k in (0,10,len(order)):
                _,active,field=candidate(d,k)
                actual=point_dose(p,e,u,active,tables=field.tables)
                np.testing.assert_allclose(rates[:,k],actual,atol=1e-11,rtol=0)

    def test_reference(self):
        _,a,_=configuration(46)
        _,b,_=candidate(30,46)
        np.testing.assert_array_equal(a,b)
        self.assertEqual(geometry(32)[3].sum(),113)

    def test_priority(self):
        # Keep the nominal collimator whenever it passes, even if another width has a lower mean.
        rows=[dict(diameter=d,ptv_mean=m,oar_max=15.) for d,m in [(24,90.),(30,63.),(32,59.)]]
        self.assertEqual(NOMINAL,30)
        self.assertEqual(choose(rows)['diameter'],30)
        # Otherwise step away in 2 mm increments to the closest passing width.
        self.assertEqual(choose([r for r in rows if r['diameter']!=30])['diameter'],32)
        self.assertRaises(ValueError,choose,[])

    def test_neighbours(self):
        rows=screen([22,32,34])
        self.assertEqual({r['diameter'] for r in rows if r['passes']},{32})

    @unittest.skipUnless((FOLDER/'selected.json').exists(),'Run diameter stage')
    def test_final(self):
        plan=json.loads((FOLDER/'selected.json').read_text())
        d=plan['diameter_at_half_max_mm']
        ids,mask,field=candidate(d,plan['reopened'])
        _,e,u,_,_=geometry(d)
        self.assertEqual(ids[mask].tolist(),plan['active_ids'])
        self.assertEqual(ids[~mask].tolist(),plan['blocked_ids'])
        for key in ('ptv','oar','shell'):
            z=plan['metrics'][key]
            self.assertTrue(z['passes'])
            value=point_dose(z['point_mm'],e,u,mask,plan['minutes'],tables=field.tables)
            self.assertAlmostEqual(value,z['dose_Gy'],10)
