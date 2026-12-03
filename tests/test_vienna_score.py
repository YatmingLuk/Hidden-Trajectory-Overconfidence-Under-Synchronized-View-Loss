import unittest

import numpy as np

from pmsd.design import Grid, block, paired_score
from pmsd.tampere import NS
from scripts.vienna_score import Z, common_enu, ecef, nearest, predict, target


class ViennaScore(unittest.TestCase):
    def setUp(self):
        self.g=Grid(0,24*NS,NS)
        self.w=block(self.g,10)
        self.a={j:np.asarray([0.8*j,1.1*j]) for j in self.g.domain}
        self.b={j:np.asarray([[0,0,9.8],[0,0,9.8+j/12]]) for j in self.g.domain}
        self.shift=tuple(j+1 for j in self.w)

    def call(self,a,b,w,both=True):
        return predict(self.g,24.,a,b,self.w,w,both)

    def test_no_view_is_closed_form_endpoint_bridge(self):
        empty={j:[] for j in self.g.domain}
        res=self.call(empty,empty,self.w)
        half=Z*.45*np.sqrt(12*12/24)
        np.testing.assert_allclose(res,(12-half,12,12+half),rtol=0,atol=1e-12)

    def test_controls_and_raw_mask_counterfactual(self):
        np.testing.assert_array_equal(self.call(self.a,self.b,self.w,False),
                                      self.call(self.a,self.b,self.shift,False))
        for mb in (self.w,self.shift):
            a={j:(v+1000 if j in self.w else v) for j,v in self.a.items()}
            b={j:(v*1000 if j in mb else v) for j,v in self.b.items()}
            np.testing.assert_array_equal(self.call(self.a,self.b,mb),self.call(a,b,mb))
        self.assertNotEqual(self.call(self.a,self.b,self.w),self.call(self.a,self.b,self.shift))

    def test_frame_endpoints_and_reference(self):
        p=np.array([[0.,0.,0.],[0.,1e-5,0.]])
        r=ecef(p)
        np.testing.assert_allclose(r[0],[6378137,0,0])
        a,b=common_enu(p,r)
        np.testing.assert_allclose(a,b)
        self.assertGreater(a[1,0],1.)
        ts=np.array([0,NS,2*NS])
        self.assertEqual(nearest(ts,NS//2),0)
        self.assertIsNone(nearest(ts,3*NS))
        mid=target(ts,np.array([[0.,0.],[2.,0.],[4.,0.]]),NS//2,np.zeros(2),np.array([1.,0.]))
        self.assertEqual(mid,1)
        first=self.call(self.a,self.b,self.w)
        self.assertNotEqual(paired_score(first,mid),paired_score(first,mid+2))
        self.assertEqual(first,self.call(self.a,self.b,self.w))
