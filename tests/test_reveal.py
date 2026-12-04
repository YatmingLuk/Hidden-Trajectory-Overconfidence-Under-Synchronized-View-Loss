from dataclasses import replace
import unittest

from pmsd.design import Grid,block
from pmsd.reveal import ReferenceRecord as R,make_reveal


class Reveal(unittest.TestCase):
    def test_nearest_flanks_tie_and_no_hidden_leakage(self):
        g=Grid(0,24000,1000)
        w=block(g,10)
        a={j:[(float(j),)] for j in g.domain}
        b={j:[(float(j),)] for j in g.domain}
        refs=[R(10090,1,(99.,),True),R(11100,2,(7.,),True),R(11100,3,(17.,),True),
              R(12001,4,(999.,),True),R(13020,5,(20.,),False),R(14010,6,(8.,),True),
              R(14125,7,(18.,),True),R(15050,8,(19.,),True)]
        x,y,c=make_reveal(g,a,b,w,12000,refs,1,1)
        self.assertEqual(c,(11,14))
        self.assertEqual(y[g.domain.index(11)][0],7)
        self.assertEqual(y[g.domain.index(14)][0],8)
        self.assertEqual({j for j,xx,yy in zip(g.domain,x,y) if xx!=yy},{11,14})
        aa={j:[(-9.e9,)] if j in w else a[j] for j in g.domain}
        bb={j:[(9.e9,)] if j in w else b[j] for j in g.domain}
        refs[3]=replace(refs[3],value=(-2.e9,))
        self.assertEqual(make_reveal(g,aa,bb,w,12000,refs,1,1),(x,y,c))

    def test_missing_flank_is_not_imputed(self):
        g=Grid(0,24000,1000)
        w=block(g,10)
        a={j:[] for j in g.domain}
        self.assertEqual(make_reveal(g,a,a,w,12000,[R(11600,0,(9.,),True)],1,1)[1:],(None,()))
