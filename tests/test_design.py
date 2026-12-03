import itertools as it
import random
import unittest
from pmsd.design import *

class TestPMSD(unittest.TestCase):
    def setUp(self):
        self.g=Grid(0,120,10)
        self.w=block(self.g,4)
        self.a={j: [(float(j),1.)] for j in self.g.domain}
        self.b={j: [(float(j),2.)] for j in self.g.domain}
    def test_grid_integer_boundary(self):
        self.assertEqual(self.g.domain,tuple(range(1,11)))
        self.assertEqual(Grid(10,111,10).q,5)
        self.assertEqual(self.g.index(10),1)
        self.assertNotIn(0, self.g.domain)
    def test_exact_signed_offsets(self):
        self.assertEqual(self.w,(4,5,6,7))
        self.assertEqual(set(offsets(self.g,self.w,self.b)),{-1,1,2})
        for k,(b,u) in offsets(self.g,self.w,self.b).items():
            self.assertIn(self.g.q,b)
            self.assertEqual(budget(self.b,b),budget(self.b,self.w))
            self.assertEqual(u,abs(k))
        self.b[4].append((40.,0.))
        self.assertEqual(set(offsets(self.g,self.w,self.b)),{-1})
    def test_sparse_exhaustive(self):
        g=Grid(0,70,10); w=block(g,2)
        a={j:[(0.,0.)]*(1+j%2) for j in g.domain}
        b={j:[(0.,0.)]*(1+(j//2)%2) for j in g.domain}
        ds=[j for j in g.domain if j!=g.q]
        brute=set()
        for decisions in it.product('-AB',repeat=len(ds)):
            ma=tuple(sorted([g.q]+[j for j,c in zip(ds,decisions) if c=='A']))
            mb=tuple(sorted([g.q]+[j for j,c in zip(ds,decisions) if c=='B']))
            if budget(a,ma)==budget(a,w) and budget(b,mb)==budget(b,w): brute.add((ma,mb))
        total,_=sparse(g,w,a,b,random.Random(1))
        self.assertGreater(total,0)
        self.assertEqual(total,len(brute))
        self.assertEqual({sparse(g,w,a,b,random.Random(1),rank=k)[1] for k in range(total)},brute)
    def test_leakage_mutation_all_arms(self):
        _,m=sparse(self.g,self.w,self.a,self.b,random.Random(7))
        for wa,wb in [(self.w,self.w),*[ (self.w,b) for b,_ in offsets(self.g,self.w,self.b).values()],m]:
            original=payload(self.g,self.a,self.b,wa,wb)
            a={j:[(9000.,-5000.)] if j in wa else x for j,x in self.a.items()}
            b={j:[(-8000.,4000.)] if j in wb else x for j,x in self.b.items()}
            self.assertEqual(payload(self.g,a,b,wa,wb),original)
            self.assertEqual(original[self.g.domain.index(self.g.q)][4:6],(0,0))
            a[1]=[(9000.,0.)]  # both feasible continuous masks leave this visible
            if 1 not in wa: self.assertNotEqual(payload(self.g,a,b,wa,wb),original)
    def test_scoring_and_reference(self):
        self.assertEqual(paired_score((0,1,2),2),(1.,2.,1.,2.))
        self.assertEqual(ref_coverage_delta((0,1,2),(0,1,2),-1,3),(0,0))
        self.assertEqual(ref_coverage_delta((0,1,2),(2,3,4),1,3),(-1,1))
        self.assertEqual(ref_coverage_delta((0,1,2),(2,3,4),2,2),(0,0))
        self.assertEqual(trip_weighted([[(1,0)]*6,[(-1,0)]]),(0.,0.))
    def test_split_rejects_overlap_and_unknown(self):
        check_split({'train':[('p0','d0','t0')],'test':[('p1','d1','t1')]})
        for row in [('p0','d1','t1'),('p1','d0','t1'),('p1','d1','t0'),(None,'d1','t1')]:
            with self.assertRaises(ValueError):check_split({'train':[('p0','d0','t0')],'test':[row]})

if __name__=='__main__': unittest.main()
