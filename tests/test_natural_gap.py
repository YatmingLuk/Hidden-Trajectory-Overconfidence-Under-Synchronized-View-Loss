from dataclasses import replace
from fractions import Fraction
import unittest

from pmsd.natural_gap import Anchor, Clock, aggregate, classify, prove
from scripts.natural_gap_replay import LIMITS, replay, stream


class NaturalGaps(unittest.TestCase):
    def test_fixture_summary_and_censoring(self):
        result=replay()
        cases=result["outcomes"]
        self.assertEqual(cases["active_silent_both_aligned"]["runs"],{"aligned":1})
        self.assertEqual(cases["one_endpoint_censored_despite_near_street_edge"]["status"],"boundary_censored")
        self.assertEqual(cases["disjoint_non_aligned_runs"]["runs"],{"unaligned":2})
        self.assertEqual(cases["empty_only_touches_street_boundary"]["status"],"no_overlap")
        self.assertEqual((result["census"]["assessable"],result["census"]["attempted"]),(7,23))
        self.assertEqual(result["census"]["distinct_overlapping_runs"],6)

    def test_negative_cases_have_no_silence_implied(self):
        for name,c in replay()["outcomes"].items():
            if any(k in name for k in ("unknown","unassessable","interruption","truncated")):
                self.assertEqual(c["status"],"unassessable",name)
                self.assertFalse(c["runs"],name)
        self.assertIsNone(aggregate([])["aligned_fraction_of_assessable"])
        self.assertIsNone(replay()["zero_assessable"]["overlap_fraction_of_assessable"])

    def test_fraction_interpolation_trim_and_no_extrapolation(self):
        c=Clock((Anchor(0,100,5),Anchor(10000,10101,5)),replace(LIMITS,max_anchor_gap_ms=10000))
        self.assertEqual(c.map(1),Fraction(1010001,10000))
        self.assertIsNone(c.map(-1))
        self.assertIsNone(c.map(10001))
        s,a=stream("A",offset=4000,start=4000,stop=8000)
        self.assertEqual(prove("A",(s,),a,(),LIMITS).healthy,((4010,7990),))
        jump=Clock((Anchor(0,100,5),Anchor(1000,60,5)),LIMITS)
        self.assertIsNone(jump.map(0))

    def test_no_token_reuse_and_bad_span(self):
        s,a=stream("A")
        p=prove("A",(s,),iter(a+(a[30],)),(),LIMITS)
        self.assertIn("receipt_missing_mismatched_or_reused",p.diagnostic)
        self.assertFalse(any(x<=6000<=y for x,y in p.healthy))
        q=prove("A",(s,),a,(),LIMITS)
        with self.assertRaises(ValueError):
            classify(4000,8000,events_qualified=True,proofs=(q,q),observations=([],[]),
                     original_logs_complete=(True,True),limits=LIMITS)
