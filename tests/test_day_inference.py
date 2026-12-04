import unittest
from dataclasses import replace

from pmsd.day_inference import Trip, infer


class DayInference(unittest.TestCase):
    def setUp(self):
        self.rows=[]
        for i in range(10):
            offsets=((1,(-1,0,1)),(2,(2,3,4)),(3,(2,3,4))) if i==0 else ((1,(-2,0,2)),)
            self.rows.append(Trip(str(i),str(i),f"d{i}",0,(-1,0,1),offsets))

    def run_it(self, rows, family=None, **changes):
        if family is None:
            family={"a":"s","b":"s","empty":"s","thin":"s"}
        kw=dict(site_days={"s":[f"d{i}" for i in range(10)]},family=family,
                cells=rows,eligible_for_inference={c:True for c in family},
                min_days=2,min_tail_draws=5,seed=12,replicates=20000)
        kw.update(changes)
        return infer(**kw)

    def test_equal_trip_fixed_family_and_shared_draws(self):
        out=self.run_it(dict(a=self.rows,b=list(reversed(self.rows)),thin=self.rows[:2]))
        a,b,empty,thin=(out["reports"][k] for k in ("a","b","empty","thin"))
        self.assertEqual(out["family_intervals"],48)
        self.assertAlmostEqual(a["estimates"]["c_offset"],(9+1/3)/10)
        self.assertIsNotNone(a["bounds"])
        self.assertEqual(a,b)
        self.assertIsNone(empty["estimates"])
        self.assertIn("empty_resample",thin["unavailable_reasons"])
        self.assertIsNotNone(thin["estimates"])
        self.assertIsNone(thin["bounds"])

    def test_descriptive_weights_trips_not_days(self):
        extra=Trip("extra","extra","d0",0,(-1,0,1),((1,(2,3,4)),))
        a=self.run_it(dict(a=self.rows+[extra]))["reports"]["a"]
        self.assertEqual(a["supported_days"],10)
        self.assertEqual(a["trips"],11)
        self.assertAlmostEqual(a["estimates"]["c_offset"],(9+1/3)/11)

    def test_upstream_and_participant_independence(self):
        a=self.run_it(dict(a=self.rows),eligible_for_inference={})["reports"]["a"]
        self.assertIn("upstream_validity_unavailable",a["unavailable_reasons"])
        b=replace(self.rows[-1],person=self.rows[0].person)
        with self.assertRaises(ValueError):
            self.run_it(dict(a=self.rows[:-1]+[b]))

    def test_multi_sign_and_too_few_tail_draws(self):
        bad=replace(self.rows[0],offsets=((1,(0,0,0)),(-1,(0,0,0))))
        with self.assertRaises(ValueError):
            self.run_it(dict(a=[bad]+self.rows[1:]))
        a=self.run_it(dict(a=self.rows),min_tail_draws=20)["reports"]["a"]
        self.assertIn("insufficient_family_tail_resolution",a["unavailable_reasons"])
