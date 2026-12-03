from pathlib import Path
from unittest import TestCase
from unittest.mock import patch

from scripts import tampere_cohort as cohort


class TestTampereCohort(TestCase):
    def test_devices_sharing_reference_are_not_extra_walks_or_dates(self):
        def fake_run(log, refs):
            day = log.stem.split("_")[-1][:8]
            self.assertTrue(refs)
            self.assertTrue(all(day in r.name.replace("-", "") for r in refs))
            if "PixelWatch" in log.name:
                raise ValueError("insufficient read")
            return {"accepted_reference": refs[0].name,
                    "window_counts": {"valid_shift": 1}}

        with patch.object(cohort, "run", fake_run):
            evidence = cohort.audit(Path("/nonexistent-fixture"))
        self.assertEqual(len(evidence["streams"]), 15)
        self.assertEqual(len(evidence["walks"]), 4)
        self.assertEqual(sum(len(g["streams"]) for g in evidence["walks"]), 12)
        self.assertFalse(evidence["date_split_possible"])
        self.assertFalse(evidence["participant_split_verified"])
        self.assertEqual(sum(v["status"] == "failed" for v in evidence["streams"].values()), 3)
