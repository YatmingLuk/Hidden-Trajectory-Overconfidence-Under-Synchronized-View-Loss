import unittest

import numpy as np

from scripts.shl_preview_screen import metrics


class SHLScreen(unittest.TestCase):
    def test_shared_blackout_does_not_count_as_discordant(self):
        out=metrics([(45_000,46_000),(50_000,51_000)],np.array([0,90_000]))
        z=out["counts"]
        self.assertEqual(z["distinct_empty_event_gaps"],1)
        self.assertEqual(z["matched_bracketed"],2)
        self.assertEqual(z["event_and_control_in_same_empty_gap"],2)
        self.assertEqual(z["empty_event_only"],0)
