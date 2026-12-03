from unittest import TestCase

from scripts.vienna_prospective import paired_intersection


class TestProspective(TestCase):
    def test_intersect_window_ids_not_counts(self):
        x=dict(nominal=({}, {1,2,3}, {1,2,3}),
               minus_1_second=({}, {1,2,4}, {1,2,4}),
               plus_1_second=({}, {1,2,5}, {1,2,5}),
               logged_utc=({}, {1,2,3}, {2,3}))
        z=paired_intersection(x)
        self.assertEqual(z["strict_eligible_all_RTK_label_variants"],2)
        self.assertEqual(z["both_signs_all_RTK_label_variants"],2)
        self.assertEqual(z["both_signs_all_label_variants_and_logged_phone_clock"],1)
