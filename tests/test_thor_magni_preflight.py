import unittest

from scripts.thor_magni_preflight import clock_map, cloud, header_and_frames, take


class ThorMagni(unittest.TestCase):
    def test_group_keys_and_exact_clock_map(self):
        self.assertEqual(take("199999_SC3B_1.csv"),take("THOR-Magni_199999_SC3B_R1.csv"))
        s=b"pcd_epoch_time,qtm_frame\n900.000,5\n900.500,55\n"
        d=clock_map(s,["900.pcd","900.500.pcd"],{5,55})
        self.assertEqual(d["exact_pcd_name_matches"],2)
        self.assertEqual(d["rows_with_scenario_frame"],2)
        self.assertEqual(d["max_elapsed_difference_at_declared_100hz_seconds"],0)
        d=clock_map(s,["900.pcd","900.505.pcd"],{5})
        self.assertEqual(d["exact_pcd_name_matches"],1)
        self.assertEqual(d["rows_with_scenario_frame"],1)
        with self.assertRaises(ValueError):
            clock_map(s+b"900.400,45\n",[],set())

    def test_schema_and_packet_size(self):
        s=b"N_FRAMES_QTM,2\nFrame,Time,X Accelerometer,Y Centroid\n1,0.0,,\n2,0.01,,\n"
        f,d=header_and_frames(s)
        self.assertEqual((f,d["accelerometer_columns_in_merged_table"]),({1,2},1))
        raw=b"FIELDS x y z\nWIDTH 2\nHEIGHT 1\nPOINTS 2\nDATA ascii\n0 0 1\n0 0 2\n"
        self.assertEqual(cloud(raw)["declared_and_counted_points"],2)
        with self.assertRaises(ValueError):
            cloud(raw.replace(b"0 0 1\n",b""))
