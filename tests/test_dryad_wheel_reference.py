import unittest
from io import BytesIO
from zipfile import ZipFile

import numpy as np

from scripts.dryad_wheel_reference import bracket, duplicate_summary, near_copy, visit_windows, wheel


class TestWheel(unittest.TestCase):
    def test_rebased_copy_and_unmatched(self):
        t = np.arange(30)**2 * 3.0
        d = np.arange(30)
        x = np.column_stack((t, d))
        y = x[2:] + [550, 4]
        assert near_copy(x, y)
        assert not near_copy(x, y[:-2])
        assert not near_copy(x, x + np.column_stack((np.arange(30)**2, d*0)))
        counts, keys = duplicate_summary({("1","1"):x,("2","1"):x,("3","1"):y})
        assert counts == dict(exact_pairs=1,near_only_pairs=2,cross_person_pairs=3,
                              multi_trace_components=1,grouped_traces=3,component_sizes=[3])
        assert len(keys) == 3


    def test_bracket_does_not_interpolate(self):
        v = np.array([[0,4],[2000,5],[5000,6]], float)
        assert bracket(v, 1000, 0) == (4,5)
        assert bracket(v, 1000, 1000) == (4,4)
        assert bracket(v, 1000, -1000) == (5,5)
        assert bracket(v, 3000, 0) is None
        assert bracket(v, -1, 0) is None


    def test_clocks_and_budget(self):
        g = np.arange(-1000, 26000, 1000)
        a = np.arange(-200, 26000, 10)
        rt = np.arange(-3000, 28000, 1000)+123
        v = np.column_stack((rt, np.arange(len(rt))))
        (signs, tr), = list(visit_windows((0,24000,g,a),v))
        assert signs == (-1,1)
        assert all(all(x is not None for x in row) for row in tr)
        g = g[g != 12000]
        (signs, _), = list(visit_windows((0,24000,g,a),v))
        assert signs == ()


    def test_bad_wheel_export_rejected(self):
        with ZipFile(BytesIO(), "w") as z:
            z.writestr("reset", "ms,distance\n10,0\n20,1\n30,0\n")
            z.writestr("repeat", "ms,distance\n10,0\n20,0\n30,1\n")
            z.writestr("good", "ms,distance\n10,0\n20,1\n30,2\n")
            assert wheel(z,"reset")[0] == "distance_not_strict"
            assert wheel(z,"repeat")[0] == "distance_not_strict"
            assert wheel(z,"good")[0] == "strict_meter_trace"
            assert wheel(z,"missing")[0] == "missing_or_schema"
