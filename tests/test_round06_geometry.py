from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import numpy as np
from scripts.kuramae_geometry import read_route, walkable
from scripts.nantes_reference import read_pos, window_geometry
from pmsd.tampere import NS


class TestRound06(TestCase):
    def test_osm_explicit_connection_only_and_no_indoor_shortcut(self):
        raw = b"""<osm><node id="1041337244" lat="35" lon="139"><tag k="ref" v="A2"/><tag k="railway" v="subway_entrance"/></node>
        <node id="5754017600" lat="35" lon="139.002"><tag k="ref" v="A6"/><tag k="railway" v="subway_entrance"/></node>
        <node id="99" lat="35.001" lon="139.001"/>
        <way id="200"><nd ref="1041337244"/><nd ref="5754017600"/><tag k="highway" v="footway"/><tag k="tunnel" v="yes"/></way>
        <way id="201"><nd ref="1041337244"/><nd ref="99"/><nd ref="5754017600"/><tag k="highway" v="footway"/></way>
        </osm>"""
        d=read_route(raw)
        self.assertEqual(d["path_way_ids"],["201","201"])
        self.assertGreater(d["graph_path_length_m"],d["endpoint_chord_m"])
        self.assertFalse(walkable({"highway":"footway","level":"-1"}))
        bad=raw.replace(b'<nd ref="99"/><nd ref="5754017600"/>',b'<nd ref="99"/>')
        with self.assertRaisesRegex(ValueError,"No contiguous"):
            read_route(bad)

    def test_tow_monotonicity_and_short_chord_gate(self):
        with TemporaryDirectory() as root:
            p=Path(root)/"p.csv"
            p.write_text("Awinda_TOW,Awinda_lat,Awinda_lon,Awinda_alt\n1,47,1,50\n1,47,1,50\n")
            with self.assertRaisesRegex(ValueError,"non-monotonic"):
                read_pos(p)
        t=np.arange(90,dtype=np.int64)*NS
        self.assertEqual(window_geometry(t,np.zeros((90,2))),
                         {"attempted":2,"short_chord":2})
        p=np.column_stack((np.arange(90),np.zeros(90)))
        self.assertEqual(window_geometry(t,p),{"attempted":2,"geometry_pass":2})
