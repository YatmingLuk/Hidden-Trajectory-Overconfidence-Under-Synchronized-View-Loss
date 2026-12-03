from unittest import TestCase
from scripts.round08_routes import inspect

class TestRouteGate(TestCase):
    def test_disconnected_entrance_is_not_snapped_to_permitted_way(self):
        raw=b"""<osm>
        <node id="1" lat="31" lon="121"><tag k="railway" v="subway_entrance"/><tag k="ref" v="14"/></node>
        <node id="2" lat="31" lon="121.001"><tag k="railway" v="subway_entrance"/><tag k="ref" v="4"/></node>
        <node id="3" lat="31.0000001" lon="121"/>
        <way id="1"><nd ref="3"/><nd ref="2"/><tag k="highway" v="footway"/></way>
        </osm>"""
        report=inspect(raw,"fixture",{"14":"1","4":"2"})
        self.assertEqual(report["status"],"excluded")
        self.assertEqual(report["endpoints"]["14"]["permitted_ways"],0)
        self.assertIn("No contiguous",report["error"])
        self.assertNotIn("map",report)
