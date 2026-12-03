"""Apply the unchanged walkability rule to a prioritized pair of OSM extracts."""
import argparse
import hashlib
import json
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

from scripts.kuramae_geometry import read_route, tags, walkable

ROOT="https://api.openstreetmap.org/api/0.6/map?bbox="
CASES = {
    "west_nanjing_road": (
        ROOT+"121.4528,31.2285,121.4592,31.2320", {"14": "3923199265", "4": "3080447434"},
    ),
    "hongo_sanchome": (
        ROOT+"139.7575,35.7052,139.7624,35.7085", {"2": "1817716824", "3": "4414246612"},
    ),
}

def inspect(raw, source, endpoints):
    root=ET.fromstring(raw)
    ways=root.findall("way")
    nodes={n.get("id"):n for n in root.findall("node")}
    out=dict(source=source, snapshot_sha256=hashlib.sha256(raw).hexdigest(),
             credit="© OpenStreetMap contributors", license="ODbL-1.0", endpoints={})
    for label,nid in endpoints.items():
        node=nodes.get(nid)
        if node is None:
            raise ValueError(f"Expected endpoint {label} missing")
        if tags(node).get("railway")!="subway_entrance" or tags(node).get("ref")!=label:
            raise ValueError(f"Expected endpoint {label} had different label")
        incidence=[w for w in ways if any(j.get("ref")==nid for j in w.findall("nd"))]
        out["endpoints"][label]=dict(node_id=nid,version=node.get("version"),
            incident_ways=len(incidence), permitted_ways=sum(walkable(tags(w)) for w in incidence))
    try:
        out["map"]=read_route(raw,endpoints,source)
    except ValueError as e:
        out["status"]="excluded"
        out["error"]=str(e)
    else:
        out["status"]="connected"
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path,required=True)
    p.add_argument("--summary",type=Path,required=True)
    p.add_argument("--map",type=Path,required=True)
    p.add_argument("--download",action="store_true")
    a=p.parse_args()
    result={}
    selected=None
    for key,(url,ids) in CASES.items():
        filename=a.raw/f"{key}.xml"
        if a.download:
            a.raw.mkdir(parents=True,exist_ok=True)
            with urllib.request.urlopen(url,timeout=25) as r:
                raw=r.read(4*1024**2+1)
            if len(raw)>4*1024**2:
                raise ValueError("OSM size cap")
            filename.write_bytes(raw)
        report=inspect(filename.read_bytes(),url,ids)
        if "map" in report:
            # Honor Shanghai-first selection; never replace the first qualifying route.
            chosen=report.pop("map")
            if not any(x["status"]=="connected" for x in result.values()):
                chosen["audit_date"]="2026-12-03"
                chosen["route_case"]=key
                selected=chosen
        result[key]=report
    a.summary.write_text(json.dumps(result,ensure_ascii=False,indent=2)+"\n")
    if selected is None:
        raise SystemExit("No qualified route; existing map output, if any, was not touched.")
    a.map.write_text(json.dumps(selected,ensure_ascii=False,indent=2)+"\n")

if __name__=="__main__":
    main()
