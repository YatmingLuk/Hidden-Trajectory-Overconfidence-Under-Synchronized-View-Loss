"""Read only explicitly connected mapped footways; no snapping or time estimates."""
import argparse
import hashlib
import heapq
import json
import math
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

URL = "https://api.openstreetmap.org/api/0.6/map?bbox=139.7898,35.7024,139.7931,35.7063"
ENTRANCES = {"A2": "1041337244", "A6": "5754017600"}


def tags(e):
    return {x.get("k"): x.get("v") for x in e.findall("tag")}


def walkable(t):
    return (
        t.get("highway") in {"footway", "pedestrian", "path"}
        and t.get("tunnel", "no") == "no"
        and t.get("covered", "no") == "no"
        and t.get("indoor", "no") == "no"
        and t.get("layer", "0") == "0"
        and t.get("level", "0") == "0"
        and t.get("location", "outdoor") != "underground"
        and t.get("access", "yes") in {"yes", "public", "permissive"}
        and t.get("foot", "yes") in {"yes", "designated", "permissive"}
        and t.get("oneway:foot", "no") == "no"
    )


def meters(a, b):
    x, y = map(math.radians, a)
    u, v = map(math.radians, b)
    h = math.sin((x-u)/2)**2 + math.cos(x)*math.cos(u)*math.sin((y-v)/2)**2
    return 2*6371008.8*math.asin(min(1,math.sqrt(h)))


def read_route(raw, entrances=None, source=URL):
    if entrances is None:
        entrances = ENTRANCES
    if len(entrances) != 2 or len(set(entrances.values())) != 2:
        raise ValueError("Two distinct route endpoints required")
    root = ET.fromstring(raw)
    allowed = {"ref", "name", "railway", "footway", "highway", "crossing", "crossing:signals"}
    def picked(e):
        return {k: v for k, v in tags(e).items() if k in allowed}
    nodes = {n.get("id"):n for n in root.findall("node")}
    loc = {k:(float(n.get("lat")), float(n.get("lon"))) for k,n in nodes.items()}
    ways = {w.get("id"):w for w in root.findall("way")}
    graph = {}
    for wid, w in ways.items():
        if not walkable(tags(w)):
            continue
        ns = [n.get("ref") for n in w.findall("nd")]
        for a,b in zip(ns,ns[1:]):
            if a in loc and b in loc:
                cost = meters(loc[a],loc[b])
                graph.setdefault(a,[]).append((b,wid,cost))
                graph.setdefault(b,[]).append((a,wid,cost))
    for label, nid in entrances.items():
        if tags(nodes[nid]).get("ref") != label or tags(nodes[nid]).get("railway")!="subway_entrance":
            raise ValueError("Entrance label mismatch, or not mapped as subway entrance")
    start, end = entrances.values()
    queue = [(0.0,start,())]
    seen = set()
    while queue:
        dist, n, route = heapq.heappop(queue)
        if n in seen:
            continue
        seen.add(n)
        if n == end:
            break
        for nxt,wid,d in graph.get(n,[]):
            if nxt not in seen:
                heapq.heappush(queue,(dist+d,nxt,route+((wid,nxt),)))
    else:
        raise ValueError("No contiguous eligible path; do not snap or invent links")
    def meta(e):
        return {k:e.get(k) for k in ("id","version","timestamp")} | {"tags":picked(e)}
    ids = [start] + [n for _,n in route]
    return dict(
        scope="Public street link only; not paid areas, timing, rider tracks or exhaustive route set",
        source=source, license="ODbL-1.0", attribution="© OpenStreetMap contributors",
        snapshot_sha256=hashlib.sha256(raw).hexdigest(),
        endpoint_chord_m=meters(loc[start],loc[end]), graph_path_length_m=dist,
        entrances=[meta(nodes[n]) for n in (start,end)],
        path_nodes=[meta(nodes[n]) | {"lat_deg":loc[n][0],"lon_deg":loc[n][1]} for n in ids],
        ways=[meta(ways[w]) for w in dict.fromkeys(w for w,_ in route)],
        path_way_ids=[w for w,_ in route],
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    p.add_argument("--download",action="store_true")
    a=p.parse_args()
    if a.download:
        with urllib.request.urlopen(URL,timeout=25) as f:
            raw=f.read(3*1024**2+1)
        if len(raw)>3*1024**2:
            raise ValueError("OSM size cap")
        a.raw.write_bytes(raw)
    result=read_route(a.raw.read_bytes())
    a.out.write_text(json.dumps(result,indent=2,ensure_ascii=False)+"\n")

if __name__=="__main__":
    main()
