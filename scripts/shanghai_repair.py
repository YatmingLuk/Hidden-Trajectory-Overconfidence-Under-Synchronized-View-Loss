"""Explicit OSM corridor-derived sensitivity geometries; never an OSM edit."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path
import urllib.request
import xml.etree.ElementTree as ET

import numpy as np

from pmsd.map_pilot import arc
from pmsd.tampere import xy
from scripts.kuramae_geometry import tags
from scripts.round08_routes import CASES

URL, ENTRANCES = CASES["west_nanjing_road"]
CORRIDOR = ["240666069", "413789558"]
MAOMING = ["1490094602","4690264553","12947774525","602243501"]
WUJIANG = ["602243501","602243498","602243214","4150438059"]

def projection(p, line):
    s=arc(line)
    parts=np.diff(line,axis=0)
    w=np.clip(np.einsum("ij,ij->i",p-line[:-1],parts)/(np.diff(s)**2),0,1)
    off=line[:-1]+w[:,None]*parts
    i=int(np.argmin(np.linalg.norm(off-p,axis=1)))
    return float(s[i]+w[i]*(s[i+1]-s[i]))


def laterally_shift(line, shift):
    # Approximation to a sidewalk parallel to the cartographic centerline,
    # not a measured lane width or side assignment.
    unit=np.diff(line,axis=0)/np.diff(arc(line))[:,None]
    n=np.column_stack((-unit[:,1],unit[:,0]))
    normal=np.vstack((n[0], (n[:-1]+n[1:])/2, n[-1]))
    return line+shift*normal


def trim(line, a, b):
    s=arc(line)
    if not 0<=a<b<=s[-1]:
        raise ValueError("bad corridor coordinates")
    at=lambda x: np.array([np.interp(x,s,line[:,i]) for i in range(2)])
    return np.vstack((at(a),line[(s>a)&(s<b)],at(b)))


def make_geometry(raw):
    root=ET.fromstring(raw)
    nodes={n.get("id"):n for n in root.findall("node")}
    ways={w.get("id"):w for w in root.findall("way")}
    ids=list(ENTRANCES.values())
    for label,n in ENTRANCES.items():
        t=tags(nodes[n])
        if t.get("railway")!="subway_entrance" or t.get("ref")!=label:
            raise ValueError("entrance identity changed")
    for wid, ordered, name in zip(CORRIDOR,(MAOMING,WUJIANG),("茂名北路","吴江路")):
        w=ways[wid]
        if tags(w).get("name") != name:
            raise ValueError("corridor identity changed")
        seq=[n.get("ref") for n in w.findall("nd")]
        if not any(ordered==z[i:i+len(ordered)] for z in (seq,seq[::-1]) for i in range(len(z))):
            raise ValueError("corridor road topology changed")
    keys=ids+MAOMING+WUJIANG[1:]
    ll=np.array([[float(nodes[n].get(k)) for k in ("lat","lon")] for n in keys])
    X=xy(ll,ll[0])
    start,end=X[:2]; road=X[2:]; s=arc(road)
    u=projection(start,road[:4])
    v=float(s[3]+projection(end,road[3:]))
    if v-u<65 or u<8 or v+8>s[-1]:
        raise ValueError("corridor projection out of registered sensitivity domain")
    variants={}
    for d,l in itertools.product((0,-8,8),(0,-3,3)):
        mid=laterally_shift(trim(road,u+d,v-d),l)
        path=np.vstack((start,mid,end))
        key=f"attachment_{d:+d}_lateral_{l:+d}"
        variants[key]=dict(
            path_xy_m=path.tolist(), arc_m=float(arc(path)[-1]),
            entrance_links_m=[float(np.linalg.norm(path[1]-start)),float(np.linalg.norm(end-path[-2]))],
            attachment_adjustment_m=d,lateral_perturbation_m=l)
    return dict(
        license="ODbL-1.0", attribution="© OpenStreetMap contributors", source=URL,
        scope="Corridor-derived simulation assumptions; topology and sidewalk geometry not verified",
        snapshot_sha256=hashlib.sha256(raw).hexdigest(),
        origin_lat_lon=ll[0].tolist(),
        entry_id_versions=[(x,nodes[x].get("version")) for x in ids],
        street_way_versions=[(x,ways[x].get("version")) for x in CORRIDOR], street_node_ids=keys[2:],
        chord_m=float(np.linalg.norm(end-start)), variants=variants)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--download",action="store_true")
    a=p.parse_args()
    if a.download:
        with urllib.request.urlopen(URL,timeout=25) as r:
            data=r.read(4*1024**2+1)
        if len(data)>4*1024**2:
            raise ValueError("OSM size cap")
        a.raw.parent.mkdir(parents=True,exist_ok=True)
        a.raw.write_bytes(data)
    result=make_geometry(a.raw.read_bytes())
    a.out.write_text(json.dumps(result,indent=2,ensure_ascii=False)+"\n")

if __name__=="__main__":
    main()
