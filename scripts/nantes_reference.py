"""Reference-only Nantes S4 qualification; no phone or passenger result."""
import argparse
from collections import Counter
import csv
from decimal import Decimal
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import numpy as np

from pmsd.remote_zip import fetch_ranges
from pmsd.tampere import brackets, xy, NS

URL = "https://zenodo.org/records/12566912/files/Android_GNSS_Dataset_Nantes.zip?download=1"
SIZE = 5596780847
P = "Android_GNSS_Dataset_Nantes"
S4 = f"{P}/dataset/S4"
A1 = f"{S4}/A1/AWINDA"
MEMBERS = [
    f"{P}/LICENSE.txt", f"{P}/dataset/notes.txt", f"{S4}/notes.txt",
    f"{A1}/pos_awinda_60hz.csv", f"{S4}/A2/AWINDA/pos_awinda_60hz.csv",
    f"{A1}/awinda_final.kml", f"{A1}/p_awinda_compare.mat",
]


def read_pos(p):
    with p.open(newline="", encoding="utf-8-sig") as f:
        r = csv.DictReader(f)
        if r.fieldnames != ["Awinda_TOW", "Awinda_lat", "Awinda_lon", "Awinda_alt"]:
            raise ValueError("Unexpected Awinda position schema")
        rows = [(int(Decimal(x["Awinda_TOW"])*NS),float(x["Awinda_lat"]),
                 float(x["Awinda_lon"]),float(x["Awinda_alt"])) for x in r]
    t=np.array([x[0] for x in rows],dtype=np.int64)
    ll=np.array([x[1:] for x in rows])
    if len(t)<2 or np.any(np.diff(t)<=0):
        raise ValueError("Missing or non-monotonic reference timestamps")
    if not np.isfinite(ll).all() or np.any(np.abs(ll[:,:2]) >= [90,180]):
        raise ValueError("Invalid reference coordinates")
    return t,ll


def window_geometry(t, rp):
    # Relative TOW only; no relationship to Android time implied.
    counts=Counter()
    start=(int(t[0])//NS+31)*NS
    for a in range(start,int(t[-1])-24*NS+1,24*NS):
        counts["attempted"]+=1
        ps=[]
        for q in (a,a+12*NS,a+24*NS):
            b=brackets(t,q,1_250_000_000)
            if b is None:
                break
            i,j=b
            ps.append(rp[i] if i==j else rp[i]+(rp[j]-rp[i])*((q-t[i])/(t[j]-t[i])))
        if len(ps)!=3:
            counts["bracket_unavailable"]+=1
        elif np.linalg.norm(ps[-1]-ps[0])<2:
            counts["short_chord"]+=1
        else:
            counts["geometry_pass"]+=1
    return dict(counts)


def kml_audit(p, ll):
    root=ET.parse(p).getroot()
    parts=[e for e in root.iter() if e.tag.endswith("}coordinates")]
    if len(parts)!=1:
        raise ValueError("Expected one KML line")
    k=np.array([list(map(float,c.split(",")))[:2][::-1] for c in parts[0].text.split()])
    cp=xy(ll[:,:2],ll[0,:2]); kp=xy(k,ll[0,:2])
    # Coarse same-source geographic concordance only: ratios/precision are not labels.
    # Full CSV, evenly spaced KML query subset, bounded working memory.
    near=[]
    for pt in kp[::10]:
        near.append(float(np.min(np.linalg.norm(cp-pt,axis=1))))
    stamps=sum(e.tag.split("}")[-1] in {"when","TimeStamp","TimeSpan"} for e in root.iter())
    return dict(line_vertices=len(k), time_elements=stamps, sampled_vertices=len(near),
                nearest_csv_median_m=float(np.median(near)),
                nearest_csv_p95_m=float(np.percentile(near,95)))


def report(root, manifest):
    allnotes=(root/f"{P}/dataset/notes.txt").read_text()
    local=(root/f"{S4}/notes.txt").read_text()
    dataset_years=sorted(set(re.findall(r"All surveys were performed during [^\n]+?(20\d{2})\.",allnotes)))
    s4_years=sorted(set(re.findall(r"^Date:\s*(20\d{2})\.",local,re.MULTILINE)))
    mat_header=(root/f"{A1}/p_awinda_compare.mat").read_bytes()[:128]
    report=dict(scope="Reference-only source audit; no independently validated phone-reference synchronization or target precision",
                source=dict(url=URL, license="CC-BY-4.0", **manifest),
                dataset_note_years=dataset_years, s4_note_date_years=s4_years,
                companion_mat_format="MATLAB 5.0" if mat_header.startswith(b"MATLAB 5.0") else "unknown",
                scoring_gate="not qualified: no UTC anchors or independent target accuracy bound")
    for a in ("A1","A2"):
        t,ll=read_pos(root/f"{S4}/{a}/AWINDA/pos_awinda_60hz.csv")
        rp=xy(ll[:,:2],ll[0,:2])
        report[a]=dict(rows=len(t),duration_s=float((t[-1]-t[0])/NS),
                       median_sample_interval_ms=float(np.median(np.diff(t))/10**6),
                       max_sample_interval_ms=float(np.max(np.diff(t))/10**6),
                       full_recording_chord_m=float(np.linalg.norm(rp[-1]-rp[0])),
                       reference_only_windows=window_geometry(t,rp))
        if a=="A1":
            report[a]["companion_kml"]=kml_audit(root/f"{A1}/awinda_final.kml",ll)
    return report


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--download",action="store_true")
    a=p.parse_args()
    m=a.raw/"round06_manifest.json"
    if a.download:
        x=fetch_ranges(URL,SIZE,MEMBERS,a.raw,max_bytes=4*1024**2,tail_bytes=524288)
        m.write_text(json.dumps(x,indent=2)+"\n")
    z=report(a.raw,json.loads(m.read_text()))
    a.out.write_text(json.dumps(z,indent=2)+"\n")

if __name__=="__main__":
    main()
