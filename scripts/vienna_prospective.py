"""Check the top frozen new RTK candidate on each other date, then count stable intersections."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from pmsd.tampere import NS
from scripts.vienna_inventory import selected, url
from scripts.vienna_pilot import gnsslogger, windows
from scripts.vienna_winter import read_ref, run_one, LIMIT_CQ2D, PHASE

NEW={"13":("16_12_2025","2025_12_16_14_21_58"),"24":("18_12_2025","2025_12_18_15_07_23")}

def paths(n):
    d,t=NEW[n]
    base=f"collected_data/{d}/dataset_{n}/"
    return [base+f"description{n}.txt",base+f"rover_trajectory_data/dataset_{n}_trajectory.txt",
            base+f"Pixel_7pro/gnss_log_{t}.txt"]


def stable_support(raw,n):
    _,ref,phone=[raw/x for x in paths(n)]
    g,a,logger,_,_=gnsslogger(phone)
    r,x,q,c=read_ref(ref)
    span=(max(g[0],a[0],r[0]),min(g[-1],a[-1],r[-1]))
    quality=np.where((q==PHASE)&(c<=LIMIT_CQ2D),PHASE,"unqualified")
    outputs={}
    for label,rr,ii in (("nominal",r,a),("minus_1_second",r-NS,a),("plus_1_second",r+NS,a),("logged_utc",r,logger)):
        outputs[label]=windows(g,ii,rr,x,quality,span,True,required_role=PHASE,return_sign_ids=True)
    return paired_intersection(outputs)


def paired_intersection(outputs):
    # Intersect window IDs, not the minimum of the marginal counts.
    variants=("nominal","minus_1_second","plus_1_second")
    s={key:len(set.intersection(*(outputs[v][idx] for v in variants))) for key,idx in
       (("strict_eligible_all_RTK_label_variants",1),("both_signs_all_RTK_label_variants",2))}
    s["both_signs_all_label_variants_and_logged_phone_clock"]=len(set.intersection(
        *(outputs[v][2] for v in (*variants,"logged_utc"))))
    return s


def run(raw, screen_path, prior_path):
    screen_b=screen_path.read_bytes()
    prior_b=prior_path.read_bytes()
    screen=json.loads(screen_b)
    prior=json.loads(prior_b)
    by=screen["cases"]
    for n,(day,_) in NEW.items():
        k=sorted((j for j,v in by.items() if v["date"]==day and v["status"]=="reference_candidate"),
                 key=lambda j:(-by[j]["stable_pm1s"],-by[j]["stable_fraction"],int(j)))
        if not k or k[0]!=n:
            raise ValueError("prespecified phone is not the frozen top reference candidate")
    out={}
    for n in NEW:
        z=run_one(raw,n,paths(n))
        out[n]=dict(date=NEW[n][0],reference_screen=by[n],counts=z,stable=stable_support(raw,n))
    q=prior["result"]["phase_and_reported_CQ2D_le_0p10m"]
    matrix={}
    for n,z in out.items():
        c=z["counts"]["phase_and_reported_CQ2D_le_0p10m"]["primary"]
        matrix[n]=dict(date=z["date"],attempted=c["attempted"],eligible=c.get("eligible",0),
                       both_signs=c.get("both_signs",0),stable_pm1s=z["stable"]["strict_eligible_all_RTK_label_variants"])
    # Infer the intersection for the earlier case only if one variant removed
    # none and the other removed a known number of nominal window IDs.
    v=[q["sensitivity"][k]["lost"] for k in ("reference_minus_1s","reference_plus_1s")]
    if min(v)!=0:
        raise ValueError("prior marginal counts do not prove stability intersection")
    c=q["primary"]
    matrix[str(prior["run"])]=dict(date=prior["date"],attempted=c["attempted"],
                  eligible=c["eligible"],both_signs=c["both_signs"],stable_pm1s=c["eligible"]-sum(v))
    return dict(scope="Separate dates, one rig each, no known independent participant grouping; no model scores",
        source=url("april"),license="CC-BY-4.0",reference_screen_sha256=hashlib.sha256(screen_b).hexdigest(),
        prior_followup_sha256=hashlib.sha256(prior_b).hexdigest(),evaluated=out,
        three_date_matrix=matrix,range_extraction=json.loads((raw/"extraction.json").read_text()))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path,required=True)
    p.add_argument("--screen",type=Path,required=True)
    p.add_argument("--prior",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--download",action="store_true")
    a=p.parse_args()
    # Verify the public frozen selection before requesting any phone data.
    frozen=json.loads(a.screen.read_text())["cases"]
    for n,(day,_) in NEW.items():
        assert frozen[n]["date"]==day and frozen[n]["status"]=="reference_candidate"
    if a.download:
        z=selected("april",a.raw,[k for n in NEW for k in paths(n)],max_bytes=16*1024**2)
        (a.raw/"extraction.json").write_text(json.dumps(z,indent=2)+"\n")
    b=run(a.raw,a.screen,a.prior)
    a.out.write_text(json.dumps(b,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    main()
