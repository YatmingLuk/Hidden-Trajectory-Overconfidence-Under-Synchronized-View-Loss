"""New-date Vienna acquisition, frozen two-control replay; aggregate output only."""
import argparse
from collections import Counter, defaultdict
import csv

import json
from statistics import mean
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from pmsd.design import Grid, budget, paired_score
from pmsd.tampere import NS, brackets
from scripts.vienna_pilot import gnsslogger, qualify_clock, rtk
from scripts.vienna_score import features, score_frame
from scripts.vienna_winter import PHASE
from scripts.pmsd_tampere_shared_support import device_panel, embed
from scripts.pmsd_tampere_sparse_arm import build
from scripts.pedroam_calibration.pmsd_f51_handheld_holdouts import BASE, digest, read
from scripts.pedroam_calibration.pmsd_f48_fixed_holdouts import F47_SHA, METRICS
from scripts.pmsd_native_sequence_pilot import EXPECTED, SEEDS, batch_predict, model_fit, setup, training, windows
from scripts.pmsd_three_arm_fit import fit_inputs
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_vienna_sparse_fit_support import preflight

SOURCE = "https://doi.org/10.48436/0g1we-dm372"
ZIP_SHA = "05d0bdfb9065087c566a78b6f4e0f27e615ea719fc706d49213718b74cdd91e4"
FOLDER = "dataset_backpack/dataset_01"
PHONE = FOLDER + "/9pro/gnss_log_2026_09_10_15_19_31.txt"
REF = FOLDER + "/RTK.txt"


def extract(archive, folder):
    if digest(archive) != ZIP_SHA:
        raise ValueError("archive SHA-256 mismatch")
    files = {}
    with ZipFile(archive) as zz:
        for n in (PHONE, REF):
            zz.extract(n, folder)
            files[n] = digest(folder/n)
    return files


def panel(folder):
    g, lla, a, acc = features(folder/PHONE)
    _, _, _, counts, anchor = gnsslogger(folder/PHONE)
    local, rp, role = rtk(folder/REF)
    choices, clock = qualify_clock(g, local)
    qa = dict(gps_fixes=len(g), fused_excluded=counts["flp"], inertial_records=len(acc),
              phone_utc_anchor_max_ms=float(np.max(np.abs(anchor))/1e6),
              reference_roles=dict(Counter(role.tolist())),
              reference_utc_rule=clock,
              clock_overlap_counts={k:dict(phone=z[1],reference=z[2]) for k,z in choices.items()})
    if clock != "Vienna_civil_local_time":
        raise ValueError(qa)
    r = choices[clock][0]
    with (folder/REF).open(encoding="utf-8-sig",newline="") as f:
        xyz = np.array([[float(x[f"WGS84 Cartesian {k} [m]"].replace(",",".")) for k in "XYZ"]
                        for x in csv.DictReader(f,delimiter="\t")])
    pe, re, qa["frame"] = score_frame(r,rp,np.where(role=="Fixed RTK",PHASE,"excluded"),xyz,g,lla)
    if not qa["frame"]["pass"]:
        raise ValueError(qa)
    d = (g, pe, a, acc, None)
    qa["reference_speed_median_m_s"] = float(np.median(np.linalg.norm(np.diff(re,axis=0),axis=1)/(np.diff(r)/NS)))
    st_lo = max(g[0],a[0],r[0])
    st_hi = min(g[-1],a[-1],r[-1])
    admissions = Counter()
    out = []
    for st in range((int(r[0])//NS+31)*NS,int(st_hi)-24*NS+1,24*NS):
        if st < st_lo:
            continue
        admissions["attempted"] += 1
        tm = st+12*NS
        grid = Grid(st,st+24*NS,NS)
        mids = {}
        # Use declared civil timestamps as primary; ±1 s is an explicit sensitivity,
        # never feedback into time alignment or model selection.
        for label, shift in (("nominal",0),("rover_label_minus_1s",-1),("rover_label_plus_1s",1)):
            t = r + shift*NS
            b = brackets(t,tm,1_250_000_000)
            if b is not None and all(role[x]=="Fixed RTK" for x in b):
                i,j=b
                mids[label] = re[i] if i==j else re[i]+(re[j]-re[i])*((tm-t[i])/(t[j]-t[i]))
        if "nominal" not in mids:
            admissions["no_fixed_midpoint"] += 1
            continue
        ps, why = device_panel(d,grid,mids["nominal"])
        if ps is None:
            admissions[why] += 1
            continue
        A,B,K,W,u,y = ps
        signed = sorted(k for k in K if -k in K)
        if not signed:
            admissions["no_mirrored_pair"] += 1
            continue
        mats = {}
        for k,V in [(0,W)]+[(k,K[k]) for k in signed]:
            assert grid.q in W and grid.q in V and budget(B,W)==budget(B,V)
            x = embed(grid,A,B,W,V)[:,:4]
            assert np.isfinite(x).all() and not x[grid.domain.index(grid.q)].any()
            assert np.array_equal(x,embed(grid,{i:v+9999 if i in W else v for i,v in A.items()},
                                            {i:v+12345 if i in V else v for i,v in B.items()},W,V)[:,:4])
            mats[k] = x
        sp, why = build(grid,ps,"TUW-0g1we-dm372-backpack-01","pixel9pro")
        admissions["admitted"] += 1
        admissions["offsets"] += len(signed)
        admissions["sparse_admitted" if sp else "sparse_"+why] += 1
        yy = {l:float(y+(v-mids["nominal"])@u) for l,v in mids.items()}
        out.append((mats,None if sp is None else sp[1],yy))
    qa["counts"] = dict(admissions)
    qa["fixed_clock_support"] = dict(Counter(k for _,_,y in out for k in y))
    return out,qa


def score(args, rows):
    import torch
    assert torch.__version__=="2.8.0+cpu"
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    f47 = BASE/"results/pedroam_calibration/F47_three_block_calibration.json"
    assert digest(f47)==F47_SHA
    cal = {(r["seed"],r["architecture"],r["recipe"]):r for r in read(f47)["results"]}
    sparse_source = {}
    assert preflight(args.vienna,sparse_source)==read(BASE/"results/pmsd_three_arm_fit.json")["source"]
    support = read(BASE/"results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]["vienna_r16"]["archived_support"]
    src = {n:windows(setup(args.vienna,n),support[n]) for n in EXPECTED}
    assert sum(map(len,src.values()))==28
    plan = {"continuous_only":training(src),"three_arm":fit_inputs(src,sparse_source)}
    scores = []
    pred_inputs = [({**m,**({99:s} if s is not None else {})},t["nominal"]) for m,s,t in rows]
    replay = [("nominal", [i for i,(_,_,t) in enumerate(rows) if "nominal" in t])]
    robust = [i for i,(_,_,t) in enumerate(rows) if len(t)==3]
    if robust:
        replay.extend((k,robust) for k in ("nominal_robust_subset","rover_label_minus_1s","rover_label_plus_1s"))
    for seed in SEEDS:
        for arch in ("transformer","bigru"):
            for recipe,fit in plan.items():
                f = cal[seed,arch,recipe]
                m = model_fit(arch,"full",seed,*fit)
                assert state_digest(m)==f["state_sha256"]
                pp = batch_predict(m,pred_inputs,"full")
                for clock,indices in replay:
                    use = "nominal" if clock=="nominal_robust_subset" else clock
                    for pad_name,pad in (("raw",0),("s1",f["s1_pad_m"]),("s1_p04",f["s1_p04_pad_m"])):
                        pairs = defaultdict(list)
                        for i in indices:
                            arm_pred,_ = pp[i]
                            y = rows[i][2][use]
                            for key,k in (("earlier",[j for j in arm_pred if j<0]),
                                          ("later",[j for j in arm_pred if 0<j<99]),
                                          ("sparse",[99] if 99 in arm_pred else [])):
                                if not k:
                                    continue
                                sf=lambda j:np.array(paired_score(np.asarray(arm_pred[j])+[-pad,0,pad],y))
                                pairs[key].append((sf(0),np.mean([sf(j) for j in k],axis=0),abs(y)))
                        for arm,v in pairs.items():
                            sync=np.mean([p[0] for p in v],axis=0)
                            alt=np.mean([p[1] for p in v],axis=0)
                            end=float(np.mean([p[2] for p in v]))
                            scores.append(dict(seed=seed,architecture=arch,recipe=recipe,state_sha256=f["state_sha256"],
                                clock=clock,pad=pad_name,alternative_arm=arm,windows=len(v),endpoint_mae_m=end,
                                sync=dict(zip(METRICS,sync)),alternative=dict(zip(METRICS,alt)),
                                alternative_minus_sync=dict(zip(METRICS,alt-sync)),alternative_minus_endpoint_mae_m=float(alt[2]-end)))
    return scores


def summarize(rows):
    group = defaultdict(list)
    for row in rows:
        group[tuple(row[k] for k in ("clock","pad","recipe","alternative_arm"))].append(row)
    out = {}
    for key, vals in group.items():
        w = {r["windows"] for r in vals}
        e = {r["endpoint_mae_m"] for r in vals}
        assert len(w)==len(e)==1 and len(vals)==6
        item = {"windows":w.pop(),"endpoint_mae_m":round(e.pop(),6)}
        fields = ("sync","alternative","alternative_minus_sync")
        for field in fields:
            item[field] = [round(mean(r[field][metric] for r in vals),6) for metric in METRICS]
        item["alternative_beats_sync_fits"] = sum(bool(r["alternative_minus_sync"][METRICS[2]]<0) for r in vals)
        item["alternative_beats_endpoint_fits"] = sum(bool(r["alternative_minus_endpoint_mae_m"]<0) for r in vals)
        out["/".join(key)] = item
    states = sorted({f'{r["seed"]}/{r["architecture"]}/{r["recipe"]}:{r["state_sha256"]}' for r in rows})
    return {"metric_order":METRICS,"frozen_states":states,"mean_over_fits":out}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("archive","raw","out"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--vienna",type=Path)
    args=p.parse_args()
    files=extract(args.archive,args.raw)
    rows,qa=panel(args.raw)
    out=dict(source=SOURCE,archive_sha256=ZIP_SHA,member_sha256=files,
             scope="A distinct acquisition date and run, participant separation and rover clock precision unverified. Ordinary instrumented walk; no metro-transfer inference.",
             design="F51 24 s windows; 1-s cells; fixed GNSS endpoints and mirrored equal-budget offsets; one fixed sparse draw; no refit on this candidate",
             support=qa, scores=summarize(score(args,rows)) if args.vienna and rows else None)
    args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    main()
