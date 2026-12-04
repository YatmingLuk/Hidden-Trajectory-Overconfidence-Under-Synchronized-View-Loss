"""F16: fixed-model intervention on B cells restored by a signed shift.

Native scores are reproduced before intervention. In the intervention, keep
mask flags, fixed position stream, same reference and all commonly visible B
features. Only replace newly restored values with one trip-and-|k|-specific
median from B cells visible in sync and both shifts. This is not real data
equalization or a causal estimate of information in the physical signal.
"""
import argparse
import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from pmsd.design import paired_score
from scripts.pmsd_real_neural_pilot import dump, padded, predict, score


DEVICES = ("pixel", "oneplus")


def read(p):
    return json.loads(Path(p).read_text())


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def recently_visible(x0, xk):
    return (x0[:,3] == 0) & (xk[:,3] == 1)


def intervene(x, k):
    native = [x[0], x[-k], x[k]]
    valid = [(v[:,3] == 1) for v in native]
    common = valid[0] & valid[1] & valid[2]
    if not common.any():
        return None
    if not all(np.array_equal(native[0][g,1], a[g,1])
               for a, g in zip(native[1:], [valid[0] & v for v in valid[1:]])):
        raise ValueError("Common B changed before intervention")
    value = float(np.median(native[0][common,1]))
    saved = {}
    for n in (-k, k):
        dest = x[n].copy()
        restored = recently_visible(x[0], dest)
        if not restored.any() or int(restored.sum()) != int((valid[0] & (dest[:,3] == 0)).sum()):
            raise ValueError("occupancy exchange is not balanced")
        observed = dest[restored,1].copy()
        dest[restored,1] = value
        locked = ~restored
        if (not np.array_equal(x[n][:,[0,2,3]], dest[:,[0,2,3]]) or
            not np.array_equal(x[n][locked], dest[locked]) or
            np.any((dest[:,3] == 0) & (dest[:,1] != 0))):
            raise ValueError("altered a mask or common feature")
        saved[n] = (dest, observed)
    return value, saved


def per_arm(p_sync,p_shift,y,pad):
    return np.asarray(paired_score(padded(p_sync,pad),y)) - np.asarray(paired_score(padded(p_shift,pad),y))


def aggregate(rows):
    # One mean per window first; equal weight for opposite signs at each |k|.
    return np.mean([np.mean(v, axis=0) for v in rows.values()],axis=0).tolist()


def diagnostic(batch, params, pad):
    full_pred = predict(batch, "full", params)
    ntrip=len(batch)
    by={v:defaultdict(list) for v in ("native_raw","intervened_raw","native_adjusted","intervened_adjusted")}
    paired_b_value_gap=defaultdict(list)
    paired_b_count_gap=defaultdict(list)
    center_effect=defaultdict(list)
    width_effect=defaultdict(list)
    sensor=defaultdict(list)
    diagnostics={"magnitudes_attempted":0,"magnitudes_without_common_B":0,"magnitudes_retained":0}
    for i, ((x,y),(natural,_)) in enumerate(zip(batch,full_pred)):
        if 0 not in x or any(-j not in x for j in x):
            raise ValueError("nonmirrored offset")
        edits={}
        for k in sorted(k for k in x if k>0):
            diagnostics["magnitudes_attempted"]+=1
            z=intervene(x,k)
            if z is None:
                diagnostics["magnitudes_without_common_B"]+=1
                continue
            diagnostics["magnitudes_retained"]+=1
            value, saved=z
            minus,plus=(saved[n][1] for n in (-k,k))
            paired_b_value_gap[i].append(float(minus.mean()-plus.mean()))
            paired_b_count_gap[i].append(int(minus.size-plus.size))
            for n,(u,observed) in saved.items():
                edits[n] = u
                name="earlier" if n<0 else "later"
                sensor[(i,name)].append((observed.size,float(observed.mean()),
                                         float(np.abs(observed-value).mean())))
        if not edits:
            continue
        p,_=predict([({0:x[0],**edits},y)],"full",params)[0]
        np.testing.assert_allclose(p[0],natural[0],rtol=0,atol=1e-12)
        for n in edits:
            name="earlier" if n<0 else "later"
            key=(i,name)
            for v,q in (("native",natural[n]),("intervened",p[n])):
                by[v+"_raw"][key].append(per_arm(natural[0],q,y,0))
                by[v+"_adjusted"][key].append(per_arm(natural[0],q,y,pad))
            center_effect[key].append(p[n][1]-natural[n][1])
            width_effect[key].append((p[n][2]-p[n][0])-(natural[n][2]-natural[n][0]))
    if not sensor:
        raise ValueError("no valid support")
    win=len({i for i,j in sensor})
    result={"native_windows":ntrip,"intervention_windows":win,**diagnostics,
            "earlier_minus_later_restored_mean_mps2":float(aggregate(paired_b_value_gap)),
            "absolute_restored_mean_gap_mps2":float(aggregate({i:np.abs(v) for i,v in paired_b_value_gap.items()})),
            "fraction_offset_magnitudes_equal_restored_counts":float(aggregate(
                    {i:np.asarray(v)==0 for i,v in paired_b_count_gap.items()})),
            "sides":{}}
    for side in ("earlier","later"):
        pick=lambda d:{i:v for (i,k),v in d.items() if k==side}
        result["sides"][side]={
            "restored_cell_count_mean_value_mean_abs_difference_from_common_median":aggregate(pick(sensor)),
            "intervened_minus_native_center_m":float(aggregate(pick(center_effect))),
            "intervened_minus_native_width_m":float(aggregate(pick(width_effect))),
            "center_change_abs_m":float(aggregate(pick({k:np.abs(v) for k,v in center_effect.items()}))),
            **{k:aggregate(pick(v)) for k,v in by.items()}}
    return result


def verify_inputs(a):
    f09=read("results/pmsd_real_neural_pilot.json")
    for name, key in (("weights","frozen_weight_sha256"),("calibration","calibration_sha256")):
        if sha(a.frozen/(name+".json"))!=f09[key]:
            raise ValueError("F09 artifact SHA mismatch")
    s11=read("results/pmsd_tampere_shared_support.json")
    manifest=read(a.tampere/"f11_manifest.json")
    if manifest["member_checks"]!=s11["manifest"]["member_checks"]:
        raise ValueError("Tampere manifest changed")
    for m in manifest["member_checks"]:
        if sha(a.tampere/m["path"])!=m["sha256"]:
            raise ValueError("Tampere source bytes changed")
    return f09,s11


def verify_native(batch,params,pad,archived):
    native=predict(batch,"full",params)
    for key,a_pad in (("raw",0),("adjusted",pad)):
        got=score(native,a_pad)
        old=archived[key]
        for direction in ("earlier","later"):
            for col in ("sync","shifted","delta"):
                np.testing.assert_allclose(got[direction][col],old[direction][col],rtol=0,atol=1e-10)


def main():
    from scripts.pmsd_tampere_shared_support import S3, S4, audit
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("tampere","frozen","out"):
        p.add_argument("--"+name,type=Path,required=True)
    for name in ("uliss","uliss-archive","uliss-readme"):
        p.add_argument("--"+name,type=Path)
    a=p.parse_args()
    if any((a.uliss,a.uliss_archive,a.uliss_readme)) and not all((a.uliss,a.uliss_archive,a.uliss_readme)):
        p.error("ULISS requires all three paths")
    f09,s11=verify_inputs(a)
    f12=read("results/pmsd_tampere_frozen_neural.json")
    params=read(a.frozen/"weights.json")["full"]["parameters"]
    pad=read(a.frozen/"calibration.json")["full"]["adjustment"]
    result={"scope":"Exploratory restoration-value intervention on ordinary outdoor records, no field validation",
            "frozen_weight_sha256":f09["frozen_weight_sha256"],
            "frozen_calibration_sha256":f09["calibration_sha256"],
            "paired_score_columns":["coverage","width_m","absolute_error_m","interval_score_m"],
            "contrast":"sync minus signed shifted; average offsets within window, then windows",
            "native_readback":"Raw and adjusted sync/shift/delta vectors for both signs; F12 Tampere and F09 S2 if supplied",
            "walks":{}}
    for walk in (S3,S4):
        data={}
        if audit(a.tampere,walk,collect_fixed=data)!=s11["walks"][walk]:
            raise ValueError("frozen paired support changed")
        result["walks"][walk]={}
        for device in DEVICES:
            batch=data[device]
            verify_native(batch,params,pad,f12["results"][walk]["full"][device])
            result["walks"][walk][device]=diagnostic(batch,params,pad)
    if a.uliss is not None:
        from scripts.pmsd_real_neural_pilot import take_uliss
        from scripts.uliss_external_score import ARCHIVE, README
        if sha(a.uliss_archive)!=ARCHIVE or sha(a.uliss_readme)!=README:
            raise ValueError("ULISS source SHA mismatch")
        support=read("results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]
        groups=take_uliss(a.uliss,(6,4,5),support,"S2")
        batch=sum(groups.values(),[])
        verify_native(batch,params,pad,f09["results"]["full"]["all"])
        result["ULISS_S2"]={"native_walk_window_counts":{k:len(v) for k,v in groups.items()},
                            **diagnostic(batch,params,pad)}
    dump(a.out,result)


if __name__=="__main__":
    main()
