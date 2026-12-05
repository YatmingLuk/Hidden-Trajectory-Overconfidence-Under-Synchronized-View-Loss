"""Synthetic F150 integration and weighting check; not a physical walk."""
import copy
import json
from pathlib import Path
import sys
from f150_equal_width import allowed, freeze, registry, score, sha, summarize, write

root=Path(sys.argv[1])
root.mkdir(exist_ok=False)
rad,reg=registry()
d={k:"synthetic fixture" for k in
   ("admission_witness","clock_witness","reference_frame","inference_witness")}
d.update(kind="synthetic_smoke",walk_id="fixture",
         native_witness_sha256="0"*64,states={k:v[0] for k,v in reg.items()},windows=[])
y={"walk_id":"fixture","by_window":{}}
for i in range(2):
    s=i*24_000_000_000
    b=[10]*22
    if i:
        b[3]=b[18]=11
    ks=sorted(allowed(b))
    assert len(ks)==(4 if i else 8)
    med={"0":22. if i else 10.}
    med.update({str(k):(10. if i else 22.) if k<0 else (22. if i else 12.) for k in ks})
    a={k:[v-2,v,v+3] for k,v in med.items()}
    d["windows"].append(dict(id=str(i),start_ns=s,midpoint_ns=s+12_000_000_000,
       a_counts=[1]*22,b_counts=b,phone_chord_m=20.,
       retained_a_detrended_m={str(j):0. for j in (*range(1,7),*range(17,23))},
       raw_absolute_quantiles_m={k:a for k in reg}))
    y["by_window"][str(i)]={"midpoint_ns":s+12_000_000_000,"projected_m":10.}
target=root/"sealed.json"; write(target,y)
d["sealed_targets_sha256"]=sha(target)
fp=root/"forecast.json"; write(fp,d)
target.rename(root/"offline.json")
lock=root/"lock.json";write(lock,freeze(fp))
out=summarize(fp,lock,sha(lock),root/"offline.json");write(root/"synthetic_summary.json",out)
assert out["kind"]=="synthetic_smoke" and out["offsets_per_window"]=={"earlier":[4,2],"later":[4,2]}
for t in out["summaries"]:
    if t["variant"]=="common_width":
        assert t["sync"]["width_m"]==t["shifted"]["width_m"]==2*rad[0]
        if t["direction"]=="earlier":
            assert t["delta"]["interval_score_m"]==0  # opposing effects cancel only at equal window weights
        elif t["fit"] not in ("endpoint","retained_position"):
            assert t["delta"]["mae_m"]==-1
    if t["fit"] in ("endpoint","retained_position"):
        assert all(v==0 for v in t["delta"].values())
assert score((0,1,2),3)==(0.,-.9,2,2,22,20)
wrong=copy.deepcopy(y);wrong["by_window"]["0"]["projected_m"]=999
write(root/"wrong.json",wrong)
try:
    summarize(fp,lock,sha(lock),root/"wrong.json")
except AssertionError as e:
    assert "sealed target" in str(e)
else:
    raise AssertionError("wrong target accepted")
m=copy.deepcopy(d);del m["windows"][0]["raw_absolute_quantiles_m"][next(iter(reg))]["1"]
write(root/"wrong_arms.json",m)
try:
    freeze(root/"wrong_arms.json")
except AssertionError:
    pass
else:
    raise AssertionError("missing mirrored arm accepted")
print("PASS: two synthetic windows; 4/2 offsets per sign; equal-window weighting; widths and controls invariant; wrong targets and missing arm blocked.")
