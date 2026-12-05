"""F147: instrumented robustness control (freeze and score separate)."""
import csv, io, hashlib, json, sys, tempfile, zipfile
from pathlib import Path
from collections import Counter
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = Path(sys.argv[2]).resolve()
sys.path[:0] = [str(ROOT),str(ROOT/"scripts/pedroam_calibration/f134_pilot_a")]
import pilot_a as A
W = ROOT/"results/pedroam_calibration/F134_lock_summary.json"
R = ROOT/"results/pedroam_calibration/F138_input_screen.json"
SHIFT = (-A.NS//4,0,A.NS//4)
SHA = "05d0bdfb9065087c566a78b6f4e0f27e615ea719fc706d49213718b74cdd91e4"
A.PHONE = "p.txt"
A.REF = "r.txt"

def binds():
    return {f.name:A.digest(f) for f in (Path(__file__),HERE/"protocol.txt",W,R,Path(A.__file__))}
def fetch(z,key,rec,h):
    b = z.read(rec[key])
    assert hashlib.sha256(b).hexdigest()==rec[h], (key,rec[key])
    return b
def setup(z,root,rec):
    (root/A.PHONE).write_bytes(fetch(z,"phone",rec,"phone_sha256"))
    b=fetch(z,"reference",rec,"reference_member_sha256")
    with io.TextIOWrapper(io.BytesIO(b),encoding=rec["reference_encoding"],newline="") as f:
        fields=["Date/Time","Point Role"]
        m=[{k:r[k] for k in fields} for r in csv.DictReader(f,delimiter="\t")]
    with (root/A.REF).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter="\t");w.writeheader();w.writerows(m)
    return b

def freeze(archive,out):
    assert A.digest(archive)==SHA
    f138=json.loads(R.read_bytes())["vienna"]
    assert not f138["reference_coordinates_parsed"] and not f138["outcome_scores_computed"]
    assert A.digest(W)==f138["lock_sha256"]
    fit=json.loads(W.read_bytes())["fit"]
    holds={}
    with zipfile.ZipFile(archive) as z,tempfile.TemporaryDirectory() as d:
        root=Path(d)
        for k,rec in f138["candidates"].items():
            raw=setup(z,root,rec)
            header=raw.decode(rec["reference_encoding"]).splitlines()[0].split("\t")
            usable_frame=all(f"WGS84 Cartesian {j} [m]" in header for j in "XYZ")
            rows,counts,meta=A.held_rows(root,fit)
            g,*_=A.arrays(root)
            c=Counter(r["context"] for r in rows if r["sign"]==1)
            assert [c[0],c[1]]==rec["support"] and counts==rec["counts"] and meta==rec["metadata"]
            assert len(rows)==2*sum(c.values())>0
            assert {r["s"] for r in rows if r["sign"]==-1}=={r["s"] for r in rows if r["sign"]==1}
            holds[k]=dict(f138=rec,forecasts=rows,span=[int(g[0]),int(g[-1])],usable_frame=usable_frame)
            print(k,rec["support"],flush=True)
    for x,a in holds.items():
        for y,b in holds.items():
            if x>=y:continue
            # Do not treat overlapping instruments as separate physical acquisitions.
            assert a["span"][1]<b["span"][0] or b["span"][1]<a["span"][0], (x,y)
    A.dump(dict(bindings=binds(), archive_sha=SHA,holds=holds,coordinates_opened=False),out)
    print("LOCK",A.digest(out),flush=True)

def score(archive,lock,digest,out):
    assert A.digest(lock)==digest and A.digest(archive)==SHA
    d=json.loads(Path(lock).read_bytes())
    assert d["bindings"]==binds() and not d["coordinates_opened"]
    outp={}; blocked={}
    with zipfile.ZipFile(archive) as z,tempfile.TemporaryDirectory() as t:
        root=Path(t)
        for k,h in d["holds"].items():
            rec=h["f138"]
            if not h["usable_frame"]:
                blocked[k]=dict(support=rec["support"],reason="Reference contains only projected Easting/Northing; archive does not identify its CRS, so F134 transform cannot be applied.")
                continue
            raw=setup(z,root,rec)
            g,_,_,_,ll=A.arrays(root);rt,q,_=A.rtk_meta(root/A.REF,g)
            with io.TextIOWrapper(io.BytesIO(raw),encoding=rec["reference_encoding"],newline="") as f:
                xyz=np.array([[float(r[f"WGS84 Cartesian {j} [m]"].replace(",",".")) for j in "XYZ"] for r in csv.DictReader(f,delimiter="\t")])
            pg,rp=A.common_enu(ll,xyz)
            near=[float(np.linalg.norm(pg[i]-rp[j])) for j,t in enumerate(rt) if q[j] and (i:=A.nearest(g,int(t))) is not None]
            assert len(near)>=10 and np.median(near)<=20,(k,len(near),np.median(near))
            def target_rows(offsets,dt):
                v=[]
                for r in h["forecasts"]:
                    mid=r["s"]+12*A.NS
                    if not all((b:=A.brackets(rt,mid+o,A.GAP)) and all(q[j] for j in b) for o in offsets): continue
                    ia,ib=r["endpoint_indices"];u=pg[ib]-pg[ia];L=np.linalg.norm(u)
                    y=A.target(rt,rp,mid+dt,pg[ia],u/L)
                    v.append(dict(r,y=int(y<=L/2)))
                ss=A.score_rows(v)
                # F147 reports marginal scores only; suppress sparse contextual label cells.
                return {j:b for j,b in ss.items() if j.endswith("/all")}
            ss=target_rows((0,),0)
            assert ss["1/all"]["n"]==sum(rec["support"])
            outp[k]=dict(support=rec["support"],nominal=ss,
                clock_common={str(q0/A.NS):target_rows(SHIFT,q0) for q0 in SHIFT},
                frame_sanity=dict(n=len(near),median_phone_ref_m=float(np.median(near))))
    def summarise(key):
        out={}
        for sign in ("-1","1"):
            for metric in ("brier","log_score"):
                w=[(v["nominal"] if key is None else v["clock_common"][key])[sign+"/all"] for v in outp.values()]
                w=[v for v in w if v["n"]]
                if not w:continue
                m={n:np.mean([v["forecasts"][n][metric] for v in w],axis=0).tolist() for n in ("revisions","prevalence","endpoint_speed")}
                a=m["revisions"]
                out.setdefault(sign,dict(walks=len(w),windows=sum(v["n"] for v in w)))[metric]=dict(m,rich_minus_coarse=[a[1]-a[0],a[2]-a[0]])
        return out
    A.dump(dict(lock_sha256=digest,bindings=binds(),walks=outp,blocked=blocked,equal_walk_nominal=summarise(None),
        equal_walk_clock={str(y/A.NS):summarise(str(y/A.NS)) for y in SHIFT},
        scope="distinct phone time spans in one instrumented campaign; no participant-level independence"),out)

{"freeze":freeze,"score":score}[sys.argv[1]](*sys.argv[3:])
