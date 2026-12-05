"""Apply the F136 archival amendment. Two explicit phases: freeze then score."""
from pathlib import Path
import collections, hashlib, importlib.util, json, os, sys, zipfile
import numpy as np

D = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("PMSD_REPO", D.parents[2])).resolve()
Q = ROOT / "scripts/pedroam_calibration"
RES = ROOT / "results/pedroam_calibration"
FIT = RES / "F134_lock_summary.json"
SCREEN = RES / "F136_screen.json"
PROTOCOL = D / "protocol.txt"
ADAPTER = Q / "f136_pilot_a/run.py"
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Q / "f134_pilot_a"))
original_argv = sys.argv[:]
sys.argv[2] = str(Q / "f135_pilot_a")
spec = importlib.util.spec_from_file_location("f136_archive", ADAPTER)
F = importlib.util.module_from_spec(spec)
spec.loader.exec_module(F)
sys.argv[:] = original_argv
A, H = F.A, F.H

def bindings():
    return {p.name: A.digest(p) for p in (PROTOCOL, FIT, SCREEN, ADAPTER, Path(__file__),
                                           Path(A.__file__), Path(H.__file__))}

def freeze(out):
    orig = json.loads(SCREEN.read_bytes())
    assert not orig["test_reference_positions_opened"] and orig["selected"] is None
    assert A.digest(FIT) == H.FIT == orig["frozen_fit_hash"]
    assert A.digest(ADAPTER.with_name("protocol.txt")) == F.P == orig["protocol_hash"]
    fit = json.loads(FIT.read_bytes())["fit"]
    assert fit["context_cut"] == orig["context_cut_mps"]
    reg, locks = {}, {}
    for path in F.order:
        try:
            gn = F.bind_gn(path)
            prior = orig["candidates"][path]
            with zipfile.ZipFile(path) as z:
                hashes = {k: hashlib.file_digest(z.open(k), "sha256").hexdigest()
                          for k in (gn, H.IM, H.GT, H.LOC)}
                assert hashes == prior["member_hashes"], "pinned F136 member hashes differ"
                ct = F.load(Path(path), F.participant(path), "flp", 8)["unfiltered_cross_app_time_differences"]
                assert ct == prior["phone_clock"], "clock witness mismatch"
                assert ct["n"] >= 100 and ct["absolute_ms_p95_max"][1] <= 5
                ap = H.archive_inputs(z)
                rt, valid, meta = H.meta(z)  # reference timestamps and valid flags only
                assert meta["ref_utc_vs_gps_max_ms"] <= 5
                A.arrays = lambda _: ap[:5]
                A.rtk_meta = lambda *_: (rt, valid, meta)
                A.PHONE, A.REF = gn, H.GT
                rows, cnt, mi = A.held_rows(".", fit)
            c = collections.Counter(r["context"] for r in rows if r["sign"] == 1)
            s1 = {r["s"] for r in rows if r["sign"] == 1}
            s2 = {r["s"] for r in rows if r["sign"] == -1}
            assert s1 == s2 and len(s1) * 2 == len(rows)
            assert [c[0], c[1]] == prior["contexts"] and cnt == prior["support"]
            assert s1, "no matched window"
            info = dict(phone_clock=ct, support=cnt, metadata=mi, contexts=[c[0],c[1]],
                        archive_sha256=A.digest(path), member_hashes=hashes,
                        prior_archive_bytes_match=(A.digest(path)==prior["archive_sha256"]))
            reg[path] = dict(participant=F.participant(path), status="admitted", info=info)
            locks[path] = dict(archive=path, gn=gn, forecasts=rows, info=info, protocol_hash=F.P,
                               fit_hash=H.FIT, code_sha256=A.digest(ADAPTER),
                               f135_adapter_sha256=A.digest(H.__file__),
                               f134_mask_builder_sha256=A.digest(A.__file__),
                               test_reference_positions_opened=False)
        except (OSError, AssertionError, ValueError, KeyError) as e:
            reg[path] = dict(participant=F.participant(path), status="blocked",
                             reason=f"{type(e).__name__}: {e}")
        print(path, reg[path]["status"], reg[path].get("info", {}).get("contexts", []),
              reg[path].get("reason",""), flush=True)
    A.dump(dict(bindings=bindings(), registry=reg, locks=locks,
                test_reference_positions_opened=False), out)
    print("combined lock", A.digest(out), flush=True)

def score(lock, want, out):
    assert A.digest(lock) == want
    d = json.loads(Path(lock).read_bytes())
    assert d["bindings"] == bindings() and not d["test_reference_positions_opened"]
    panel, blocked = {}, {}
    for path in F.order:
        if path not in d["locks"]:
            blocked[path] = d["registry"][path]["reason"]; continue
        q = d["locks"][path]
        # Use the original F136 scorer without changing feature or reference handling.
        sub = Path(out).with_name(path+".score_lock.json")
        score_file = Path(out).with_name(path+".original_score.json")
        A.dump(q, sub)
        try:
            assert A.digest(path) == q["info"]["archive_sha256"]
            F.evaluate(sub, A.digest(sub), score_file)
        except (AssertionError, OSError, ValueError, KeyError) as e:
            blocked[path] = f"{type(e).__name__}: {e}"
            continue
        v = json.loads(score_file.read_bytes())
        panel[path] = {k:v[k] for k in ("reference","frame_sanity","clock_common_count","scores","info")}
        assert v["scores"]["0.0"]["1/all"]["n"]==sum(q["info"]["contexts"])
        # Original scorer reports nominal on all and the two nonzero shifts on
        # their all-offset common support. Recompute only the matched nominal
        # summary to make the clock comparison denominator identical.
        F.bind_gn(path)
        with zipfile.ZipFile(path) as z:
            g,pg,_,_,ll,_ = H.archive_inputs(z)
            rt,rll,_ = H.ref(z,H.GT)
            rp = H.xy(rll,ll[0])
        rows=[]
        for r in q["forecasts"]:
            t=r["s"]+12*H.NS
            if not all(H.brackets(rt,t+k,A.GAP) for k in (-H.NS//4,0,H.NS//4)): continue
            ia,ib=r["endpoint_indices"]; u=pg[ib]-pg[ia]; L=np.linalg.norm(u)
            rows.append(dict(r,y=int(A.target(rt,rp,t,pg[ia],u/L)<=L/2)))
        matched=A.score_rows(rows)
        assert matched["1/all"]["n"] == matched["-1/all"]["n"] == v["clock_common_count"]
        panel[path]["matched_nominal_clock"] = matched
    def summary(context):
        out2={}
        for s in (-1,1):
            groups=[p["scores"]["0.0"][f"{s}/{context}"] for p in panel.values()]
            groups=[g for g in groups if g["n"]]
            if not groups: continue
            out2[str(s)] = dict(walks=len(groups),windows=sum(g["n"] for g in groups))
            for key in ("brier","log_score"):
                v={name:np.mean([g["forecasts"][name][key] for g in groups],axis=0).tolist()
                   for name in ("revisions","prevalence","endpoint_speed")}
                v["restore_minus_coarse"]=[v["revisions"][i]-v["revisions"][0] for i in (1,2)]
                out2[str(s)][key]=v
        return out2
    A.dump(dict(combined_lock_sha256=want, bindings=d["bindings"], panel=panel,blocked=blocked,
                equal_walk_nominal={"all":summary("all"),"lower":summary(0)},
                scope="outcome-blind, covariate-informed archive evaluation; no distinct-participant, pace interaction, or metro claim",
                numpy_version=np.__version__),out)

if __name__=="__main__":
    {"freeze":freeze,"score":score}[sys.argv[1]](*sys.argv[2:])

