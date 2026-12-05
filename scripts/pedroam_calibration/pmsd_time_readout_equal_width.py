"""Rescore unchanged source-fold neural medians at prespecified common widths."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import torch

from scripts.pedroam_calibration import pmsd_time_readout_source as src

SOURCE_SHA = "e7b7a76772b4c2ff97f5005eec8e9c6c9a41a7f6b87869936df0c732557788ce"
RAW_SHA = "2f9aef9dedf99218ff69cac1cfe4765adf8e9a962a4c8285aa5143408c288691"
WIDTHS = (1., 2., 4.10, 8., 20.40605848985106)
MAIN = 4.10
METRICS = ("coverage", "width_m", "center_mae_m", "interval_score_m", "miss_penalty_m")


def digest(b):
    return hashlib.sha256(b).hexdigest()


def mean(rows):
    return {key: sum(x[key] for x in rows) / len(rows) for key in METRICS}


def score(q, y, w):
    mid = q[:, 1].astype(np.float64)
    band = np.stack((mid-w/2, mid, mid+w/2), axis=-1)
    m = src.metrics(band, y)
    miss = float(np.mean(20 * np.maximum(np.abs(mid-y)-w/2, 0)))
    np.testing.assert_allclose(m["interval_score_m"], w + miss, rtol=0, atol=1e-11)
    assert abs(m["width_m"]-w) < 1e-12
    return {**m, "miss_penalty_m": miss}


def run(raw, root):
    assert digest(Path(src.__file__).read_bytes()) == SOURCE_SHA
    archived = root / "results/pedroam_calibration/ML_TIME_READOUT_SOURCE.json"
    assert digest(archived.read_bytes()) == RAW_SHA
    previous = json.loads(archived.read_bytes())
    captured = []
    original = src.fit

    def retrieve(train, held, seed, variant):
        q, y, flipped = original(train, held, seed, variant)
        captured.append((held, seed, variant, q, y))
        return q, y, flipped

    src.fit = retrieve
    try:
        raw_check = src.run(raw, root)
    finally:
        src.fit = original
    assert raw_check == previous, "The published raw scores did not reproduce exactly"
    assert len(captured) == len(previous["results"]) == 27
    report = []
    for (held, seed, variant, q, y), record in zip(captured, previous["results"]):
        assert seed == record["seed"] and variant == record["variant"]
        for key, raw_group in record["groups"].items():
            sign, arm = key.split("/")
            ix = [i for i,r in enumerate(held) if r[1:3] == (int(sign),arm)]
            assert len(ix) == raw_group["n"] == previous["source_windows"][record["rig"]]
            assert src.metrics(q[ix], y[ix]) == raw_group
            for w in WIDTHS:
                m = score(q[ix], y[ix], w)
                np.testing.assert_allclose(m["center_mae_m"], raw_group["center_mae_m"], rtol=0, atol=2e-6)
                report.append(dict(rig=record["rig"],seed=seed,variant=variant,sign=int(sign),arm=arm,width=w,**m))
    assert len(report) == 540
    # Each rig has the same number of seeds/arms, hence each rig has equal summary weight.
    summaries = {}
    for w in WIDTHS:
        for panel in (*src.WALKS, "equal_rig"):
            for branch in ("all", "-1/sync", "-1/shift", "1/sync", "1/shift"):
                records = [x for x in report if x["width"] == w and (panel=="equal_rig" or panel==x["rig"])
                           and (branch=="all" or branch==f'{x["sign"]}/{x["arm"]}')]
                summaries[f"{w}/{panel}/{branch}"] = {v: mean([x for x in records if x["variant"]==v])
                                                      for v in src.VARIANTS}
    return dict(scope="source-development replay, no external holdout or field scores",
                source_aggregate_sha256=RAW_SHA, source_code_sha256=SOURCE_SHA,
                selected_width_m=MAIN, fixed_full_widths_m=WIDTHS, physical_windows=previous["source_windows"],
                raw_exact_reproduction=True, summaries=summaries, groups=report)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("raw",type=Path)
    p.add_argument("output",type=Path)
    a = p.parse_args()
    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    result = run(a.raw, Path(__file__).resolve().parents[2])
    a.output.write_text(json.dumps(result, sort_keys=True, separators=(",",":"), allow_nan=False)+"\n")


if __name__ == "__main__":
    main()

