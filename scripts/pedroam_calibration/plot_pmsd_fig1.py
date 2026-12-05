"""Render Fig. 1 from the previously released F146/F147 aggregates only."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from statistics import mean

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

SPECS = [
    ("Hong Kong", "F146_pilot_a_archival.json", "0885e29862ff4754e7ad504df2f9aa8ffe8ac40031b67f18086b4397b1dbfc14",
     "panel", ("Apr21-PM.zip", "Apr23-AM.zip", "Apr23-PM.zip", "Apr22-AM2.zip"), "H"),
    ("Vienna", "F147_instrumented.json", "90b6d96a25421f95c82b3e1dd494bf5acff721bc715a063a528cea6b72c1d8b5",
     "walks", ("backpack02", "backpack03", "forest10", "forest14"), "V"),
]
CLOCKS = ("-0.25", "0.0", "0.25")
COLORS = ("#007a84", "#9c3b20", "#433d85")

def extract(folder):
    rows, labels = [], {}
    for group, file, digest, key, ids, prefix in SPECS:
        raw = (folder / file).read_bytes()
        assert hashlib.sha256(raw).hexdigest() == digest, file
        blob = json.loads(raw)[key]
        for i, walk in enumerate(ids, 1):
            w, wid = blob[walk], f"{prefix}{i}"
            if prefix == "H":
                maps = {"nominal": w["scores"]["0.0"], **w["scores"]}
                maps["0.0"] = w["matched_nominal_clock"]
            else:
                maps = {"nominal": w["nominal"], **w["clock_common"]}
            labels[wid] = (maps["nominal"]["-1/all"]["n"], maps["0.0"]["-1/all"]["n"])
            for clock, m in maps.items():
                expected_n = labels[wid][clock != "nominal"]
                for sign in (-1, 1):
                    z = m[f"{sign}/all"]
                    assert z["n"] == expected_n
                    f = z["forecasts"]
                    for idx, arm in enumerate(("restored_1", "restored_2"), 1):
                        row = dict(panel=group, walk=wid, source_key=walk, clock=clock,
                                   n=z["n"], sign=sign, arm=arm)
                        for metric in ("brier", "log_score"):
                            coarse, rich = f["revisions"][metric][0], f["revisions"][metric][idx]
                            row.update({f"{metric}_rich": rich, f"{metric}_coarse": coarse,
                                        f"{metric}_d_coarse": rich - coarse})
                            for baseline in ("prevalence", "endpoint_speed"):
                                vals = f[baseline][metric]
                                assert max(vals) - min(vals) < 1e-12
                                row[f"{metric}_d_{baseline}"] = rich - vals[0]
                        rows.append(row)
    return rows, labels

def plot(rows, labels, out):
    plt.rcParams.update({"font.size": 9.5, "font.family": "DejaVu Sans", "svg.fonttype": "none",
                         "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(10, 7.15), layout="constrained")
    gs = fig.add_gridspec(2, 2, height_ratios=[2.25, 1.05])
    a, b, c = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])
    fig.suptitle("Forecast skill and the value of restoring observations separate", fontsize=16, weight="bold")
    nominal = [r for r in rows if r["clock"] == "nominal"]
    ys = [0, 1, 2, 3, 4.45, 5.45, 6.45, 7.45]
    for ax, title, xl in [(a, "a  Frozen forecast vs. simple baselines", "Rich minus baseline Brier"),
                          (b, "b  Same-window value of restored IMU data", "Rich minus coarse Brier")]:
        ax.axvline(0, c="#222222", lw=0.9)
        ax.axhline(3.73, c="#b8bdc4", lw=0.8)
        ax.axhspan(-0.5, 3.5, color="#eef6f7", zorder=0)
        ax.axhspan(3.95, 7.95, color="#f6f5f2", zorder=0)
        ax.set(ylim=(7.95, -0.5), xlabel=xl + "  (×10⁻³)", yticks=ys)
        ax.set_title(title, loc="left", weight="bold", pad=10)
        ax.grid(axis="x", color="#e0e4e9", linewidth=0.65)
    a.set_yticklabels([f"{w} | {labels[w][0]}" for w in labels])
    a.set_ylabel("Hong Kong (H) / Vienna (V) • nominal windows")
    b.set_yticklabels([])
    def strip(ax, vals, y, color, markers):
        ax.hlines(y, min(vals), max(vals), color=color, alpha=0.75, linewidth=1.1, zorder=2)
        for k, (v, marker) in enumerate(zip(vals, markers)):
            ax.plot(v, y + (-.09 if k < 2 else .09), marker=marker, ms=5, mfc="white" if k % 2 else color,
                    mec=color, mew=.95, ls="", zorder=3)
    for wid, y in zip(labels, ys):
        rr = [r for r in nominal if r["walk"] == wid]
        mk = ["o", "o", "^", "^"]
        for k, key in enumerate(("prevalence", "endpoint_speed")):
            strip(a, [r[f"brier_d_{key}"] * 1e3 for r in rr], y + (-.19 if k == 0 else .19), COLORS[k], mk)
        strip(b, [r["brier_d_coarse"] * 1e3 for r in rr], y, COLORS[2], mk)
    a.legend(handles=[Line2D([0],[0],color=COLORS[0],label="Source prevalence"),
                      Line2D([0],[0],color=COLORS[1],label="Endpoint speed")], loc="lower right", fontsize=8)
    b.text(.025, .975, "Below zero favors rich", transform=b.transAxes, va="top", fontsize=8)
    c.axhline(0, c="#222222", lw=.9)
    c.grid(axis="y", color="#e0e4e9", linewidth=.65)
    for group, color, xoff in [("Hong Kong", COLORS[0], -.018), ("Vienna", COLORS[1], .018)]:
        for j, co in enumerate(CLOCKS):
            rr = [r for r in rows if r["panel"] == group and r["clock"] == co]
            vals = [1e3 * mean(r["brier_d_coarse"] for r in rr if (r["sign"], r["arm"]) == (s, arm))
                    for s in (-1,1) for arm in ("restored_1", "restored_2")]
            x = float(co) + xoff
            c.vlines(x, min(vals), max(vals), color=color, linewidth=1.2)
            for k, v in enumerate(vals):
                c.plot(x + (-.005 if k < 2 else .005), v, marker="o" if k < 2 else "^",
                       ms=5, mfc="white" if k % 2 else color, mec=color, mew=.95, ls="")
    c.set(title="", xlabel="Reference time shift (ms)", ylabel="Δ Brier (×10⁻³)",
          xlim=(-.33,.33), xticks=[-.25,0,.25], xticklabels=["−250","0","+250"])
    c.set_title("c  Restoration under reference-time sensitivity • equal walk weights", loc="left", weight="bold")
    c.legend(handles=[Line2D([0],[0],color=COLORS[0], label="Hong Kong · 152 windows"),
                      Line2D([0],[0],color=COLORS[1], label="Vienna · 23 windows")], loc="upper right", fontsize=8)
    fig.supxlabel("Circle / triangle: mask sign − / +. Filled / hollow: restored arm 1 / 2. Lines span arms, not confidence intervals.", fontsize=9)
    for ext in ("svg", "png", "pdf"):
        meta = {"Date": None} if ext == "svg" else ({"CreationDate": None} if ext == "pdf" else None)
        fig.savefig(out / f"PMSD_Fig1.{ext}", dpi=230, metadata=meta)
    plt.close(fig)

def main():
    p = argparse.ArgumentParser()
    p.add_argument("aggregates", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    rows, labels = extract(args.aggregates)
    assert len(rows) == 128
    for panel, n, ncommon, n_both in [("Hong Kong",153,152,13),("Vienna",25,23,7)]:
        q = [r for r in rows if r["panel"] == panel and r["sign"] == -1 and r["arm"] == "restored_1"]
        assert sum(r["n"] for r in q if r["clock"]=="nominal")==n
        assert all(sum(r["n"] for r in q if r["clock"]==co)==ncommon for co in CLOCKS)
        both = sum(r["brier_d_coarse"]<0 and r["log_score_d_coarse"]<0 for r in rows
                   if r["panel"]==panel and r["clock"]=="nominal")
        assert both == n_both
        print(panel, n, ncommon, f"{both}/16 both scores improve")
        for co in CLOCKS:
            out = [mean(r["brier_d_coarse"] for r in rows if r["panel"] == panel
                        and r["clock"] == co and r["sign"] == s and r["arm"] == a)
                   for s in (-1,1) for a in ("restored_1", "restored_2")]
            print(co, f"{min(out):+.8f} to {max(out):+.8f}")
    with (args.output / "PMSD_Fig1_scores.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, rows[0])
        writer.writeheader()
        writer.writerows(rows)
    plot(rows, labels, args.output)

if __name__ == "__main__":
    main()
