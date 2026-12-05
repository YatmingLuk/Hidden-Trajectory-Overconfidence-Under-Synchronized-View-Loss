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

def plot(rows, labels, out, qa_module=None):
    from matplotlib import font_manager
    font = "Arial" if any(f.name == "Arial" for f in font_manager.fontManager.ttflist) else "DejaVu Sans"
    plt.rcParams.update({
        "font.size": 8, "font.family": "sans-serif", "font.sans-serif": [font],
        "svg.fonttype": "none", "pdf.fonttype": 42, "text.color": "#222222",
        "axes.labelcolor": "#222222", "axes.spines.top": False,
        "axes.spines.right": False, "axes.linewidth": 0.55,
        "xtick.major.width": 0.55, "ytick.major.width": 0.55,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    })
    ink, neutral, accent = "#20272b", "#7b8388", "#1f697a"
    fig = plt.figure(figsize=(183/25.4, 124/25.4), facecolor="white")
    gs = fig.add_gridspec(2, 2, left=.167, right=.972, top=.875, bottom=.116,
                          height_ratios=[2.45, 1], hspace=.70, wspace=.22)
    a, b, c = fig.add_subplot(gs[0, 0], label="a"), fig.add_subplot(gs[0, 1], label="b"), fig.add_subplot(gs[1, :], label="c")
    nominal = [r for r in rows if r["clock"] == "nominal"]
    ys = [0, 1, 2, 3, 4.7, 5.7, 6.7, 7.7]
    for lab, ax, title, xlabel in (
        ("a", a, "Skill against baselines", "(Rich − baseline) Brier × 1000"),
        ("b", b, "Effect of restoring IMU data", "(Rich − coarse) Brier × 1000"),
        ("c", c, "Reference-time sensitivity", "Reference time shift (ms)"),
    ):
        ax.text(0, 1.25 if lab=="c" else 1.12, lab, weight="bold", fontsize=10,
                transform=ax.transAxes, ha="left", va="bottom")
        ax.text(.069 if lab=="c" else .085, 1.25 if lab=="c" else 1.12, title, weight="bold",
                transform=ax.transAxes, ha="left", va="bottom")
        ax.set_xlabel(xlabel, labelpad=3)
    for ax in (a, b):
        ax.set_ylim(8.15, -1.15)
        ax.set_yticks(ys)
        ax.tick_params(axis="y", length=0, pad=4)
        ax.spines["left"].set_visible(False)
        ax.axvline(0, lw=.65, c="#777e82", zorder=0)
        ax.axhline(3.85, lw=.4, c="#dedfe1", zorder=0)
    a.set_yticklabels([f"{w}  |  {labels[w][0]}" for w in labels])
    a.text(-.015, 1.03, "Walk | windows", transform=a.transAxes, ha="right", va="bottom", fontsize=7)
    b.set_yticklabels([])
    a.set(xlim=(-188, 72), xticks=[-150, -100, -50, 0, 50])
    b.set(xlim=(-3.8, 4.65), xticks=[-3, -2, -1, 0, 1, 2, 3, 4])
    for y, txt in [(-.72, "Hong Kong · handheld"), (4.25, "Vienna · instrumented")]:
        a.text(-183, y, txt, va="center", ha="left", fontsize=7, color=ink, weight="bold")
    for y, txt in [(-.72, "13/16 improved"), (4.25, "7/16 improved")]:
        b.text(-3.67, y, txt, va="center", ha="left", fontsize=7, color=ink)
    def line_point(ax, x, y, v, marker, color, filled):
        ax.plot(x, y, ls="", marker=marker, ms=v, mec=color, mew=.65,
                mfc=color if filled else "white", zorder=3)
    for wid, y in zip(labels, ys):
        rr = [r for r in nominal if r["walk"] == wid]
        for k, base in enumerate(("prevalence", "endpoint_speed")):
            vals = [1e3 * r[f"brier_d_{base}"] for r in rr]
            yy, col, mk = y + (-.18 if k==0 else .18), [ink, neutral][k], ["s","o"][k]
            a.hlines(yy, min(vals), max(vals), color=col, lw=.8)
            line_point(a, mean(vals), yy, 3.3, mk, col, k==0)
        vals = [1e3 * r["brier_d_coarse"] for r in rr]
        b.hlines(y, min(vals), max(vals), color=accent, alpha=.65, lw=.75)
        for k, val in enumerate(vals):
            line_point(b, val, y+(-.13 if k<2 else .13), 3.45,
                       "o" if k<2 else "^", accent, k%2==0)
    a.legend(handles=[Line2D([0],[0], marker="s", color=ink, ms=3.4, label="Prevalence"),
                      Line2D([0],[0], marker="o", mfc="white", color=neutral, ms=3.4, label="Endpoint speed")],
             loc="lower left", bbox_to_anchor=(0, 1.006), frameon=False, ncol=2,
             columnspacing=1.0, handlelength=1.15, borderaxespad=0, fontsize=7)
    b.legend(handles=[Line2D([0],[0], marker="o", color=accent, ls="", ms=3.5, label="Earlier gap"),
                      Line2D([0],[0], marker="^", color=accent, ls="", ms=3.5, label="Later gap")],
             loc="lower left", bbox_to_anchor=(0, 1.006), frameon=False, ncol=2,
             columnspacing=.85, handlelength=1, borderaxespad=0, fontsize=7)
    c.axhline(0, c="#777e82", lw=.65, zorder=0)
    for group, color, xoff, marker in [("Hong Kong", accent, -.019, "o"), ("Vienna", ink, .019, "s")]:
        for co in CLOCKS:
            rr = [r for r in rows if r["panel"] == group and r["clock"] == co]
            vals = [1e3 * mean(r["brier_d_coarse"] for r in rr if (r["sign"], r["arm"]) == (s, arm))
                    for s in (-1,1) for arm in ("restored_1", "restored_2")]
            x = float(co) + xoff
            c.vlines(x, min(vals), max(vals), color=color, lw=.9)
            line_point(c, x, mean(vals), 3.55, marker, color, group=="Hong Kong")
    c.set(ylabel="(Rich − coarse)\nBrier × 1000", xlim=(-.35,.35), ylim=(-1.45,3.03),
          yticks=[-1,0,1,2], xticks=[-.25,0,.25], xticklabels=["−250","0","+250"])
    c.legend(handles=[Line2D([0],[0], marker="o", color=accent, ms=3.5, label="Hong Kong (152 windows)"),
                      Line2D([0],[0], marker="s", mfc="white", color=ink, ms=3.5, label="Vienna (23 windows)")],
             loc="lower left", bbox_to_anchor=(0,1.024), frameon=False, ncol=2,
             columnspacing=1.3, handlelength=1.15, borderaxespad=0, fontsize=7)
    fig.text(.167,.031,"Negative values favor rich inputs. Segments show the range across four arms, not confidence intervals.", fontsize=7)
    fig.canvas.draw()
    if qa_module:
        import importlib.util
        spec = importlib.util.spec_from_file_location("audit_panel_alignment", qa_module)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        module.require_matplotlib_panel_alignment(fig, json_out=out/"PMSD_Fig1_v2_alignment.json")
    fig.savefig(out / "PMSD_Fig1_v2.svg", metadata={"Date": None})
    fig.savefig(out / "PMSD_Fig1_v2.pdf", metadata={"CreationDate": None})
    fig.savefig(out / "PMSD_Fig1_v2.png", dpi=450)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("aggregates", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--qa-module", type=Path)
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
    plot(rows, labels, args.output, args.qa_module)

if __name__ == "__main__":
    main()
