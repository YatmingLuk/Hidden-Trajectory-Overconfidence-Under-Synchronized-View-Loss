"""Bounded, aggregate-only census of all pedestrian Mimir streams in release 8340005."""
import argparse
import json
import re
from collections import defaultdict
from pathlib import Path

from pmsd.remote_zip import fetch_ranges
from pmsd.tampere import run
from scripts.tampere_extract import PREFIX, SIZE, URL

S2 = "S2_dynamic_campus"
S3 = "S3_dynamic_hervanta"
S4 = "S4_dynamic_lake"
LOGS = {
    S2: "GooglePixel7_20230801110405 GooglePixelWatch_20230801110404 OnePlusNord2_20230811103018 SamsungA52_20230811101903 Xiaomi11T_20230801111451".split(),
    S3: "GooglePixel7_20230811141817 GooglePixelWatch_20230811141922 OnePlusNord2_20230811141819 SamsungA52_20230811141745 Xiaomi11_20230811141828".split(),
    S4: "GooglePixel7_20230811150244 GooglePixelWatch_20230811150346 OnePlusNord2_20230811150159 SamsungA52_20230811150240 Xiaomi11_20230811150208".split(),
}
REFS = {
    S2: "2023-08-01_08-14-05 2023-08-01_08-24-35 2023-08-11_07-29-33 2023-08-11_07-40-20".split(),
    S3: ["2023-08-11_12-00-17"],
    S4: ["2023-08-11_12-31-17"],
}

def logs(s):
    return [f"{PREFIX}/{s}/raw/log_{n}.txt" for n in LOGS[s]]

def refs(s):
    return [f"{PREFIX}/{s}/_reference/rover/NMND17420010S_{n}.pos" for n in REFS[s]]

def public_error(e):
    # Do not push raw parser inputs or local paths in exceptions.
    allowed = {
        "insufficient read", "phone GPS UTC not strictly increasing",
        "reference matching ambiguous by declared timebase",
        "unverified RTKLIB GPST format", "reference clock not strictly increasing",
    }
    reason = e.strerror if isinstance(e, OSError) else str(e)
    if not isinstance(e, OSError) and reason not in allowed:
        reason = "unexpected parser error (raw value withheld)"
    return f"{type(e).__name__}: {reason}"

def audit(root):
    results = {}
    groups = defaultdict(list)
    for s in LOGS:
        for member in logs(s):
            p = root / member
            day_match = re.search(r"_(\d{8})\d{6}\.txt$", p.name)
            day = day_match[1]
            r = [root / n for n in refs(s) if day in n.replace("-", "")]
            try:
                result = run(p, r)
            except (ValueError, OSError, IndexError) as e:
                result = {"status": "failed", "error": public_error(e)}
            else:
                result["status"] = "time_matched"
                groups[(s, day, result["accepted_reference"])].append(p.name)
            result["scenario"] = s
            result["date"] = day
            results[p.name] = result
    walks = [
        dict(scenario=s, date=day, reference=r, streams=sorted(names),
             with_supported_windows=sum(bool(results[n]["window_counts"].get("valid_shift", 0)) for n in names))
        for (s, day, r), names in sorted(groups.items())
    ]
    return dict(
        protocol="Round 04 frozen time-only pairing and mask logic; no outcome used for matching.",
        physical_group_rule="One scenario/date/reference group. Do not count multiple devices on a traversal as independent.",
        date_split_possible=len({g["date"] for g in walks if g["with_supported_windows"]}) >= 3,
        participant_split_verified=False,
        walks=walks, streams=results,
    )

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--download", action="store_true")
    a = p.parse_args()
    m = a.raw / "manifest.json"
    if a.download:
        names = [n for s in LOGS for n in refs(s) + logs(s)]
        fetched = fetch_ranges(URL, SIZE, names, a.raw, max_bytes=155 * 1024**2)
        m.write_text(json.dumps(dict(source=URL, license="CC-BY-4.0", **fetched), indent=2) + "\n")
    result = audit(a.raw)
    manifest = json.loads(m.read_text())
    result["source"] = manifest
    a.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(f"Audited {len(result['streams'])} streams; {len(result['walks'])} reference-matched walk groups; "
          f"{manifest['downloaded_bytes']} archive bytes retrieved.")

if __name__ == "__main__":
    main()
