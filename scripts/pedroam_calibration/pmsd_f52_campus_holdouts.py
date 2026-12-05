"""Apply the unchanged F51 screen and three frozen pads to the two Aug 11 campus passes."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from pmsd.remote_zip import fetch_ranges
from scripts.pedroam_calibration.pmsd_f51_handheld_holdouts import (
    ARCHIVE_API, BASE, PREFIX, S2, SIZE, digest, evaluate, panel, read,
)

MEMBERS = {
    name: (f"{PREFIX}/{S2}/raw/log_{phone}.txt",
           f"{PREFIX}/{S2}/_reference/rover/NMND17420010S_2023-08-11_{rover}.pos")
    for name, phone, rover in (
        ("samsung_a52", "SamsungA52_20230811101903", "07-29-33"),
        ("oneplus_nord2", "OnePlusNord2_20230811103018", "07-40-20"),
    )
}

def dump(out, data):
    out.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")

def source(root, download):
    census = read(BASE/"results/round05_tampere_cohort.json")
    names = [filename for pair in MEMBERS.values() for filename in pair]
    checks = {x["path"]: x for x in census["source"]["member_checks"] if x["path"] in names}
    assert set(checks) == set(names)
    for phone, rover in MEMBERS.values():
        assert census["streams"][Path(phone).name]["accepted_reference"] == Path(rover).name
    if download:
        pulled = fetch_ranges(ARCHIVE_API, SIZE, names, root, max_bytes=100*1024**2)["member_checks"]
        assert {x["path"]: x for x in pulled} == checks
    for member in checks.values():
        assert digest(root/member["path"]) == member["sha256"]
    return checks

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--vienna", type=Path)
    p.add_argument("--download", action="store_true")
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    dump(a.out/"F52_registration.json", {
        "date": "2023-08-11",
        "assessment_only": MEMBERS,
        "design": "F51 unchanged; same campus route different walks/date from F51; date shared with historical S3/S4, not a new independent day relative to F48",
        "parameter_selection": "none",
        "planned_comparisons": ["s1", "s1_p04", "three_block"],
    })
    checks = source(a.raw, a.download)
    inputs, audits = {}, {}
    for k, (phone, rover) in MEMBERS.items():
        inputs[k], audits[k] = panel(a.raw, phone, rover)
        for metric in ("attempts", "admitted", "signed_offsets"):
            audits[k]["counts"].setdefault(metric, 0)
    dump(a.out/"F52_support.json", {"members": checks, "panels": audits})
    print(json.dumps(audits, indent=2), flush=True)
    if a.vienna and any(inputs.values()):
        with TemporaryDirectory(dir=a.out) as loc:
            evaluate(inputs, a.vienna, Path(loc))
            (Path(loc)/"F51_grouped.csv").replace(a.out/"F52_grouped.csv")

if __name__ == "__main__":
    main()
