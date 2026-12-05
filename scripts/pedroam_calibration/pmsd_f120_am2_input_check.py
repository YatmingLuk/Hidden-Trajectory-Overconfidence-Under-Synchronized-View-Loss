"""F120 screening of the separate AM2 session; reads only P02 phone streams and GT time/valid flags."""
import argparse,csv,hashlib,json,zipfile
from decimal import Decimal
from pathlib import Path
from scripts.pmsd_pedroam_clock_crosscheck import load
from scripts.pmsd_pedroam_calibration_support import text

def run(path):
    p="P02"
    # Upstream method uses only unique shared fixes by rounded coordinate,
    # with no spatial error scoring or lag search.
    check={k:load(path,p,k,8) for k in ("gps","flp")}
    with zipfile.ZipFile(path) as z:
        paths=[v for v in z.namelist() if v.startswith("phones/"+p+"/gnsslogger/") and v.endswith(".txt")]
        assert len(paths)==1 and "2026_04_22_11_44_27" in paths[0]
        keys=[paths[0],f"phones/{p}/sensorlogger/Location.csv",
              f"phones/{p}/sensorlogger/AccelerometerUncalibrated.csv",
              f"reference/{p}/trajectory-gt.csv"]
        with text(z,keys[-1]) as f:
            r=[(Decimal(row["observation_utc_seconds"]),row["gt_valid"].lower() in {"true","1","1.0"})
                 for row in csv.DictReader(f)]
        assert all(b[0]>a[0] for a,b in zip(r,r[1:]))
        member_hashes={k:hashlib.file_digest(z.open(k),"sha256").hexdigest() for k in keys}
    with path.open("rb") as f: h=hashlib.file_digest(f,"sha256").hexdigest()
    return dict(session="0422-AM2-2026",scope="input/clock and reference flags only; separate F50 P02 PM untouched",
        archive_sha256=h,members_sha256=member_hashes,ref_rows=len(r),ref_rows_valid=sum(ok for _,ok in r),
        reference_span_s=float(r[-1][0]-r[0][0]),phone_clock=check,
        reference_position_values_parsed=False)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("archive",type=Path);p.add_argument("out",type=Path);a=p.parse_args()
    a.out.write_text(json.dumps(run(a.archive),sort_keys=True,separators=(",",":"),allow_nan=False)+"\n")
if __name__=="__main__":main()
