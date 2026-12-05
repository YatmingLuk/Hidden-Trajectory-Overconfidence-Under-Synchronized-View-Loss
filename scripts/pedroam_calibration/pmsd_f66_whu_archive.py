"""Read the two public WHU–Baidu walking packs, aggregate native streams only."""
import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tarfile

FILES = {
    "0804walk": "81831c81fa78e712f986b25d19299f37137696a9395e8456e4f49f5b8f243166",
    "0813walk": "d839cc435ae722dfc0b9d6468f7215bf686e943464506dcc0229eb6ebe33f6b2",
}
RELEASE = "https://github.com/curlyVero/WHU-Baidu-Dataset/releases/tag/v1.0.0"


def log(f):
    fields = {}
    totals, fix, gga = Counter(), Counter(), Counter()
    valid_gps = uncal = 0
    for line in f:
        tag, _, rest = line.rstrip(b"\r\n").partition(b",")
        if tag.startswith(b"#"):
            k = tag[1:].strip()
            if k in (b"Fix", b"UncalAccel", b"NMEA"):
                fields[k] = {name.strip():i for i,name in enumerate(rest.split(b","))}
            continue
        if not rest:
            continue
        totals[tag.decode("ascii",errors="replace")] += 1
        if tag not in fields:
            continue
        h = fields[tag]
        q = rest.split(b",")
        try:
            if tag == b"Fix":
                p = q[h[b"Provider"]].lower()
                fix[p.decode("ascii",errors="replace")] += 1
                lat,lon = [float(q[h[n]]) for n in (b"LatitudeDegrees",b"LongitudeDegrees")]
                if p == b"gps" and q[h[b"MockLocation"]].lower() in (b"0", b"false") and -90 < lat < 90 and -180 < lon < 180:
                    int(q[h[b"UnixTimeMillis"]]); int(q[h[b"elapsedRealtimeNanos"]])
                    valid_gps += 1
            elif tag == b"UncalAccel":
                xyz = [float(q[h[b"UncalAccel"+axis+b"Mps2"]]) for axis in (b"X",b"Y",b"Z")]
                int(q[h[b"elapsedRealtimeNanos"]])
                uncal += int(all(map(math.isfinite,xyz)))
            elif tag == b"NMEA":
                i = q[h[b"Message"]]
                if i.endswith(b"GGA"):
                    gga[q[h[b"Message"]+6].decode("ascii",errors="replace") or "empty"] += 1
        except (IndexError, KeyError, ValueError):
            totals["field_parse_failures"] += 1
    return dict(row_types=dict(totals),fix_provider_counts=dict(fix),
                native_nonmock_gps_fixes=valid_gps, native_finite_uncal_accel=uncal,
                embedded_logger_nmea_gga_fix_qualities=dict(gga))


def inspect(path, label):
    with path.open("rb") as f:
        assert hashlib.file_digest(f,"sha256").hexdigest()==FILES[label]
    rows = []
    media = 0
    other = []
    with subprocess.Popen(["zstd","-dc","--",str(path)],stdout=subprocess.PIPE) as proc:
        with tarfile.open(fileobj=proc.stdout,mode="r|") as t:
            for member in t:
                if not member.isfile():
                    continue
                p=Path(member.name)
                if p.parent.name=="log" and p.suffix==".txt":
                    q=log(t.extractfile(member))
                    rows.append(dict(sensor_log_index=len(rows)+1,bytes=member.size,**q))
                elif p.parent.name=="fig" and p.suffix.lower() in {".jpg",".png"}:
                    media+=1
                else:
                    other.append(p.suffix)
        # Consume the last zero padding so the decompressor isn't interrupted.
        while proc.stdout.read(1<<20):
            pass
        if proc.wait()!=0:
            raise RuntimeError("zstd did not finish successfully")
    assert not other
    return dict(archive_bytes=path.stat().st_size,sha256=FILES[label],collection_images=media,
                sensor_logs=rows,other_regular_members=len(other),
                independently_identified_reference_members=0)


def main():
    a=argparse.ArgumentParser(description=__doc__)
    for k in (*FILES,"out"):
        a.add_argument("--"+k,type=Path,required=True)
    p=a.parse_args()
    o={k:inspect(getattr(p,k),k) for k in FILES}
    r=[s for x in o.values() for s in x["sensor_logs"]]
    out=dict(release=RELEASE,batches=o,logs_with_both_native_streams=sum(
        v["native_nonmock_gps_fixes"]>0 and v["native_finite_uncal_accel"]>0 for v in r),
        total_sensor_logs=len(r),qualified_new_walks=0,
        evidence_scope="No independent rover reference or linked timing file in the verified release packs. Inline Android NMEA is a phone logger output.")
    p.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
