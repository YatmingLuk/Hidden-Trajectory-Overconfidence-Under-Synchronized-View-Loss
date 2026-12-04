"""Verify D04 original media fingerprints and reproducible playback-frame facts."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path

HASHES = {
    "gz.mp4": "f0b3e93d2450a241e50076f0a1151af866239f8ba3e20a9e3e5b44563f104cea",
    "sh-0.jpg": "207bfa228846b7fed3c7eef8bb2a3b3c0079069024d016edcd9e092a6ad02899",
    "sh-1.jpg": "bec89f77e230a5be4473cedb134cd7906235fb087ed41013ce901d153ea64d4c",
    "sh-2.jpg": "6277d072993cf2cf2f960bc0744a8ab20a9ec95db3c12c499e401416a2528218",
    "sh-3.jpg": "cbb42ee3505ec69db6fcfa06dc45db6bd91b7f7a8b079fcb77882b6c83a4cc23",
}
SAMPLES=(272,273,765,810,824,846,860,886,887)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--media-dir",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    out={}
    for name,h in HASHES.items():
        path=a.media_dir/name
        digest=hashlib.sha256(path.read_bytes()).hexdigest()
        if digest!=h:
            raise ValueError(f"changed source {name}: {digest}")
        out[name]={"sha256":digest,"bytes":path.stat().st_size}
    f=subprocess.check_output(["ffprobe","-v","error","-select_streams","v:0",
        "-show_entries","stream=avg_frame_rate,nb_frames:frame=best_effort_timestamp_time",
        "-of","json", str(a.media_dir/"gz.mp4")])
    q=json.loads(f)
    frames=[float(row["best_effort_timestamp_time"]) for row in q["frames"]]
    stream=q["streams"][0]
    sample={str(i):frames[i] for i in SAMPLES}
    assert stream["avg_frame_rate"]=="30/1" and len(frames)==1078
    assert sample["273"]==9.1 and sample["887"]==29.566667
    a.out.write_text(json.dumps(dict(source_fingerprints=out,
        guangzhou_presentation_timestamps_s=sample,shanghai_preview_stride_s=5,
        scope="Encoded playback positions only; no independently timed capture events"),indent=2)+"\n")

if __name__=="__main__":
    main()

