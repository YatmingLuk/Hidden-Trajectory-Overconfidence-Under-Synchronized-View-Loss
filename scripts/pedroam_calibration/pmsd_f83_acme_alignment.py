"""Check ACME CMU release metadata, camera pairing and QR-clock candidates."""
import argparse
import datetime
from hashlib import sha256
import json
from pathlib import Path
from statistics import median
import subprocess
import tomllib
from zipfile import ZipFile

NAMES=('326-1','326-2')
REVISION='a0f117c11a1aee25413da95cf8612f5f8209c171'
PIPELINE_REVISION='8ec39f0adce6bc24ea8ac805915b2b966cd93fcf'


def video_info(p):
    out=subprocess.check_output(['ffprobe','-v','error','-select_streams','v:0',
        '-show_entries','stream=width,height,avg_frame_rate,nb_frames:format=duration:format_tags=creation_time',
        '-of','json',str(p)],text=True)
    return json.loads(out)


def run(root):
    qrs={v:[] for v in NAMES}
    for line in (root/'codes.tsv').read_text().splitlines():
        directory,filename,t=line.split()
        n=(int(Path(filename).stem)-1)*3
        qrs[directory.removesuffix('.qr')].append((n,float(t)))
    with ZipFile(root/'sample.zip') as z:
        assert z.testzip() is None
        n=z.namelist()
        ts=list(map(float,z.read(next(x for x in n if x.endswith('timestamps.txt'))).splitlines()))
        assert all(t<u for t,u in zip(ts,ts[1:]))
        tracks=json.loads(z.read(next(x for x in n if x.endswith('tracks.json'))))
        pts=sum(x.endswith('.pcd') for x in n)
        rgb=sum(x.endswith('.jpg') for x in n)
        assert rgb==pts==len(tracks)==len(ts)
    one={}
    for name in NAMES:
        metadata=video_info(root/(name+'.ext'))
        assert metadata['streams'][0]['avg_frame_rate']=='30000/1001'
        dur=float(metadata['format']['duration'])
        offsets=[s-i*1001/30000 for i,s in qrs[name]]
        t0=median(offsets)
        d=tomllib.loads((root/(name+'.toml')).read_text())
        tracks_with_index=[r for r in d.values() if 'frame_number' in r]
        balanced=[r for r in tracks_with_index if len(r['frame_number'])==len(r['trajectories'])]
        last=max(max(r['frame_number']) for r in tracks_with_index)
        one[name]=dict(video=metadata,
                       toml_tracks_with_explicit_frame_indices=len(tracks_with_index),
                       toml_tracks_mismatched_index_coordinate_counts=len(tracks_with_index)-len(balanced),
                       toml_last_compatible_index=max(max(r['frame_number']) for r in balanced),
                       toml_indexed_positions=sum(len(r['frame_number']) for r in tracks_with_index),
                       toml_last_index=last,toml_last_nominal_s=last/10,
                       qr_frames=len(offsets),qr_unique_display_values=len({s for i,s in qrs[name]}),
                       qr_frame_zero_proxy_utc=datetime.datetime.fromtimestamp(t0,datetime.timezone.utc).isoformat(),
                       qr_proxy_peak_to_peak_ms=1000*(max(offsets)-min(offsets)),
                       onboard_candidate_relative_s=[ts[0]-t0,ts[-1]-t0],
                       onboard_span_inside_proxy_video=t0<=ts[0]<=ts[-1]<=t0+dur)
    for v in NAMES:
        dur=float(one[v]['video']['format']['duration'])
        one[v]['video_end_minus_same_name_label_end_s']=dur-one[v]['toml_last_nominal_s']
        other=next(w for w in NAMES if w!=v)
        one[v]['video_end_minus_crossed_label_end_s']=dur-one[other]['toml_last_nominal_s']
    p=[root/'sample.zip',root/'326-2.target']
    p += [root/(v+ext) for v in NAMES for ext in ('.H','.ext','.toml')]
    return dict(dataset_revision=REVISION,publisher_code_revision=PIPELINE_REVISION,
                sha256={f.name:sha256(f.read_bytes()).hexdigest() for f in p},
                onboard=dict(rgb_count=rgb,lidar_count=pts,paired_sample_span_s=ts[-1]-ts[0]),
                records=one, final_matched_pedestrian_score_count=0)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    a.output.write_text(json.dumps(run(a.root),indent=2,allow_nan=False)+'\n')
