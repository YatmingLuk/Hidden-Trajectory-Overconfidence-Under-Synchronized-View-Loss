"""CRC range read and label-provenance screen for Hannover stereo clips."""
import argparse
from bisect import bisect_left
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
from statistics import median
import json
import re
import struct
import subprocess
from tempfile import TemporaryFile
from zipfile import ZipFile
import zlib

URL = 'https://data.uni-hannover.de/vault/icsens/nguyen/multi-view-pedestrian-tracking'
VIEWS = (1,2,3)
SEQS = tuple(f'{i:04d}' for i in range(10))


def archive(root,i):
    p=root/f'view{i}.central'
    h=root/f'view{i}.central.headers'
    if not p.exists():
        subprocess.run(['curl','-fsSL','--max-time','20','--max-filesize','500000',
            '-D',str(h),'-r','-500000',f'{URL}/view{i}.zip','-o',str(p)],check=True)
    m=re.search(r'bytes (\d+)-(\d+)/(\d+)',h.read_text(),re.I)
    a,b,n=map(int,m.groups()); assert b==n-1 and n-a==p.stat().st_size
    with TemporaryFile() as f:
        f.seek(a); f.write(p.read_bytes()); f.flush()
        with ZipFile(f) as z: info={q.filename:q for q in z.infolist()}
    return info,n


def member(root,i,q,total):
    local=root/q.filename
    if local.exists():
        data=local.read_bytes()
    else:
        k=q.header_offset; end=k+q.compress_size+512-1
        with TemporaryFile() as h:
            raw=subprocess.check_output(['curl','-fsSL','--max-time','25','--max-filesize',
                str(end-k+1),'-r',f'{k}-{end}','-D',f'/proc/self/fd/{h.fileno()}',
                f'{URL}/view{i}.zip'],pass_fds=(h.fileno(),))
            h.seek(0); assert f'bytes {k}-{end}/{total}' in h.read().decode().lower()
        assert raw[:4]==b'PK\x03\x04'
        a,b=struct.unpack_from('<HH',raw,26)
        assert raw[30:30+a].decode()==q.filename
        p=30+a+b; payload=raw[p:p+q.compress_size]
        assert q.compress_type in (0,8)
        data=zlib.decompress(payload,-15) if q.compress_type==8 else payload
        local.parent.mkdir(parents=True,exist_ok=True); local.write_bytes(data)
    assert len(data)==q.file_size and zlib.crc32(data)==q.CRC
    return data


def filekeys(info,i,seq,side):
    return sorted(q for q in info if q.startswith(f'view{i}/{seq}/{side}/') and q.endswith('.png'))


def nearest(t,a):
    j=bisect_left(a,t); return min(range(max(0,j-1),min(j+1,len(a))),key=lambda k:(abs(a[k]-t),k))


def scan(root, sample_images=False):
    models={i:archive(root,i) for i in VIEWS}
    l=root/'ground_truth.zip'
    names=defaultdict(list); annotation=defaultdict(lambda:defaultdict(set))
    with ZipFile(l) as z:
        for n in z.namelist():
            if re.fullmatch(r'ground_truth/view[123]/[0-9]{4}\.txt',n):
                raw=z.read(n)
                names[sha256(raw).hexdigest()].append(n)
                for line in raw.decode().splitlines():
                    fr,ped,*_ = line.split()
                    annotation[n][int(fr)].add(int(ped))
    dup=[v for v in names.values() if len(v)>1]
    labels={i:sorted(n.split('/')[-1][:4] for v in names.values() for n in v if n.startswith(f'ground_truth/view{i}/')) for i in VIEWS}
    files={(i,s):f'view{i}/{s}/time_stamp.csv' for i in VIEWS for s in SEQS}
    present={i: [s for s in SEQS if files[i,s] in models[i][0]] for i in VIEWS}
    common=sorted(set.intersection(*(set(present[i]) for i in VIEWS)))
    def clock(i_s):
        i,s=i_s; m,n=models[i]; key=files[i,s]
        data=member(root,i,m[key],n)
        ts=list(map(Decimal,data.decode().splitlines()))
        left,right=(filekeys(m,i,s,side) for side in ('left','right'))
        assert len(left)==len(ts)==len(right) and all(x<y for x,y in zip(ts,ts[1:]))
        assert [Path(x).name for x in left]==[Path(x).name for x in right]
        assert all(int(Path(path).stem)==j for j,path in enumerate(left))
        return i,s,ts,sha256(data).hexdigest()
    with ThreadPoolExecutor(max_workers=8) as e:
        clocks={(i,s):(t,h) for i,s,t,h in e.map(clock,itertools_product(common))}
    rows={}; candidates=[]; shared_id_candidates=[]
    for s in common:
        seq=[clocks[i,s][0] for i in VIEWS]; a=seq[0]
        d={}; links={}
        for i,v in zip((2,3),seq[1:]):
            nearest_ids=[nearest(t,v) for t in a]
            links[i]=nearest_ids; delta=[(v[j]-t)*1000 for j,t in zip(nearest_ids,a)]
            d[i]=dict(signed_median_ms=float(median(delta)),abs_median_ms=float(median(map(abs,delta))),
                      max_abs_ms=float(max(map(abs,delta))),count_abs_le_50=sum(abs(x)<=50 for x in delta))
        cnt=0; id_cnt=0
        for j in range(len(a)-40):
            q=list(range(j,j+41,5)); m={i:[links[i][k] for k in q] for i in (2,3)}
            if any(len(set(m[i]))!=9 for i in m): continue
            off=[[float((seq[i-1][v]-a[k])*1000) for k,v in zip(q,m[i])] for i in (2,3)]
            w=max(abs(x) for ds in off for x in ds)
            if w>50: continue
            cnt+=1
            if s in labels[1] and s in labels[2] and all(not any(f'view{i}/{s}.txt' in n for n in group) for group in dup for i in (1,2)):
                candidate=(w,s,j,{'1':q,'2':m[2],'3':m[3]},off)
                candidates.append(candidate)
                matched=set.intersection(*[annotation[f'ground_truth/view{i}/{s}.txt'][ids[k]]
                        for i,ids in ((1,q),(2,m[2])) for k in (0,4,8)])
                if matched:
                    id_cnt+=1
                    shared_id_candidates.append((*candidate,len(matched)))
        rows[s]=dict(rows=[len(v) for v in seq],clock_sha256=[clocks[i,s][1] for i in VIEWS],
                     relative_to_view1=d,clock_valid_candidate_windows=cnt, candidate_windows_with_shared_annotation_id=id_cnt)
    def describe(row):
        w,s,j,idx,deltas,*ids=row
        paths={str(i):[filekeys(models[i][0],i,s,'left')[x] for x in idx[str(i)]] for i in VIEWS}
        return dict(sequence=s,first_view1_row=j,view_rows=idx,delta_ms=deltas,
                    max_abs_ms=w,left_paths=paths,
                    common_annotation_ids=ids[0] if ids else None)
    image_checks=None
    if sample_images:
        selected=describe(min(shared_id_candidates))['left_paths']
        keys=[selected[str(i)][j] for i in VIEWS for j in (0,4,8)]
        keys.append(selected['3'][4].replace('/left/','/right/'))
        def image_check(k):
            i=int(k[4]); m,n=models[i]; d=member(root,i,m[k],n)
            assert d[:8]==b'\x89PNG\r\n\x1a\n' and d[12:16]==b'IHDR'
            return k,dict(sha256=sha256(d).hexdigest(), size_pixels=struct.unpack_from('>2I',d,16))
        with ThreadPoolExecutor(max_workers=8) as e:
            image_checks=dict(e.map(image_check,keys))
    return dict(sequence_inventory=present,common=common,labels=labels,duplicate_label_groups=dup,
                ground_truth_sha256=sha256(l.read_bytes()).hexdigest(),per_sequence=rows,
                temporal_only_selection=describe(min(candidates)),
                temporal_plus_shared_id_selection=describe(min(shared_id_candidates)),
                image_checks=image_checks, scope='Clocks, archive labels and sampled pixels only; independent 3D midpoint has not been validated.')


def itertools_product(common):
    return [(i,s) for i in VIEWS for s in common]


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive-dir',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--sample-images',action='store_true')
    a=p.parse_args()
    a.output.write_text(json.dumps(scan(a.archive_dir,a.sample_images),indent=2)+'\n')
