"""Inspect time and mask availability; do not read evaluation target values."""
from collections import Counter, defaultdict
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import re
import struct
import sys
from zipfile import ZipFile
from pmsd.design import Grid, block, offsets

d=Path(sys.argv[1]); archive=d/'archive.zip'
assert sha256(archive.read_bytes()).hexdigest()=='7119639b2a1ada85ead81c22dbeae4656d906f87f4296786f4483a9b2b0a1fd1'
with ZipFile(archive) as z:
    name,=[n for n in z.namelist() if n.endswith('/HKB43.zip')]
    with ZipFile(BytesIO(z.read(name))) as q:
        gn=q.read('HKB43_ublox.ubx'); imu=q.read('HKB43_sti.csv')
        raw_b=[round(float(line.split(b',',1)[0])*1e9) for line in imu.splitlines() if line.strip()]
gps_utc=defaultdict(set)
at=0
while (i:=gn.find(b'\xb5\x62',at))>=0:
    if i+8>len(gn): break
    k,m,n=struct.unpack_from('<BBH',gn,i+2); end=i+8+n
    aa=bb=0
    for t in gn[i+2:end-2]:
        aa=(aa+t)&255;bb=(bb+aa)&255
    if gn[end-2:end]!=bytes((aa,bb)):
        at=i+2; continue
    at=end
    if (k,m,n)!=(1,0x21,20): continue
    tow,_,nano,_,_,_,hh,mm,ss,valid=struct.unpack_from('<IIiH6B',gn,i+6)
    if valid&7==7:
        utc=((hh*3600+mm*60+ss)*1000+round(nano/1e6))%86400000
        gps_utc[utc].add(tow)
fixes=[]
gga=Counter()
for row in re.findall(rb'\$[A-Z]{2}GGA,[^\r\n$]*?\*[0-9A-Fa-f]{2}',gn):
    body,cs=row[1:].split(b'*')
    chk=0
    for t in body: chk^=t
    if chk!=int(cs,16): continue
    x=body.split(b',')
    if len(x)<7 or not x[1] or not x[6]: continue
    gga['valid_sentence']+=1
    if int(x[6])==0 or not x[2] or not x[4]: continue
    gga['has_fix']+=1
    ts=x[1]; ms=(int(ts[:2])*3600+int(ts[2:4])*60)*1000+round(1000*float(ts[4:]))
    if len(gps_utc[ms])==1:
        fixes.append(next(iter(gps_utc[ms]))*1_000_000)
    elif len(gps_utc[ms])>1:
        gga['ambiguous']+=1
    else:
        gga['no_utc_key']+=1
with ZipFile(archive) as z:
    manual,=[n for n in z.namelist() if n.lower().endswith('track4_ipin2020competition.pdf')]
    pdf=z.read(manual)
assert sha256(pdf).hexdigest()=='6752431f7268b94ce15c0e6521bccd87e2d7d82f09dcd4011fb48724d4606e0b'
import subprocess
t=subprocess.run(['pdftotext','-layout','-','-'],input=pdf,capture_output=True,check=True).stdout.decode('utf-8')
start=t.index('   Key Point       GPS Time')
stop=t.index('GPS time of week being',start)
ids={}
for l in t[start:stop].splitlines():
    if re.fullmatch(r'\s*\d+\s+\d{9}(?:\s+\d+\s+\d{9}){1,2}\s*',l):
        v=list(map(int,l.split()))
        ids.update(dict(zip(v[::2],v[1::2])))
assert sorted(ids)==list(range(1,69))
from bisect import bisect_left,bisect_right
ca=Counter()
A=sorted(set(fixes)); B=sorted(raw_b)
def clip(seq,low,high):
    return seq[bisect_left(seq,low):bisect_left(seq,high)]
def has_near(seq,at):
    return bisect_right(seq,at+1_000_000_000)>bisect_left(seq,at-1_000_000_000)
for j,tow in ids.items():
    if j==1: continue
    mid=tow*1_000_000;a=mid-12_000_000_000;b=mid+12_000_000_000
    if not (has_near(A,a) and has_near(A,b)):continue
    ca['position_near_both_nominal_boundaries_1s']+=1
    grid=Grid(a,b,1_000_000_000)
    aa={k:[] for k in grid.domain};bb={k:[] for k in grid.domain}
    for v,lst in ((A,aa),(B,bb)):
        for z in clip(v,a,b):
            k=grid.index(z)
            if k in lst:lst[k].append(())
    if not (aa[grid.q] and bb[grid.q]):continue
    ca['plus_native_A_B_occupied_query_cell']+=1
    r=offsets(grid,block(grid,10),bb)
    if r:ca['plus_equal_B_budget_admissible_shift']+=1
    if any(-k in r for k in r):ca['plus_mirrored_signed_shift']+=1
out=dict(outer_sha256=sha256(archive.read_bytes()).hexdigest(),no_reference_coordinates_opened=True,
    native_inertial_rows=len(B),nmea_gga=dict(gga),unique_tow_fixes=len(A),
    checkpoint_nominal_count=67,input_only_ceiling_not_final_eligible=dict(ca))
(d/'input_only_support.json').write_text(json.dumps(out,indent=2)+'\n'); print(out)
