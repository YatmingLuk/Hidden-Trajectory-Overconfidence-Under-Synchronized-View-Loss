"""Public ZIP fixed byte ranges: no video persisted, no full member CRC claim."""
import argparse, hashlib, io, json, struct, zlib
from decimal import Decimal
from pathlib import Path
import numpy as np
from pmsd.ros1_extract import extract
from scripts.gvio_range_audit import URL,get
BAG_HEADER_OFFSET=184013
EXPECTED_REFERENCE_SHA='8b6f992b5565ccbcbc68e1ad20f79e0904171a3d3bc3addebc3e04f25d19e190'

def audit(reference,mb,save_prefix=None,read_prefix=None):
    rb=reference.read_bytes()
    assert hashlib.sha256(rb).hexdigest()==EXPECTED_REFERENCE_SHA
    stamps=[];positions=[]
    for line in rb.decode().splitlines():
        if not line or line.startswith('#'):continue
        cols=line.split()
        if len(cols)!=8:raise ValueError('unexpected TUM reference format')
        stamps.append(int(Decimal(cols[0])*10**9));positions.append(tuple(map(float,cols[1:4])))
    gt=np.array(stamps,dtype=np.int64)
    if not np.all(np.diff(gt)>0):raise ValueError('non-increasing reference clock')
    assert 1<=mb<=32
    z=read_prefix.read_bytes() if read_prefix else get(URL,BAG_HEADER_OFFSET,BAG_HEADER_OFFSET+mb*1024**2)
    if len(z)!=mb*1024**2:raise ValueError('bad prefix length')
    if save_prefix is not None:
        with save_prefix.open('xb') as f: f.write(z)
    if z[:4]!=b'PK\x03\x04':raise ValueError('wrong local member offset')
    codec,=struct.unpack_from('<H',z,8)
    fn,extra=struct.unpack_from('<HH',z,26)
    if codec!=8 or z[30:30+fn]!=b'Outdoor-1/outdoor_1.bag':raise ValueError('wrong member')
    inner=zlib.decompressobj(-15).decompress(z[30+fn+extra:],128*1024**2)
    out,record=extract(io.BytesIO(inner),partial=True)
    stats={}
    for k,rows in out.items():
        t=np.array([r[0] for r in rows],dtype=np.int64)
        at=np.array([r[1] for r in rows],dtype=np.int64)
        if not len(t):
            stats[k]=dict(valid=0);continue
        u=np.unique(t); ix=np.searchsorted(gt,t)
        ga=np.clip(ix-1,0,len(gt)-1); gb=np.clip(ix,0,len(gt)-1)
        inds=(t>=gt[0]) & (t<=gt[-1])
        min_ns=np.minimum(np.abs(t-gt[ga]),np.abs(t-gt[gb]))[inds]
        stats[k]=dict(valid=len(t),unique=len(u),nonmonotonic=int(np.sum(np.diff(t)<0)),
            source_delta_median_ms=float(np.median(np.diff(u))/1e6) if len(u)>1 else None,
            observed_span_s=float((u[-1]-u[0])/1e9),
            first_header_minus_reference_start_s=float((u[0]-gt[0])/1e9),
            last_header_minus_reference_start_s=float((u[-1]-gt[0])/1e9),bag_minus_header_p50_ms=float(np.median(at-t)/1e6),
            in_reference_time_span=int(inds.sum()),
            nearest_reference_median_ms=float(np.median(min_ns)/1e6) if len(min_ns) else None)
    return dict(protocol='zip_prefix_only_no_full_member_crc',source=URL,
      compressed_prefix_bytes=len(z),prefix_sha256=hashlib.sha256(z).hexdigest(),decoded_prefix_bytes=len(inner),reference_rows=len(gt),
      reference_span_s=float((gt[-1]-gt[0])/1e9),stats=stats,bag=record,
      nonclaims='Prefix only: no asserted rest-of-track support, frame or device offset calibration, participant independence, or field model result.')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--reference',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--mib',type=int,default=16);p.add_argument('--save-prefix',type=Path);p.add_argument('--read-prefix',type=Path);a=p.parse_args()
    a.out.write_text(json.dumps(audit(a.reference,a.mib,a.save_prefix,a.read_prefix),indent=2)+'\n')
