"""Bounded ROS1 bag reader for named non-image streams, preserving both clocks."""
from __future__ import annotations
import bz2, math, struct
from dataclasses import dataclass

BAGMAGIC=b'#ROSBAG V2.0\n'
CAP=128*1024**2
TOPICS={'/gnss0':'sensor_msgs/NavSatFix','/imu0':'sensor_msgs/Imu'}

class PartialRecord(EOFError): pass

def take(f,n):
    b=f.read(n)
    if len(b)!=n: raise PartialRecord(f'expected {n} bytes, got {len(b)}')
    return b

def u32(b,offset=0):return struct.unpack_from('<I',b,offset)[0]
def ros_time(b,offset=0):
    s,n=struct.unpack_from('<II',b,offset)
    if n>=10**9:raise ValueError('bad timestamp')
    return s*10**9+n

def fields(b):
    p=0; d={}
    while p<len(b):
        n=u32(b,p);p+=4
        if n==0 or p+n>len(b):raise ValueError('malformed ROS field')
        k,v=bytes(b[p:p+n]).split(b'=',1);p+=n
        if not k or k in d:raise ValueError('unexpected ROS field')
        d[k]=v
    return d

def records(f,partial=False):
    while b:=f.read(4):
        try:
            if len(b)!=4:raise PartialRecord('truncated length')
            hlen=u32(b)
            if not 1<=hlen<=1024**2:raise ValueError('invalid header length')
            h=fields(take(f,hlen)); n=u32(take(f,4))
            if n>CAP:raise ValueError('oversize bag record')
            data=take(f,n)
        except PartialRecord:
            if partial:return
            raise
        yield h,data

def extract(f,partial=False):
    import io
    if take(f,len(BAGMAGIC))!=BAGMAGIC:raise ValueError('not ROS bag 2.0')
    conns={}; type_counts={}; n_chunks=0
    out={k:[] for k in TOPICS}
    def visit(h,b):
        op=h[b'op']
        if op==b'\x07':
            cid=u32(h[b'conn']);topic=h[b'topic'].decode('utf-8')
            obj=fields(b);typ=obj[b'type'].decode('utf-8')
            if cid in conns and conns[cid]!=(topic,typ):raise ValueError('connection mapping changed')
            conns[cid]=topic,typ
        if op!=b'\x02':return
        cid=u32(h[b'conn']);rt=ros_time(h[b'time'])
        if cid not in conns:raise ValueError('message precedes connection metadata')
        topic,typ=conns[cid]
        if topic not in out:return
        if TOPICS[topic]!=typ:raise ValueError('topic message type does not match expected schema')
        stamp=ros_time(b,4); o=16+u32(b,12)
        if topic=='/gnss0':
            if len(b)-o!=100:raise ValueError('unexpected NavSatFix size')
            status,service,lat,lon,alt=struct.unpack_from('<bHddd',b,o)
            if status<0 or not all(math.isfinite(x) for x in (lat,lon,alt)) or abs(lat)>90 or abs(lon)>180:
                type_counts['invalid_navsat']=type_counts.get('invalid_navsat',0)+1
                return
            vals=(lat,lon,alt)
        else:
            if len(b)-o!=296:raise ValueError('unexpected Imu size')
            rot=struct.unpack_from('<ddd',b,o+104)
            acc=struct.unpack_from('<ddd',b,o+200)
            vals=(*rot,*acc)
            if not all(math.isfinite(x) for x in vals):
                type_counts['invalid_imu']=type_counts.get('invalid_imu',0)+1
                return
        if not stamp:
            type_counts['zero_stamp']=type_counts.get('zero_stamp',0)+1
            return
        out[topic].append((stamp,rt,*vals))
    for h,b in records(f,partial):
        if h[b'op']!=b'\x05':
            visit(h,b);continue
        size=u32(h[b'size'])
        if not 0<size<=CAP:raise ValueError('oversize decoded chunk')
        comp=h[b'compression']
        if comp==b'none':chunk=b
        elif comp==b'bz2':
            dec=bz2.BZ2Decompressor();chunk=dec.decompress(b,max_length=size+1)
            if not dec.eof:raise ValueError('bad bz2 chunk')
        elif comp==b'lz4':
            import lz4.frame
            dec=lz4.frame.LZ4FrameDecompressor()
            chunk=dec.decompress(b,max_length=size+1)
            if not dec.eof:raise ValueError('bad lz4 chunk')
        else: raise ValueError('unknown bag chunk compression '+repr(comp))
        if len(chunk)!=size:raise ValueError('bag chunk size mismatch')
        for ih,ib in records(io.BytesIO(chunk)):visit(ih,ib)
        n_chunks+=1
    return out,dict(connections=sorted(set(conns.values())),chunks=n_chunks,excluded=type_counts)
