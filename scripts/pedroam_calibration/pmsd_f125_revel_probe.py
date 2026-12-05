"""REveL static bag: bounded ROS1 footer plus two sensor-chunk previews."""
import argparse, bz2, hashlib, io, json, re, struct, urllib.request,zipfile
from pathlib import Path
import numpy as np
from pmsd.ros1_extract import BAGMAGIC,records,ros_time,take,u32,fields
URL="https://drive.usercontent.google.com/download?id=1pnvPAn8pFNmOWoOCncafEGx4LphoSToQ&export=download&confirm=t"
SIZE=1581570924
CHUNK_CAP=8*1024**2
def fetch(start,stop):
    req=urllib.request.Request(URL,headers={"Range":f"bytes={start}-{stop-1}","Accept-Encoding":"identity"})
    with urllib.request.urlopen(req,timeout=30) as r:
        assert r.status==206 and r.headers["Content-Range"]==f"bytes {start}-{stop-1}/{SIZE}"
        x=r.read(stop-start+1)
    assert len(x)==stop-start
    return x
def sh(x):return hashlib.sha256(x).hexdigest()
def packet(f):
    n=u32(take(f,4));assert n<1024*1024
    h=fields(take(f,n));size=u32(take(f,4))
    return h,size
def chunks_one(pos,expected,conns):
    h,n=packet(io.BytesIO(fetch(pos,pos+4096)))
    assert h[b'op']==b'\x05' and n<CHUNK_CAP
    # Header length and data length are both explicitly counted.
    b0=fetch(pos,pos+4096);f=io.BytesIO(b0);_,_=packet(f);p=f.tell()
    raw=fetch(pos+p,pos+p+n)
    codec=h[b'compression']
    if codec==b'none': body=raw
    elif codec==b'bz2':body=bz2.decompress(raw)
    elif codec==b'lz4':
        import lz4.frame
        body=lz4.frame.decompress(raw)
    else:raise ValueError(codec)
    assert len(body)==u32(h[b'size'])<=CHUNK_CAP
    observed={}
    for q,d in records(io.BytesIO(body)):
        if q[b'op']!=b'\x02':continue
        c=u32(q[b'conn']); v=observed.setdefault(c,{"stamps":[],"bag":[],"nonzero_translation":0})
        v["bag"].append(ros_time(q[b'time']))
        # Header-bearing calibrated measurements; payloads are not exported.
        t=conns[c]["type"]
        if t in ("geometry_msgs/TransformStamped","sensor_msgs/PointCloud2","sensor_msgs/Image","sensor_msgs/Imu","dvs_msgs/EventArray"):
            if len(d)>16:v["stamps"].append(ros_time(d,4))
        if t=="geometry_msgs/TransformStamped":
            pos0=16+u32(d,12); pos1=pos0+4+u32(d,pos0)
            xyz=struct.unpack_from("<ddd",d,pos1)
            v["nonzero_translation"]+=int(any(abs(z)>1e-12 for z in xyz))
    assert len(observed)>0
    assert {x:len(y['bag']) for x,y in observed.items()}==expected
    for c,item in observed.items():
        stamps=item.pop("stamps"); bag=item.pop("bag")
        item.update(n=len(bag),source_stamp_count=len(stamps),source_nonzero_stamps=int(np.sum(np.array(stamps)>0)),
            source_span_s=float((max(stamps)-min(stamps))/1e9) if stamps else None)
        if stamps and len(stamps)==len(bag):
            item["median_bag_minus_header_ms"]=float(np.median(np.array(bag)-stamps)/1e6)
    return dict(compressed_bytes=n,decoded_bytes=len(body),raw_chunk_sha256=sh(raw),topics={conns[k]["topic"]:v for k,v in observed.items()})

def run(local):
    b=fetch(0,4096); assert b.startswith(BAGMAGIC)
    f=io.BytesIO(b[len(BAGMAGIC):]);h,n=packet(f)
    assert h[b'op']==b'\x03'
    start=struct.unpack("<Q",h[b'index_pos'])[0];assert 0<SIZE-start<5*1024**2
    tail=fetch(start,SIZE); conns={};ch=[]
    for h,d in records(io.BytesIO(tail)):
        op=h[b'op']
        if op==b'\x07':
            c=u32(h[b'conn']);meta=fields(d)
            conns[c]=dict(topic=h[b'topic'].decode(),type=meta[b'type'].decode())
        if op==b'\x06':
            assert u32(h[b'count'])*8==len(d)
            cnt={c:n for c,n in struct.iter_unpack("<II",d)}
            ch.append((struct.unpack("<Q",h[b'chunk_pos'])[0],ros_time(h[b'start_time']),ros_time(h[b'end_time']),cnt))
    cnts={k:sum(c[3].get(k,0) for c in ch) for k in conns}
    names={conns[k]["topic"] for k in conns}
    print("topics:",names,flush=True)
    # Choose chunks with the largest count of coexisting relevant streams,
    # near fixed elapsed times, without looking for favorable coordinates.
    limits=(min(z[1] for z in ch),max(z[2] for z in ch))
    target=[limits[0]+int((limits[1]-limits[0])*f) for f in (.25,.65)]
    needed={k for k,v in conns.items() if v["type"] in {"geometry_msgs/TransformStamped","sensor_msgs/Image","sensor_msgs/PointCloud2"}}
    good=[z for z in ch if needed.issubset(z[3])]
    picks=[min(good or ch,key=lambda x:abs(x[1]-t)) for t in target]
    previews=[chunks_one(z[0],z[3],conns) for z in picks]
    files={}
    for n in ("revel-calibration.yaml","revel-notes.json","revel-classes.txt","revel-labels.zip"):
        data=(local/n).read_bytes();files[n]={"bytes":len(data),"sha256":sh(data)}
    with zipfile.ZipFile(local/"revel-labels.zip") as z:
        ts=sorted(int(m.rsplit("/",1)[-1].removesuffix(".txt")) for m in z.namelist() if re.fullmatch(r"labels/\d+\.txt",m))
        assert z.testzip() is None
    return dict(scope="public static bag index and two bounded chunk previews; no scoring or emitted image/pose records",
        source_public_file_id="1pnvPAn8pFNmOWoOCncafEGx4LphoSToQ",bag_bytes=SIZE,header_sha256=sh(b),footer_sha256=sh(tail),
        footer_bytes=len(tail),indexed_chunks=len(ch),indexed_common_type_chunks=len(good),
        bag_span_s=(limits[1]-limits[0])/1e9,indexed_topics={conns[k]["topic"]:{**v,"count":cnts[k]} for k,v in conns.items()},
        preview_chunks=previews,sidecar_files=files,annotation_timestamp_count=len(ts),annotations_in_bag_span=sum(limits[0]<=t<=limits[1] for t in ts))
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("public_sidecars",type=Path);p.add_argument("out",type=Path);a=p.parse_args()
    a.out.write_text(json.dumps(run(a.public_sidecars),sort_keys=True,separators=(",",":"),allow_nan=False)+"\n")
if __name__=="__main__":main()
