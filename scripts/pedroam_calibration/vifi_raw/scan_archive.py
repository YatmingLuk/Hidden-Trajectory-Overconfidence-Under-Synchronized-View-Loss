import collections, gzip, hashlib, json, pathlib, re, sys, tarfile, time, os
root=pathlib.Path("sidecars")
root.mkdir(exist_ok=True)
c=collections.Counter(); selected=[]; suspects=[]; total=0
start=time.time(); last=start
class CounterInput:
    def __init__(self,raw):self.raw=raw; self.n=0; self.h=hashlib.sha256()
    def read(self,size=-1):
        x=self.raw.read(size); self.h.update(x); self.n+=len(x)
        now=time.time()
        if now-self.report>25:
            print("compressed_bytes",self.n,"regular_members",sum(c.values()),"seconds",round(now-start),flush=True)
            self.report=now
        return x
cin=CounterInput(sys.stdin.buffer);cin.report=start
with gzip.GzipFile(fileobj=cin) as gz, tarfile.open(fileobj=gz,mode='r|',bufsize=262144) as tf:
    for m in tf:
        if not m.isfile():continue
        p=pathlib.PurePosixPath(m.name)
        parts=tuple(x for x in p.parts if x!='.')
        parent=parts[0] if len(parts)>1 else "ROOT"
        if parent.startswith("2021") and len(parts)>=3:parent=parts[1]
        c[parent]+=1
        k=p.name.lower()
        is_sidecar=bool(re.search(r'calib|survey|trimble|extrinsic|intrinsic|pose|offset|frame_range|zedbox|readme|clock|(^|_)gps',k))
        is_sensor=parent.lower() in ('imu','gps') and p.suffix.lower() in ('.csv','.txt','.json')
        if is_sidecar or is_sensor:
            print("relevant member",parent,("native "+p.suffix if is_sensor else p.name),m.size,flush=True)
            if m.size<=12000000 and total+m.size<=60000000:
                fn=("%03d"%len(selected))+p.suffix.lower()
                b=tf.extractfile(m).read()
                (root/fn).write_bytes(b); total+=len(b)
                selected.append(dict(path=m.name,file=fn,bytes=len(b),sha256=hashlib.sha256(b).hexdigest()))
                (root/'private_index.json').write_text(json.dumps(selected,indent=2))
            else:suspects.append(dict(kind=parent,bytes=m.size))
    while gz.read(524288):pass
while cin.read(524288):pass
out=dict(compressed_bytes=cin.n,sha256=cin.h.hexdigest(),counts=dict(c),sidecar_count=len(selected),unextracted=suspects)
pathlib.Path("inventory.json").write_text(json.dumps(out,indent=2)+"\n")
print("COMPLETE",json.dumps(out),flush=True)
