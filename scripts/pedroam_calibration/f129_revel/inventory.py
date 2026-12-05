import concurrent.futures as cf, os, io, json, struct, urllib.request, sys
from pathlib import Path
from pmsd.ros1_extract import BAGMAGIC,records,ros_time,take,u32,fields
BAGS={"dynamic":("1i4fLjQ06hPZGa1-wbuTtfUYBNhLzcGxO",7287305421),"dog_like":("1GpwjxpNMh4c1NuPzFKcqK477PeVDjwjS",6637506678),"non_square":("1DHwnuXjDdM_andhvT7U_eAVOzEGohV6w",2323118594),"static":("1pnvPAn8pFNmOWoOCncafEGx4LphoSToQ",1581570924),"cam_lidar_calib":("1W3zYMPyggG8OQNIETmEnIxtdhHqhpBpJ",2430130626),"vicon_cam_calib":("1wMF5p8aqe0ztHgTJu9kWpNjLUhxeqS38",3480508028)}
def get(name,a,b):
 f=Path(f"{name}-{a}-{b}.bin")
 if os.environ.get("F126_RANGE_CACHE") and not f.exists() and (Path(os.environ["F126_RANGE_CACHE"])/f).exists():f=Path(os.environ["F126_RANGE_CACHE"])/f
 if f.exists() and f.stat().st_size==b-a:return f.read_bytes()
 id,size=BAGS[name]
 url=f"https://drive.usercontent.google.com/download?id={id}&export=download&confirm=t"
 request=urllib.request.Request(url,headers={"Range":f"bytes={a}-{b-1}","Accept-Encoding":"identity"})
 with urllib.request.urlopen(request,timeout=40) as r:
  assert r.status==206 and r.headers["Content-Range"]==f"bytes {a}-{b-1}/{size}", (r.status,r.headers)
  d=r.read(b-a+1)
 assert len(d)==b-a
 f.write_bytes(d)
 return d
def index(name):
 f=io.BytesIO(get(name,0,4096))
 assert f.read(len(BAGMAGIC))==BAGMAGIC
 h=fields(take(f,u32(take(f,4))))
 p=int.from_bytes(h[b"index_pos"],"little")
 cons={}; ch=[]
 for h,d in records(io.BytesIO(get(name,p,BAGS[name][1]))):
  if h[b'op']==b'\x07':
   meta=fields(d);cons[u32(h[b'conn'])]=(h[b'topic'].decode(),meta[b'type'].decode())
  if h[b'op']==b'\x06':
   ch.append((int.from_bytes(h[b'chunk_pos'],"little"),ros_time(h[b'start_time']),ros_time(h[b'end_time']),dict(struct.iter_unpack("<II",d))))
 return cons,sorted(ch),p
def main():
 with cf.ThreadPoolExecutor(3) as pool:
  for name,data in zip(BAGS,pool.map(index,BAGS)):
   cons,ch,p=data
   print(name,(max(z[2] for z in ch)-min(z[1] for z in ch))/1e9,len(ch),cons,flush=True)
if __name__=="__main__":main()
