"""Read public NavWareSet MCAP via validated bounded byte ranges."""
import io,struct,hashlib,sys,urllib.request,json, pathlib,collections,zlib
import zstandard as zstd
MAGIC=b"\x89MCAP0\r\n"
class Scan:
 def __init__(self,i,size,revision):
  self.scene=i;self.size=size;self.revision=revision
 def get(self,a,b):
  assert 0<=a<b<=self.size and b-a<=64*1024**2
  p=pathlib.Path(f'{self.scene}.{a}-{b-1}.bin')
  if p.exists() and p.stat().st_size==b-a:return p.read_bytes()
  url=f'https://huggingface.co/datasets/Voxel51/navwareset/resolve/{self.revision}/data/{self.scene}.mcap?download=true&seg={a}-{b-1}'
  req=urllib.request.Request(url,headers={'Range':f'bytes={a}-{b-1}','Accept-Encoding':'identity'})
  with urllib.request.urlopen(req,timeout=35) as f:
   assert f.status==206 and f.headers['Content-Range']==f'bytes {a}-{b-1}/{self.size}'
   raw=f.read(b-a+1)
  assert len(raw)==b-a
  p.write_bytes(raw)
  return raw
 def summary(self):
  foot=self.get(self.size-65536,self.size)
  assert foot[-8:]==MAGIC and foot[-37]==2 and unpack('<Q',foot,-36)==20
  ss,so,crc=struct.unpack_from('<QQI',foot,len(foot)-28)
  assert self.get(0,65536)[:8]==MAGIC
  assert 0<ss<so<self.size
  summ=self.get(ss,self.size-37)
  if crc: assert zlib.crc32(summ+foot[-37:-12])==crc
  con={};chunks=[];schema={};stats=None
  for o,d in records(summ):
   if o==3:
    f=io.BytesIO(d);k=read(f,'H');name=string(f);encoding=string(f);x=f.read(read(f,'I'));schema[k]=dict(name=name,encoding=encoding,data=x)
   if o==4:
    f=io.BytesIO(d);k=read(f,'H');j=read(f,'H');con[k]=dict(schema=j,topic=string(f),encoding=string(f))
   if o==8:
    f=io.BytesIO(d)
    s,e,p,n=read(f,'QQQQ')
    indices={k:x for k,x in struct.iter_unpack('<HQ',f.read(read(f,'I')))}
    idxbytes=read(f,'Q');codec=string(f);c,u=read(f,'QQ')
    chunks.append(dict(start_ns=s,end_ns=e,byte_start=p,chunk_bytes=n,indices=indices,idxbytes=idxbytes,codec=codec,compressed=c,uncompressed=u))
   if o==11:
    f=io.BytesIO(d);msgs,ns,nc,att,meta,nch,first,last=read(f,'QHIIIIQQ')
    counts=dict(struct.iter_unpack('<HQ',f.read(read(f,'I'))))
    stats=dict(messages=msgs,schemas=ns,channels=nc,chunks=nch,first=first,last=last,channel_counts=counts)
  return con,chunks,schema,stats,hashlib.sha256(summ).hexdigest()
 def chunk(self,c):
  raw=self.get(c['byte_start'],c['byte_start']+c['chunk_bytes'])
  rr=list(records(raw));assert len(rr)==1 and rr[0][0]==6
  f=io.BytesIO(rr[0][1]);start,end,size,crc=read(f,'QQQI');codec=string(f)
  z=f.read(read(f,'Q'));assert len(z)==c['compressed']
  raw=zstd.ZstdDecompressor().decompress(z,max_output_size=size) if codec=='zstd' else z
  assert len(raw)==size
  if crc:assert zlib.crc32(raw)==crc
  return raw
def read(f,fmt):
 x=struct.unpack('<'+fmt,f.read(struct.calcsize('<'+fmt)))
 return x if len(x)>1 else x[0]
def unpack(fmt,b,p):return struct.unpack_from(fmt,b,p)[0]
def string(f):return f.read(read(f,'I')).decode()
def records(raw):
 f=io.BytesIO(raw)
 while t:=f.read(1):
  n=read(f,'Q');assert n<=len(raw)-f.tell()
  yield t[0],f.read(n)
def scan(scene=46):
 rev=json.loads(pathlib.Path('dataset_api.json').read_text())['sha']
 files=json.loads(pathlib.Path('index.json').read_text())
 size=next(d['size'] for d in files if d['path']==f'data/{scene}.mcap')
 return Scan(scene,size,rev)
if __name__=='__main__':
 s=scan(int(sys.argv[1]));c,ch,schemas,st,h=s.summary()
 print(s.revision,len(ch), st)
 print('MAX chunk',max(x['chunk_bytes'] for x in ch),'codec',set(x['codec'] for x in ch))
 print([(k,v['topic'],v['encoding'],schemas[v['schema']]['name'],st['channel_counts'].get(k)) for k,v in c.items()])
 print('first',ch[0])
