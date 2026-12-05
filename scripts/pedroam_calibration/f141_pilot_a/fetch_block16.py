from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess, tempfile, hashlib
part=740236301
base=6*2411724800
start=454788992
stop=part-2097152
step=24*1024**2
url='https://dataverse.harvard.edu/api/access/datafile/8098728'
def fetch(ab):
    a,b=ab
    for _ in range(2):
        try:
            with tempfile.NamedTemporaryFile() as hdr:
                x=subprocess.run(['curl','-fLsS','--max-time','100','--range',f'{a}-{b-1}',
                                  '-D',hdr.name,url+f'?f=f141-span-{a}'],capture_output=True,check=True).stdout
                headers=Path(hdr.name).read_text().lower().splitlines()
                if f'content-range: bytes {a}-{b-1}/{part}' not in headers:
                    raise ValueError('range identity mismatch')
            if len(x)!=b-a:raise ValueError('bad length')
            return a,x
        except (OSError,ValueError,subprocess.CalledProcessError) as e:last=e
    raise last
with open('d16.sparse','r+b') as out, ThreadPoolExecutor(max_workers=8) as p:
    for a,x in p.map(fetch,((i,min(i+step,stop)) for i in range(start,stop,step))):
        out.seek(base+a);out.write(x);print(a,len(x),hashlib.sha256(x).hexdigest(),flush=True)
print('complete',stop-start)
