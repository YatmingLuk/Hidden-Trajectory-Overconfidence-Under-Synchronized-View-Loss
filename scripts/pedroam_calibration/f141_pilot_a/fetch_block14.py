from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess, tempfile, hashlib
part=269923059
base=6*2411724800
start=0
stop=part-2097152
step=24*1024**2
url='https://dataverse.harvard.edu/api/access/datafile/8098882'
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
previous_part=2411724800
previous_start=2405086309
subprocess.run(['curl','-fLsS','--max-time','60','--range',f'{previous_start}-{previous_part-1}','-D','D14-block6.h','https://dataverse.harvard.edu/api/access/datafile/8098885?f=f141-span-14prev','-o','D14-block6.bin'],check=True)
assert f'content-range: bytes {previous_start}-{previous_part-1}/{previous_part}' in Path('D14-block6.h').read_text().lower().splitlines()
with open('d14.sparse','r+b') as f:
    x=Path('D14-block6.bin').read_bytes(); assert len(x)==previous_part-previous_start
    f.seek(5*previous_part+previous_start);f.write(x)
    print('previous_last_bytes',len(x),hashlib.sha256(x).hexdigest(),flush=True)
with open('d14.sparse','r+b') as out, ThreadPoolExecutor(max_workers=8) as p:
    for a,x in p.map(fetch,((i,min(i+step,stop)) for i in range(start,stop,step))):
        out.seek(base+a);out.write(x);print(a,len(x),hashlib.sha256(x).hexdigest(),flush=True)
print('complete',stop-start)
