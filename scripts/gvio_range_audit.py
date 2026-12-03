"""Read the pinned public ZIP directory + a reference member with bounded range GETs."""
import argparse, tempfile, zipfile, hashlib, json, urllib.request
from pathlib import Path

URL='https://zenodo.org/records/24711981/files/Outdoor-1.zip?download=1'
SIZE=5_822_210_706
REF='Outdoor-1/ground_truth.txt'

def get(url,start,stop):
    req=urllib.request.Request(url,headers={'Range':f'bytes={start}-{stop-1}','Accept-Encoding':'identity'})
    with urllib.request.urlopen(req,timeout=30) as res:
        if res.status!=206 or res.headers.get('Content-Range')!=f'bytes {start}-{stop-1}/{SIZE}':
            raise ValueError('unexpected content range; stop without full download')
        b=res.read(stop-start+1)
    if len(b)!=stop-start: raise ValueError('truncated range')
    return b

def run(out):
    start=SIZE-131072
    tail=get(URL,start,SIZE)
    with tempfile.TemporaryFile() as f:
        f.seek(start);f.write(tail);f.flush()
        with zipfile.ZipFile(f) as z:
            m=z.getinfo(REF)
            members=[dict(name=i.filename,size=i.file_size,compressed_bytes=i.compress_size,method=i.compress_type) for i in z.infolist()]
        assert m.file_size<1_000_000 and m.compress_size<250_000 and m.header_offset<256
        earliest_next=min(i.header_offset for i in zipfile.ZipFile(f).infolist() if i.header_offset>m.header_offset)
        assert earliest_next<262144
        head=get(URL,0,earliest_next)
        f.seek(0);f.write(head);f.flush()
        with zipfile.ZipFile(f) as z: body=z.read(REF)
    return dict(status='reference_only_sensor_payload_not_read',release_doi='10.5281/zenodo.24711981',
        source=URL,bytes_total=SIZE,bytes_fetched=len(tail)+len(head),members=members,
        reference_bytes=len(body),reference_lines=len(body.splitlines()),
        reference_sha256=hashlib.sha256(body).hexdigest(),crc32=f'{m.CRC:08x}')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    a.out.write_text(json.dumps(run(a.out),indent=2)+'\n')
