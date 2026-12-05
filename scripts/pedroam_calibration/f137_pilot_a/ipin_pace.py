"""Raw F111 candidate pace-context support; read no checkpoint coordinates."""
import bisect,collections,hashlib,io,json,re,struct,subprocess,sys,zipfile
from pathlib import Path
import numpy as np
from pmsd.design import Grid,block,offsets
from pmsd.tampere import xy,NS
from scripts.vienna_score import nearest
P='69545044eca74e0619e23cb87ad82d629af2d9f062a6fa50bfb6f5b8f128c5b8'
def run(src,fit_file):
    assert hashlib.sha256(Path(__file__).with_name('protocol.txt').read_bytes()).hexdigest()==P
    assert hashlib.file_digest(open(fit_file,'rb'),'sha256').hexdigest()=='582740751434a15d01df2c30444cf0e1da0a9bc4fb2ca16e2c9f287c3062810a'
    cut=json.loads(Path(fit_file).read_text())['fit']['context_cut']
    h=hashlib.file_digest(open(src,'rb'),'sha256').hexdigest()
    assert h=='7119639b2a1ada85ead81c22dbeae4656d906f87f4296786f4483a9b2b0a1fd1'
    with zipfile.ZipFile(src) as z:
        name,=[n for n in z.namelist() if n.endswith('/HKB43.zip')]
        with zipfile.ZipFile(io.BytesIO(z.read(name))) as zz:
            gn=zz.read('HKB43_ublox.ubx'); b=np.sort([round(float(line.split(b',',1)[0])*NS) for line in zz.read('HKB43_sti.csv').splitlines() if line.strip()])
        doc,=[n for n in z.namelist() if n.endswith('track4_ipin2020competition.pdf')]
        pdf=z.read(doc)
    m=collections.defaultdict(set)
    i=0
    while (j:=gn.find(b'\xb5\x62',i))>=0:
        if j+8>len(gn):break
        k,u,n=struct.unpack_from('<BBH',gn,j+2);e=j+8+n;aa=bb=0
        for x in gn[j+2:e-2]:aa=(aa+x)&255;bb=(bb+aa)&255
        if gn[e-2:e]!=bytes((aa,bb)):i=j+2;continue
        i=e
        if (k,u,n)!=(1,0x21,20):continue
        tow,_,nano,_,_,_,hh,mm,ss,valid=struct.unpack_from('<IIiH6B',gn,j+6)
        if valid&7==7:m[((hh*3600+mm*60+ss)*1000+round(nano/1e6))%86400000].add(tow)
    p=collections.defaultdict(set)
    for row in re.findall(rb'\$[A-Z]{2}GGA,[^\r\n$]*?\*[0-9A-Fa-f]{2}',gn):
        d,cs=row[1:].split(b'*');v=0
        for x in d:v^=x
        if v!=int(cs,16):continue
        x=d.split(b',')
        if len(x)<7 or not x[1] or not x[2] or not x[4] or int(x[6] or b'0')==0:continue
        t=x[1];ms=(int(t[:2])*3600+int(t[2:4])*60)*1000+round(1000*float(t[4:]))
        if len(m[ms])!=1:continue
        a,b2=float(x[2]),float(x[4]);la=a//100+(a%100)/60;ln=b2//100+(b2%100)/60
        p[next(iter(m[ms]))*10**6].add((la if x[3]==b'N' else -la,ln if x[5]==b'E' else -ln))
    g=np.array(sorted(t for t in p if len(p[t])==1),dtype=np.int64);ll=np.array([next(iter(p[t])) for t in g])
    pe=xy(ll,ll[0])
    t=subprocess.run(['pdftotext','-layout','-','-'],input=pdf,capture_output=True,check=True).stdout.decode()
    ids={}
    for l in t[t.index('   Key Point       GPS Time'):t.index('GPS time of week being')].splitlines():
        if re.fullmatch(r'\s*\d+\s+\d{9}(?:\s+\d+\s+\d{9}){1,2}\s*',l):
            v=list(map(int,l.split()));ids.update(dict(zip(v[::2],v[1::2])))
    assert sorted(ids)==list(range(1,69))
    count=collections.Counter();rows=[]
    for i,gt in sorted(ids.items())[1:]:
        q=gt*10**6;s=q-12*NS;e=q+12*NS
        ia,ib=nearest(g,s),nearest(g,e)
        if ia is None or ib is None:count['no_endpoints_550ms']+=1;continue
        L=np.linalg.norm(pe[ib]-pe[ia])
        if L<2:count['chord_under_2m']+=1;continue
        grid=Grid(s,e,NS)
        ca={j:int(np.diff(np.searchsorted(g,[s+j*NS,s+(j+1)*NS]))[0]) for j in grid.domain}
        cb={j:[None]*int(np.diff(np.searchsorted(b,[s+j*NS,s+(j+1)*NS]))[0]) for j in grid.domain}
        if ca[grid.q]==0 or len(cb[grid.q])==0:count['missing_either_view_in_query_cell']+=1;continue
        o=offsets(grid,block(grid,10),cb);m=[k for k in o if k>0 and -k in o]
        if not m:count['no_exact_mirrored_offsets']+=1;continue
        rows.append(dict(id=i,s=s,e=e,c=int(L/24>=cut),mag=int(min(m)),v=float(L/24)))
    keep=[];end=None
    for r in sorted(rows,key=lambda q:(q['e'],q['id'])):
        if end is None or r['s']>=end:keep.append(r);end=r['e']
    # Outcome-blind availability frontier only; it does not reselect a scoring set.
    frontier=[{(0,0)}]; ends=[r['e'] for r in rows]
    for j,r in enumerate(rows):
        i=bisect.bisect_right(ends,r['s'],0,j)
        frontier.append(frontier[-1]|{(a+(r['c']==0),b+(r['c']==1)) for a,b in frontier[i]})
    best_support=max(min(x) for x in frontier[-1])
    def hist(rows):return [sum(r['c']==c for r in rows) for c in (0,1)]
    return dict(checkpoints=67,input_fix_count=len(g),n_inertial=len(b),context_cut_mps=cut,hard_counts=count,
        eligible_all_contexts=hist(rows),eligible_nonoverlap_contexts=hist(keep),selected_ids=[r['id'] for r in keep],
        eligible_chord_speed_quartiles_mps=np.percentile([r['v'] for r in keep],[0,25,50,75,100]).tolist() if keep else [],
        pass_both_contexts=min(hist(keep))>=5,max_possible_smaller_context_nonoverlap=best_support,reference_positions_opened=False,
        scope='foot-mounted independent archive; not handheld, exact checkpoint time/coordinate provenance still distinct')
if __name__=='__main__':
    d=run(*sys.argv[1:3]);Path(sys.argv[3]).write_text(json.dumps(d,sort_keys=True,indent=2)+'\n');print(d)
