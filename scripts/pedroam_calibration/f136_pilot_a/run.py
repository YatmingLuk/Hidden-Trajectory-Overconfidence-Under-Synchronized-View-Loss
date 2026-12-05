"""Use F135/F134 archive adapters and immutable weights; select by unlabeled contexts."""
from pathlib import Path
import sys,json,zipfile,collections
import numpy as np
from scripts.pmsd_pedroam_clock_crosscheck import load

# Explicit path to the preserved adapter sources, whose predictor is not fit here.
sys.path.insert(0,sys.argv[2])
import run as H
sys.path.pop(0)
A=H.A
P='1a00369e639b8d96e23f34d2ed5c706ee478015ffe8c63521c788bc7ada67ee2'
order=['Apr21-PM.zip','Apr23-AM.zip','Apr23-PM.zip','Apr22-AM2.zip']
def participant(path):return 'P04' if path=='Apr22-AM2.zip' else 'P02'
def bind_gn(path):
    pc=participant(path)
    with zipfile.ZipFile(path) as z:
        gn,=[k for k in z.namelist() if k.startswith('phones/'+pc+'/gnsslogger/') and k.endswith('.txt')]
        H.GN=gn
        H.IM=f'phones/{pc}/sensorlogger/AccelerometerUncalibrated.csv';H.LOC=f'phones/{pc}/sensorlogger/Location.csv';H.GT=f'reference/{pc}/trajectory-gt.csv'
        return gn
def screen(weights,out):
    assert A.digest(Path(__file__).with_name('protocol.txt'))==P
    assert A.digest(weights)==H.FIT
    fit=json.loads(Path(weights).read_text())['fit']
    screen={};locks={}
    for archive in order:
        gn=bind_gn(archive)
        c=load(Path(archive),participant(archive),'flp',8)['unfiltered_cross_app_time_differences']
        if c is None or c['n']<100 or c['absolute_ms_p95_max'][1]>5:
            screen[archive]=dict(phone_clock=c,status='not_measurable_clock');print(archive,screen[archive],flush=True);continue
        with zipfile.ZipFile(archive) as z:
            ap=H.archive_inputs(z);rt,valid,meta=H.meta(z)
            assert meta['ref_utc_vs_gps_max_ms']<=5
            A.arrays=lambda _:ap[:5];A.rtk_meta=lambda *_:(rt,valid,meta); A.PHONE=gn; A.REF=H.GT
            rows,cnts,mi=A.held_rows('.',fit)
            hashes={k:__import__('hashlib').file_digest(z.open(k),'sha256').hexdigest() for k in (gn,H.IM,H.GT,H.LOC)}
        context=collections.Counter(r['context'] for r in rows if r['sign']==1)
        available=min(context[0],context[1])>=5
        info=dict(phone_clock=c,support=cnts,metadata=mi,contexts=[context[0],context[1]],
           status='passes' if available else 'too_few_in_one_context',member_hashes=hashes,archive_sha256=A.digest(archive))
        locks[archive]=(gn,rows,info);screen[archive]=info
        print(archive,info['contexts'],cnts,flush=True)
    ranking=sorted((k for k in order if screen[k]['status']=='passes'),
        key=lambda k:(-min(screen[k]['contexts']),-sum(screen[k]['contexts']),order.index(k)))
    selected=ranking[0] if ranking else None
    lock=None
    if selected:
        gn,rows,info=locks[selected]
        lock='lock_private.json'
        A.dump(dict(archive=selected,gn=gn,forecasts=rows,info=info,protocol_hash=P,
          fit_hash=H.FIT,code_sha256=A.digest(__file__),f135_adapter_sha256=A.digest(H.__file__),
          f134_mask_builder_sha256=A.digest(A.__file__),test_reference_positions_opened=False),lock)
    A.dump(dict(protocol_hash=P,frozen_fit_hash=H.FIT,context_cut_mps=fit['context_cut'],
                candidates=screen,selected=selected,selected_lock_sha256=A.digest(lock) if lock else None,
                test_reference_positions_opened=False),out)
    print('selection',selected, 'LOCK',A.digest(lock) if lock else None,flush=True)
def evaluate(lock,h,out):
    assert A.digest(lock)==h
    d=json.loads(Path(lock).read_bytes())
    assert d['code_sha256']==A.digest(__file__) and d['fit_hash']==H.FIT and d['f135_adapter_sha256']==A.digest(H.__file__) and d['f134_mask_builder_sha256']==A.digest(A.__file__)
    assert A.digest(d['archive'])==d['info']['archive_sha256']
    assert bind_gn(d['archive'])==d['gn']
    with zipfile.ZipFile(d['archive']) as z:
        g,pg,_,_,ll,_=H.archive_inputs(z);rt,rll,rf=H.ref(z,H.GT)
        rt0,_,_=H.meta(z);assert np.array_equal(rt,rt0)
        rp=H.xy(rll,ll[0])
    ds=[float(np.linalg.norm(pg[i]-rp[j])) for j,t in enumerate(rt) if (i:=A.nearest(g,int(t))) is not None]
    assert len(ds)>=10 and np.median(ds)<=20
    aggregate={}; rows_by={}
    for shift in (-H.NS//4,0,H.NS//4):
        score=[]
        for r in d['forecasts']:
            t=r['s']+12*H.NS+shift
            if not H.brackets(rt,t,A.GAP):continue
            ia,ib=r['endpoint_indices'];u=pg[ib]-pg[ia];L=np.linalg.norm(u)
            y=A.target(rt,rp,t,pg[ia],u/L)
            score.append(dict(r,y=int(y<=L/2)))
        rows_by[shift]=score
    co=set.intersection(*({r['s'] for r in v} for v in rows_by.values()))
    for k,v in rows_by.items():
        m=A.score_rows(v if k==0 else [r for r in v if r['s'] in co])
        for s,z in m.items():
            if not z['n']:continue
            f=z['forecasts']['revisions']
            z['restoration_minus_coarse']={typ:[f[typ][i]-f[typ][0] for i in [1,2]] for typ in ('brier','log_score')}
        aggregate[str(k/H.NS)]=m
    A.dump(dict(session=d['archive'],lock_sha256=h,info=d['info'],frame_sanity=dict(n=len(ds),median_m=float(np.median(ds))),
        reference=rf,clock_common_count=len(co),scores=aggregate,scope='one untouched physical handheld stream; not an independent participant or transfer claim'),out)
    for k in ['-1/all','1/all']:print(k,aggregate['0.0'][k],flush=True)
if __name__=='__main__':
    if sys.argv[1]=='screen':screen(*sys.argv[3:])
    elif sys.argv[1]=='score':evaluate(*sys.argv[3:])
    else:raise ValueError(sys.argv[1])
