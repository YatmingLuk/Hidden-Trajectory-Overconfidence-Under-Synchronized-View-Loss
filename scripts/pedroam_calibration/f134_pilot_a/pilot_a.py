"""Pilot A external walk: freeze all forecasts before parsing target coordinates."""
import csv,hashlib,json,sys,math
from collections import Counter
from datetime import datetime
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from pmsd.design import Grid,block,offsets
from pmsd.tampere import brackets
from scripts.vienna_score import NS,GAP,features,common_enu,nearest,target,members
from scripts.vienna_pilot import qualify_clock
from scripts.pedroam_calibration.pmsd_f116_source_probability import WALKS,sample

BASE="dataset_forest_area/dataset_13/"
PHONE=BASE+"Google Pixel 9 Pro/gnss_log_2026_09_22_14_34_26.txt"
REF=BASE+"RTK_points.txt"
PROTO="d334f40521f38bfb59ac8366c6be654e65a7c1630ea8d3983031166bb8d49ddf"
def digest(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def dump(x,p):Path(p).write_text(json.dumps(x,sort_keys=True,indent=2,allow_nan=False,default=lambda z:z.item())+'\n')
def model(X,y,w,penalty=.025):
    X=np.asarray(X,float);y=np.asarray(y,float); w=np.asarray(w)/sum(w)
    mu,sd=X.mean(0),X.std(0);sd[sd<1e-10]=1.
    Z=np.c_[np.ones(len(X)),(X-mu)/sd]
    def fun(b):
        t=Z@b
        return w@(np.logaddexp(0,t)-y*t)+penalty/2*(b[1:]@b[1:])
    def jac(b):return Z.T@(w*(expit(Z@b)-y))+penalty*np.r_[0,b[1:]]
    res=minimize(fun,np.zeros(Z.shape[1]),jac=jac,method="L-BFGS-B",
      bounds=[(-8,8)]+[(None,None)]*(Z.shape[1]-1),options=dict(ftol=1e-12))
    assert res.success
    return dict(mean=mu.tolist(),sd=sd.tolist(),coef=res.x.tolist())
def p(m,xx):
    return expit(np.c_[np.ones(len(xx)),(np.asarray(xx)-m['mean'])/m['sd']]@m['coef'])
def train_panels(ss):
    X,Y,W,spd,label,w0=[],[],[],[],[],[]
    for z in ss.values():
        for x in z:
            spd.append([x['speed']]);label.append(x['y']);w0.append(1/len(z))
            for r in x['pairs'].values():
                X.extend(r);Y.extend([x['y']]*3);W.extend([1/len(z)]*3)
    return dict(full=model(X,Y,W),endpoints=model(spd,label,w0),prevalence=float(np.average(label,weights=w0)),
                fit_counts={k:len(v) for k,v in ss.items()},context_cut=float(np.median(spd)))
def probabilities(fit,X,speed):
    return {'revisions':p(fit['full'],X).tolist(),'prevalence':[fit['prevalence']]*3,
     'endpoint_speed':[float(p(fit['endpoints'],[[speed]])[0])]*3}
def walk_rows(source):
    return {n:sample(Path(source),n) for n in WALKS}
def source_compare(ss):
    out={}
    for h,w in ss.items():
        fit=train_panels({n:z for n,z in ss.items() if n!=h})
        rows=[dict(sign=int(np.sign(k)),context=int(x['speed']>=fit['context_cut']),y=x['y'],probs=probabilities(fit,z,x['speed']))
          for x in w for k,z in x['pairs'].items()]
        out[h]=dict(fit=fit,summary=score_rows(rows))
    return out
def rtk_meta(path,g):
    with Path(path).open(encoding='utf-8-sig',newline='') as f:
        # Coordinate columns are never accessed as numeric fields in this phase.
        reader=csv.DictReader(f,delimiter='\t')
        meta=[(v['Date/Time'].strip(),v['Point Role'].strip()) for v in reader]
    local=[datetime.strptime(t,"%d.%m.%Y %H:%M:%S") for t,_ in meta]
    opts,clock=qualify_clock(g,local);assert clock=='Vienna_civil_local_time'
    rt=opts[clock][0];valid=np.array([q=='Fixed RTK' for _,q in meta])
    return rt,valid,dict(clock=clock,overlap={k:list(v[1:]) for k,v in opts.items()},n_ref=len(rt),n_fixed=int(valid.sum()))
def arrays(root):
    g,ll,imu,acc=features(Path(root)/PHONE)
    pg,_=common_enu(ll,np.empty((0,3)))
    return g,pg,imu,acc,ll
def held_rows(root,fit):
    g,pg,a,acc,_=arrays(root);rt,valid,info=rtk_meta(Path(root)/REF,g)
    lo=max(g[0],a[0],rt[0]);hi=min(g[-1],a[-1],rt[-1]);cnt=Counter();rows=[]
    for s in range((int(lo)//NS+31)*NS,int(hi)-24*NS+1,24*NS):
        cnt['candidate']+=1;tm=s+12*NS
        b=brackets(rt,tm,GAP)
        if not b or not all(valid[x] for x in b):cnt['no_fixed_rtk_bracket']+=1;continue
        ia,ib=(nearest(g,int(t)) for t in (s,s+24*NS))
        if ia is None or ib is None:cnt['no_phone_endpoints']+=1;continue
        orig=pg[ia];v=pg[ib]-orig;L=np.linalg.norm(v)
        if L<2:cnt['short_chord']+=1;continue
        axis=v/L;gr=Grid(s,s+24*NS,NS)
        A={j:(pg[(g>=s+j*NS)&(g<s+(j+1)*NS)]-orig)@axis-j/24*L for j in gr.domain}
        B={j:np.linalg.norm(acc[(a>=s+j*NS)&(a<s+(j+1)*NS)],axis=1) for j in gr.domain}
        if not len(A[gr.q]) or not len(B[gr.q]):cnt['no_native_center_support']+=1;continue
        w=set(block(gr,10));ks=offsets(gr,tuple(sorted(w)),{j:B[j].tolist() for j in B})
        mags=[k for k in ks if k>0 and -k in ks]
        if not mags:cnt['no_mirrored_pair']+=1;continue
        mag=min(mags)
        def stat(xs):return [math.log1p(sum(len(x) for x in xs)),
            float(np.mean([np.std(x) for x in xs if len(x)])) if any(len(x) for x in xs) else 0.]
        def ap(side):
            z=[A[j] for j in gr.domain if j not in w and side*(j-gr.q)>0 and len(A[j])]
            return float(np.median(np.concatenate(z))) if z else 0.
        for k in (-mag,mag):
            v=set(ks[k][0]);h=w|v
            assert gr.q in w&v and len(w)==len(v)
            assert sum(len(B[j]) for j in w-v)==sum(len(B[j]) for j in v-w)>0
            e0=[L/24,ap(-1),ap(1)]+sum([stat([B[j] for j in gr.domain if j not in h and side*(j-gr.q)>0]) for side in (-1,1)],[])
            z=np.stack([np.r_[e0,stat([B[j] for j in sorted(r)]),int(bool(r))] for r in [(),v-w,w-v]])
            rows.append(dict(s=s,endpoint_indices=[ia,ib],ref_indices=list(b),sign=1 if k>0 else -1,offset=k,
                  context=int(L/24>=fit['context_cut']),masks=[sorted(w),sorted(v)],probs=probabilities(fit,z,L/24)))
        cnt['eligible']+=1
    return rows,dict(cnt),dict(info,n_phone=len(g),n_imu=len(a))
def score_rows(rows):
    out={}
    for sign in (-1,1):
        for c in ('all',0,1):
            a=[r for r in rows if r['sign']==sign and (c=='all' or r['context']==c)]
            k=f'{sign}/{c}'
            if not a:out[k]=dict(n=0);continue
            y=np.array([r['y'] for r in a])[:,None];result={}
            for n in ('revisions','prevalence','endpoint_speed'):
                p0=np.array([r['probs'][n] for r in a]);q=np.clip(p0,1e-12,1-1e-12)
                result[n]=dict(revisions=np.mean(p0[:,1:]-p0[:,:1],axis=0).tolist(),
                    brier=np.mean((p0-y)**2,axis=0).tolist(),log_score=np.mean(-y*np.log(q)-(1-y)*np.log1p(-q),axis=0).tolist())
            out[k]=dict(n=len(a),observed_event_rate=float(y.mean()),forecasts=result)
    return out
def freeze(source,holdout,out):
    assert digest(Path(__file__).with_name('protocol.txt'))==PROTO
    ss=walk_rows(source);fit=train_panels(ss)
    rows,cnt,meta=held_rows(holdout,fit)
    d=dict(source_files={m:digest(Path(source)/m) for w in WALKS for m in members(w)},fit=fit,
      code_sha256=digest(__file__),protocol_sha256=PROTO,holdout_hashes={m:digest(Path(holdout)/m) for m in [PHONE,REF]},
      native_support=cnt,metadata=meta,test_reference_coordinates_read=False,forecasts=rows,source_compare=source_compare(ss))
    dump(d,out);print('freeze',digest(out),cnt,meta,len(rows),fit['prevalence'],fit['fit_counts'])
def evaluate(root,lock,want,out):
    assert digest(lock)==want
    d=json.loads(Path(lock).read_bytes())
    assert digest(__file__)==d['code_sha256']
    assert all(digest(Path(root)/m)==h for m,h in d['holdout_hashes'].items())
    g,_,_,_,ll=arrays(root);rt,q,info=rtk_meta(Path(root)/REF,g)
    with (Path(root)/REF).open(encoding='utf-8-sig',newline='') as f:
        xyz=np.array([[float(v[f'WGS84 Cartesian {k} [m]'].replace(',','.')) for k in 'XYZ'] for v in csv.DictReader(f,delimiter='\t')])
    pg,rp=common_enu(ll,xyz)
    ne=[np.linalg.norm(pg[i]-rp[j]) for j,t in enumerate(rt) if q[j] and (i:=nearest(g,int(t))) is not None]
    assert len(ne)>=10 and np.median(ne)<=20
    rows=d['forecasts']
    for r in rows:
        ia,ib=r['endpoint_indices'];u=pg[ib]-pg[ia];L=np.linalg.norm(u)
        y=target(rt,rp,r['s']+12*NS,pg[ia],u/L)
        r['y']=int(y<=L/2)
    score=score_rows(rows)
    summary=dict(lock_sha256=want,score=score,fit=d['fit'],holdout_hashes=d['holdout_hashes'],native_support=d['native_support'],
      metadata=d['metadata'],frame_check=dict(n_near=len(ne),median_phone_ref_distance=float(np.median(ne))),source_loo=d['source_compare'],
      scope='one new outdoor moving rig recording; no participant-level or street-transfer inference')
    dump(summary,out);print(json.dumps({k:v for k,v in score.items() if k.endswith('all')},indent=2))
if __name__=='__main__':
    if sys.argv[1]=='freeze':freeze(*sys.argv[2:])
    elif sys.argv[1]=='score':evaluate(*sys.argv[2:])
    else:raise ValueError(sys.argv[1])
