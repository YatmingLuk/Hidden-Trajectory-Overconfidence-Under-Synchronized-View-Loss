"""F114: source-development synthetic pilots; no external data. Python 3, NumPy, SciPy."""
from fractions import Fraction as F
from statistics import NormalDist
import json, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.optimize import minimize
from scipy.special import ndtr

SEED = 240511
ALPHA = .10
Z90 = NormalDist().inv_cdf(1-ALPHA/2)
THRESHOLDS = (-1., 0., 1.)

def diagnostic():
    # One native row per interior cell. C is outside the union, A is unchanged.
    domain = set(range(-5, 6))
    w = set(range(-2, 3))
    a = domain-w
    masks = {}
    for k in (-1,1):
        other = {x+k for x in w}
        c = domain-(w|other)
        rs, ro = domain-w, domain-other
        assert c < rs and c < ro and 0 not in (a|rs|ro) and len(rs)==len(ro)
        assert len(rs-c)==len(ro-c)==1 and len(a)==len(domain)-len(w)
        masks[str(k)] = dict(A=sorted(a), coarse_B=sorted(c),
            sync_restored=sorted(rs-c), offset_restored=sorted(ro-c),
            A_deleted_native_rows_and_cells=len(w),
            B_deleted_native_rows_and_cells_perArm=len(other))
    # Embedded analytic cases: shared information fixes a context. Every rich
    # arm restores one informative draw; unmodelled other visible rows are inert.
    gh, gw = np.polynomial.hermite.hermgauss(80)
    gw = gw/np.sqrt(np.pi)
    gaussian, binary = [], []
    for k in (-1,1):
        for arm in ("sync","offset"):
            noise = 1.3 if arm=="sync" else (.55 if k<0 else 2.1)
            v = .9
            gain = v/(v+noise)
            rv = v*noise/(v+noise)
            for c,m in enumerate((-.8,.8)):
                rm = m + gain*np.sqrt(2*(v+noise))*gh
                revision = float(gw @ ((rm-m)**2))
                cdf = [float(gw @ ndtr((z-rm)/np.sqrt(rv))-ndtr((z-m)/np.sqrt(v))) for z in THRESHOLDS]
                assert abs(revision-(v-rv))<1e-12 and max(map(abs,cdf))<1e-12
                gaussian.append(dict(k=k,arm=arm,context=c,revision_sq=revision,variance_drop=v-rv,cdf_residual=cdf))
            # Both arms have the same context-conditional marginal P(Y=0).
            # Their rich refinements differ and are represented by equally
            # likely branches. Conditional on Y the observations can be
            # realized independently by Bayes' rule in a single joint law.
            delta = F(1,10) if arm=="sync" else (F(1,20) if k<0 else F(3,20))
            for label in ("oracle","blind_coarse"):
                vals = []
                for c,p in enumerate((F(7,10),F(3,10))):
                    rich = [p-delta,p+delta]
                    pc = p if label=="oracle" else F(1,2)
                    v = lambda x: x*(1-x)
                    revision = sum((x-pc)**2 for x in rich)/2
                    drop = v(pc)-sum(v(x) for x in rich)/2
                    vals.append(dict(context=c,coarse_cdf=float(pc),rich_cdf=list(map(float,rich)),
                        cdf_residual=float(sum(rich)/2-pc),revision_sq=float(revision),
                        variance_drop=float(drop),moment_residual=float(revision-drop)))
                pooled = sum(t["cdf_residual"] for t in vals)/2
                assert abs(pooled)<1e-12 and all(t["moment_residual"]==0 for t in vals)
                assert max(abs(t["cdf_residual"]) for t in vals)==(0 if label=="oracle" else .2)
                binary.append(dict(k=k,arm=arm,forecast=label,contexts=vals,pooled_cdf_residual=pooled))
    return dict(mask_fixture=masks,normal_cdf_thresholds=THRESHOLDS,gaussian=gaussian,skew_binary_at_0=binary)

def cv(a,b): # Brownian bridge, endpoint-conditioned on a 12-second grid.
    return (np.minimum(a,b)-a*b/12)*.42

def generate(n, rng, shift=False):
    # Each simulated walk has two repeats of each distance x quality profile.
    g = np.tile(np.repeat([0,1],6),(n,1))
    q = np.tile(np.tile([0,0,1,1,2,2],2),(n,1))
    times = np.stack([np.where(g==0,5.,2.),np.where(g==0,7.,10.)],axis=-1)
    qual = np.stack([np.where(q==0,-1.,np.where(q==1,-1.,1.)),np.where(q<=1,np.where(q==0,-1.,1.),1.)],axis=-1)
    qual += rng.uniform(-.3,.3,qual.shape) # available continuous proxy, not true noise
    actual = qual.copy()
    if shift: # documented synthetic stress: "good" quality proxy stops being reliable on far walks
        actual = np.where((g==1)[...,None] & (qual<0), -qual, qual)
    variance = .80*np.exp(1.25*actual)
    K = cv(times[..., :,None],times[...,None,:])
    cross = cv(times,6.)
    v = cv(6.,6.)
    full = np.concatenate((np.concatenate((np.full((n,12,1,1),v),cross[...,None,:]),axis=-1),
        np.concatenate((cross[..., :,None],K),axis=-1)),axis=-2)
    innovation = np.sqrt(.35)*rng.normal(size=(n,1,5))+np.sqrt(.65)*rng.normal(size=(n,12,5))
    latent = (np.linalg.cholesky(full) @ innovation[...,:3,None])[...,0]
    obs = latent[...,1:]+np.sqrt(variance)*innovation[...,3:]
    h = np.linalg.solve(K+1.15*np.eye(2),cross[...,None])[...,0]
    # Fixed ordinary Kalman-bridge mean, shared by ALL interval estimates.
    m = np.sum(h*obs,axis=-1)
    process = v-2*np.sum(h*cross,axis=-1)+np.einsum("...i,...ij,...j->...",h,K,h)
    actual_scale = np.sqrt(process+np.sum(h*h*variance,axis=-1))
    return dict(error=latent[...,0]-m, abs_error=np.abs(latent[...,0]-m),
        geom=g, group=q, qual=qual, h=h, process=process, oracle=actual_scale)

def scale(p,d):
    logvar=p[0]+p[1]*d["qual"]
    return np.sqrt(d["process"]+np.sum(d["h"]**2*np.exp(logvar),axis=-1))

def conformal(x):
    a=np.sort(np.ravel(x))
    return float(a[min(len(a)-1,int(np.ceil((len(a)+1)*(1-ALPHA)))-1)])

def score(d,width):
    a=d["abs_error"]
    inside = a<=width
    wis=2*width+2/ALPHA*np.maximum(a-width,0)
    return dict(interval=wis, cover=inside, width=2*width, mae=a)

def prediction():
    training, calib, evaluation, stress, boot = map(np.random.default_rng,np.random.SeedSequence(SEED).spawn(5))
    tr,ca,te,sh = generate(320,training),generate(200,calib),generate(400,evaluation),generate(400,stress,True)
    def objective(p):
        var=scale(p,tr)**2
        return float(np.mean(np.log(var)+tr["error"]**2/var)/2)
    fit=minimize(objective,[0.,0.],bounds=[(-4,3),(-3,3)],method="L-BFGS-B")
    assert fit.success
    p=fit.x
    qprop=conformal(ca["abs_error"]/scale(p,ca))
    nominal=(float(np.log(1.15)),0.)
    qpooled=conformal(ca["abs_error"]/scale(nominal,ca))
    # Conventional same-center local split calibration on both visible covariates.
    local=[[conformal(ca["abs_error"][(ca["geom"]==g)&(ca["group"]==q)]/
                      scale(nominal,ca)[(ca["geom"]==g)&(ca["group"]==q)]) for q in range(3)] for g in range(2)]
    # Smooth same-center conventional adaptive calibration using identical
    # continuous metadata: fit log residual magnitude, then calibrate globally.
    def log_features(d):
        mean_q = d["qual"].mean(axis=-1)
        contrast_q = np.abs(d["qual"][...,0]-d["qual"][...,1])
        g = d["geom"]
        return np.stack((np.ones_like(mean_q),g,mean_q,contrast_q,
                         g*mean_q,g*contrast_q),axis=-1)
    coef=np.linalg.lstsq(log_features(tr).reshape(-1,6),
        np.log(np.maximum(tr["abs_error"],1e-6)).ravel(),rcond=None)[0]
    smooth=lambda d: np.exp(log_features(d)@coef)
    q_smooth=conformal(ca["abs_error"]/smooth(ca))
    def evaluate(d):
        s0=scale(nominal,d)
        methods={"plain_bridge": Z90*s0, "pooled_normalized":qpooled*s0,
           "adaptive_local_joint":np.asarray(local)[d["geom"],d["group"]]*s0,
           "adaptive_smooth_joint":q_smooth*smooth(d),
           "proposed_quality_model":qprop*scale(p,d), "oracle_fixed_center": Z90*d["oracle"]}
        masks={"all": d["geom"]>=0, "difficult_far_poor":(d["geom"]==1)&(d["group"]==2)}
        for g in range(2):
            for q in range(3):
                masks[f"distance{g}_quality{q}"]=(d["geom"]==g)&(d["group"]==q)
        idx=boot.integers(0,len(d["geom"]),size=(3000,len(d["geom"])))
        out={}
        for group, mask in masks.items():
            summary={m:{k:np.asarray(v)[mask].reshape(len(mask),-1).mean(1)
                for k,v in score(d,x).items()} for m,x in methods.items()}
            metrics={m:{k:float(v.mean()) for k,v in stats.items()} for m,stats in summary.items()}
            comp={}
            pstats=summary["proposed_quality_model"]
            for m,s in summary.items():
                if m=="proposed_quality_model":continue
                delta={k:pstats[k]-s[k] for k in s}
                comp[m]={k:dict(delta=float(val.mean()),paired_walk_bootstrap_95=np.quantile(val[idx].mean(1),[.025,.975]).tolist())
                    for k,val in delta.items() if k in ("interval","cover")}
                assert np.array_equal(pstats["mae"],s["mae"])
            out[group]=dict(n_walks=len(mask),n_windows=int(mask.sum()),means=metrics,proposed_minus=comp)
        return out
    return dict(seed=SEED, nominal_coverage=1-ALPHA, n_walks=dict(fit=320,calibration=200,development_evaluation=400,stress=400),
        windows_per_walk=12, bootstrap_draws=3000, quality_labels=["both_good","mixed","both_poor"],
        fitted_log_noise_intercept_slope=list(map(float,p)), q_proposed=qprop, q_pooled=qpooled,
        adaptive_local_normalized_q=local, adaptive_smooth_coef=coef.tolist(), adaptive_smooth_q=q_smooth, in_distribution=evaluate(te), quality_proxy_shift=evaluate(sh))

def main():
    import argparse
    cli=argparse.ArgumentParser()
    cli.add_argument("output",type=Path)
    args=cli.parse_args()
    result=dict(versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),
        scope="synthetic source development only; no official holdout",pilot_A=diagnostic(),pilot_B=prediction())
    args.output.write_text(json.dumps(result,separators=(",",":"),sort_keys=True)+"\n")
if __name__=="__main__":
    main()

