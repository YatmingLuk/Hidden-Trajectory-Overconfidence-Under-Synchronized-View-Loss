"""A frozen retained-position interval compared with S1-calibrated S6 controls."""
import argparse
import csv
from fractions import Fraction
from hashlib import file_digest
import json
from pathlib import Path
from statistics import mean

from pmsd.decision_kernel import quantile
from pmsd.design import Grid, paired_score
from .pmsd_f67_endpoint_interval import (
    ARCHIVE, BASE, METRICS, P03_SHA, R, README, data_windows, neural, read, take_uliss,
)

GRID = Grid(0,24_000_000_000,1_000_000_000)
FROZEN_RADIUS = 10.201514622462765


def sha(p):
    with p.open('rb') as f:
        return file_digest(f,'sha256').hexdigest()


def center(xs):
    a=xs[0]
    q=GRID.domain.index(GRID.q)
    assert a.shape==(len(GRID.domain),4) and not a[q,2]
    assert all((x[:,[0,2]]==a[:,[0,2]]).all() for x in xs.values())
    lo=max(j for j in range(q) if a[j,2])
    hi=min(j for j in range(q+1,len(a)) if a[j,2])
    return float((a[lo,0]*(hi-q)+a[hi,0]*(q-lo))/(hi-lo))


def summarize(rows,radius,predict):
    vals=[]
    for xs,y in rows:
        x=predict(xs)
        l,m,u=x-radius,x,x+radius
        v=paired_score((l,m,u),y)
        err=abs(x-y)
        assert abs(v[2]-err)<1e-12
        assert abs(v[-1]-(2*radius+20*max(0.,err-radius)))<1e-10
        vals.append(v)
    return dict(zip(METRICS,map(mean,zip(*vals))))


def neural_rows(panel,n,ref):
    p=R/('F49_P03_grouped_scores.csv' if panel=='P03' else 'F48_grouped_holdout_scores.csv')
    cols=METRICS if panel=='P03' else ('coverage_fraction','width_m','predictive_median_mae_m','interval_score_m')
    rows=[]
    with p.open() as f:
        for x in csv.DictReader(f):
            if panel!='P03' and x['panel']!=panel: continue
            assert int(x['windows' if panel=='P03' else 'test_windows'])==n
            rows.append(dict(key=[x[k] for k in ('architecture','recipe','seed','sign','arm')],
                metrics=dict(zip(METRICS,[float(x['s1_'+q]) for q in cols]))))
    assert len(rows)==48 and len({tuple(x['key']) for x in rows})==48
    means=[]
    for arm in ('sync','shifted'):
        for recipe in ('continuous_only','three_arm'):
            selected=[x['metrics'] for x in rows if x['key'][1]==recipe and x['key'][-1]==arm]
            assert len(selected)==12
            a={q:mean(x[q] for x in selected) for q in METRICS}
            assert a==neural(panel,n,arm,'s1',recipe)==ref['neural'][arm][recipe]
            means.append(dict(arm=arm,recipe=recipe,metrics=a))
    return rows,means


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for v in ('s1','s2','p03','archive','readme','out'):
        p.add_argument('--'+v,type=Path,required=True)
    a=p.parse_args()
    assert sha(a.archive)==ARCHIVE and sha(a.readme)==README and sha(a.p03)==P03_SHA
    info=read(BASE/'results/pmsd_mirrored_real_scores.json')['symmetric_offsets_only']['cohorts']
    src=take_uliss(a.s1,(2,3),info,'S1')
    assert {k:len(v) for k,v in src.items()}=={'TEST_02':2,'TEST_03':7}
    s1=sum(src.values(),[])
    # Freeze before opening test targets. The midpoint is not shifted by calibration.
    def halfwidth(predict):
        return quantile([(abs(y-predict(x)),1) for x,y in s1],Fraction(9,10))
    retained=halfwidth(center)
    assert retained==FROZEN_RADIUS
    endpoint=halfwidth(lambda _:0.)
    u=take_uliss(a.s2,(4,5,6),info,'S2')
    assert {k:len(v) for k,v in u.items()}=={'TEST_04':7,'TEST_05':7,'TEST_06':12}
    pp=data_windows(a.p03,'P03',read(R/'F49_P03_support.json')['members'],31)
    old=read(R/'F67_endpoint_interval.json')['panels']
    panels={}
    for panel,rows in [('P03',pp),('ULISS_S2',sum(u.values(),[]))]:
        n=len(rows)
        ref=old[panel]['probabilistic']['s1']
        frows,means=neural_rows(panel,n,ref)
        baseline=summarize(rows,retained,center)
        ctrl=summarize(rows,endpoint,lambda _:0.)
        assert abs(ctrl['median_mae_m']-old[panel]['point_interpolation_mae_m'])<1e-10
        field='interval_score_m'
        panels[panel]=dict(windows=n,retained_symmetric=baseline,endpoint_symmetric=ctrl,
            f67_endpoint_residual_quantiles=ref['endpoint'],frozen_neural_recipe_arm=means,
            same_holdout_neural_fit_arm_count=len(frows),
            neural_fits_lower_interval_score=sum(x['metrics'][field]<baseline[field] for x in frows),
            comparison_range_neural_minus_retained_m=[
                f(x['metrics'][field]-baseline[field] for x in means) for f in (min,max)])
    panels['ULISS_S2']['retained_by_walk']={k:dict(windows=len(v),**summarize(v,retained,center)) for k,v in u.items()}
    a.out.write_text(json.dumps(dict(
        source_windows=9,source_archive_sha256=ARCHIVE,source_readme_sha256=README,p03_archive_sha256=P03_SHA,
        archived_score_hashes={n:sha(R/n) for n in ('F49_P03_grouped_scores.csv','F48_grouped_holdout_scores.csv','F67_endpoint_interval.json')},
        nominal_coverage=.9,retained_radius_m=retained,endpoint_radius_m=endpoint,
        panels=panels),indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
