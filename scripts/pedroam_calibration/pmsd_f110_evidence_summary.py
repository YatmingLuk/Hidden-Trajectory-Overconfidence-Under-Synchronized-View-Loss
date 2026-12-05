"""Exact non-pooled crosswalk of F106–F109 probability comparisons."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

FILES=('F106_retained_interval.json','F107_tampere_interval_transfer.json',
       'F108_equal_width_summary.json','F109_hervanta_interval_transfer.json')


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('results',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    f106,f107,f108,f109=[json.loads((a.results/n).read_bytes()) for n in FILES]
    native={}
    common={}
    def add(dest,name,n,ret,ep,m,aggregation):
        r,e=(x['interval_score_m'] for x in (ret,ep))
        z=[x[3] for x in m]
        ranks={'retained':r,'endpoint':e,'neural_min':min(z),'neural_max':max(z)}
        winner=('retained' if r<min(e,*z)-1e-9 else 'endpoint' if e<min(r,*z)-1e-9 else
            'all_neural' if max(z)<min(r,e)-1e-9 else
            'tie' if max(r,e,*z)-min(r,e,*z)<1e-9 else 'mixed')
        dest[name]=dict(n=n,aggregation=aggregation,retained=ret,endpoint=ep,neural_means=m,
                        proper_score_m=ranks,best=winner)
    mkeys=('coverage','width_m','median_mae_m','interval_score_m')
    def named(metrics): return dict(zip(mkeys,metrics))
    for n,x in f106['panels'].items():
        m=[[y['metrics'][q] for q in mkeys] for y in x['frozen_neural_recipe_arm']]
        add(native,n,x['windows'],x['retained_symmetric'],x['endpoint_symmetric'],m,
            'two recipes by sync/shifted (signs averaged)')
    for n,x in f107['panels'].items():
        key='campus/'+n
        neu=[[y[q] for q in ('coverage','width_m','mae_m','interval_score_m')] for y in x['neural_s1']]
        add(native,key,x['n'],x['retained'],x['endpoint'],neu,'two recipes by sync/earlier/later')
        def equal(c):
            return [row[-1] for row in f108['aggregate_rows'] if row[0]==n and row[1]==c]
        add(common,key,x['n'],named(equal('retained_cell')[0]),named(equal('endpoint')[0]),
            equal('neural_median'),'two recipes by sync/earlier/later')
    for n,x in f109['simple'].items():
        z=[row for row in f109['aggregate_rows'] if row[0]==n]
        add(native,n,x['n'],x['retained'],x['endpoint_native_radius'],[row[3] for row in z],
            'two recipes by sync/earlier/later')
        add(common,n,x['n'],x['retained'],x['endpoint_equal_radius'],[row[4] for row in z],
            'two recipes by sync/earlier/later')
    assert len(native)==9 and len(common)==7
    out=dict(sources_sha256={n:sha256((a.results/n).read_bytes()).hexdigest() for n in FILES},
        neural_metrics=mkeys,native=native,equal_width=common,
        native_best_counts=dict(Counter(x['best'] for x in native.values())),
        equal_width_best_counts=dict(Counter(x['best'] for x in common.values())))
    a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
