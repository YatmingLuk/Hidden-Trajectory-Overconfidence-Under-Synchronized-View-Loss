"""Transfer frozen F106 intervals to exact F95 Tampere support without fitting."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
from statistics import mean
import numpy as np

from .pmsd_f56_campus_reveal import PANELS, panel, source
from .pmsd_f96_tampere_anchor_attribution import comparisons
from .pmsd_f106_retained_interval import R, center, read, sha, summarize


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('data',type=Path)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    checks=source(a.data,False)
    f95,f106=[read(R/n) for n in ('F95_tampere_native_position.json','F106_retained_interval.json')]
    assert checks==f95['fixed_archive_members']
    radius=f106['retained_radius_m']
    endpoint=f106['endpoint_radius_m']
    collected=defaultdict(list)
    for row in f95['fit_rows']:
        f=dict(zip(f95['fit_columns'],row,strict=True))
        v=f['archived_padded_groups']['s1']
        assert abs(v[2]-f['point_mae_m'])<1e-10
        collected[f['panel'],f['recipe'],f['arm']].append(v)
    output={}
    for walk,((ph,ro),tag,n) in PANELS.items():
        orig,support=panel(a.data,ph,ro)
        assert len(orig)==n and support==read(R/f'{tag}_support.json')['panels'][walk]
        diag,err=comparisons(a.data,ph,ro,orig)
        np.testing.assert_allclose(err[:,1],[abs(center(x)-y) for x,y in orig],atol=1e-12,rtol=0)
        names=('endpoints','retained_position_cell_centers','retained_position_native_times')
        np.testing.assert_allclose(err.mean(axis=0),[f95['controls'][walk]['mae_m'][k] for k in names],atol=1e-12,rtol=0)
        c=summarize(orig,radius,center)
        ep=summarize(orig,endpoint,lambda _:0.)
        misses=[]
        for i,(_,ce,ne) in enumerate(err):
            if ce<=radius:
                continue
            mode={k:list(map(float,(pa,an,sg))) for j,k,pa,an,sg in diag if i==j}
            if 'retained' in mode:
                assert abs(abs(mode['retained'][2])-ne)<1e-12
            misses.append(dict(window_ordinal=i+1,absolute_cell_error_m=float(ce),
                endpoint_error_m=float(err[i,0]),distance_outside_m=float(ce-radius),
                interval_score_penalty_m=float(20*(ce-radius)),anchor_diagnostics_m=mode))
        extra=mean([20*max(0,float(ce-radius)) for ce in err[:,1]])
        assert abs(c['interval_score_m']-c['width_m']-extra)<1e-10
        neural=[]
        for (pa,recipe,arm),g in sorted(collected.items()):
            if pa!=walk: continue
            assert len(g)==6
            cv,wi,ma,sc=map(mean,zip(*g))
            neural.append(dict(recipe=recipe,arm=arm,coverage=cv,width_m=wi,mae_m=ma,interval_score_m=sc,
                mean_miss_penalty_m=sc-wi,retained_minus_neural_score_m=c['interval_score_m']-sc,
                retained_minus_neural_width_m=c['width_m']-wi,
                retained_minus_neural_miss_penalty_m=extra-(sc-wi)))
        assert len(neural)==6
        output[walk]=dict(n=n,retained=c,endpoint=ep,retained_miss_penalty_mean_m=extra,
            retained_misses=misses,neural_s1=neural)
    a.out.write_text(json.dumps(dict(calibration={'retained_radius_m':radius,'endpoint_radius_m':endpoint},
        parent_sha256={n:sha(R/n) for n in ('F95_tampere_native_position.json','F106_retained_interval.json')},
        anchor_diagnostic_columns=['reference_path','phone_anchor','signed_error'],
        panels=output),indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
