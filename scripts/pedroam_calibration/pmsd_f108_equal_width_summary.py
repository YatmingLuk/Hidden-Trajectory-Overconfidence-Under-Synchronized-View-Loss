"""Verify replay parity and compare the three centers at exactly the F106 width."""
from argparse import ArgumentParser
from collections import defaultdict
import json
from pathlib import Path
from statistics import mean

from .pmsd_f106_retained_interval import FROZEN_RADIUS, R, read, sha


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('replay',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    b=read(a.replay)
    rows=b.pop('same_width_rows')
    f95=R/'F95_tampere_native_position.json'
    f107=R/'F107_tampere_interval_transfer.json'
    assert b==read(f95)
    assert read(f107)['calibration']['retained_radius_m']==FROZEN_RADIUS
    fits={(x[0],x[1],x[2],x[3],x[4]):x[5] for x in b['fit_rows']}
    assert len(fits)==108 and len(rows)==324
    grouped=defaultdict(list)
    seen=set()
    for w,seed,arch,recipe,arm,center,v in rows:
        fitid=(w,seed,arch,recipe,arm)
        identifier=(*fitid,center)
        assert fitid in fits and identifier not in seen
        seen.add(identifier)
        assert abs(v[1]-2*FROZEN_RADIUS)<1e-12
        if center=='neural_median':
            assert abs(v[2]-fits[fitid])<1e-12
        else:
            pointname={'endpoint':'endpoints','retained_cell':'retained_position_cell_centers'}[center]
            assert abs(v[2]-b['controls'][w]['mae_m'][pointname])<1e-12
        grouped[w,center,recipe,arm].append(v)
    summary=[]
    bywalk=defaultdict(set)
    for (w,c,r,h), grp in sorted(grouped.items()):
        assert len(grp)==6
        values=list(map(mean,zip(*grp)))
        summary.append([w,c,r,h,values])
        if c!='neural_median':
            bywalk[w,c].add(tuple(values))
    for (_,c), z in bywalk.items():
        assert c in ('retained_cell','endpoint') and len(z)==1
    a.out.write_text(json.dumps(dict(radius_m=FROZEN_RADIUS,score_metrics=['coverage','width_m','mae_m','interval_score_m'],
        aggregate_columns=['walk','center','recipe','arm','metrics'],old_tables_sha256={p.name:sha(p) for p in (f95,f107)},
        verified_original_score_groups=b['verified_padded_groups'],aggregate_rows=summary,
        fit_row_columns=['walk','seed','arch','recipe','arm','center','metrics'],fit_rows=rows),
        allow_nan=False,separators=(',',':'))+'\n')


if __name__=='__main__':
    main()
