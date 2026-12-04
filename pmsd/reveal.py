"""Isolated S8 positive-control payload, no training/calibration path."""
from dataclasses import dataclass
from math import isfinite

from pmsd.design import payload


@dataclass(frozen=True)
class ReferenceRecord:
    timestamp: int
    annotation_rank: int
    value: tuple
    accepted: bool


def make_reveal(grid,a,b,w,target_time,independent,dim_a,dim_b):
    """Return (baseline, reveal or None, selected cells).

    The caller supplies clock-/precision-admissible records and features
    in the same position coordinates as a. Main-arm data are not changed.
    """
    if grid.index(target_time)!=grid.q or grid.q not in w or not set(w)<=set(grid.domain):
        raise ValueError("target and fixed synchronized mask disagree")
    w=set(w)
    original=payload(grid,a,b,w,w,dim_a,dim_b)
    choices={}
    ranks=set()
    for r in independent:
        j=grid.index(r.timestamp)
        if not r.accepted or j==grid.q or j not in w:
            continue
        if r.annotation_rank in ranks or len(r.value)!=dim_a or not all(map(isfinite,r.value)):
            raise ValueError("ambiguous or invalid eligible reference annotation")
        ranks.add(r.annotation_rank)
        k=abs(j-grid.q),abs(r.timestamp-target_time),r.annotation_rank
        sign=-1 if j<grid.q else 1
        if sign not in choices or k<choices[sign][0]:
            choices[sign]=(k,j,r.value)
    if set(choices)!={-1,1}:
        return original,None,()
    # Discard natural input observations from every masked cell before
    # adding the independent records, then aggregate the retained position view.
    visible={j:[] if j in w else list(a[j]) for j in grid.domain}
    chosen=tuple(choices[s][1] for s in (-1,1))
    for _,j,v in choices.values():
        visible[j].append(v)
    reveal=payload(grid,visible,b,(),w,dim_a,dim_b)
    q=grid.domain.index(grid.q)
    if reveal[q]!=original[q]:
        raise AssertionError("reveal changed the target")
    return original,reveal,chosen
