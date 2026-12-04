"""S3/S8 conservative status gate and natural observation silence classifier.

All times are signed integer milliseconds on a specified clock, except
piecewise mapped bounds retained as exact Fractions. The caller provides
authenticated and pilot-validated telemetry; the schema does not create
trust or verify the claimed error bound from callback rows.
"""
from bisect import bisect_right
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import pairwise
from typing import NamedTuple


@dataclass(frozen=True)
class Limits:
    step_ms: int
    heartbeat_ms: int
    max_report_gap_ms: int
    ack_deadline_ms: int
    max_anchor_gap_ms: int
    max_drift_ppm: int
    clock_bound_ms: int
    max_cells: int = 10000

    def __post_init__(self):
        if (not 0<self.heartbeat_ms<=self.max_report_gap_ms<self.step_ms or
            not 0<self.ack_deadline_ms<self.step_ms or
            not 0<self.clock_bound_ms<self.step_ms or
            min(self.max_anchor_gap_ms,self.max_drift_ppm,self.max_cells)<1):
            raise ValueError("invalid limits")


class Identity(NamedTuple):
    listener: str
    boot: str
    session: str


@dataclass(frozen=True)
class Anchor:
    native: int
    common: int
    error_bound_ms: int
    accepted: bool = True


@dataclass(frozen=True)
class Report:
    seq: int
    native: int
    token: str
    registered: bool = True
    write_health: bool = True
    transitioned_since_previous: bool = False


@dataclass(frozen=True)
class Receipt:
    who: Identity
    seq: int
    token: str
    sent_common: int
    received_common: int


@dataclass(frozen=True)
class Session:
    who: Identity
    anchors: tuple
    reports: tuple
    source_verified: bool = False


@dataclass(frozen=True)
class Proof:
    listener: str
    healthy: tuple
    interruption: tuple
    diagnostic: dict


def overlap(lo,hi,x,y):
    return max(lo,x)<min(hi,y)


def covered(spans,lo,hi):
    return any(x<=lo and hi<=y for x,y in spans)


class Clock:
    def __init__(self,anchors,limit):
        self.anchors=tuple(anchors)
        self.start=tuple(a.native for a in anchors)
        self.allowed=set()
        self.runs=[]
        mono=all(a.native<b.native and a.common<b.common for a,b in pairwise(anchors))
        if not mono or len(anchors)<2:
            return
        for i,(a,b) in enumerate(pairwise(anchors)):
            dn,dg=b.native-a.native,b.common-a.common
            if (a.accepted and b.accepted and
                all(0<=x.error_bound_ms<=limit.clock_bound_ms for x in (a,b)) and
                0<dn<=limit.max_anchor_gap_ms and
                abs(dg-dn)*1_000_000<=limit.max_drift_ppm*dn):
                self.allowed.add(i)
                if self.runs and self.runs[-1][1]==a.native:
                    self.runs[-1]=(self.runs[-1][0],b.native)
                else:
                    self.runs.append((a.native,b.native))

    def map(self,t):
        i=bisect_right(self.start,t)-1
        if i not in self.allowed:
            if i>0 and self.start[i]==t and i-1 in self.allowed:
                i-=1
            else:
                return None
        a,b=self.anchors[i:i+2]
        return Fraction(a.common)+Fraction((b.common-a.common)*(t-a.native),b.native-a.native)

    def valid_path(self,a,b):
        return a<b and covered(self.runs,a,b)


def prove(listener,sessions,receipts,interruptions,limits):
    if not listener:
        raise ValueError("listener identity required")
    faults=tuple(sorted(interruptions))
    if any(a>=b for a,b in faults):
        raise ValueError("empty documented fault")
    # Do not trust a token reused across streams or sessions.
    receipts=tuple(receipts)
    ack={}
    tokens=Counter(r.token for r in receipts)
    for r in receipts:
        if tokens[r.token]==1:
            ack[r.token]=r
    findings=Counter()
    sessions=tuple(sessions)
    if len({s.who for s in sessions})!=len(sessions):
        raise ValueError("duplicate session identifier")
    tok=Counter(r.token for s in sessions for r in s.reports)
    all_spans=[]
    for s in sessions:
        if s.who.listener!=listener or not s.who.session or not s.who.boot or not s.source_verified:
            findings["unverified_session_identity"]+=1
            continue
        if any(a.native>=b.native or a.seq>=b.seq for a,b in pairwise(s.reports)):
            findings["nonmonotone_report_log"]+=1
            continue
        clock=Clock(s.anchors,limits)
        valid={}
        for r in s.reports:
            t=clock.map(r.native)
            receipt=ack.get(r.token)
            if not r.registered or not r.write_health:
                findings["subscription_or_write_health_failed"]+=1
            elif t is None:
                findings["unknown_report_clock"]+=1
            elif (not r.token or tok[r.token]!=1 or receipt is None or
                  receipt.who!=s.who or receipt.seq!=r.seq):
                findings["receipt_missing_mismatched_or_reused"]+=1
            elif not (0<=receipt.received_common-receipt.sent_common<=limits.ack_deadline_ms and
                      receipt.sent_common<=t-limits.clock_bound_ms and
                      t+limits.clock_bound_ms<=receipt.received_common):
                findings["receipt_late_or_time_uncertain"]+=1
            else:
                valid[r.seq]=t
        chain=[]
        for a,b in pairwise(s.reports):
            if a.seq not in valid or b.seq not in valid:
                continue
            t,u=valid[a.seq],valid[b.seq]
            pad=limits.clock_bound_ms
            if (a.seq+1!=b.seq or b.transitioned_since_previous or
                not 0<b.native-a.native<=limits.max_report_gap_ms or
                not 0<u-t<=limits.max_report_gap_ms or not clock.valid_path(a.native,b.native) or
                any(overlap(t-pad,u+pad,x,y) for x,y in faults)):
                findings["unsafe_adjacent_status_span"]+=1
                continue
            if chain and chain[-1][1]==t:
                chain[-1]=(chain[-1][0],u)
            else:
                chain.append((t,u))
        all_spans.extend((a+limits.clock_bound_ms,b-limits.clock_bound_ms) for a,b in chain
                         if b-a>2*limits.clock_bound_ms)
    all_spans.sort()
    if any(a[1]>b[0] for a,b in pairwise(all_spans)):
        # A single logical listener cannot independently establish concurrent boots.
        findings["overlapping_sessions_or_clock_regimes"]+=1
        all_spans=[]
    return Proof(listener,tuple(all_spans),faults,dict(findings))


def classify(a,b,*,events_qualified,proofs,observations,original_logs_complete,limits):
    """observations is original admissibly aligned common-clock timestamps per listener.

    No mask, imputation, or sampled substitute belongs in observations.
    """
    A,B=proofs
    completed=tuple(original_logs_complete)
    observed=tuple(observations)
    if len(completed)!=2 or len(observed)!=2:
        raise ValueError("one completeness flag and observation stream per listener")
    if A.listener==B.listener:
        raise ValueError("two independent listener identities required")
    d=limits.step_ms
    reasons=[]
    if not events_qualified or a is None or b is None or a>=b:
        return dict(status="unassessable", reasons=["event_or_reference_match_failed"],runs={})
    if completed!=(True,True):
        reasons.append("original_observation_log_unavailable")
    lo,hi=a-d,b+d
    if (hi-lo)//d>limits.max_cells:
        raise ValueError("comparison window exceeds cap")
    if any(overlap(lo,hi,x,y) for p in (A,B) for x,y in p.interruption):
        reasons.append("documented_interruption")
    # Require the entire physical comparison interval, not merely the cells.
    if not all(covered(p.healthy,lo,hi) for p in (A,B)):
        reasons.append("listener_status_or_clock_unverified")
    if reasons:
        return dict(status="unassessable",reasons=reasons,runs={})
    first=-1; last=(hi-a)//d-1
    health=lambda j: all(covered(p.healthy,a+j*d,a+(j+1)*d) for p in (A,B))
    occupied={(x-a)//d for values in observed for x in values}
    counts=Counter()
    consumed=set()
    for j in range(first,last+1):
        if (j in consumed or j in occupied or
            not overlap(a+j*d,a+(j+1)*d,a,b)):
            continue
        left=right=j
        while left-1 not in occupied and health(left-1):
            left-=1
            if j-left>=limits.max_cells:
                raise ValueError("leftward extension exceeds cap")
        while right+1 not in occupied and health(right+1):
            right+=1
            if right-j>=limits.max_cells:
                raise ValueError("rightward extension exceeds cap")
        consumed.update(range(left,right+1))
        closed_left=left-1 in occupied and health(left-1)
        closed_right=right+1 in occupied and health(right+1)
        if not closed_left or not closed_right:
            counts["boundary_censored"]+=1
        elif abs(left*d)<=d and abs(a+(right+1)*d-b)<=d:
            counts["aligned"]+=1
        else:
            counts["unaligned"]+=1
    status=next((s for s in ("aligned","boundary_censored","unaligned") if counts[s]),"no_overlap")
    return dict(status=status,reasons=[],runs=dict(counts))


def aggregate(cases):
    cases=list(cases)
    status=Counter(x["status"] for x in cases)
    reason=Counter(s for x in cases for s in x["reasons"])
    run=Counter()
    for x in cases:
        run.update(x["runs"])
    n=len(cases); a=n-status["unassessable"]; o=a-status["no_overlap"]
    divisor=lambda x,y: x/y if y else None
    label=("aligned","unaligned","boundary_censored")
    r=sum(run.values())
    return dict(attempted=n,assessable=a,unassessable=status["unassessable"],no_overlap=status["no_overlap"],
        overlapping_trips=o,trip_reason_counts=dict(reason),distinct_overlapping_runs=r,
        trip_category_counts={k:status[k] for k in label},run_category_counts={k:run[k] for k in label},
        overlap_fraction_of_assessable=divisor(o,a),aligned_fraction_of_assessable=divisor(status["aligned"],a),
        trip_category_fraction_of_overlapping={k:divisor(status[k],o) for k in label},
        run_category_fraction_of_overlapping={k:divisor(run[k],r) for k in label},
        unassessable_reason_fraction_of_attempted={k:divisor(v,n) for k,v in reason.items()})
