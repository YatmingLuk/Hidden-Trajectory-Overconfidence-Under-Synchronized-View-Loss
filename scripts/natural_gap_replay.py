"""Run original IdeaSpark natural-gap admission logic on constructed records only."""
import json
from dataclasses import replace

from pmsd.natural_gap import Anchor, Identity, Limits, Receipt, Report, Session, aggregate, classify, prove

LIMITS=Limits(step_ms=1000,heartbeat_ms=200,max_report_gap_ms=250,ack_deadline_ms=100,
              max_anchor_gap_ms=1200,max_drift_ppm=300,clock_bound_ms=10)


def stream(listener,*,start=0,stop=12000,offset=0,session="s"):
    who=Identity(listener,"boot-"+session,session)
    steps=sorted(set(range(start,stop,1000))|{stop})
    a=tuple(Anchor(n-offset,n,5) for n in steps)
    rr=[]; ack=[]
    for seq,n in enumerate(range(start,stop+1,200)):
        tok=f"{listener}:{session}:{seq}"
        rr.append(Report(seq,n-offset,tok))
        ack.append(Receipt(who,seq,tok,n-25,n+25))
    return Session(who,a,tuple(rr),True),tuple(ack)


def mutate(s,when,**kw):
    return replace(s,reports=tuple(replace(r,**kw) if r.native==when else r for r in s.reports))


def replay():
    s,a=stream("A"); t,b=stream("B")
    ack=a+b
    pa=prove("A",(s,),ack,(),LIMITS)
    pb=prove("B",(t,),ack,(),LIMITS)
    def evaluate(p=pa,q=pb,rows=(3500,8500),second=(),events=True,start=4000,stop=8000,complete=(True,True)):
        return classify(start,stop,events_qualified=events,proofs=(p,q),observations=(rows,second),original_logs_complete=complete,limits=LIMITS)

    def bp(t=t,receipts=ack,faults=()):
        return prove("B",(t,),receipts,faults,LIMITS)

    left,la=stream("B",start=2980)
    restart1,r1=stream("B",stop=5200,session="first")
    restart2,r2=stream("B",start=5800,offset=5800,session="second")
    stopped=prove("B",(restart1,restart2),a+r1+r2,((5200,5800),),LIMITS)
    badanchors=tuple(replace(x,common=x.common+200) if x.native>=6000 else x for x in t.anchors)
    missing_anchors=tuple(x for x in t.anchors if x.native!=6000)
    idcheck=next(r for r in t.reports if r.native==6000)
    wrong=tuple(replace(r,who=s.who) if r.token==idcheck.token else r for r in ack)
    late=tuple(replace(r,received_common=r.received_common+130) if r.token==idcheck.token else r for r in ack)
    missed=tuple(r for r in ack if r.token!=idcheck.token)
    # This is a public callback-only input pattern, not a real SHL/Dryad trip.
    no_telemetry=(prove("A",(),(),(),LIMITS),prove("B",(),(),(),LIMITS))
    outcomes={
        "active_silent_both_aligned":evaluate(),
        "observations_in_either_listener_end_run":evaluate(rows=(3500,),second=(8500,)),
        "truncated_export_is_not_observed_silence":evaluate(complete=(True,False)),
        "one_unknown_listener":evaluate(q=bp(replace(t,source_verified=False))),
        "clock_missing_unknown":evaluate(q=bp(replace(t,anchors=()))),
        "clock_jump_unknown":evaluate(q=bp(replace(t,anchors=badanchors))),
        "clock_anchor_gap_unknown":evaluate(q=bp(replace(t,anchors=missing_anchors))),
        "clock_error_bound_unknown":evaluate(q=bp(replace(t,anchors=tuple(
            replace(a,error_bound_ms=11) if a.native==6000 else a for a in t.anchors)))),
        "sequence_gap_unknown":evaluate(q=bp(replace(t,reports=tuple(r for r in t.reports if r.native!=6000)))),
        "missed_ack_unknown":evaluate(q=bp(receipts=missed)),
        "wrong_listener_ack_unknown":evaluate(q=bp(receipts=wrong)),
        "late_ack_unknown":evaluate(q=bp(receipts=late)),
        "write_health_failure_unknown":evaluate(q=bp(mutate(t,6000,write_health=False))),
        "failed_registration_unknown":evaluate(q=bp(mutate(t,6000,registered=False))),
        "state_transition_unknown":evaluate(q=bp(mutate(t,6000,transitioned_since_previous=True))),
        "stopped_restarted_documented_interruption":evaluate(q=stopped),
        "observed_no_overlap":evaluate(rows=(4500,5500,6500,7500)),
        "empty_only_touches_street_boundary":evaluate(rows=(4010,5510,6510,7510)),
        "one_endpoint_censored_despite_near_street_edge":evaluate(
            q=prove("B",(left,),a+la,(),LIMITS),rows=(2500,8500)),
        "disjoint_non_aligned_runs":evaluate(rows=(3500,5500,8500)),
        "confirmed_unaligned_single":evaluate(rows=(3500,4500,6500,7500,8500)),
        "missing_independent_events_unknown":evaluate(events=False),
        "callback_only_unassessable_even_with_known_fixture_events":evaluate(*no_telemetry),
    }
    return dict(scope="synthetic status and classification contract only",fixture_limits=LIMITS.__dict__,
        outcomes=outcomes,census=aggregate(outcomes.values()),
        zero_assessable=aggregate([outcomes["missing_independent_events_unknown"]]))


if __name__=="__main__":
    print(json.dumps(replay(),indent=2,sort_keys=True,allow_nan=False))
