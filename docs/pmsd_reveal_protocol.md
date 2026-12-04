# S8 reveal control: reference flanks, not a gap-repair method

Use only the synchronized arm, adding exactly one independent position on
each side of the hidden target only when there is an eligible reference
within that side of the original fixed mask. Find the nearest eligible
cell on each side; inside the cell select the timestamp nearest to the
measured target time, breaking ties by stable annotation rank. Reject
unknown clock/precision eligibility upstream, never insert at q, and do
not substitute model reconstructions or GPS endpoint positions. Other
features, including endpoints and hidden truth, remain fixed. Prove
that mutation of the original masked values and of candidate values
exactly at q cannot change either the baseline or revealed input. S8
reveal data stay separate from all main scores, selection, and calibration.

Scope of this patch: position insertion and no-leakage fixture only;
it does not score a fitted S8 control or combine it with a real cohort.
