# F14 protocol: hold both sensor streams fixed, change the endpoint frame

F13 exchanges B at fixed A. This next test addresses the part that
F13 cannot isolate: the two phones' endpoint observations define
different chord directions and origins, so the same physical rover
midpoint has different scoring coordinates. Use the exact same 46
fixed-reference windows and 312 common signed offsets as F11–F13.
For each source phone, retain all its own raw interior A and B
observations and masks. Transform A and the independent midpoint to
either phone's observed chord frame; use the associated observed
endpoints in the interpolation baseline. Do this in both directions,
without choosing a preferred phone. No rover endpoint or hidden phone
fix is used to define the frame. Keep the original F09 weights and
S1 padding, with hashes verified. Native diagonal scores must equal F12.
Report all walk, source and frame cells. This is a coupled change to the
feature/target coordinate definition and endpoint baseline, not a
pure change to a score label. It does not validate either chord as
the better physical truth or score a participant transfer.
