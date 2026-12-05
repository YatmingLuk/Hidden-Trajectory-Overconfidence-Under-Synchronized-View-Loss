"""Recompute F45's three-block threshold from grouped F33/F40 evidence only."""
import argparse
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path

P = F(9, 10)
P04_LT = F(11, 12)
S1_EXPECT = (F(8, 9), F(11, 12))

def limits(s_lt, s_le, p_lt, p_le_min, p_le_max):
    assert 0 <= s_lt <= s_le <= 1 and 0 <= p_lt <= p_le_min <= p_le_max <= 1
    return (3*P-s_lt-p_lt, 3*P-s_le-p_le_max, 3*P-s_le-p_le_min)

def relation(c_lt, c_le, p04_tie, a, c):
    assert 0 <= c_lt <= c_le <= 1
    assert 0 <= p04_tie <= 1-P04_LT
    if c_lt >= a:
        return -1
    return 0 if c_le >= c-p04_tie else 1

def direct(s1, p04, third):
    # Arbitrary synthetic score locations: -1, 0 (the old cutoff), +1.
    # Compare by explicitly pooling and evaluating the inverse empirical CDF.
    blocks = (s1, p04, third)
    pairs = sorted((score, w/3) for lo, le in blocks
                   for score, w in zip((-1,0,1),(lo,le-lo,1-le)) if w > 0)
    mass = F(0)
    for score, w in pairs:
        mass += w
        if mass >= P:
            return score
    raise AssertionError("mass not normalized")

def verify(a,b,c):
    e = F(1,1800)
    grid=sorted({F(0),F(1),*(x+y for x in (a,b,c) for y in (-e,0,e))})
    checked = 0
    for tie in (F(0),F(1,24),F(1,12)):
        for lo in grid:
            for le in grid:
                if lo <= le:
                    assert relation(lo,le,tie,a,c) == direct(S1_EXPECT,(P04_LT,P04_LT+tie),(lo,le))
                    checked += 1
    assert relation(a,a,0,a,c) == -1
    assert relation(c-e,c,0,a,c) == 0
    assert relation(c-e,c-e,0,a,c) == 1
    assert relation(b,b,F(1,12),a,c) == 0
    assert relation(b-e,b-e,F(1,12),a,c) == 1
    return checked+5

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("public_f33_json", type=Path)
    args=parser.parse_args()
    data=args.public_f33_json.read_bytes()
    r=json.loads(data)["results"]
    found=[]
    for model in r.values():
        for recipe in model.values():
            for spec in recipe.values():
                passes=spec["weight_by_pass"].values()
                all_m, above, at = [sum(F(str(z[k])) for z in passes) for k in
                                    ("weight","weight_strictly_above_cutoff","weight_exactly_at_cutoff")]
                found.append(((all_m-above-at)/all_m,(all_m-above)/all_m))
    assert len(found)==12 and set(found)=={S1_EXPECT}
    a,b,c=limits(*S1_EXPECT,P04_LT,P04_LT,F(1))
    assert (a,b,c)==(F(161,180),F(47,60),F(13,15))
    def fmt(x): return {"exact":str(x),"percent":float(100*x)}
    print(json.dumps({
        "analysis": "conditional; not newly calibrated or scored",
        "public_f33_json_sha256": hashlib.sha256(data).hexdigest(),
        "verified_fits":len(found),
        "existing_s1_mass_strictly_below_old_pad":fmt(S1_EXPECT[0]),
        "existing_s1_mass_at_or_below_old_pad":fmt(S1_EXPECT[1]),
        "existing_p04_mass_strictly_below_old_pad":fmt(P04_LT),
        "p04_exact_tie_mass_known":False,
        "cap_on_p04_tie_mass":fmt(1-P04_LT),
        "third_block_strict_mass_threshold_for_lower_pad": fmt(a),
        "third_block_inclusive_mass_boundary_for_no_increase_min_max":list(map(fmt,(b,c))),
        "conditional_inclusive_boundary": "13/15 - P04 tie mass",
        "synthetic_inverse_cdf_checks_passed":verify(a,b,c),
        "real_third_block_scored":False,"held_out_sets_rescored":False,
    },indent=2))
if __name__=="__main__":
    main()
