import numpy as np

from scripts.pmsd_target_coupling_witness import run


def test_same_observables_can_have_opposing_risk_order():
    z=run(1024)
    assert all(len(x)==10 and 12 in x for x in z["masks"].values())
    l,r,b=z["worlds"].values()
    for s,sel in ((-2,r),(2,l)):
        c=sel["sync_minus_shift"][s]
        assert c["fixed_width"][0]<-.05 and c["fixed_width"][2]>.1
        assert abs(c["matched_oracle"][0])<1e-12
        c=b["sync_minus_shift"][s]
        assert c["fixed_width"][0]>.02 and c["fixed_width"][2]<0
        assert abs(c["matched_oracle"][0])<1e-12
    np.testing.assert_array_equal(l["sync_minus_shift"][-2]["fixed_width"],np.zeros(4))
    np.testing.assert_array_equal(r["sync_minus_shift"][2]["fixed_width"],np.zeros(4))
