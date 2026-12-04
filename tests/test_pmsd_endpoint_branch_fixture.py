from scripts.pmsd_endpoint_branch_fixture import NS, fixture, run


def test_relative_clock_rebinning_changes_support_without_duration_or_geometry_change():
    r = run()
    base = r["base"]
    h = r["cases"]["reanchored_relative_clock"]
    b = h["branch"]
    assert b["b"] - b["a"] == base["b"] - base["a"] == 24*NS
    assert b["physical_endpoint_xy"] == base["physical_endpoint_xy"]
    assert b["midpoint_ns"] - base["midpoint_ns"] == NS//2
    assert h["lost_offsets"] == [1]
    # Even an unchanged offset index must be run against current inputs.
    for arm in h["arm_diagnostics"].values():
        assert arm["payload_max_abs_difference"] > .05
        assert arm["branch_prediction_m"] != arm["baseline_prediction_m"]
    assert h["arm_diagnostics"][0]["fresh_scores"][0] == 1
    assert h["arm_diagnostics"][0]["stale_scores"][0] == 0


def test_physical_boundary_displacement_changes_time_position_and_target_cell():
    base, b = fixture(), fixture(start=.5)
    assert b["a"] - base["a"] == NS//2 and b["b"] == base["b"]
    assert b["physical_endpoint_xy"][0][0]-base["physical_endpoint_xy"][0][0] == .5
    assert base["target_cell"] == 12 and b["target_cell"] == 11
    assert b["target_cell"] in b["a_mask"]
    assert all(b["target_cell"] in arm["mask"] for arm in b["arms"].values())


def test_reference_only_change_does_not_change_inputs_or_support():
    base, b = fixture(), fixture(reference_error=.20)
    assert b["arms"] == base["arms"]
    assert abs(b["label_m"] - base["label_m"] - .20) < 1e-12
    assert run()["cases"]["reference_only"]["action"] == "label_only"


def test_consistent_spatial_and_temporal_coordinate_changes_cancel():
    r=run()
    b=r["cases"]["rigid_origin_control"]
    assert b["branch"]["label_m"] == r["base"]["label_m"]
    assert b["branch_offsets"] == b["base_offsets"]
    assert all(a["payload_max_abs_difference"] < 1e-12 for a in b["arm_diagnostics"].values())
