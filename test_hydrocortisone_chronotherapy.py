"""
Unit tests for hydrocortisone_chronotherapy.py

Run with either:
    python test_hydrocortisone_chronotherapy.py
    pytest -q
"""

import numpy as np
import hydrocortisone_chronotherapy as h


def test_solver_matches_analytic_solutions():
    """RK4 vs closed-form Bateman function and constant-infusion curve."""
    e_bateman, e_infusion = h.validate()
    assert e_bateman < 0.001      # percent of peak
    assert e_infusion < 0.001     # percent of steady state


def test_reference_is_dose_consistent_and_positive():
    """Reference mean equals the dose-implied mean; concentrations stay positive."""
    t = np.arange(0, 24, h.DT)
    ref = h.target(t)
    assert abs(ref.mean() - h.MEAN_TGT) < 0.1
    assert ref.min() > 0


def test_inversion_is_feasible():
    """Feedforward inversion R = V*(C' + ke*C) never needs a negative rate."""
    t = np.arange(0, 24, h.DT)
    assert np.min(h.target_dot(t) + h.KE * h.target(t)) >= 0


def test_all_regimens_have_equal_exposure():
    """Linearity: equal daily dose gives equal 24-h AUC (within 0.5%)."""
    D = h.DOSE_MG
    standard = [(7.0, 0.5 * D), (13.0, 0.25 * D), (19.0, 0.25 * D)]
    flat = lambda t: D * h.NMOL_MG / 24
    circadian = lambda t: (D * h.NMOL_MG / 24) * h.target(t) / h.MEAN_TGT
    aucs = [
        h.metrics(h.simulate(doses=standard))[4],
        h.metrics(h.simulate(rate=flat))[4],
        h.metrics(h.simulate(rate=circadian))[4],
    ]
    assert (max(aucs) - min(aucs)) / np.mean(aucs) < 0.005


def test_timing_changes_time_in_range():
    """Headline claim: shifting the morning tablet earlier raises time-in-range
    above the standard 07/13/19 schedule at the same total dose."""
    D = h.DOSE_MG
    standard = [(7.0, 0.5 * D), (13.0, 0.25 * D), (19.0, 0.25 * D)]
    earlier = [(5.0, 0.5 * D), (9.5, 0.25 * D), (14.0, 0.25 * D)]
    tir_standard = h.metrics(h.simulate(doses=standard))[1]
    tir_earlier = h.metrics(h.simulate(doses=earlier))[1]
    assert tir_earlier > tir_standard


def test_flat_infusion_has_lowest_time_in_range():
    """Flat infusion is the worst match to the circadian reference."""
    D = h.DOSE_MG
    standard = [(7.0, 0.5 * D), (13.0, 0.25 * D), (19.0, 0.25 * D)]
    flat = lambda t: D * h.NMOL_MG / 24
    tir_flat = h.metrics(h.simulate(rate=flat))[1]
    tir_standard = h.metrics(h.simulate(doses=standard))[1]
    assert tir_flat < tir_standard


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for fn in tests:
        fn()
        print(f"PASS  {fn.__name__}")
    print(f"\n{len(tests)} tests passed")
