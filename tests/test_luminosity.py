import math
import numpy as np
import pytest

from gammaupc.core import GammaUPC
from helpers import assert_close, assert_finite_positive, explicit_lumi


def test_pp_lumi_matches_explicit_integration():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")

    W = 100.0

    L_num = explicit_lumi(g, W, ignore_survival_suppression=False, nuclear_profile="WS", npts=6000)
    L_api = g.lumi(W, ignore_survival_suppression=False, nuclear_profile="WS")

    s = 4.0 * g.beam_config.ebeam1 * g.beam_config.ebeam2
    dL_num = (2.0 * W / s) * L_num
    dL_api = g.diff_lumi(W, ignore_survival_suppression=False, nuclear_profile="WS")

    assert_finite_positive(L_num)
    assert_finite_positive(L_api)
    assert math.isclose(L_num, L_api, rel_tol=5e-4, abs_tol=1e-12)

    assert_finite_positive(dL_num)
    assert_finite_positive(dL_api)
    assert math.isclose(dL_num, dL_api, rel_tol=5e-4, abs_tol=1e-12)


def test_pbpb_ws_lumi_matches_explicit_integration():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")

    W = 20.0

    L_num = explicit_lumi(g, W, ignore_survival_suppression=False, nuclear_profile="WS", npts=5000)
    L_api = g.lumi(W, ignore_survival_suppression=False, nuclear_profile="WS")

    s = 4.0 * g.beam_config.ebeam1 * g.beam_config.ebeam2
    dL_num = (2.0 * W / s) * L_num
    dL_api = g.diff_lumi(W, ignore_survival_suppression=False, nuclear_profile="WS")

    assert_finite_positive(L_num)
    assert_finite_positive(L_api)
    assert math.isclose(L_num, L_api, rel_tol=2e-3, abs_tol=1e-12)

    assert_finite_positive(dL_num)
    assert_finite_positive(dL_api)
    assert math.isclose(dL_num, dL_api, rel_tol=2e-3, abs_tol=1e-12)


def test_lumi_vectorized_matches_scalar():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")

    W = np.array([20.0, 50.0, 100.0])
    vec = g.lumi(W)
    ref = np.array([g.lumi(float(w)) for w in W])

    assert np.all(np.isfinite(vec))
    assert np.all(vec >= 0.0)
    assert np.allclose(vec, ref, rtol=1e-12, atol=1e-14)


def test_diff_lumi_vectorized_matches_scalar():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")

    W = np.array([20.0, 50.0, 100.0])
    vec = g.diff_lumi(W)
    ref = np.array([g.diff_lumi(float(w)) for w in W])

    assert np.all(np.isfinite(vec))
    assert np.all(vec >= 0.0)
    assert np.allclose(vec, ref, rtol=1e-12, atol=1e-14)


def test_deltab_W_vectorized_matches_scalar():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")

    W = np.array([10.0, 20.0, 50.0])
    vec = g.deltab_W(W)
    ref = np.array([g.deltab_W(float(w)) for w in W])

    assert np.all(np.isfinite(vec))
    assert np.all(vec >= 0.0)
    assert np.allclose(vec, ref, rtol=1e-12, atol=1e-14)


def test_lumi_default_profile_matches_ws_for_ions():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")
    W = 20.0
    assert_close(
        g.lumi(W),
        g.lumi(W, nuclear_profile="WS"),
        rel=1e-12,
        abs_=1e-14,
    )


def test_diff_lumi_default_profile_matches_ws_for_ions():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")
    W = 20.0
    assert_close(
        g.diff_lumi(W),
        g.diff_lumi(W, nuclear_profile="WS"),
        rel=1e-12,
        abs_=1e-14,
    )


def test_lumi_invalid_profile_raises():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")
    with pytest.raises(ValueError, match="nuclear_profile"):
        g.lumi(20.0, nuclear_profile="BAD")


def test_diff_lumi_invalid_profile_raises():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")
    with pytest.raises(ValueError, match="nuclear_profile"):
        g.diff_lumi(20.0, nuclear_profile="BAD")


def test_lumi_ignore_survival_warns_when_profile_provided():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")
    with pytest.warns(UserWarning, match="overrides nuclear_profile"):
        g.lumi(20.0, nuclear_profile="HS", ignore_survival_suppression=True)


def test_diff_lumi_ignore_survival_warns_when_profile_provided():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")
    with pytest.warns(UserWarning, match="overrides nuclear_profile"):
        g.diff_lumi(20.0, nuclear_profile="HS", ignore_survival_suppression=True)