import numpy as np
import pytest

from gammaupc.core import GammaUPC
from helpers import assert_close, assert_finite_positive, assert_leq


def test_two_instances_do_not_cross_talk():
    g1 = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")
    g2 = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")

    f1a = g1.flux_x1x2(1e-3, 2e-3, nuclear_profile="HS")
    f2 = g2.flux_x1x2(1e-3, 2e-3)
    f1b = g1.flux_x1x2(1e-3, 2e-3, nuclear_profile="HS")

    assert f1a == pytest.approx(f1b, rel=1e-12, abs=1e-14)
    assert f1a != f2


def test_flux_x1x2_pp_vectorized_matches_scalar():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")

    x1 = [1e-3, 2e-3, 3e-3]
    x2 = [2e-3, 3e-3, 4e-3]

    vec = g.flux_x1x2(x1, x2)
    ref = [g.flux_x1x2(a, b) for a, b in zip(x1, x2)]

    for v, r in zip(vec, ref):
        assert_close(float(v), float(r), rel=1e-12, abs_=1e-14)


def test_flux_x1x2_shape_mismatch_raises():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")
    with pytest.raises(ValueError, match="same shape"):
        g.flux_x1x2([1e-3, 2e-3], [2e-3])


def test_pp_flux_smoke():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")

    f = g.flux_x1x2(1e-3, 2e-3)
    f1 = g.flux_x1x2(1e-3, 2e-3, ignore_survival_suppression=True)

    assert_finite_positive(f)
    assert_finite_positive(f1)
    assert_leq(f, f1)


def test_pa_hardsphere_force_bound():
    g = GammaUPC.get("p", "Pb208", 4000.0, 1570.0, FF="EDFF")

    x1, x2 = 1e-3, 2e-3
    f = g.flux_x1x2(x1, x2, nuclear_profile="HS")
    f1 = g.flux_x1x2(x1, x2, nuclear_profile="HS", ignore_survival_suppression=True)

    assert_finite_positive(f)
    assert_finite_positive(f1)
    assert_leq(f, f1)


def test_pa_woodssaxon_force_bound():
    g = GammaUPC.get("p", "Pb208", 4000.0, 1570.0, FF="EDFF")

    x1, x2 = 1e-3, 2e-3
    f = g.flux_x1x2(x1, x2, nuclear_profile="WS")
    f1 = g.flux_x1x2(x1, x2, nuclear_profile="WS", ignore_survival_suppression=True)

    assert_finite_positive(f)
    assert_finite_positive(f1)
    assert_leq(f, f1)


def test_ab_hardsphere_force_bound():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")

    x1, x2 = 1e-3, 2e-3
    f = g.flux_x1x2(x1, x2, nuclear_profile="HS")
    f1 = g.flux_x1x2(x1, x2, nuclear_profile="HS", ignore_survival_suppression=True)

    assert_finite_positive(f)
    assert_finite_positive(f1)
    assert_leq(f, f1)


def test_ab_woodssaxon_force_bound():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")

    x1, x2 = 1e-3, 2e-3
    f = g.flux_x1x2(x1, x2, nuclear_profile="WS")
    f1 = g.flux_x1x2(x1, x2, nuclear_profile="WS", ignore_survival_suppression=True)

    assert_finite_positive(f)
    assert_finite_positive(f1)
    assert_leq(f, f1)


def test_ab_identical_beams_symmetry_hs():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")

    x1, x2 = 1e-3, 2e-3
    f12 = g.flux_x1x2(x1, x2, nuclear_profile="HS")
    f21 = g.flux_x1x2(x2, x1, nuclear_profile="HS")

    assert_close(f12, f21, rel=1e-9, abs_=1e-14)


def test_ab_identical_beams_symmetry_ws():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")

    x1, x2 = 1e-3, 2e-3
    f12 = g.flux_x1x2(x1, x2, nuclear_profile="WS")
    f21 = g.flux_x1x2(x2, x1, nuclear_profile="WS")

    assert_close(f12, f21, rel=1e-9, abs_=1e-14)


def test_pa_orientation_invariance_hs():
    g_pa = GammaUPC.get("p", "Pb208", 4000.0, 1570.0, FF="EDFF")
    g_ap = GammaUPC.get("Pb208", "p", 1570.0, 4000.0, FF="EDFF")

    x1, x2 = 1e-3, 2e-3
    f_pa = g_pa.flux_x1x2(x1, x2, nuclear_profile="HS")
    f_ap = g_ap.flux_x1x2(x2, x1, nuclear_profile="HS")

    assert_close(f_pa, f_ap, rel=1e-9, abs_=1e-14)


def test_pa_orientation_invariance_ws():
    g_pa = GammaUPC.get("p", "Pb208", 4000.0, 1570.0, FF="EDFF")
    g_ap = GammaUPC.get("Pb208", "p", 1570.0, 4000.0, FF="EDFF")

    x1, x2 = 1e-3, 2e-3
    f_pa = g_pa.flux_x1x2(x1, x2, nuclear_profile="WS")
    f_ap = g_ap.flux_x1x2(x2, x1, nuclear_profile="WS")

    assert_close(f_pa, f_ap, rel=1e-9, abs_=1e-14)


def test_flux_default_profile_matches_ws_for_ions():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")

    x1, x2 = 1e-3, 2e-3
    f_default = g.flux_x1x2(x1, x2)
    f_ws = g.flux_x1x2(x1, x2, nuclear_profile="WS")

    assert_close(f_default, f_ws, rel=1e-12, abs_=1e-14)


def test_invalid_nuclear_profile_raises():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")
    with pytest.raises(ValueError, match="nuclear_profile"):
        g.flux_x1x2(1e-3, 2e-3, nuclear_profile="BAD")


def test_ignore_survival_warns_when_profile_provided():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")
    with pytest.warns(UserWarning, match="overrides nuclear_profile"):
        g.flux_x1x2(1e-3, 2e-3, nuclear_profile="HS", ignore_survival_suppression=True)


def test_flux_scaling_smoothness():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")

    tau = 1e-4
    ell = np.linspace(0.0, np.log(1.0 / tau), 100)

    x1 = np.exp(-ell)
    x2 = tau / x1

    vals = g.flux_x1x2(x1, x2)
    assert np.all(np.isfinite(vals))
    assert np.all(vals >= 0.0)


def test_charge_formfactor_smoke():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="ChFF")

    f = g.flux_x1x2(1e-3, 2e-3, nuclear_profile="WS")
    f1 = g.flux_x1x2(1e-3, 2e-3, nuclear_profile="WS", ignore_survival_suppression=True)

    assert_finite_positive(f)
    assert_finite_positive(f1)
    assert_leq(f, f1)