import numpy as np
import pytest

from gammaupc.core import GammaUPC
from helpers import assert_finite_positive


def test_generate_Q2_scalar_proton():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")
    q2 = g.generate_Q2(1e-3, beam="beam1", Q2max=2.0)
    assert np.isfinite(q2)
    assert q2 >= 0.0


def test_generate_Q2_vector_proton_shape():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")
    x = np.array([1e-4, 1e-3, 1e-2])
    q2 = g.generate_Q2(x, beam="beam1", Q2max=2.0)
    assert q2.shape == x.shape
    assert np.all(np.isfinite(q2))
    assert np.all(q2 >= 0.0)


def test_generate_Q2_with_N_shape_scalar():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")
    q2 = g.generate_Q2(1e-3, beam="beam1", Q2max=2.0, N=5)
    assert q2.shape == (5,)
    assert np.all(np.isfinite(q2))
    assert np.all(q2 >= 0.0)


def test_generate_Q2_with_N_shape_vector():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")
    x = np.array([1e-4, 1e-3, 1e-2])
    q2 = g.generate_Q2(x, beam="beam1", Q2max=2.0, N=4)
    assert q2.shape == (3, 4)
    assert np.all(np.isfinite(q2))
    assert np.all(q2 >= 0.0)


def test_generate_Q2_ion_smoke():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")
    q2 = g.generate_Q2(1e-3, beam="beam1", Q2max=2.0)
    assert np.isfinite(q2)
    assert q2 >= 0.0


def test_generate_Q2_invalid_beam_raises():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")
    with pytest.raises(ValueError, match="beam must be"):
        g.generate_Q2(1e-3, beam="foo")


def test_flux_single_scalar_proton_edff():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")
    f = g.flux_single(1e-3, beam="beam1")
    assert np.isfinite(f)
    assert f >= 0.0


def test_flux_single_vector_proton_edff():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")
    x = np.array([1e-4, 1e-3, 1e-2])
    f = g.flux_single(x, beam="beam1")
    assert f.shape == x.shape
    assert np.all(np.isfinite(f))
    assert np.all(f >= 0.0)


def test_flux_single_scalar_ion_edff():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")
    f = g.flux_single(1e-3, beam="beam1")
    assert np.isfinite(f)
    assert f >= 0.0


def test_flux_single_scalar_proton_chff():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="ChFF", proton_FF_correction=True)
    f = g.flux_single(1e-3, beam="beam1")
    assert np.isfinite(f)
    assert f >= 0.0


def test_flux_single_vector_ion_chff():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="ChFF")
    x = np.array([1e-4, 1e-3, 1e-2])
    f = g.flux_single(x, beam="beam1")
    assert f.shape == x.shape
    assert np.all(np.isfinite(f))
    assert np.all(f >= 0.0)


def test_flux_single_invalid_beam_raises():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")
    with pytest.raises(ValueError, match="beam must be"):
        g.flux_single(1e-3, beam="foo")