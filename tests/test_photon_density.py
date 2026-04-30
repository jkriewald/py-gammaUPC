import numpy as np
import pytest

from gammaupc.core import GammaUPC


def test_photon_number_density_scalar_proton_edff():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")
    val = g.photon_number_density(10.0, 10.0, beam="beam1")
    assert np.isfinite(val)
    assert val >= 0.0


def test_photon_number_density_vector_proton_edff():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")
    b = np.array([5.0, 10.0, 20.0])
    val = g.photon_number_density(b, 10.0, beam="beam1")
    assert val.shape == b.shape
    assert np.all(np.isfinite(val))
    assert np.all(val >= 0.0)


def test_photon_number_density_scalar_ion_edff():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")
    val = g.photon_number_density(10.0, 10.0, beam="beam1")
    assert np.isfinite(val)
    assert val >= 0.0


def test_photon_number_density_scalar_proton_chff():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="ChFF", proton_FF_correction=True)
    val = g.photon_number_density(10.0, 10.0, beam="beam1")
    assert np.isfinite(val)
    assert val >= 0.0


def test_photon_number_density_vector_ion_chff():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="ChFF")
    b = np.array([5.0, 10.0, 20.0])
    val = g.photon_number_density(b, 10.0, beam="beam1")
    assert val.shape == b.shape
    assert np.all(np.isfinite(val))
    assert np.all(val >= 0.0)


def test_photon_number_density_invalid_beam_raises():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")
    with pytest.raises(ValueError, match="beam must be"):
        g.photon_number_density(10.0, 10.0, beam="foo")