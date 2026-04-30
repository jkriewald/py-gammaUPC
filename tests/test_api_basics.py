import pickle

import pytest

import gammaupc
from gammaupc.core import GammaUPC, BeamConfig, list_supported_beams


def test_list_supported_beams_contains_expected_entries():
    beams = list_supported_beams()
    assert "p" in beams
    assert "Pb208" in beams
    assert "Au197" in beams


def test_version_is_exposed():
    assert isinstance(gammaupc.__version__, str)
    assert gammaupc.__version__


def test_identical_configs_return_identical_instance():
    g1 = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")
    g2 = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")
    assert g1 is g2


def test_clear_cache_recreates_instance():
    g1 = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")
    GammaUPC.clear_cache()
    g2 = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")
    assert g1 is not g2


def test_cache_info_reports_cached_instances():
    GammaUPC.clear_cache()
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")

    info = GammaUPC.cache_info()

    assert info["size"] == 1
    assert info["alive_workers"] == 1
    assert info["closed_workers"] == 0
    assert "total_worker_rss_bytes" in info
    assert "total_worker_rss_mb" in info
    assert len(info["instances"]) == 1

    entry = info["instances"][0]
    assert entry["beam_config"]["beam1"] == "p"
    assert entry["beam_config"]["beam2"] == "p"
    assert entry["beam_config"]["collision_type"] == "pp"
    assert entry["use_charge_formfactor"] is False
    assert entry["worker_pid"] is not None
    assert entry["worker_alive"] is True
    assert "worker_rss_bytes" in entry
    assert "worker_rss_mb" in entry
    assert entry["connection_open"] is True

    g.close()


def test_cache_summary_is_human_readable():
    GammaUPC.clear_cache()
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")

    summary = GammaUPC.cache_summary()

    assert "GammaUPC cache:" in summary
    assert "p+p" in summary
    assert "EDFF" in summary

    g.close()


def test_close_all_alias_clears_cache():
    GammaUPC.clear_cache()
    GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")

    GammaUPC.close_all()

    assert GammaUPC.cache_info()["size"] == 0


def test_different_configs_return_different_instances():
    g1 = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")
    g2 = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="ChFF")
    assert g1 is not g2


def test_beam_aliases_are_canonicalized():
    g = GammaUPC.get("proton", "lead", 6500.0, 2560.0, FF="EDFF")
    assert g.beam_config.beam1 == "p"
    assert g.beam_config.beam2 == "Pb208"


def test_invalid_beam_raises():
    with pytest.raises(ValueError, match="Unsupported beam"):
        GammaUPC.get("foo", "p", 1.0, 1.0)


def test_invalid_ff_raises():
    with pytest.raises(ValueError, match="FF"):
        GammaUPC.get("p", "p", 6500.0, 6500.0, FF="banana")


def test_invalid_beam_energy_raises():
    with pytest.raises(ValueError, match="ebeam1"):
        GammaUPC.get("p", "p", 0.0, 6500.0)


def test_pickle_guard_explains_live_worker():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")
    with pytest.raises(TypeError, match="cannot be pickled"):
        pickle.dumps(g)


def test_public_input_validation_rejects_obvious_invalid_values():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")

    with pytest.raises(ValueError, match="x1"):
        g.flux_x1x2(-1e-3, 1e-3)
    with pytest.raises(ValueError, match="scale"):
        g.lumi(-1.0)
    with pytest.raises(ValueError, match="N"):
        g.generate_Q2(1e-3, N=0)
    with pytest.raises(ValueError, match="b"):
        g.photon_number_density(-1.0, 10.0)
    with pytest.raises(ValueError, match="Ebeam"):
        g.flux_single(1e-3, Ebeam=0.0)


def test_beam_config_property():
    g = GammaUPC.get("p", "Pb208", 4000.0, 1570.0, FF="EDFF")
    bc = g.beam_config
    assert isinstance(bc, BeamConfig)
    assert bc.beam1 == "p"
    assert bc.beam2 == "Pb208"
    assert bc.ebeam1 == 4000.0
    assert bc.ebeam2 == 1570.0


def test_use_charge_formfactor_property():
    g1 = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="ChFF")
    g2 = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")
    assert g1.use_charge_formfactor is True
    assert g2.use_charge_formfactor is False


def test_repr_contains_useful_info():
    g = GammaUPC.get("p", "Pb208", 4000.0, 1570.0, FF="EDFF")
    r = repr(g)
    assert "GammaUPC(" in r
    assert "beam1='p'" in r
    assert "beam2='Pb208'" in r
    assert "ebeam1=4000.0" in r


def test_markdown_repr_contains_info():
    g = GammaUPC.get("p", "Pb208", 4000.0, 1570.0, FF="EDFF")
    md = g._repr_markdown_()
    assert "GammaUPC" in md
    assert "Beam 1: p" in md
    assert "Beam 2: Pb208" in md


def test_context_manager_closes_instance():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")
    with g as gg:
        assert gg is g
        val = gg.flux_x1x2(1e-3, 2e-3)
        assert val >= 0.0

    with pytest.raises(RuntimeError, match="closed"):
        g.get_beams()


def test_close_then_restart_raises():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")
    g.close()
    with pytest.raises(RuntimeError, match="closed"):
        g.restart()


def test_restart_keeps_instance_usable():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")
    before = g.flux_x1x2(1e-3, 2e-3)
    g.restart()
    after = g.flux_x1x2(1e-3, 2e-3)
    assert after >= 0.0
    assert before == pytest.approx(after, rel=1e-12, abs=1e-14)


def test_get_beams_matches_config():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")
    bc = g.get_beams()
    assert bc.beam1 == "Pb208"
    assert bc.beam2 == "Pb208"
    assert bc.a1 == 208
    assert bc.z1 == 82
    assert bc.a2 == 208
    assert bc.z2 == 82


def test_get_nuclear_info_smoke():
    g = GammaUPC.get("Pb208", "Pb208", 2760.0, 2760.0, FF="EDFF")
    info = g.get_nuclear_info("Pb208")
    assert "Z" in info
    assert "R" in info
    assert "aa" in info
    assert "w" in info
    assert info["Z"] == 82


def test_get_nuclear_info_rejects_proton():
    g = GammaUPC.get("p", "p", 6500.0, 6500.0, FF="EDFF")
    with pytest.raises(ValueError, match="Unsupported ion"):
        g.get_nuclear_info("p")
