"""Tests of the python API (readme 005). Run: python -m pytest tests"""
import numpy as np
import pytest

import radionuclide_data as rd


@pytest.mark.parametrize("name", ["Lu177", "lu-177", "177Lu", "LU177"])
def test_names(name):
    assert rd.nuclide_name(name) == "Lu-177"


def test_isomer_names():
    assert rd.nuclide_name("Tc99m") == "Tc-99m"
    assert rd.nuclide_name("Ir-192M2") == "Ir-192m2"
    with pytest.raises(ValueError):
        rd.nuclide_name("Lutetium")


@pytest.mark.parametrize("db, i113, i208", [("ensdf", 0.0623, 0.1041),
                                            ("ddep", 0.06223, 0.10425),
                                            ("icrp107", 0.064, 0.11)])
def test_lu177_gamma(db, i113, i208):
    g = rd.lines("Lu177", "gamma", db)
    assert g["database"] == db
    for e, i in [(112.95, i113), (208.37, i208)]:
        k = np.argmin(abs(g["energy_keV"] - e))
        assert abs(g["energy_keV"][k] - e) < 0.01
        assert g["intensity"][k] == pytest.approx(i)


def test_not_provided_and_fallback():
    with pytest.raises(rd.NotInDatabase):
        rd.lines("Lu177", "ce", "ddep")  # DDEP text tables have no electrons
    with pytest.raises(rd.NotInDatabase):
        rd.lines("Tb161", "gamma", "ddep")  # not evaluated by DDEP
    assert rd.lines("Tb161", "gamma", ["ddep", "ensdf"])["database"] == "ensdf"
    with pytest.raises(rd.NotInDatabase, match="no annihilation lines"):
        rd.lines("Lu177", "annihilation", "ddep")  # given by DDEP, but none for Lu-177
    with pytest.raises(rd.NotInDatabase):
        rd.spectrum("Lu177", "beta+", "ensdf")
    # the fallback also moves on when the nuclide has no such spectrum
    assert rd.spectrum("Cu64", "beta-", ["icrp107", "ensdf"])["database"] == "ensdf"


def test_aliases():
    assert rd.lines("Lu177", "IE", "icrp107")["type"] == "ce"
    assert rd.spectrum("Lu177", "e-", "ensdf")["type"] == "beta-"


@pytest.mark.parametrize("db", ["ensdf", "icrp107"])
def test_beta_histogram(db):
    h = rd.spectrum_histogram("Lu177", "beta-", db)
    assert len(h["edges_keV"]) == len(h["weights"]) + 1
    assert h["weights"].sum() == pytest.approx(1.0, abs=0.002)
    assert h["edges_keV"][-1] == pytest.approx(497, abs=1)


def test_combined_beta_icrp107():
    with pytest.raises(rd.NotInDatabase, match="ask for 'beta'"):
        rd.spectrum("Cu64", "beta-", "icrp107")
    assert rd.spectrum("Cu64", "beta", "icrp107")["normalisation"] == pytest.approx(0.565, abs=0.001)
    assert rd.spectrum("Cu64", "beta+", "ensdf")["normalisation"] == pytest.approx(0.174, abs=0.001)


def test_half_life_and_info():
    assert rd.half_life("Lu177", "ddep") == pytest.approx(6.644 * 86400, rel=1e-3)
    i = rd.info("Bi212", "ddep")
    fr = {m["mode"]: m["fraction"] for m in i["decay_modes"]}
    assert fr["A"] == pytest.approx(0.3593)  # recomputed (readme 002)
    assert "Lu-177" in rd.nuclides("icrp107")


def test_lines_without_intensity():
    # ENSDF gives the Ba-129m gamma lines without absolute intensities
    with pytest.raises(rd.NotInDatabase, match="without intensities"):
        rd.lines("Ba129m", "gamma", "ensdf")
    assert rd.lines("Ba129m", "gamma", ["ensdf", "icrp107"])["database"] == "icrp107"
