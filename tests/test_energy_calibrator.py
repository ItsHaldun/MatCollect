import numpy as np
import pytest
from conftest import make_material

from matcollect.core.stability_analysis.energy_calibrator import EnergyCalibrator

TRUE_OFFSETS = {"Na": 0.10, "Cl": -0.05}  # eV/atom, what the fit must recover


def pair(fractions: dict, ref_ef: float, noise: float = 0.0) -> dict:
    """Matched pair whose energy difference is generated from TRUE_OFFSETS."""
    delta = sum(x * TRUE_OFFSETS[el] for el, x in fractions.items()) + noise
    return {"ref_id": "r", "other_id": "o", "formula": "X", "ref_ef": ref_ef,
            "other_ef": ref_ef - delta, "delta": delta, "fractions": fractions}


PAIRS = [pair({"Na": 0.5, "Cl": 0.5}, -2.0),
         pair({"Na": 2 / 3, "Cl": 1 / 3}, -1.0),
         pair({"Na": 0.25, "Cl": 0.75}, -0.5)]


def fit(pairs: list[dict]) -> tuple[dict | None, dict]:
    return EnergyCalibrator({}, "ref")._fit_offsets(pairs, "other")


def test_recovers_known_offsets_exactly():
    offsets, report = fit(PAIRS)
    assert offsets == pytest.approx(TRUE_OFFSETS)
    assert report["status"] == "success"
    assert report["rmse_meV"] == pytest.approx(0.0, abs=1e-6)
    assert report["warnings"] == []


def test_underdetermined_fit_fails():
    offsets, report = fit(PAIRS[:1])
    assert offsets is None
    assert report["status"] == "failed"


def test_noisy_fit_warns_unreliable():
    noisy = [pair(p["fractions"], p["ref_ef"], noise=n)
             for p, n in zip(PAIRS * 2, [0.3, -0.3, 0.2, -0.2, 0.3, -0.3], strict=True)]
    _, report = fit(noisy)
    assert any("unreliable" in w for w in report["warnings"])
    assert all(se > 0 for se in report["offset_stderr_meV"].values())


def test_rank_deficient_fit_warns():
    same_stoich = [pair({"Na": 0.5, "Cl": 0.5}, e) for e in (-2.0, -1.5, -1.0)]
    _, report = fit(same_stoich)
    assert report["rank"] == 1
    assert any("Rank-deficient" in w for w in report["warnings"])


@pytest.mark.parametrize("reference", ["missing_db", "A"])
def test_no_calibration_when_reference_missing_or_alone(nacl, reference):
    materials = {"Cl-Na": {"A": {"a": make_material(nacl, "A", "a", -2.0)}}}
    out = EnergyCalibrator(materials, reference).calibrate()
    assert out["Cl-Na"]["A"]["a"]["normalized_attributes"]["formation_energy_per_atom"] == -2.0


def test_calibrate_end_to_end_maps_other_database_onto_reference(nacl):
    """NaCl and Na5Cl3 exist in both databases; 'other' is shifted by TRUE_OFFSETS."""
    na5cl3 = nacl.copy()
    na5cl3.replace(4, "Na")  # first Cl site -> Na
    materials = {"Cl-Na": {"ref": {}, "other": {}}}
    for mid, struct, ref_ef in [("nacl", nacl, -2.0), ("na5cl3", na5cl3, -1.0)]:
        frac = struct.composition.fractional_composition
        shift = sum(frac[el] * TRUE_OFFSETS[el] for el in TRUE_OFFSETS)
        materials["Cl-Na"]["ref"][mid] = make_material(struct, "ref", mid, ref_ef)
        materials["Cl-Na"]["other"][mid] = make_material(struct, "other", mid, ref_ef - shift)

    cal = EnergyCalibrator(materials, "ref")
    out = cal.calibrate()

    assert cal.calibration_report["other"]["n_matches"] == 2
    assert {el: cal.element_offsets[("other", el)] for el in TRUE_OFFSETS} == \
        pytest.approx(TRUE_OFFSETS)
    for mid in ("nacl", "na5cl3"):
        ref = out["Cl-Na"]["ref"][mid]["normalized_attributes"]["formation_energy_per_atom"]
        other = out["Cl-Na"]["other"][mid]["normalized_attributes"]
        assert other["formation_energy_per_atom"] == pytest.approx(ref)
        assert other["formation_energy_per_atom_uncorrected"] != pytest.approx(ref)


def test_apply_corrections_propagates_stderr(nacl):
    materials = {"Cl-Na": {"other": {"o": make_material(nacl, "other", "o", -1.0)}}}
    cal = EnergyCalibrator(materials, "ref")
    cal._covariances["other"] = (["Cl", "Na"], np.array([[4e-4, 0.0], [0.0, 4e-4]]))
    cal._apply_corrections("other", TRUE_OFFSETS)
    attrs = materials["Cl-Na"]["other"]["o"]["normalized_attributes"]
    assert attrs["calibration_correction"] == pytest.approx(0.025)
    # var = 0.5^2*4e-4 + 0.5^2*4e-4 = 2e-4
    assert attrs["calibration_correction_stderr"] == pytest.approx(np.sqrt(2e-4))
