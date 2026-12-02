import pytest

from matcollect.core.database_search import optimade_extractor
from matcollect.core.database_search.optimade_extractor import OptimadeExtractor


@pytest.fixture
def extractor(monkeypatch):
    """Extractor with the network client stubbed out."""
    monkeypatch.setattr(optimade_extractor, "OptimadeClient", lambda **_: None)
    return OptimadeExtractor()


@pytest.mark.parametrize(("attrs", "expected"), [
    ({"reduced_formula": "NaCl"}, "Cl-Na"),
    ({"chemical_formula": "Fe2O3"}, "Fe-O"),
    ({"elements": ["O", "Li"]}, "Li-O"),
    ({}, None),
])
def test_parse_chemsys(extractor, attrs, expected):
    assert extractor._parse_chemsys(attrs) == expected


def test_parse_composition_from_species(extractor):
    out = extractor._parse_composition({"species_at_sites": ["Fe", "Fe", "O", "O", "O", "O"]})
    assert out["composition"] == {"Fe": 2, "O": 4}
    assert out["composition_reduced"] == {"Fe": 1, "O": 2}
    assert out["composition_fractional"] == pytest.approx({"Fe": 1 / 3, "O": 2 / 3})


def test_parse_composition_without_data_returns_none(extractor):
    assert set(extractor._parse_composition({}).values()) == {None}


@pytest.mark.parametrize(("attrs", "database", "expected"), [
    ({"_oqmd_delta_e": "-1.5"}, "oqmd", -1.5),
    ({"_mp_stability": {"gga_gga+u": {"formation_energy_per_atom": -2.0}}},
     "materialsproject", -2.0),
    # Only GGA/GGA+U is used: no fallback to r2SCAN or mixed energies
    ({"_mp_stability": {"r2scan": {"formation_energy_per_atom": -2.5}}},
     "materialsproject", None),
    ({"_mp_stability": {"gga_gga+u_r2scan": {"formation_energy_per_atom": -2.5}}},
     "materialsproject", None),
    ({"_mp_stability": {"gga_gga+u": {"formation_energy_per_atom": None},
                        "r2scan": {"formation_energy_per_atom": -2.5}}},
     "materialsproject", None),
    ({"_mp_stability": {"gga_gga+u": {}}}, "materialsproject", None),
    ({"_mp_stability": None}, "materialsproject", None),
    ({"_mp_stability": {"gga_gga+u": {"formation_energy_per_atom": -2.0}}}, "oqmd", None),
    ({"_oqmd_delta_e": "not a number"}, "oqmd", None),
])
def test_formation_energy_extraction(extractor, attrs, database, expected):
    assert extractor._get_formation_energy_per_atom(attrs, database) == expected
