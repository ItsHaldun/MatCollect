import pytest
from conftest import cscl, make_material
from pymatgen.core import Composition

from matcollect.core.stability_analysis.e_above_hull_analyzer import HullAnalyzer
from matcollect.core.utils.pymatgen_helper import FormationEnergyEntry


@pytest.fixture
def offline_analyzer(monkeypatch):
    """Elemental references at 0 eV/atom instead of fetching them over OPTIMADE."""
    terminals = {el: [FormationEnergyEntry(Composition(el), 0.0, entry_id=el)]
                 for el in ("Na", "Cl", "H")}
    monkeypatch.setattr(HullAnalyzer, "_get_terminal_entries", lambda self: terminals)
    return lambda materials: HullAnalyzer(materials, "mp")


def test_energy_above_hull_binary(offline_analyzer, nacl):
    materials = {"Cl-Na": {"A": {
        "stable": make_material(nacl, "A", "stable", -2.0),
        "meta": make_material(cscl(), "A", "meta", -1.9),  # 0.1 eV/atom above NaCl
    }}}
    hull, _ = offline_analyzer(materials).analyze()
    e_hull = {mid: m["normalized_attributes"]["energy_above_hull"]
              for mid, m in hull["Cl-Na"]["A"].items()}
    assert e_hull == pytest.approx({"stable": 0.0, "meta": 0.1})


def test_filter_stable_materials(offline_analyzer, nacl):
    def mat(mid, e_hull):
        m = make_material(nacl, "A", mid, -1.0)
        m["normalized_attributes"]["energy_above_hull"] = e_hull
        return m
    materials = {"Cl-Na": {"A": {"a": mat("a", 0.0), "b": mat("b", 0.05),
                                 "c": mat("c", 0.2), "d": mat("d", None)}}}
    kept = offline_analyzer(materials).filter_stable_materials(materials, 0.05)
    assert set(kept["Cl-Na"]["A"]) == {"a", "b"}


@pytest.mark.parametrize(("value", "expected"), [
    ("mp", "mp"),
    ("https://alexandria.icams.rub.de/pbe", "alexandria"),
    ("http://www.oqmd.org/", "oqmd"),
])
def test_resolve_provider(value, expected):
    assert HullAnalyzer._resolve_terminal_energy_provider(value) == expected


def test_resolve_unknown_provider_raises():
    with pytest.raises(ValueError, match="Could not resolve"):
        HullAnalyzer._resolve_terminal_energy_provider("https://unknown.example.org")
