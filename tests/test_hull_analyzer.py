import pytest
from conftest import cscl, make_material
from pymatgen.core import Composition, Lattice, Structure

from matcollect.core.stability_analysis.e_above_hull_analyzer import HullAnalyzer
from matcollect.core.utils.pymatgen_helper import FormationEnergyEntry


def reference_entry(formula: str, e_form_per_atom: float) -> FormationEnergyEntry:
    """Terminal-provider entry; FormationEnergyEntry takes the total formation energy."""
    comp = Composition(formula)
    return FormationEnergyEntry(comp, e_form_per_atom * comp.num_atoms, entry_id=f"ref-{formula}")


@pytest.fixture
def offline_analyzer(monkeypatch):
    """Elemental references at 0 eV/atom instead of fetching them over OPTIMADE.

    Extra terminal-provider compounds can be passed as {chemsys: [entries]}.
    """
    def build(materials: dict, extra_terminals: dict | None = None) -> HullAnalyzer:
        terminals = {el: [FormationEnergyEntry(Composition(el), 0.0, entry_id=el)]
                     for el in ("Na", "Cl", "K", "H")}
        terminals.update(extra_terminals or {})
        monkeypatch.setattr(HullAnalyzer, "_get_terminal_entries", lambda self: terminals)
        return HullAnalyzer(materials, "mp")
    return build


def knacl2() -> Structure:
    return Structure(Lattice.cubic(6.0), ["K", "Na", "Cl", "Cl"],
                     [[0, 0, 0], [0.5, 0.5, 0.5], [0.5, 0, 0], [0, 0.5, 0]])


def e_hull_of(hull: dict, chemsys: str, db: str = "A") -> dict:
    return {mid: m["normalized_attributes"]["energy_above_hull"]
            for mid, m in hull[chemsys][db].items()}


def test_energy_above_hull_binary(offline_analyzer, nacl):
    materials = {"Cl-Na": {"A": {
        "stable": make_material(nacl, "A", "stable", -2.0),
        "meta": make_material(cscl(), "A", "meta", -1.9),  # 0.1 eV/atom above NaCl
    }}}
    hull, _ = offline_analyzer(materials).analyze()
    e_hull = {mid: m["normalized_attributes"]["energy_above_hull"]
              for mid, m in hull["Cl-Na"]["A"].items()}
    assert e_hull == pytest.approx({"stable": 0.0, "meta": 0.1})


def test_user_subsystem_enters_higher_order_hull(offline_analyzer, nacl):
    # KNaCl2 decomposes into KCl + NaCl. The user's NaCl (-2.0) is lower than the reference
    # NaCl (-1.5), so the hull at KNaCl2 is (-2.0 + -2.0) / 2 = -2.0, not -1.75.
    materials = {
        "Cl-Na": {"A": {"nacl": make_material(nacl, "A", "nacl", -2.0)}},
        "Cl-K-Na": {"A": {"knacl2": make_material(knacl2(), "A", "knacl2", -1.9)}},
    }
    extra = {"Cl-K": [reference_entry("KCl", -2.0)], "Cl-Na": [reference_entry("NaCl", -1.5)]}
    analyzer = offline_analyzer(materials, extra)
    hull, _ = analyzer.analyze()
    assert e_hull_of(hull, "Cl-K-Na") == pytest.approx({"knacl2": 0.1})

    # The Cl-Na edge of the ternary hull equals the Cl-Na hull itself
    def stable_binaries(chemsys):
        return {e.composition.reduced_formula: e.energy_per_atom
                for e in analyzer.phase_diagram_objects[chemsys].stable_entries
                if {str(el) for el in e.composition.elements} == {"Cl", "Na"}}
    assert stable_binaries("Cl-K-Na") == pytest.approx(stable_binaries("Cl-Na"))


def test_reference_compounds_of_same_chemsys_compete(offline_analyzer, nacl):
    materials = {"Cl-Na": {"A": {"nacl": make_material(nacl, "A", "nacl", -1.9)}}}
    hull, _ = offline_analyzer(materials, {"Cl-Na": [reference_entry("NaCl", -2.0)]}).analyze()
    assert e_hull_of(hull, "Cl-Na") == pytest.approx({"nacl": 0.1})


def test_subsystem_hull_energies_not_overwritten(offline_analyzer, nacl):
    # NaCl is far above the KCl-based hull in the ternary, but its E_hull must come
    # from its own Cl-Na run (where it is the only compound, so 0).
    materials = {
        "Cl-Na": {"A": {"nacl": make_material(nacl, "A", "nacl", -1.0)}},
        "Cl-K-Na": {"A": {"knacl2": make_material(knacl2(), "A", "knacl2", -1.9)}},
    }
    hull, _ = offline_analyzer(materials, {"Cl-K": [reference_entry("KCl", -2.0)]}).analyze()
    assert e_hull_of(hull, "Cl-Na") == pytest.approx({"nacl": 0.0})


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
