import pytest
from conftest import make_material

from matcollect.core.utils.pymatgen_helper import convert_to_pd_entry, convert_to_structure


def test_convert_to_structure_roundtrip(nacl_supercell):
    attrs = make_material(nacl_supercell, "db", "id", -2.0)["normalized_attributes"]
    s = convert_to_structure(attrs)
    assert s.composition.reduced_formula == "NaCl"
    assert len(s) == len(nacl_supercell)
    assert s.matches(nacl_supercell)


def test_convert_to_pd_entry_energy_is_per_atom_times_nsites(nacl):
    attrs = make_material(nacl, "db", "id", -2.0)["normalized_attributes"]
    entry = convert_to_pd_entry(attrs, material_id="id")
    assert entry.energy == pytest.approx(-2.0 * len(nacl))
    assert entry.energy_per_atom == pytest.approx(-2.0)
    assert entry.entry_id == "id"
