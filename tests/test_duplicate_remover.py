import numpy as np
import pytest
from conftest import make_material

from matcollect.core.duplicate_removal.duplicate_remover import DuplicateRemover


def run(entries: list[tuple], priority: list[str],
        **tolerances: float) -> tuple[dict, DuplicateRemover]:
    """entries: (structure, db, id, e_form). Returns ({db: set(ids)} kept, remover)."""
    materials = {"Cl-Na": {}}
    for struct, db, mid, ef in entries:
        materials["Cl-Na"].setdefault(db, {})[mid] = make_material(struct, db, mid, ef)
    remover = DuplicateRemover(materials, priority, *([tolerances] if tolerances else []))
    unique, _ = remover.deduplicate()
    return {db: set(ids) for db, ids in unique["Cl-Na"].items() if ids}, remover


def test_detects_supercell_and_strain_but_not_polymorph(nacl, nacl_supercell,
                                                       nacl_strained, nacl_cscl):
    kept, remover = run([(nacl, "A", "rs", -2.0), (nacl_supercell, "A", "super", -1.9),
                         (nacl_strained, "A", "strain", -1.8), (nacl_cscl, "A", "cscl", -1.5)],
                        ["A"])
    assert kept == {"A": {"rs", "cscl"}}  # lowest energy rocksalt kept, polymorph kept
    truth = remover.truth_matrices["Cl-Na"]
    assert truth.shape == (4, 4)
    assert np.array_equal(truth, truth.T)
    assert truth.sum() == 4 + 2 * 3  # diagonal + 3 symmetric rocksalt pairs


def test_tight_tolerance_keeps_distorted_copy(nacl, nacl_strained):
    entries = [(nacl, "A", "rs", -2.0), (nacl_strained, "A", "strain", -1.8)]
    assert run(entries, ["A"])[0] == {"A": {"rs"}}
    assert run(entries, ["A"], ltol=0.02, stol=0.3, angle_tol=5)[0] == {"A": {"rs", "strain"}}


def test_priority_database_wins_over_lower_energy(nacl, nacl_supercell):
    kept, _ = run([(nacl, "A", "a1", -3.0), (nacl_supercell, "B", "b1", -1.0)], ["B", "A"])
    assert kept == {"B": {"b1"}}


@pytest.mark.parametrize("bad_energy", [None, float("nan")])
def test_lowest_energy_wins_and_missing_energy_loses(nacl, nacl_supercell, bad_energy):
    kept, _ = run([(nacl, "A", "bad", bad_energy), (nacl_supercell, "A", "good", 1.0)], ["A"])
    assert kept == {"A": {"good"}}


def test_different_formulas_never_compared(nacl):
    other = nacl.copy()
    other.replace(0, "Cl")  # Na3Cl5: same lattice, different formula
    kept, remover = run([(nacl, "A", "nacl", -2.0), (other, "A", "other", -1.0)], ["A"])
    assert kept == {"A": {"nacl", "other"}}
    assert not remover.truth_matrices["Cl-Na"][0, 1]
