"""Shared synthetic materials. All expected answers are known analytically."""

import pytest
from pymatgen.core import Lattice, Structure


def make_material(structure: Structure, db: str, mid: str, e_form: float | None) -> dict:
    """Build a material dict with the same keys OptimadeExtractor produces."""
    comp = structure.composition
    return {
        "normalized_attributes": {
            "material_id": mid,
            "database": db,
            "nsites": len(structure),
            "lattice_vectors": structure.lattice.matrix.tolist(),
            "cartesian_site_positions": structure.cart_coords.tolist(),
            "species_at_sites": [str(s.specie) for s in structure],
            "chemsys": comp.chemical_system,
            "chemical_formula": comp.formula,
            "reduced_formula": comp.reduced_formula,
            "composition": {str(k): v for k, v in comp.as_dict().items()},
            "formation_energy_per_atom": e_form,
            "energy_above_hull": None,
        }
    }


def rocksalt(a: float = 5.64) -> Structure:
    return Structure.from_spacegroup("Fm-3m", Lattice.cubic(a), ["Na", "Cl"],
                                     [[0, 0, 0], [0.5, 0.5, 0.5]])


def cscl(a: float = 3.3) -> Structure:
    return Structure(Lattice.cubic(a), ["Na", "Cl"], [[0, 0, 0], [0.5, 0.5, 0.5]])


@pytest.fixture
def nacl() -> Structure:
    return rocksalt()


@pytest.fixture
def nacl_supercell() -> Structure:
    return rocksalt() * (2, 1, 1)  # identical crystal, different cell


@pytest.fixture
def nacl_strained() -> Structure:
    # 10 % tetragonal strain: a duplicate at default ltol=0.2, distinct at ltol=0.02.
    # (Uniform strain would not do: StructureMatcher rescales volume by default.)
    s = rocksalt()
    s.apply_strain([0, 0, 0.10])
    return s


@pytest.fixture
def nacl_cscl() -> Structure:
    return cscl()  # different polymorph, must never match rocksalt
