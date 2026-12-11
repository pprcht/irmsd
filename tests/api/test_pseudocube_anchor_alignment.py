"""Regression test for the anchor-based pre-alignment in ``min_rmsd``.

``tests/data/ZnPseudoCube_{GFN2,MACE}.xyz`` are the same T-symmetric Zn8L6
pseudo-cube isomer (632 atoms), optimised with GFN2-xTB and with a MACE model.
No atom has a unique canonical rank, and the three principal moments of the
near-spherical cage differ by only about 5%. That is above the 1% at which
min_rmsd treats them as degenerate, so only the flips of three unique axes are
searched, but the axes are too poorly defined to correspond between the two
structures. Neither the mass-weighted nor the equal-weight frame then lines
them up, and the LSAP matches atoms across the
cage: 1.17 A with 215 changed bonds. Superimposing the structures on every
mapping of three atoms of the smallest group of symmetry-equivalent atoms
(here the eight Zn) finds the match: about 0.54 A, with the bonds preserved
apart from a few stretched Zn-N contacts.

Unlike the Fe4Cage test, the operations of T cannot be applied to one
structure, as optimised pseudo-cubes are only approximately T-symmetric (the
geometric symmetry search finds C1). Two optimisations of the same isomer are
compared instead.
"""

from pathlib import Path

import pytest

from irmsd.api.irmsd_exposed import get_irmsd
from irmsd.utils.xyz import read_extxyz
from irmsd import check_bond_preservation

DATA = Path(__file__).parents[1] / "data"


@pytest.fixture(scope="module")
def pseudocubes():
    out = []
    for tag in ("GFN2", "MACE"):
        mol = read_extxyz(DATA / f"ZnPseudoCube_{tag}.xyz")
        out.append((mol.get_atomic_numbers(), mol.get_positions()))
    return out


@pytest.mark.parametrize("order", [(0, 1), (1, 0)])
def test_pseudocube_anchor_alignment(pseudocubes, order):
    (Z1, P1), (Z2, P2) = (pseudocubes[i] for i in order)
    rmsdval, Z1n, P1n, Z2n, P2n = get_irmsd(Z1, P1, Z2, P2)
    mismatches, _ = check_bond_preservation(Z1n, P1n, Z2n, P2n)
    assert rmsdval < 0.7, f"iRMSD {rmsdval:.3f} A -- anchor pre-alignment may be missing or broken"
    assert mismatches < 10, f"{mismatches} bonds changed by the atom matching"
