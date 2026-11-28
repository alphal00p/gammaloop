"""Operator bases and the action of b for the Standard Model with flavour (stage D, slow; ``pytest --runslow
tests/test_bases_flavour_sm.py``).

* One family: the generated bases, names, b-table rank and kernel and the derived kernel description equal those
  of stage A (``tests/data/stage_a_one_family_bases.json``, generated on the integration branch, origin in the
  file): |Q| = 109, |N| = 353, rank 84, kernel 25.
* Three families (general complex Yukawa matrices, one loop): |Q| and |N| equal the sum over the classes of the
  flavour-free count times the number of independent structures; the kernel of b has the dimension of the hand count
  of ``SCRATCHPAD/automation/stageD/DESIGN.md`` sec. 9, derived independently of the code: 121 = field matrices 26
  (Q 6, U 5, D 5, L 5, E 5) + H 4 + Yukawa directions 34 (y_u 12, y_d 12, y_e 10) + lambda 8 + m2 4 + gauge-field
  and ghost renormalisations and gauge couplings with their trace copies 32 + charges 13 (hypercharge, baryon and
  lepton number with three trace copies each, and the lepton charge matrix ``y_e y_e^dag`` on L, ``y_e^dag y_e`` on
  E); the derived directions span it; b^2 = 0 on the four-dimensional bases; every element is spurion covariant.
"""

from __future__ import annotations

import json

import numpy as np
import pytest
from conftest import DATA

from hepkit_renorm import builtin_model
from hepkit_renorm.baction import b_closure, b_table, invariant_directions, spurion_charges
from hepkit_renorm.bases import FlavourStructures, breaking_basis, counterterm_basis, singular_basis
from hepkit_renorm.brst import BRST
from hepkit_renorm.classes import leg_classes
from hepkit_renorm.fingerprint import Fingerprinter
from hepkit_renorm.flavour import rotated_samples

pytestmark = pytest.mark.slow


def test_one_family_bases_are_those_of_stage_a(sm):
    golden = json.loads((DATA / "stage_a_one_family_bases.json").read_text())
    brst = BRST(sm)
    Q, N = counterterm_basis(sm), breaking_basis(sm)
    assert Q.names == golden["Q"] and N.names == golden["N"]
    assert [e.name for e in singular_basis(Q).evanescent] == golden["E"]
    table = b_table(Q, N, brst=brst)
    assert (table.rank, table.kernel.shape[0]) == (golden["rank"], golden["kernel"]) == (84, 25)
    k = invariant_directions(table, brst)
    assert [[d.name, d.kind, d.closed] for d in k.directions] == golden["directions"]
    assert k.rank_by_kind == golden["rank_by_kind"]
    assert all(e.flavour is None for e in Q)


@pytest.fixture(scope="module")
def sm3():
    return builtin_model("sm")


@pytest.fixture(scope="module")
def brst3(sm3):
    return BRST(sm3)


@pytest.fixture(scope="module")
def Q3(sm3):
    return counterterm_basis(sm3)


@pytest.fixture(scope="module")
def N3(sm3):
    return breaking_basis(sm3)


@pytest.fixture(scope="module")
def table3(Q3, N3, brst3):
    return b_table(Q3, N3, brst=brst3)


def test_three_family_bases_are_complete(sm3, Q3, N3):
    fs = FlavourStructures(sm3)
    for basis, g in ((Q3, 0), (N3, 1)):
        assert len(basis) == sum(c.n_structures * fs.count(c.fields, 2 - len(c.fields)) for c in leg_classes(sm3, g))
    assert (len(Q3), len(N3)) == (571, 2892)


def test_three_family_kernel(sm3, Q3, N3, table3, brst3):
    assert table3.rank + table3.kernel.shape[0] == len(Q3)
    assert (table3.rank, table3.kernel.shape[0]) == (450, 121)
    k = invariant_directions(table3, brst3)
    assert k.spanned == 121 and k.remainder.shape[0] == 0
    assert len(spurion_charges(sm3)) == 13
    _, rows = b_closure(N3, brst=brst3, fingerprinter=table3.fingerprinter, samples_per_class=2)
    assert not np.any((rows.values.astype(object) @ table3.matrix.T.astype(object)) % table3.field.p)


def test_three_family_bases_are_spurion_covariant(sm3, Q3, N3):
    fp = Fingerprinter(sm3)
    rng = np.random.default_rng(11)
    rots = {f: rng.integers(1, fp.field.p, size=(3, 3)) for f in sm3.flavoured_multiplets()}
    for basis in (Q3, N3):
        for cls, _ in basis.layout:
            smp = fp.samples(cls, 2, salt=3)
            rot = rotated_samples(fp, smp, rots)
            for e in basis:
                if cls in e.classes:
                    assert np.array_equal(fp.functional(e.functional, smp), fp.functional(e.functional, rot)), e.name
