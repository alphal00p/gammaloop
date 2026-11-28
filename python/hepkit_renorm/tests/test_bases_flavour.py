"""Operator bases and the action of b with flavour (stage D, modules ``classes``, ``bases``, ``baction``): the fast
gates on the two-generation toy model ``toy_flavour`` (U(1), two Yukawa matrices ``y_a: L -> A``, ``y_b: L -> B``).

The three-family Standard Model gates are in ``test_bases_flavour_sm.py`` (slow). Expected numbers derived by hand,
independently of the code (one loop, at most one trace, weight bound ``weight(W) <= n - 2 + 2 l``):

* field-renormalisation matrices (hermitian structures ``f -> f`` of degree <= 2): L ``1, y_a y_a^dag, y_b y_b^dag,
  Tr(y_a y_a^dag), Tr(y_b y_b^dag)`` (5), A ``1, y_a^dag y_a`` and two traces (4), B (4), phi ``1`` and two traces (3);
* Yukawa directions ``delta y = T`` with ``T`` of degree 1 or 3 from ``L`` to ``A``: ``y_a, y_a y_a^dag y_a,
  y_b y_b^dag y_a, y_a Tr(y_a y_a^dag), y_a Tr(y_b y_b^dag)`` (5), two real directions each: 10 per matrix;
* ``lambda (phi^dag phi)^2`` with ``1``, two degree-2 and three degree-4 single traces (6), ``m2`` with ``1`` and two
  traces (3): 45 matter directions; gauge sector ``Q_T`` (3) and ghost ``O_c`` (3), each with ``1`` and two traces;
  charges: the U(1) charge of ``X`` deformed along the two whole-multiplet symmetries (fermion number and the
  ``X``-like one) times ``1`` and two traces (6). Total 57.
"""

from __future__ import annotations

import numpy as np
import pytest

from hepkit_renorm import Density, LocalFunctional, builtin_model, linalg
from hepkit_renorm import classes as C
from hepkit_renorm.baction import (
    b_closure,
    b_table,
    bd_singular,
    charge_deformation,
    global_symmetries,
    invariant_directions,
    spurion_charges,
    yukawa_direction,
)
from hepkit_renorm.bases import (
    FlavourStructures,
    counterterm_basis,
    flavour_factorised_matrix,
    operator_basis,
    singular_basis,
)
from hepkit_renorm.brst import BRST
from hepkit_renorm.fingerprint import Fingerprinter, is_zero
from hepkit_renorm.flavour import Structure, rotated_samples

YA, YAD, YB, YBD = ("y_a", False), ("y_a", True), ("y_b", False), ("y_b", True)


@pytest.fixture(scope="module")
def toy():
    return builtin_model("toy_flavour")


@pytest.fixture(scope="module")
def brst(toy):
    return BRST(toy)


@pytest.fixture(scope="module")
def Q(toy):
    return counterterm_basis(toy)


@pytest.fixture(scope="module")
def N(toy):
    return operator_basis(toy, 1, hermitian=False)


@pytest.fixture(scope="module")
def table(Q, N, brst):
    return b_table(Q, N, brst=brst)


def zero(model, f) -> bool:
    return is_zero(model, LocalFunctional.integrate(f))


# ---------------------------------------------------------------------------------------------- classes
def test_flavour_multiplets_and_admissibility(toy):
    """Start / end multiplets in leg order; fermion-number-violating bilinears (L L, A B: no spurion structure for
    any matrices) are not classes."""
    assert C.flavour_multiplets(toy, ("X", "L", "Lbar")) == (("L",), ("L",))
    assert C.flavour_multiplets(toy, ("gh_X", "Lbar", "src_Lbar")) == (("L",), ("L",))
    assert C.flavour_multiplets(toy, ("L", "Abar", "phidag")) == (("A",), ("L",))
    assert C.flavour_admissible(toy, ("L", "Abar", "phidag")) and C.flavour_admissible(toy, ("Bbar", "A", "X"))
    assert not C.flavour_admissible(toy, ("L", "L")) and not C.flavour_admissible(toy, ("A", "B"))
    g0 = [c.fields for c in C.leg_classes(toy, 0)]
    assert ("L", "L") not in g0 and ("A", "B") not in g0 and ("L", "Lbar") in g0
    one = builtin_model("sm_one_family")
    assert C.flavour_multiplets(one, ("Q", "Qbar")) == ((), ()) and C.flavour_admissible(one, ("Q", "Qbar"))


def test_structure_counts_are_per_flavour_structure(toy):
    """The counts do not depend on N_f (flavour is the coefficient's); identical flavoured legs are refused."""
    assert C.structure_counts(toy, ("L", "Lbar"), 1) == (0, 1)
    assert C.structure_counts(toy, ("X", "L", "Lbar"), 0) == (1,)
    with pytest.raises(NotImplementedError):
        C.structure_counts(toy, ("L", "L"), 1)  # a Majorana-type bilinear would need a symmetric flavour tensor


# ---------------------------------------------------------------------------------------------- flavour structures
def test_flavour_structures_and_the_degree_bound(toy):
    fs = FlavourStructures(toy)
    assert fs.weights == {"y_a": 1, "y_b": 1}
    strs = lambda d: {k: [str(w) for w in v] for k, v in d.items()}
    assert strs(fs.by_degree(("L", "Lbar"), 0)) == {
        0: ["[1]_(0,0)"],
        2: ["[1]_(0,0) Tr(y_a y_a^dag)", "[1]_(0,0) Tr(y_b y_b^dag)", "[y_a y_a^dag]_(0,0)", "[y_b y_b^dag]_(0,0)"],
    }
    yuk = fs.by_degree(("Lbar", "A", "phi"), -1)
    assert sorted(yuk) == [1, 3] and len(yuk[3]) == 4
    assert strs(fs.by_degree((), 0)) == {0: ["1"], 2: ["Tr(y_a y_a^dag)", "Tr(y_b y_b^dag)"]}
    assert fs.count(("phi", "phi", "phidag", "phidag"), -2) == 6  # 1 + 2 + 3 single traces
    assert fs.count(("L", "Abar", "phidag"), -1) == 5
    assert FlavourStructures(toy, order=0).count(("L", "Lbar"), 0) == 1
    # order 2: two traces, degree 4 on L -> L; the Cayley-Hamilton relation of 2 x 2 matrices is found by rank
    two = FlavourStructures(toy, order=2)
    alg = two.algebra
    deg4 = [
        st
        for st in alg.structures(["L"], ["L"], 4, 2)
        if all(n == "y_a" for _, w, _ in st.chains for n, _ in w) and all(n == "y_a" for t in st.traces for n, _ in t)
    ]
    assert len(deg4) == 4 and len(two._independent(("L", "Lbar"), deg4, 0)) == 3
    assert FlavourStructures(builtin_model("sm_one_family")).by_degree(("Q", "Qbar"), 0) == {0: [Structure(())]}


# ---------------------------------------------------------------------------------------------- bases
def test_toy_bases_are_complete(toy, Q, N):
    """|basis| = sum over the classes of (flavour-free count) x (independent structures), full column rank on the
    layout; Q hermitian; names carry the structure."""
    fs = FlavourStructures(toy)
    for basis, g in ((Q, 0), (N, 1)):
        expected = sum(c.n_structures * fs.count(c.fields, 2 - len(c.fields)) for c in C.leg_classes(toy, g))
        assert len(basis) == expected
        fp = Fingerprinter(toy)
        assert linalg.rank(basis.matrix(fp).values, fp.field) == len(basis)
        assert len(set(basis.names)) == len(basis)
        for e in basis:
            assert e.flavour is not None
            assert e.name.endswith(f"{{{e.flavour}}}") if e.flavour.degree else "{" not in e.name
    assert (len(Q), len(N)) == (126, 175)
    for e in Q:
        assert zero(toy, e.functional - e.functional.conjugate()), e.name


def test_toy_bases_are_spurion_covariant(toy, Q, N):
    """Every element is invariant under random GL(2) rotations of the five multiplets with the matrices transformed
    as spurions (the rotated bases span the rotated spaces element by element); rotating the fields only is not."""
    fp = Fingerprinter(toy)
    rng = np.random.default_rng(5)
    rots = {f: rng.integers(1, fp.field.p, size=(2, 2)) for f in toy.flavoured_multiplets()}
    for basis in (Q, N):
        for cls, n in basis.layout:
            smp = fp.samples(cls, 3, salt=2)
            rot = rotated_samples(fp, smp, rots)
            for e in basis:
                assert np.array_equal(fp.functional(e.functional, smp), fp.functional(e.functional, rot)), e.name
    e = next(e for e in Q if e.flavour.degree == 1)
    smp = fp.samples(e.leg_class, 3)
    from dataclasses import replace

    fields_only = replace(rotated_samples(fp, smp, rots), parameters=smp.parameters)
    assert not np.array_equal(fp.functional(e.functional, smp), fp.functional(e.functional, fields_only))


def test_bases_do_not_depend_on_the_samples(toy, Q):
    """A basis selected on other random matrices (another seed) spans the same space."""
    other = counterterm_basis(toy, fingerprinter=Fingerprinter(toy, seed=3))
    assert len(other) == len(Q)
    assert Q.contains(other.functionals) and other.contains(Q.functionals)


# ---------------------------------------------------------------------------------------------- b, kernel
def test_toy_b_table_kernel_and_closure(toy, Q, N, table, brst):
    """rank + kernel = |Q|; kernel 57 (module docstring); b of the kernel is zero; b^2 = 0 as rows of b N on the
    ghost-number-2 classes; the images lie in N (the solve succeeded)."""
    assert table.rank + table.kernel.shape[0] == len(Q)
    assert (table.rank, table.kernel.shape[0]) == (69, 57)
    for vec in table.kernel:
        assert table.is_closed(vec)
    _, rows = b_closure(N, brst=brst, fingerprinter=table.fingerprinter)
    p = table.field.p
    assert not np.any((rows.values.astype(object) @ table.matrix.T.astype(object)) % p)


def test_toy_kernel_is_spanned_by_derived_directions(toy, table, brst):
    """Field renormalisations (b-exact, with matrix structures), coupling directions with trace copies, Yukawa-matrix
    directions, spurion charges and invariants span the kernel (remainder 0)."""
    k = invariant_directions(table, brst)
    assert k.dimension == 57 and k.spanned == 57 and k.remainder.shape[0] == 0
    assert all(d.closed for d in k.directions if d.kind != "phase")
    # accumulated ranks: b-exact 32 (16 hermitian field matrices, Q_T and O_c with their trace copies, 10 rotations
    # i H that are Yukawa directions), + 19 couplings (e, m2, lambda with two trace copies each, 10 Yukawa directions),
    # the phases are spanned, + 3 charges, + 3 invariants (lambda-type (phi^dag phi)^2 x the three quartic traces)
    assert k.rank_by_kind == {"exact": 32, "coupling": 51, "phase": 51, "charge": 54, "invariant": 57}


def test_spurion_charges(toy):
    """Toy: the two whole-multiplet symmetries with their two trace copies; no polynomial charge matrix (y_a and
    y_b leave no non-trivial commutant on L). Whole-multiplet phases unchanged (order 0)."""
    sc = spurion_charges(toy)
    assert len(sc) == 6
    assert all(w.degree in (0, 2) and (w.degree == 0 or w.traces) for q in sc for c in q.values() for w in c)
    assert len(global_symmetries(toy)) == 2
    deform = charge_deformation(toy, "X", sc[1], BRST(toy))
    assert not Fingerprinter(toy).vanishes(deform)


def test_yukawa_directions(toy, brst, Q, table):
    """delta y = T and i T: hermitian, closed, in Q; T = y_a reproduces the y_a part of S_0 (Euler)."""
    for w in (
        Structure(((0, (YA,), 0),)),
        Structure(((0, (YB, YBD, YA), 0),)),
        Structure(((0, (YA,), 0),), ((YB, YBD),)),
    ):
        for phase in (False, True):
            d = yukawa_direction(toy, brst.action, "y_a", w, phase=phase)
            assert zero(toy, d - d.conjugate())
            assert table.is_closed(Q.coordinates([d], table.fingerprinter)[0])
    euler = yukawa_direction(toy, brst.action, "y_a", Structure(((0, (YA,), 0),)))
    part = [m for m in brst.action.monomials() if "y_a(" in str(m.coefficient)]
    assert part and zero(toy, euler - Density.from_monomials(toy.fields, part))
    with pytest.raises(ValueError):
        yukawa_direction(toy, brst.action, "lambda", Structure(()))


def test_singular_basis_with_flavour(toy, Q, brst):
    """The evanescent operators carry their trace copies (P(K) - K x Tr(y y^dag)); they vanish in four dimensions,
    P(K) - K and its copies are b_d-closed."""
    q = operator_basis(toy, 0, classes=[("X", "X"), ("phi", "phidag"), ("L", "Lbar")])
    sing = singular_basis(q)
    ev = sing.evanescent
    copies = [e for e in ev if e.origin.startswith("P(") and e.flavour.degree]
    assert len(copies) == 4  # P(F2[X]) - F2[X] and P(DS2[phi]) - DS2[phi], times two traces
    fp4 = Fingerprinter(toy)
    for e in ev:
        assert fp4.vanishes(e.functional), e.name
    closed = {e.name: c for e, _, c in bd_singular(sing, brst)}
    assert all(closed[e.name] for e in ev if e.origin.startswith("P("))


def test_source_pairs_of_a_neutral_fermion(toy, brst):
    """brst.BRST.pairs (fix of stage D): for a field with s X = 0 (the neutral L of the toy) the sign of the pair is
    read off the gauge fermion, as for a charged fermion (A); before, the pair (Lbar, src_Lbar) had the wrong sign
    and the gauged fermion number was not b-closed."""
    pairs = {p.field: (p.sign, p.side, p.left_sign) for p in brst.pairs}
    assert pairs["L"] == pairs["A"] and pairs["Lbar"] == pairs["Abar"] == (-1, "left", -1)
    assert pairs["gh_X"] == (1, "left", 1)
    for q in global_symmetries(toy):
        deform = charge_deformation(toy, "X", q, brst)
        assert is_zero(toy, LocalFunctional.integrate(brst.b(deform)), dimensions=(4,)), q


def test_factorised_fingerprints_are_exact(toy, Q, N, table):
    """flavour_factorised_matrix (traces as numbers per sample, shared rests) equals the direct fingerprints of
    the basis and of the b-images, on every row."""
    fp = Fingerprinter(toy, seed=2)
    for funcs in (N.functionals, table.images):
        direct = fp.matrix(funcs, layout=N.layout, salt=1).values
        assert np.array_equal(flavour_factorised_matrix(fp, funcs, N.layout, 1).values, direct)
