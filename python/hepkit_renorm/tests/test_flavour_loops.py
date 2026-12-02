"""Flavour in the loop pipeline (stage D): graphs at multiplet level with flavour pieces (hepkit_renorm.graphs), class
results organised by flavour structure on flavour-blind samples (hepkit_renorm.class_results) and the class data of
the matching (hepkit_renorm.loopdata).

Gates, with the two-generation toy (models/toy_flavour.toml, every class, fast) and the three-family Standard Model
(models/sm.toml; a selection by default, every sector with ``--runslow``):

* one generation: a graph without flavour slots is its own single piece, and the per-graph cache keys are those of
  stage A (the frozen key below was computed with the code of commit f23f08105, before the flavour pieces);
* enumeration: the three-family graphs are the one-family graphs, class by class (655 + 2218 in total);
* brute force: the flavour-blind pieces contracted with their structures equal the unsplit multiplet-level graphs
  evaluated with every flavour component summed explicitly (random complex matrices fixed in the fingerprinter,
  constant tensors in the flavour labels), the pole in D = 6 on full spinors and ``P N1`` in D = 4 on physical spinors;
* diagonal Yukawa matrices: every graph equals the sum over the families of the one-family graph at the couplings of
  that family (open fermion lines weighted by the external flavour components, closed fermion loops summed, i.e. a
  flavour-blind loop counted N_f times; graphs without fermions once);
* covariance: the class results are invariant under the spurion rotations of the multiplets (random GL(N_f), which
  contains U(N_f)), with per-sample matrices;
* the resolved class data (values and parametric forms) equal the direct class results, and the data organised by
  structure contract to them.
"""

from __future__ import annotations

import os
from fractions import Fraction

import numpy as np
import pytest

from hepkit_renorm import builtin_model
from hepkit_renorm import tensors as tn
from hepkit_renorm.brst import BRST
from hepkit_renorm.class_results import ClassComputer, FlavourContraction, ResultCache
from hepkit_renorm.classes import leg_classes
from hepkit_renorm.fingerprint import Fingerprinter
from hepkit_renorm.flavour import Structure, rotated_samples
from hepkit_renorm.graphs import flavour_pieces
from hepkit_renorm.loopdata import ResolvedLoopData
from hepkit_renorm.loops import Laurent, OneLoopBackend, evaluate_jobs
from hepkit_renorm.matching import BREAKING, POLE, feynman_gauge
from hepkit_renorm.parametric import ParameterSpace
from hepkit_renorm.store import tree_store

pytestmark = pytest.mark.filterwarnings("ignore:This process .* is multi-threaded:DeprecationWarning")

PROCESSES = int(os.environ.get("HEPKIT_RENORM_PROCESSES", "4"))

TOY_SELECTION = [
    ("X", "X"),
    ("L", "Lbar"),
    ("A", "Abar"),
    ("B", "Bbar"),
    ("phi", "phidag"),
    ("X", "X", "X"),
    ("X", "L", "Lbar"),
    ("X", "A", "Abar"),
    ("X", "phi", "phidag"),
    ("L", "Abar", "phidag"),
    ("L", "Bbar", "phi"),
    ("Lbar", "A", "phi"),
    ("Lbar", "B", "phidag"),
    ("X", "X", "X", "X"),
    ("X", "X", "phi", "phidag"),
    ("phi", "phi", "phidag", "phidag"),
    ("X", "gh_X"),
    ("gh_X", "L", "Lbar"),
    ("gh_X", "A", "Abar"),
    ("gh_X", "B", "Bbar"),
    ("X", "gh_X", "L", "Lbar"),
    ("X", "gh_X", "A", "Abar"),
    ("gh_X", "L", "Abar", "phidag"),
    ("gh_X", "Lbar", "B", "phidag"),
]
"""Two-generation toy classes of the default run (every class of ghost number 0 and 1 with at most four legs except
the ghost-gauge-boson functions with three gauge legs or a scalar pair)."""

SM_SELECTION = [("Q", "Qbar"), ("H", "Hdag"), ("Q", "Ubar", "H"), ("G", "G"), ("gh_W", "L", "Lbar")]
"""Three-family classes of the default run: fermion and Higgs two-point functions, a Yukawa vertex, a closed
flavour-blind fermion loop (N_f), a ghost-fermion-antifermion breaking class."""

SM_SECTORS = [
    ("Q", "Qbar"),
    ("U", "Ubar"),
    ("D", "Dbar"),
    ("L", "Lbar"),
    ("E", "Ebar"),
    ("H", "Hdag"),
    ("Q", "Ubar", "H"),
    ("Qbar", "D", "H"),
    ("Lbar", "E", "H"),
    ("Q", "Dbar", "Hdag"),
    ("G", "Q", "Qbar"),
    ("W", "L", "Lbar"),
    ("B", "E", "Ebar"),
    ("W", "H", "Hdag"),
    ("G", "G"),
    ("B", "B"),
    ("W", "W", "W"),
    ("H", "H", "Hdag", "Hdag"),
    ("gh_G", "Q", "Qbar"),
    ("gh_W", "L", "Lbar"),
    ("gh_B", "U", "Ubar"),
    ("gh_W", "Q", "Ubar", "H"),
    ("gh_B", "Q", "Ubar", "H"),
    ("gh_W", "H", "Hdag"),
    ("gh_G", "gh_G", "Q", "src_Q"),
    ("gh_W", "gh_W", "L", "src_L"),
    ("gh_W", "gh_B", "L", "src_L"),
]
"""Every sector (``--runslow``): fermion and Higgs two-point functions, Yukawa and gauge vertices, gauge two- and
three-point functions with fermion loops, the quartic Higgs function, ghost-fermion-antifermion,
ghost-Yukawa and ghost-ghost-source-fermion breaking classes."""

SM_ZERO = {("gh_B", "Q", "Ubar", "H"), ("gh_W", "gh_B", "L", "src_L")}
"""Sector classes whose data vanish for every flavour structure, as for one family (``tests/data/
class_results_golden.json``): the abelian ghost reaches the Yukawa and source classes only through ``Delta_1`` with
both fermion legs internal."""

FROZEN_KEYS = (
    ("G", "gh_G"),
    4,
    5,
    (
        "28512d8baaf1e5ce6cf9796b5d06511e01baffcf0bff9aa317cf4f83d11c236b",
        "78696ac9db6d9fd8b2900955afbce403c9313e39c7d9093f4ec31fa5a0b97b0d",
        "e06faacd12d981e8e28c270b01c9d781f4ddfa3a5a73cdd46ef64ee9464ee527",
    ),
)
"""Class, dimension, fingerprint seed and the cache keys of its graphs on ``samples(fields, 2)``, computed with the
stage A package (``git archive 90210e9a8``; script ``SCRATCHPAD/automation/stageD/loops/frozen_key.py``)."""


@pytest.fixture(scope="module")
def sm3():
    return builtin_model("sm")


@pytest.fixture(scope="module")
def toy():
    return builtin_model("toy_flavour")


@pytest.fixture(scope="module")
def computer3(sm3):
    return ClassComputer(sm3, tree_store(sm3), processes=PROCESSES)


@pytest.fixture(scope="module")
def computer_toy(toy):
    return ClassComputer(toy, tree_store(toy), processes=PROCESSES)


def complex_matrices(model, fp: Fingerprinter, seed: int) -> dict[str, np.ndarray]:
    """Random complex matrices ``y = a + i b`` (small integers) and their complex conjugates, for ``values``."""
    rng = np.random.default_rng(seed)
    rep, nf = fp.rep, model.generations
    out = {}
    for name in model.flavour_matrices:
        a, b = rng.integers(-9, 10, (2, nf, nf))
        out[name] = np.array(
            [[rep.complex(Fraction(int(a[i, j])), Fraction(int(b[i, j]))) for j in range(nf)] for i in range(nf)],
            dtype=np.int64,
        )
        out[f"conj:{name}"] = np.array(
            [[rep.complex(Fraction(int(a[i, j])), Fraction(-int(b[i, j]))) for j in range(nf)] for i in range(nf)],
            dtype=np.int64,
        )
    return out


def brute_force(computer: ClassComputer, fields, fp: Fingerprinter, samples) -> Laurent:
    """The unsplit multiplet-level graphs on the full samples (matrices fixed in ``fp``): every flavour component
    summed by the dense contraction of the back-end."""
    _, recs = computer.records(fields)
    be = computer.backend
    vals = evaluate_jobs(
        [(be.prepare(g, computer.model), fp, samples) for g in recs], backend=be, processes=computer.processes
    )
    total = Laurent(computer.order, fp.field, samples.n, {})
    for lau in vals:  # the class sum in the units of the order (Laurent.in_order; the back-end applies couplings)
        total = total + lau.in_order(computer.order, fp)
    return total


def equal(a: Laurent, b: Laurent, p: int) -> bool:
    keys = set(a.coefficients) | set(b.coefficients)
    return all(np.array_equal(a.coefficient(*k) % p, b.coefficient(*k) % p) for k in keys)


def check_brute_force(computer, fields, seed=1) -> bool:
    """Pole (D = 6, full spinors) and, at ghost number 1, ``P N1`` (D = 4, physical spinors) of the flavour pieces
    against the brute force; True if the data are non-zero."""
    model = computer.model
    g = computer.ghost_number(fields)
    checks = [(6, False, (0, 1))] + ([(4, True, (1, 1))] if g == 1 else [])
    nonzero = False
    for dim, physical, rk in checks:
        fp = Fingerprinter(model, dimension=dim, seed=seed)
        fp = fp.replace(values=complex_matrices(model, fp, seed))
        smp = computer.samples(fp, fields, 2, salt=seed, physical=physical)
        res = computer.compute(fields, fp, smp)
        ref = brute_force(computer, fields, fp, smp)
        assert equal(res.laurent, ref, fp.field.p), (fields, dim)
        nonzero = nonzero or bool(np.any(ref.coefficient(*rk)))
    return nonzero


# ---------------------------------------------------------------------------------------------- one generation
def test_one_generation_graphs_are_single_pieces(sm):
    computer = ClassComputer(sm, tree_store(sm))
    for fields in [("Q", "Qbar"), ("Q", "Ubar", "H"), ("gh_G", "gh_G", "Q", "src_Q")]:
        _, recs = computer.records(fields)
        for g in recs:
            (piece,) = flavour_pieces(g, sm)
            assert piece.graph is g and piece.identity_loops == 0 and piece.structure == Structure(())


def test_one_generation_cache_keys_are_those_of_stage_a(sm):
    """The keys of stage A, recomputed with the stage-A identity of the one-loop back-end (``cache_id =
    "OneLoopBackend"``; rule alpha changed only the identity, ``"OneLoopBackend:alpha"``): the graph and sample
    digests of a one-generation class are those of stage A."""

    class StageA(OneLoopBackend):
        cache_id = "OneLoopBackend"

    fields, dim, seed, keys = FROZEN_KEYS
    computer = ClassComputer(sm, tree_store(sm))
    fp = Fingerprinter(sm, dimension=dim, seed=seed)
    smp = computer.samples(fp, fields, 2)
    _, recs = computer.records(fields)
    flavour = FlavourContraction(fp, smp)
    assert flavour.blind is smp
    got = tuple(ResultCache.key(pc.graph, StageA(), fp, flavour.blind) for g in recs for pc in flavour_pieces(g, sm))
    assert got == keys
    assert computer.backend.cache_id == "OneLoopBackend:alpha"


def test_one_generation_results_carry_the_trivial_structure(sm, tmp_path):
    computer = ClassComputer(sm, tree_store(sm), cache=ResultCache(tmp_path))
    fp = Fingerprinter(sm, dimension=6, seed=2)
    fields = ("Q", "Ubar", "H")
    res = computer.compute(fields, fp, computer.samples(fp, fields, 2))
    assert {g.structure for g in res.graphs} == {Structure(())}
    (only,) = res.by_structure().values()
    assert equal(only, res.laurent, fp.field.p)


# ---------------------------------------------------------------------------------------------- pieces
def test_pieces_of_the_three_family_sm(sm3, computer3):
    """Structures read off the graphs: chains along the open fermion line in the order of the line, traces of
    closed loops, N_f for closed loops without matrices."""
    want = {
        ("Q", "Qbar"): {("[1]_(0,0)", 0), ("[y_u y_u^dag]_(0,0)", 0), ("[y_d y_d^dag]_(0,0)", 0)},
        ("Q", "Ubar", "H"): {("[y_u^dag]_(0,0)", 0), ("[y_u^dag y_d y_d^dag]_(0,0)", 0)},
        ("H", "Hdag"): {("1", 0), ("Tr(y_u y_u^dag)", 0), ("Tr(y_d y_d^dag)", 0), ("Tr(y_e y_e^dag)", 0)},
        ("G", "G"): {("1", 0), ("1", 1)},
    }
    for fields, structures in want.items():
        _, recs = computer3.records(fields)
        got = {(str(pc.structure), pc.identity_loops) for g in recs for pc in flavour_pieces(g, sm3)}
        assert got == structures, fields
        for g in recs:
            for pc in flavour_pieces(g, sm3):
                legs = list(pc.graph.legs) + [leg for v in pc.graph.vertices for leg in v.legs]
                assert all(tn.label_space(x) != "flavour" for leg in legs for x in leg.labels)
                assert all(
                    tn.label_space(x) != "flavour" for pr in pc.graph.propagators for side in pr.labels for x in side
                )


def _same_graphs(one, three, fields) -> int:
    a, b = one.enumerate(fields), three.enumerate(fields)
    assert [t.key for t in a.topologies] == [t.key for t in b.topologies], fields
    assert [t.key for t in a.vanishing] == [t.key for t in b.vanishing], fields
    return len(a.topologies)


def test_three_family_enumeration_equals_one_family(sm, sm3):
    one, three = ClassComputer(sm, tree_store(sm)), ClassComputer(sm3, tree_store(sm3))
    for fields in SM_SECTORS:
        _same_graphs(one, three, fields)


@pytest.mark.slow
def test_three_family_enumeration_of_every_class(sm, sm3):
    """The graphs are multiplet level: the same keys in every class (655 + 2218 graphs)."""
    one, three = ClassComputer(sm, tree_store(sm)), ClassComputer(sm3, tree_store(sm3))
    assert [sum(_same_graphs(one, three, c.fields) for c in leg_classes(sm, g)) for g in (0, 1)] == [655, 2218]


# ---------------------------------------------------------------------------------------------- brute force
def test_toy_selection_against_brute_force(computer_toy):
    nonzero = [check_brute_force(computer_toy, fields) for fields in TOY_SELECTION]
    assert sum(nonzero) >= 17  # zero: Furry (X X X), the neutral L (X L Lbar, gh_X L Lbar), ...


@pytest.mark.slow
def test_toy_every_class_against_brute_force(toy, computer_toy):
    """Every class of ghost number 0 and 1 (about 5 min on 16 processes, 4 of them for X X X X gh_X)."""
    nonzero = [check_brute_force(computer_toy, c.fields) for g in (0, 1) for c in leg_classes(toy, g)]
    assert sum(nonzero) >= 20


@pytest.mark.parametrize("fields", SM_SELECTION, ids=[" ".join(f) for f in SM_SELECTION])
def test_sm_selection_against_brute_force(computer3, fields):
    assert check_brute_force(computer3, fields)


@pytest.mark.slow
@pytest.mark.parametrize("fields", SM_SECTORS, ids=[" ".join(f) for f in SM_SECTORS])
def test_sm_sectors_against_brute_force(computer3, fields):
    assert check_brute_force(computer3, fields, seed=7) == (fields not in SM_ZERO)


# ---------------------------------------------------------------------------------------------- diagonal matrices
def _has_fermion_line(model, graph) -> bool:
    return any(model.fields[f].kind in ("fermion", "fermion_bar") for prop in graph.propagators for f in prop.fields)


def _by_name(result) -> dict[str, Laurent]:
    out: dict[str, Laurent] = {}
    for g in result.graphs:
        out[g.name] = out[g.name] + g.laurent if g.name in out else g.laurent
    return out


def check_diagonal(sm, sm3, computer3, fields, dim=6, physical=False):
    """Every graph of a three-family class at diagonal matrices against the one-family graph per family."""
    rng = np.random.default_rng(3)
    scalars = {
        "g_s": Fraction(2),
        "g": Fraction(3, 2),
        "gp": Fraction(1, 2),
        "lambda": Fraction(3, 2),
        "m2": Fraction(1, 4),
    }
    diag = {name: [Fraction(int(x), 7) for x in rng.integers(1, 30, 3)] for name in sm3.flavour_matrices}
    fp3 = Fingerprinter(sm3, dimension=dim, seed=4)
    p = fp3.field.p
    mats = {}
    for name, d in diag.items():
        m = np.diag([fp3.field(x) for x in d]).astype(np.int64)
        mats[name] = mats[f"conj:{name}"] = m
    fp3 = fp3.replace(values={**scalars, **mats})
    smp3 = computer3.samples(fp3, fields, 2, salt=1, physical=physical)
    res3 = computer3.compute(fields, fp3, smp3)
    flavour = FlavourContraction(fp3, smp3)
    blind = flavour.blind
    one = ClassComputer(sm, tree_store(sm), processes=computer3.processes)
    fp1 = Fingerprinter(sm, dimension=dim, seed=4)
    moms = np.stack([blind.momenta[leg.momentum] for leg in blind.legs], axis=1)
    smp1 = fp1.explicit_samples(list(fields), moms, blind.polarisations)
    phis = [smp3.flavours[k] for k in range(len(fields)) if smp3.flavours and smp3.flavours[k] is not None]
    per_family = []
    for k in range(3):
        fpk = fp1.replace(values={**scalars, **{name: d[k] for name, d in diag.items()}})
        weight = np.ones(smp1.n, dtype=object)
        for phi in phis:
            weight = weight * np.asarray(phi, dtype=object)[:, k] % p
        per_family.append((_by_name(one.compute(fields, fpk, smp1)), weight))
    _, recs1 = one.records(fields)
    by_name3 = _by_name(res3)
    assert set(by_name3) == {g.name for g in recs1}
    for g in recs1:
        if _has_fermion_line(sm, g):
            coeffs: dict = {}
            for values, weight in per_family:
                for rk, c in values[g.name].coefficients.items():
                    coeffs[rk] = (coeffs.get(rk, 0) + np.asarray(c, dtype=object) * weight) % p
            want = Laurent(1, fp3.field, smp1.n, {rk: np.asarray(c, dtype=np.int64) for rk, c in coeffs.items()})
        else:
            want = per_family[0][0][g.name]
        assert equal(by_name3[g.name], want, p), (fields, g.name)


@pytest.mark.parametrize("fields", SM_SELECTION, ids=[" ".join(f) for f in SM_SELECTION])
def test_sm_diagonal_matrices_are_sums_over_families(sm, sm3, computer3, fields):
    check_diagonal(sm, sm3, computer3, fields)


@pytest.mark.slow
@pytest.mark.parametrize("fields", SM_SECTORS, ids=[" ".join(f) for f in SM_SECTORS])
def test_sm_sectors_diagonal(sm, sm3, computer3, fields):
    check_diagonal(sm, sm3, computer3, fields)
    if sum(sm3.fields[f].ghost_number for f in fields) == 1:
        check_diagonal(sm, sm3, computer3, fields, dim=4, physical=True)


# ---------------------------------------------------------------------------------------------- covariance
def check_covariance(computer, fields, seed=5):
    model = computer.model
    fp = Fingerprinter(model, dimension=6, seed=seed)
    rng = np.random.default_rng(seed)
    rotations = {m: rng.integers(0, fp.field.p, (model.generations,) * 2) for m in model.flavoured_multiplets()}
    smp = computer.samples(fp, fields, 2, salt=seed)
    a = computer.compute(fields, fp, smp).laurent
    b = computer.compute(fields, fp, rotated_samples(fp, smp, rotations)).laurent
    assert equal(a, b, fp.field.p) and any(np.any(c) for c in a.coefficients.values()), fields


def test_toy_covariance(computer_toy):
    for fields in [
        ("L", "Lbar"),
        ("Lbar", "A", "phi"),
        ("phi", "phidag"),
        ("X", "gh_X"),
        ("X", "X"),
        ("X", "X", "phi", "phidag"),
    ]:
        check_covariance(computer_toy, fields)


@pytest.mark.parametrize("fields", SM_SELECTION, ids=[" ".join(f) for f in SM_SELECTION])
def test_sm_covariance(computer3, fields):
    check_covariance(computer3, fields)


# ---------------------------------------------------------------------------------------------- class data
def test_toy_resolved_data(toy, computer_toy):
    """``values`` = the class result, ``parametric`` at a point = ``values`` there, the data by structure
    contract to the data on the samples, and the supports of the pieces are reduced by the structure degree."""
    space = ParameterSpace(toy, BRST(toy).action, feynman_gauge(toy))
    data = ResolvedLoopData(computer_toy, space, processes=PROCESSES)
    fp = Fingerprinter(toy, dimension=6, seed=8)
    for fields in [("L", "Lbar"), ("Lbar", "A", "phi"), ("phi", "phi", "phidag", "phidag"), ("X", "gh_X")]:
        quantity = POLE
        smp = computer_toy.samples(fp, fields, 3, salt=2)
        point = space.random_points(fp.field, 1, seed=3)[0]
        fpp = fp.replace(values=space.values(point))
        direct = data.values(quantity, fields, fpp, smp)
        assert np.array_equal(direct, computer_toy.compute(fields, fpp, smp).N0 % fp.field.p)
        poly = data.parametric(quantity, fields, fp, space, smp)
        assert np.array_equal(poly.at(point)[:, 0] % fp.field.p, direct) and np.any(direct)
        flavour = FlavourContraction(fp, smp)
        p = fp.field.p
        for e, lau in data.laurent(fields, fp, smp).items():
            total = np.zeros(smp.n, dtype=np.int64)
            for structure, parts in data.structures(fields, fp, smp).items():
                if e in parts:
                    total = (total + flavour.apply(structure, 0, parts[e]).coefficient(0, 1)) % p
            assert np.array_equal(total, lau.coefficient(0, 1) % p)
        for (_, piece), support in zip(data.pieces(fields), data.graphs(fields)[3]):
            letters = [lt for _, w, _ in piece.structure.chains for lt in w] + [
                lt for w in piece.structure.traces for lt in w
            ]
            matrices = sum(space.matrix_weights[name] for name, _ in letters)
            for e in support:  # one loop: weight n of the class, the matrices included
                assert sum(w * n for w, n in zip(space.weights, e)) + matrices == len(fields)
    fp4 = fp.replace(dimension=4)
    fields = ("gh_X", "A", "Abar")
    smp = computer_toy.samples(fp4, fields, 2, physical=True)
    point = space.random_points(fp.field, 1, seed=3)[0]
    direct = data.values(BREAKING, fields, fp4.replace(values=space.values(point)), smp)
    assert np.any(direct)
    assert np.array_equal(data.parametric(BREAKING, fields, fp4, space, smp).at(point)[:, 0] % fp.field.p, direct)
