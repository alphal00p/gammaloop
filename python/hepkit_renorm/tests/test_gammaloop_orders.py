"""The GammaLoop back-end at order ``l >= 2`` (:mod:`hepkit_renorm.gammaloop_backend`, package ``gl_adapter``): the
general case on the two-loop toy's records (``data/gammaloop_records/toy_order2.json.gz``, served by the stand-in
binary of ``test_gammaloop_backend.py``; the values themselves are tested in ``toy_two_loop/test_toy_gammaloop.py``).

* the loop factor of the inserted couplings per record, ``(16 pi^2)^(l - L)``
  (:func:`~hepkit_renorm.gammaloop_backend.inserted_order_factor`), and the tag of a coupling moved into the key
  (:func:`~hepkit_renorm.gammaloop_backend.tag_powers`);
* per-graph outcomes at order 2: a ``timed_out`` record (the binary's ``--wall-limit``), a ``refused`` one, a failed
  one, a graph excluded by name before the forest (:data:`~hepkit_renorm.gammaloop_backend.EXCLUSIONS`: ``E5``):
  each refuses its graph by name, never a zero; the other graph of the class is served;
* resume at order 2 (a second back-end in the same work directory calls no binary) and the wall limit of the
  command line per order (:data:`~hepkit_renorm.gammaloop_backend.WALL_LIMIT`);
* the back-end's capabilities at order 2 (bookkeeping B* only, no finite parts, the binary's ``max_vacuum_loops``)
  and its refusal of an order the binary does not serve.
"""

from __future__ import annotations

import json
from types import SimpleNamespace

import pytest
from symbolica import E, Expression

pytestmark = [
    pytest.mark.requires_licence,
    pytest.mark.filterwarnings("ignore:This process .* is multi-threaded:DeprecationWarning"),
]


@pytest.fixture(scope="module")
def split():
    from symbolica.community import hepkit

    doc = hepkit.Process.generate_diagrams.__doc__ or ""
    if "lorentz_spaces" not in doc or "total_loop_order" not in doc:
        pytest.skip("the installed HepKIT has no split Lorentz spaces (wheel of this branch needed)")


@pytest.fixture(scope="module")
def order1():
    from toy_two_loop import model as toy

    return toy.derive_order1()


def _toy(order1, tmp_path, monkeypatch, *, change=None, name="work", **kw):
    """A back-end of order 2 on the toy over the stand-in binary with the recorded records, the record of the
    two-loop graph (a) changed by ``change`` (a dict merged into it) if given."""
    from test_gammaloop_backend import recorded
    from toy_two_loop.test_toy_gammaloop import make_backend, make_computer, stand_in, toy_store

    binary, doc = stand_in(tmp_path, monkeypatch, "toy_order2.json.gz")
    if change is not None:
        _, records = recorded("toy_order2.json.gz")
        records = {k: ({**v, **change} if v["loops"] == 2 else v) for k, v in records.items()}
        records = {k: {x: y for x, y in v.items() if y is not None} for k, v in records.items()}
        cfg = json.loads(binary.config.read_text())
        cfg["records"] = records
        binary.config.write_text(json.dumps(cfg))
    store = toy_store(order1)
    backend = make_backend(order1, store, binary.binary, tmp_path / name, **kw)
    return backend, make_computer(order1, store, backend), binary


def _graphs(order1, cc):
    from toy_two_loop import model as toy

    _, graphs = cc.records(toy.TOY_CLASS)
    return graphs


def _request():
    from hepkit_renorm.backend import LoopRequest

    return LoopRequest(order=2, bookkeeping="B")


# ---------------------------------------------------------------------------------------------- factors
def test_the_inserted_order_factor_and_the_tag_of_a_coupling():
    """``(16 pi^2)^(l - L)`` per record (contract 13, section 3.1, item 3): 1 for a graph without insertion,
    ``(16 pi^2)^2`` for a one-loop graph at order 3, refused below the graph's own loop count; a coupling's ``eta^n``
    is collected per power, a non-integer power refused."""
    from hepkit_renorm.extraction import TranslationError
    from hepkit_renorm.gammaloop_backend import inserted_order_factor, tag_powers
    from hepkit_renorm.store import EVANESCENT_TAG

    pi = Expression.PI
    assert inserted_order_factor(2, 2) == Expression.num(1)
    assert (inserted_order_factor(2, 1) - 16 * pi**2).expand() == Expression.num(0)
    assert (inserted_order_factor(3, 1) - 256 * pi**4).expand() == Expression.num(0)
    with pytest.raises(ValueError, match="no data at order 1"):
        inserted_order_factor(1, 2)
    eta, x, y = EVANESCENT_TAG, E("x"), E("y")
    assert tag_powers((x + eta * y + eta**3 * x * y).expand()) == {0: x, 1: y, 3: (x * y).expand()}
    assert tag_powers(Expression.num(0)) == {}
    with pytest.raises(TranslationError, match="tag to the power"):
        tag_powers(eta ** E("1/2") * x)


# ---------------------------------------------------------------------------------------------- outcomes
@pytest.mark.parametrize(
    "change, status, reason",
    [
        (
            {
                "status": "timed_out",
                "error": "no result after 3600 s (wall limit)",
                "wall_limit": 3600,
                "keys": None,
                "legs": None,
                "checks": None,
                "key_form": None,
            },
            "failed",
            "TimedOut",
        ),
        (
            {
                "status": "refused",
                "refusal": "NotPolynomialInTag",
                "error": "a guard",
                "keys": None,
                "legs": None,
                "checks": None,
                "key_form": None,
            },
            "refused",
            "NotPolynomialInTag",
        ),
        (
            {"status": "failed", "error": "panic: boom", "keys": None, "legs": None, "checks": None, "key_form": None},
            "failed",
            "EngineFailure",
        ),
        ({"loops": 1}, "rejected", "RecordError"),
        ({"key_form": 7}, "rejected", "RecordError"),
    ],
)
def test_a_two_loop_graph_that_is_not_ok_is_refused_by_name(
    split, order1, tmp_path, monkeypatch, change, status, reason
):
    """Per-graph outcomes at order 2 (as at one loop): the two-loop graph (a) recorded ``timed_out`` (the binary's
    ``--wall-limit``), ``refused``, ``failed``, with another loop count or an unreadable ``key_form`` is refused by
    name (:class:`IncompleteClass`), never a zero; its class is incomplete; the one-loop graph (c') is served."""
    from hepkit_renorm.gammaloop_backend import IncompleteClass

    backend, cc, _ = _toy(order1, tmp_path, monkeypatch, change=change)
    graphs = _graphs(order1, cc)
    with pytest.raises(IncompleteClass, match=reason) as info:
        backend.prepare_many(graphs, order1.model, _request())
    ((_, name, outcomes),) = info.value.graphs
    assert [g.loops for g in graphs if (g.name or str(g.key)) == name] == [2]
    assert [(o.status, o.reason) for o in outcomes] == [(status, reason)]
    from toy_two_loop import model as toy

    assert set(backend.incomplete()) == {toy.TOY_CLASS}
    served = backend.prepare_many([g for g in graphs if g.loops == 1], order1.model, _request())
    assert len(served) == 1 and served[0].loops == 1 and served[0].data


def test_resume_and_the_wall_limit_at_order_two(split, order1, tmp_path, monkeypatch):
    """A second back-end in the same work directory reads every finished set and calls no binary, with equal
    values; the command line of order 2 carries ``--wall-limit`` (:data:`WALL_LIMIT`), and ``wall_limit=None``
    leaves it out; the capabilities of the back-end at order 2."""
    from hepkit_renorm.backend import BookkeepingError, Capabilities
    from hepkit_renorm.fingerprint import Fingerprinter
    from hepkit_renorm.gammaloop_backend import WALL_LIMIT
    from toy_two_loop import model as toy

    backend, cc, binary = _toy(order1, tmp_path, monkeypatch)
    assert backend.capabilities == Capabilities(max_order=3, bookkeepings=frozenset({"B"}), exact_finite=False)
    assert backend.wall_limit == WALL_LIMIT[2] == 3600 and backend.max_loops == 2
    graphs = _graphs(order1, cc)
    fp = Fingerprinter(order1.model, dimension=6, seed=3, values=toy.VALUES)
    smp = fp.samples(list(toy.TOY_CLASS), 2)

    def values(be):
        return {
            pg.graph.name: {rk: v.tolist() for rk, v in be.evaluate(pg, fp, smp).coefficients.items()}
            for pg in be.prepare_many(graphs, order1.model, _request())
        }

    first = values(backend)
    calls = binary.calls()
    assert len(calls) == 1 and "--wall-limit 3600" in calls[0]
    again, _, _ = _toy(order1, tmp_path, monkeypatch)
    assert values(again) == first and len(binary.calls()) == 1
    other, _, _ = _toy(order1, tmp_path, monkeypatch, name="nolimit", wall_limit=None)
    assert values(other) == first and "--wall-limit" not in binary.calls()[-1]
    with pytest.raises(BookkeepingError):
        backend.prepare_many(graphs, order1.model, type(_request())(order=2, bookkeeping="A"))


def test_an_order_beyond_the_binary_is_refused(split, order1, tmp_path, monkeypatch):
    """A back-end of an order the binary's capabilities do not serve (``max_vacuum_loops``) is refused by name;
    an unknown exclusion and a non-integer order too."""
    from hepkit_renorm.gammaloop_backend import GammaLoopBackend, GammaLoopError
    from toy_two_loop.test_toy_gammaloop import stand_in, toy_store

    binary, _ = stand_in(tmp_path, monkeypatch, "toy_order2.json.gz")
    store = toy_store(order1)
    with pytest.raises(GammaLoopError, match="at most 3 loops"):
        GammaLoopBackend(order1.model, store, binary.binary, tmp_path / "w4", order=4)
    with pytest.raises(ValueError, match="unknown exclusions"):
        GammaLoopBackend(order1.model, store, binary.binary, tmp_path / "w", order=2, exclusions=("E9",))
    with pytest.raises(ValueError, match="integer >= 1"):
        GammaLoopBackend(order1.model, store, binary.binary, tmp_path / "w", order=0)


def test_e5_excludes_a_multi_loop_graph_with_three_vector_bosons_at_one_vertex(sm):
    """:func:`~hepkit_renorm.gammaloop_backend.exclusion`: a diagram of two or more loops with a vertex of three
    vector bosons (``G G G``, ``W W W``) is excluded by name (``E5``, FACTS 2026-12-01 16:57 UTC); the same diagram
    at one loop, a vertex with two vector bosons and a fermion pair, or the exclusion lifted (``names=()``) is not."""
    from hepkit_renorm.gammaloop_backend import exclusion

    vertices = {"V3": ("G", "G", "G"), "VW": ("W", "W", "W"), "VF": ("G", "Q", "Qbar"), "VH": ("W", "W", "H")}
    rmap = SimpleNamespace(vertex=lambda name: SimpleNamespace(fields=vertices[name]))
    written = SimpleNamespace(reverse_map=rmap)

    def diagram(*names):
        return SimpleNamespace(vertices=[SimpleNamespace(interaction=n) for n in names])

    assert exclusion(written, sm, diagram("VF", "V3", "VF"), 2) == "E5"
    assert exclusion(written, sm, diagram("VW", "VH"), 3) == "E5"
    assert exclusion(written, sm, diagram("VF", "V3", "VF"), 1) == ""
    assert exclusion(written, sm, diagram("VF", "VH", "VF"), 2) == ""
    assert exclusion(written, sm, diagram("VF", "V3"), 2, names=()) == ""


def test_an_excluded_graph_is_refused_before_the_forest(split, order1, tmp_path, monkeypatch):
    """A diagram that an exclusion names (here: every two-loop diagram, by a stand-in exclusion rule) is ``refused``
    with the reason ``Excluded<name>`` and never reaches the binary (no DOT written); the other graph is served."""
    from hepkit_renorm import gammaloop_backend as glb
    from hepkit_renorm.gammaloop_backend import IncompleteClass

    monkeypatch.setattr(glb, "exclusion", lambda written, model, diagram, loops, names=(): "E5" if loops == 2 else "")
    backend, cc, _ = _toy(order1, tmp_path, monkeypatch, processes=1)
    graphs = _graphs(order1, cc)
    with pytest.raises(IncompleteClass, match="ExcludedE5") as info:
        backend.prepare_many(graphs, order1.model, _request())
    ((_, _, outcomes),) = info.value.graphs
    assert [(o.status, o.reason) for o in outcomes] == [("refused", "ExcludedE5")] and "E5" in outcomes[0].detail
    dots = list((backend.workdir / "sets").glob("*/dots/*.dot"))
    assert len(dots) == 1 and outcomes[0].id not in dots[0].stem
    assert backend.prepare_many([g for g in graphs if g.loops == 1], order1.model, _request())


def test_singular_counterterms_are_never_generated_in_the_forest_form(split, order1, tmp_path, monkeypatch):
    """The engine computes the children in place (forest form), so the generator gets ``role_counts`` with
    ``ct_singular`` 0 at order ``l >= 2``: a ghost-number-0 singular counterterm ``E H H`` added to the store (it
    would enter the class ``(E, gh_X)`` at order 2 in the vertex form, ``test_toy_generation.py``) is written into
    the insertion model but generates no graph; the class is served with its two graphs."""
    from hepkit_renorm.functional import Density, LocalFunctional, Occurrence
    from hepkit_renorm.store import Role, StoreEntry
    from test_gammaloop_backend import recorded
    from toy_two_loop import model as toy
    from toy_two_loop.test_toy_gammaloop import make_backend, make_computer, stand_in, toy_store

    tab = order1.model.fields
    store = toy_store(order1)
    ehh = LocalFunctional.integrate(Density.monomial(tab, 1, Occurrence("E"), Occurrence("H"), Occurrence("H")))
    store.add(StoreEntry("deltaS1_EHH", 1, Role.CT_SINGULAR, {-1: ehh}, "ghost-number-0 E H H (control)"))
    binary, _ = stand_in(tmp_path, monkeypatch, "toy_order2.json.gz")
    backend = make_backend(order1, store, binary.binary, tmp_path / "work")
    assert any(r.get("operator") == "deltaS1_EHH" for r in backend.written.data["vertex_rules"])
    _, graphs = make_computer(order1, store, backend).records(toy.TOY_CLASS)
    prepared = backend.prepare_many(graphs, order1.model, _request())
    assert len(prepared) == 2 and backend.statistics["diagrams"] == 2 and not backend.incomplete()
    assert backend.statistics["skipped_other_bookkeeping"] == 2
    _, records = recorded("toy_order2.json.gz")
    assert len(records) == 2


# ---------------------------------------------------------------------------------------------- the Standard Model
SM_POINTS = [
    {"g": 1, "gp": 1, "g_s": 1, "lambda": "5/7", "m2": "3/11"},
    {"g": 2, "gp": 1, "g_s": 3, "lambda": "2/3", "m2": "1/5"},
    {"g": 1, "gp": 2, "g_s": 5, "lambda": "1/9", "m2": "7/3"},
]


def sm_b_b_readouts(sm, backend, prepared, raw, *, computer=None, strata=(1, 2)):
    """The readouts of the order-2 one-family SM class ``B B`` at the coupling point ``raw`` (every Yukawa coupling
    0): per stratum ``L`` of ``strata`` (the prepared graphs of ``L`` loops after ``in_order``) and, with
    ``computer``, the class sum ``"total"``: ``{name: {(r, k): {structure: (re, im)}}}`` in units ``i (16 pi^2)^-2``
    of ``K_f T Rbar A``, the structures fitted exactly on ``D = 6`` samples (both embeddings of ``i``), their
    normalisation calibrated by the package's own one-loop ``B B`` (``-43/18 gp^2``; the package's ``c`` at ``L``
    loops is ``i^(1 - L)`` times the report's normalisation)."""
    from fractions import Fraction

    import numpy as np

    from hepkit_renorm import tensors as tn
    from hepkit_renorm.brst import BRST
    from hepkit_renorm.class_results import ClassComputer
    from hepkit_renorm.exact import default_field
    from hepkit_renorm.fingerprint import Fingerprinter
    from hepkit_renorm.functional import Density, LocalFunctional, Occurrence
    from hepkit_renorm.linalg import solve, split_gaussian
    from hepkit_renorm.loops import OneLoopBackend
    from hepkit_renorm.store import tree_store

    tab, fields = sm.fields, ("B", "B")
    one = ClassComputer(sm, tree_store(sm, BRST(sm)), 1, backend=OneLoopBackend())

    def structure(m1, m2, cross):
        mu, nu, r, s = (tn.fresh(tn.LORENTZ) for _ in range(4))
        H = tn.HEADS
        coeff = H[m1](mu, s) * H[m2](nu, r) if cross else H[m1](mu, nu) * H[m2](r, s)
        occ = (Occurrence("B", (mu,), (r,)), Occurrence("B", (nu,), (s,)))
        return LocalFunctional.integrate(Density.monomial(tab, coeff, *occ))

    mu, nu = (tn.fresh(tn.LORENTZ) for _ in range(2))
    mass = Density.monomial(
        tab, sm.param("m2") * tn.HEADS["gbar"](mu, nu), Occurrence("B", (mu,)), Occurrence("B", (nu,))
    )
    structs = {
        "gbar pbar2": structure("gbar", "gbar", False),
        "pbar pbar": structure("gbar", "gbar", True),
        "gbar phat2": structure("gbar", "ghat", False),
        "ghat pbar2": structure("ghat", "gbar", False),
        "ghat phat2": structure("ghat", "ghat", False),
        "pbar phat": structure("gbar", "ghat", True),
        "phat phat": structure("ghat", "ghat", True),
        "m2 gbar": LocalFunctional.integrate(mass),
    }
    F = default_field()
    point = {**{k: Fraction(v) for k, v in raw.items()}, "y_u": 0, "y_d": 0, "y_e": 0, "xi": 1}

    def fit(values_of):
        per_sign = {}
        for sign in (1, -1):
            fp = Fingerprinter(sm, F, 6, seed=23, values=point, i_sign=sign)
            smp = fp.samples(list(fields), 12, salt=13)
            A = np.stack([fp.functional(f, smp) for f in structs.values()], axis=1)
            per_sign[sign] = {rk: solve(A, v, F, require_unique=True) for rk, v in values_of(fp, smp).items()}
        out = {}
        for rk in per_sign[1]:
            re, im = split_gaussian(per_sign[1][rk], per_sign[-1][rk], F)
            out[rk] = {n: (F.reconstruct(int(re[j])), F.reconstruct(int(im[j]))) for j, n in enumerate(structs)}
            out[rk] = {n: v for n, v in out[rk].items() if v != (0, 0)}
        return out

    def stratum(loops):
        def values(fp, smp):
            tot = {}
            for pg in prepared:
                if pg.loops == loops:
                    for rk, v in backend.evaluate(pg, fp, smp).in_order(2, fp).coefficients.items():
                        tot[rk] = (tot.get(rk, 0) + v) % fp.field.p
            return tot

        return values

    a1 = fit(lambda fp, smp: dict(one.laurent(fields, fp, smp).coefficients))[(0, 1)]["gbar pbar2"]
    v1 = -Fraction(43, 18) * point["gp"] ** 2
    ur, ui = Fraction(a1[0]) / v1, Fraction(a1[1]) / v1

    def report(c):  # c = -i x value x unit, so value = i c / unit
        zr, zi = -Fraction(c[1]), Fraction(c[0])
        den = ur * ur + ui * ui
        return ((zr * ur + zi * ui) / den, (zi * ur - zr * ui) / den)

    def readout(values_of):
        return {rk: {s: report(c) for s, c in per.items()} for rk, per in fit(values_of).items()}

    out = {L: readout(stratum(L)) for L in strata}
    if computer is not None:
        out["total"] = readout(lambda fp, smp: dict(computer.laurent(fields, fp, smp).coefficients))
    return out


def sm_b_b_expected(raw):
    """The slice's verified numbers (FACTS 2026-12-01 12:22 UTC) at ``raw``: the transverse coefficient of the class sum,
    of its two-loop half and of its ``DeltaS^(1)`` insertion half at ``(0, 1)``, and the ``(0, 2)`` ``gbar phat^2``."""
    from fractions import Fraction

    g, gp, gs = (Fraction(raw[k]) for k in ("g", "gp", "g_s"))
    return {
        "total": -Fraction(461, 324) * gp**4 - Fraction(13, 12) * g**2 * gp**2 - Fraction(44, 27) * gs**2 * gp**2,
        2: -Fraction(407, 108) * gp**4 - Fraction(7, 4) * g**2 * gp**2 - Fraction(44, 9) * gs**2 * gp**2,
        1: Fraction(190, 81) * gp**4 + Fraction(2, 3) * g**2 * gp**2 + Fraction(88, 27) * gs**2 * gp**2,
        "double": -Fraction(95, 324) * gp**4 - Fraction(1, 12) * g**2 * gp**2 - Fraction(11, 27) * gs**2 * gp**2,
    }


def _sm_store():
    import gzip

    from conftest import DATA

    from hepkit_renorm import builtin_model
    from hepkit_renorm.store import OrderStore

    sm = builtin_model("sm_one_family")
    store = OrderStore.from_json(sm, gzip.open(DATA / "sm_one_family_store.json.gz").read().decode())
    store.target = 2
    return store


@pytest.mark.slow
@pytest.mark.skipif("HEPKIT_RENORM_GAMMALOOP" not in __import__("os").environ, reason="HEPKIT_RENORM_GAMMALOOP not set")
def test_sm_b_b_at_order_two_through_the_binary(split, sm, tmp_path):
    """gl_adapter item 5: the one-family Standard-Model class ``B B`` at order 2 through the binary (the insertion
    model of the frozen order-1 store at target 2, written as the driver writes it and handed to the back-end; 113
    graphs, 314 component diagrams; about 15 minutes with 16 processes) against the first verified two-loop SM numbers
    (:func:`sm_b_b_expected`), with every Yukawa coupling 0, at three coupling points: key ``(0, 1)``, transverse
    ``gbar pbar^2 - pbar pbar``, the class sum and its two halves, no ``m2`` term; key ``(0, 2)`` only ``gbar phat^2``
    with ``-(1/6)`` times the group factors; no tagged key. ``HEPKIT_RENORM_GAMMALOOP_WORKDIR`` reuses a work directory
    (its finished sets: no binary call)."""
    import os
    from pathlib import Path

    from hepkit_renorm.backend import LoopRequest
    from hepkit_renorm.class_results import ClassComputer
    from hepkit_renorm.gammaloop_backend import GammaLoopBackend
    from toy_two_loop.test_toy_gammaloop import written_insertion_model

    store = _sm_store()
    workdir = Path(os.environ.get("HEPKIT_RENORM_GAMMALOOP_WORKDIR") or tmp_path / "sm_bb")
    processes = int(os.environ.get("HEPKIT_RENORM_PROCESSES", "16"))
    from hepkit_renorm.gammaloop_backend import insertion_families

    written = written_insertion_model(sm, store)
    be = GammaLoopBackend(
        sm,
        store,
        os.environ["HEPKIT_RENORM_GAMMALOOP"],
        workdir,
        order=2,
        processes=processes,
        insertion_model=written,
        families=insertion_families(sm, store, written, 2),
    )
    cc = ClassComputer(sm, store, 2, backend=be, bookkeeping="B")
    _, recs = cc.records(("B", "B"))
    prepared = be.prepare_many(recs, sm, LoopRequest(order=2, bookkeeping="B"))
    assert (len(recs), be.statistics["diagrams"]) == (113, 314) and not be.incomplete()
    assert sorted(pg.loops for pg in prepared).count(1) == 16
    for raw in SM_POINTS:
        got, want = sm_b_b_readouts(sm, be, prepared, raw, computer=cc), sm_b_b_expected(raw)
        for name in ("total", 2, 1):
            assert got[name][(0, 1)]["gbar pbar2"] == (want[name], 0), (raw, name, got[name][(0, 1)])
            assert got[name][(0, 1)]["pbar pbar"] == (-want[name], 0), (raw, name, got[name][(0, 1)])
            assert "m2 gbar" not in got[name][(0, 1)], (raw, name)
        assert set(got["total"]) == {(0, 1), (0, 2)}, raw
        assert got["total"][(0, 2)] == {"gbar phat2": (want["double"], 0)}, (raw, got["total"][(0, 2)])


def test_the_finite_counterterm_insertions_of_b_b(split, sm, tmp_path, monkeypatch):
    """Review of gl_adapter, M1 (in the default suite): the 16 one-loop graphs of the SM class ``B B`` at order 2,
    each with ONE finite restoring counterterm ``DeltaS^(1)`` inserted (its coupling written by the package's writer
    from the frozen order-1 store), over the binary's records (``sm_b_b_order2_insertions.json.gz``, 55 component
    diagrams): their stratum after ``in_order`` is the slice's verified insertion half ``190/81 gp^4 + 2/3 g^2 gp^2 +
    88/27 g_s^2 gp^2`` of the transverse ``(0, 1)`` coefficient at two coupling points (Yukawa couplings 0), with no
    ``m2`` term: the sign and size of the inserted finite coupling, which no toy test sees."""
    from hepkit_renorm.backend import LoopRequest
    from hepkit_renorm.class_results import ClassComputer
    from hepkit_renorm.gammaloop_backend import GammaLoopBackend
    from test_gammaloop_backend import StandIn, recorded
    from toy_two_loop.test_toy_gammaloop import written_insertion_model

    doc, records = recorded("sm_b_b_order2_insertions.json.gz")
    assert len(records) == 55 and all(r["loops"] == 1 for r in records.values())
    binary = StandIn(tmp_path / "binary", monkeypatch)
    binary.serve(
        records,
        doc["gammaloop_id"],
        blank=tuple(doc["blank"]),
        capabilities={"max_vacuum_loops": 3, "options": ["records", "symbolic-couplings", "resume", "wall-limit"]},
    )
    from hepkit_renorm.gammaloop_backend import IncompleteClass, insertion_families

    store = _sm_store()
    written = written_insertion_model(sm, store)
    be = GammaLoopBackend(
        sm,
        store,
        binary.binary,
        tmp_path / "work",
        order=2,
        processes=4,
        insertion_model=written,
        families=insertion_families(sm, store, written, 2),
    )
    cc = ClassComputer(sm, store, 2, backend=be, bookkeeping="B")
    _, recs = cc.records(("B", "B"))
    one = [g for g in recs if g.loops == 1]
    assert len(one) == 16 and all(sum(v.order for v in g.vertices) == 1 for g in one)
    # the one-loop graphs alone: the generated two-loop graphs were never asked for, so the class is refused (N1);
    # once the whole class has been asked (its two-loop graphs have no records here: refused), the one-loop graphs serve
    with pytest.raises(IncompleteClass, match="NotAsked"):
        be.prepare_many(one, sm, LoopRequest(order=2, bookkeeping="B"))
    with pytest.raises(IncompleteClass):
        be.prepare_many(recs, sm, LoopRequest(order=2, bookkeeping="B"))
    prepared = be.prepare_many(one, sm, LoopRequest(order=2, bookkeeping="B"))
    for raw in SM_POINTS[:2]:
        got, want = sm_b_b_readouts(sm, be, prepared, raw, strata=(1,))[1], sm_b_b_expected(raw)[1]
        assert got[(0, 1)]["gbar pbar2"] == (want, 0) and got[(0, 1)]["pbar pbar"] == (-want, 0), (raw, got)
        assert "m2 gbar" not in got[(0, 1)] and all(rk[0] == 0 for rk in got), (raw, got)


def test_the_driver_factory_at_order_two(split, sm, tmp_path, monkeypatch):
    """The driver's requirements (driver_orders report, section 7 item 2): the factory registered under
    ``"gammaloop"`` declares its capabilities (``max_order`` 3, bookkeeping B*, poles only; the driver refuses an
    order beyond them before the order-1 step), builds the back-end of order 2 on its own work directory and
    prepares each class only when it is asked for (no batch of every class at ``l >= 2``); a prepared class raises
    :class:`IncompleteClass` for a graph that is not served (the driver records the class refused). On the
    one-family SM with its frozen order-1 store at target 2 (the toy's parameters need the toy's own families)."""
    from hepkit_renorm import driver
    from hepkit_renorm.backend import Capabilities
    from hepkit_renorm.driver import RunOptions
    from hepkit_renorm.gammaloop_backend import FACTORY_CAPABILITIES, GammaLoopBackend
    from conftest import DATA
    from toy_two_loop.test_toy_gammaloop import stand_in

    from hepkit_renorm.store import OrderStore

    import hepkit_renorm.gammaloop_backend as glb

    glb._register()
    factory = driver.LOOP_BACKENDS["gammaloop"]
    assert factory.capabilities == FACTORY_CAPABILITIES == Capabilities(3, frozenset({"B"}), False)
    if hasattr(driver, "check_capabilities"):  # the order loop of the driver (bmhv-order-l 8ccbbba9d)
        with pytest.raises(driver.BackendCapabilityError, match="order 4"):
            driver.check_capabilities("gammaloop", factory.capabilities, 4)
        with pytest.raises(driver.BackendCapabilityError, match="bookkeeping A"):
            driver.check_capabilities("gammaloop", factory.capabilities, 2, "A")
        driver.check_capabilities("gammaloop", factory.capabilities, 2, "B")
    binary, _ = stand_in(tmp_path, monkeypatch, "toy_order2.json.gz")
    import gzip

    store = OrderStore.from_json(sm, gzip.open(DATA / "sm_one_family_store.json.gz").read().decode())
    store.target = 2
    from hepkit_renorm.driver import RunOptionsError
    from toy_two_loop.test_toy_gammaloop import written_insertion_model

    options = RunOptions(output=tmp_path, loop_backend="gammaloop", gammaloop=binary.binary, processes=2)
    with pytest.raises(RunOptionsError, match="needs the driver's insertion model"):
        factory(sm, store, 2, options)  # never a model of its own (review, Q1)
    path = written_insertion_model(sm, store).write(tmp_path / "sm_one_family_order2_insertions.json")
    handed = SimpleNamespace(**{f: getattr(options, f) for f in ("output", "gammaloop", "processes", "log")})
    handed.insertion_model = str(path.resolve())  # driver_orders FOR_ADAPTERS item 2: the absolute path
    handed.gammaloop_wall_limits = {("B", "gh_B"): 7200.0}
    handed.bookkeeping = "B"
    with pytest.raises(RunOptionsError, match="needs the run's vertex families"):  # N1: one families source, handed
        factory(sm, store, 2, handed)
    handed.families = lambda model, store, order, bookkeeping: glb.insertion_families(
        model, store, written_insertion_model(model, store), order
    )
    backend = factory(sm, store, 2, handed)
    assert isinstance(backend, GammaLoopBackend) and backend.order == 2 and backend.batch == []
    assert backend.workdir == (tmp_path / "gammaloop_order2").resolve()
    assert backend.capabilities.max_order == 3 and backend.capabilities.bookkeepings == frozenset({"B"})
    assert backend.model_text == path.read_text().strip() or backend.written.data == json.loads(path.read_text())
    assert backend.wall_limits == {("B", "gh_B"): 7200.0} and backend.wall_limit == 3600


def test_the_factory_takes_the_driver_insertion_model_and_the_run_families(split, order1, tmp_path, monkeypatch):
    """The glue of the join (``python-line`` ``a39027eb0``; verification N6, its mutants ``g_hunk1`` / ``g_hunk2``):
    given a ``driver.InsertionModel`` and ``RunOptions.families``, the factory builds the back-end on THAT
    ``WrittenModel`` (the same object: its ``written`` forms kept) and on the run's families, called once with the
    order and the bookkeeping (the verification's reproducer ``test_J_glue...``)."""
    from hepkit_renorm import driver
    from hepkit_renorm.gammaloop_backend import _factory
    from toy_two_loop import model as toy
    from toy_two_loop.test_toy_gammaloop import stand_in, toy_store, written_insertion_model

    binary, _ = stand_in(tmp_path, monkeypatch, "toy_order2.json.gz")
    model, store = order1.model, toy_store(order1)
    written = written_insertion_model(model, store)
    path = written.write(tmp_path / "ins.json")
    seen = []

    def families(m, s, order, bookkeeping):
        seen.append((order, bookkeeping))
        return toy.families(m, s, order, bookkeeping)

    options = driver.RunOptions(
        output=tmp_path / "out",
        target=2,
        gammaloop=str(binary.binary),
        families=families,
        insertion_model=driver.InsertionModel(written, path.resolve(), "x" * 64, 2),
        loop_backend="gammaloop",
    )
    backend = _factory(model, store, 2, options)
    assert backend.written is written
    assert seen == [(2, "B")]
    assert [f.name for f in backend.families] == [f.name for f in toy.families(model, store, 2, "B")]


def test_the_translator_and_the_orders_declare_the_same_constants():
    """``extraction.ZETA`` and ``orders.constant_symbol`` are the same symbols (found when the driver's order loop
    loaded this back-end: Symbolica refused the second declaration of ``zeta3`` with other attributes), in either
    import order (a fresh process each)."""
    import subprocess
    import sys
    from pathlib import Path

    from hepkit_renorm.extraction import ZETA
    from hepkit_renorm.orders import constant_symbol

    assert all(ZETA[n] == constant_symbol(f"zeta{n}") for n in (3, 4, 5))
    root = Path(__file__).resolve().parent.parent
    for first, second in (("extraction", "orders"), ("orders", "extraction")):
        code = f"import hepkit_renorm.{first}, hepkit_renorm.{second}; from hepkit_renorm.orders import constant_symbol"
        code += "; constant_symbol('zeta3'); from hepkit_renorm.extraction import ZETA; print(ZETA[3])"
        out = subprocess.run([sys.executable, "-c", code], cwd=root, capture_output=True, text=True)
        assert out.returncode == 0, out.stderr[-2000:]


def test_a_numerators_record_without_its_numerators_is_refused_by_name(split, order1, tmp_path, monkeypatch):
    """At record level ``numerators`` an ``ok`` record without ``numerators_at_tag_zero`` is refused by name
    (``RecordError``) for its graph only (never a crash of the batch); the other graph is served with its
    numerators."""
    from hepkit_renorm.gammaloop_backend import IncompleteClass
    from test_gammaloop_backend import StandIn, recorded
    from toy_two_loop.test_toy_gammaloop import make_backend, make_computer, toy_store

    doc, records = recorded("toy_order2_numerators.json.gz")
    records = {
        k: ({x: y for x, y in v.items() if x != "numerators_at_tag_zero"} if v["loops"] == 2 else v)
        for k, v in records.items()
    }
    binary = StandIn(tmp_path / "binary", monkeypatch)
    binary.serve(
        records,
        doc["gammaloop_id"],
        blank=tuple(doc["blank"]),
        capabilities={"max_vacuum_loops": 3, "options": ["records", "symbolic-couplings", "resume", "wall-limit"]},
    )
    store = toy_store(order1)
    backend = make_backend(order1, store, binary.binary, tmp_path / "work", record_level="numerators")
    graphs = _graphs(order1, make_computer(order1, store, backend))
    with pytest.raises(IncompleteClass, match="RecordError") as info:
        backend.prepare_many(graphs, order1.model, _request())
    ((_, _, outcomes),) = info.value.graphs
    assert [(o.status, o.reason) for o in outcomes] == [("rejected", "RecordError")]
    assert "without numerators_at_tag_zero" in outcomes[0].detail
    (one,) = [g for g in graphs if g.loops == 1]
    assert backend.prepare_many([one], order1.model, _request())
    ((_, nums),) = backend.numerators.items()
    assert [[n["value"] for n in run] for runs in nums.values() for run in runs] == [["0"]]


# ---------------------------------------------------------------------------------------------- review fixes
def _without(order1, store, name):
    """``store`` without the entry ``name`` (a writer or an enumeration that does not know that vertex)."""
    from hepkit_renorm.store import OrderStore

    out = OrderStore(order1.model.fields, target=store.target)
    for e in store.entries():
        if e.name != name:
            out.add(e)
    return out


def test_a_graph_without_a_generated_diagram_is_refused_never_zero(split, order1, tmp_path, monkeypatch):
    """Review of gl_adapter, F1 (probe P1), and the zero proof of the full SM run: the insertion model handed to
    the back-end lacks the vertex of ``hatDelta1`` (a writer that never wrote it) while the package's enumeration has
    the graph (c'): the generator makes no diagram of (c'). The package's own evaluator gives (c') a non-zero value,
    so the class is refused with both facts (``failed`` / ``NoDiagramNotZero``: no engine diagram, the non-zero
    keys), never served as zero; graph (a) is served. A two-loop graph left without its diagrams (artificially) has
    no evaluator of the package: refused (``NoDiagram``), never zero."""
    from hepkit_renorm.gammaloop_backend import IncompleteClass
    from toy_two_loop.test_toy_gammaloop import (
        make_backend,
        make_computer,
        stand_in,
        toy_store,
        written_insertion_model,
    )

    binary, _ = stand_in(tmp_path, monkeypatch, "toy_order2.json.gz")
    store = toy_store(order1)
    written = written_insertion_model(order1.model, _without(order1, store, "hatDelta1"))
    backend = make_backend(order1, store, binary.binary, tmp_path / "work", written=written)
    graphs = _graphs(order1, make_computer(order1, store, backend))
    with pytest.raises(IncompleteClass, match="NoDiagramNotZero") as info:
        backend.prepare_many(graphs, order1.model, _request())
    ((_, name, outcomes),) = info.value.graphs
    assert "hatDelta1" in name and [(o.status, o.reason) for o in outcomes] == [("failed", "NoDiagramNotZero")]
    (detail,) = [o.detail for o in outcomes]
    assert "no engine diagram" in detail and "non-zero value" in detail and "key (" in detail
    assert backend.statistics["graphs_without_diagram"] == 1
    assert backend.statistics["zero_by_evaluator"] == 0 and backend.statistics["zeros_by_evaluator"] == []
    (a,) = [g for g in graphs if g.loops == 2]
    assert backend.prepare_many([a], order1.model, _request())[0].data
    fields = tuple(leg.field for leg in a.legs)
    backend.outcomes[fields].pop(a.key)
    with pytest.raises(IncompleteClass, match="NoDiagram") as info:
        backend.prepare_many([a], order1.model, _request())
    ((_, _, outcomes),) = info.value.graphs
    assert [(o.status, o.reason) for o in outcomes] == [("failed", "NoDiagram")]
    assert "no evaluator" in outcomes[0].detail


def test_a_generated_graph_the_enumeration_lacks_refuses_its_class(split, order1, tmp_path, monkeypatch):
    """Review of gl_adapter, F1 (the mirror) and F2: the enumeration's families lack the vertex of ``hatDelta1`` that
    the handed insertion model has, so the generator makes a diagram (of (c')) whose graph the enumeration does not
    have: the whole class is refused by name (``rejected`` / ``UnknownGraph``) BEFORE any forest call, never summed
    without it."""
    from hepkit_renorm.gammaloop_backend import IncompleteClass
    from toy_two_loop import model as toy
    from toy_two_loop.test_toy_gammaloop import make_backend, make_computer, stand_in, toy_store

    binary, _ = stand_in(tmp_path, monkeypatch, "toy_order2.json.gz")
    store = toy_store(order1)
    poor = _without(order1, store, "hatDelta1")
    families = toy.families(order1.model, poor, 2, "B")
    backend = make_backend(order1, store, binary.binary, tmp_path / "work", families=families)
    graphs = _graphs(order1, make_computer(order1, poor, backend))
    assert [g.loops for g in graphs] == [2]
    with pytest.raises(IncompleteClass, match="UnknownGraph") as info:
        backend.prepare_many(graphs, order1.model, _request())
    ((_, _, outcomes),) = info.value.graphs
    assert [(o.status, o.reason) for o in outcomes] == [("rejected", "UnknownGraph")]
    assert backend.statistics["unknown_graphs"] == 1 and binary.calls() == []
    assert set(backend.incomplete()) == {toy.TOY_CLASS}


def test_a_graph_the_enumeration_calls_vanishing_must_translate_to_zero(split, order1, tmp_path, monkeypatch):
    """A generated graph that the package's enumeration lists as vanishing is accepted only if the engine's records
    give it zero: here (c') is declared vanishing and its records are not zero, so the class is refused by name
    (``VanishingGraphNotZero``)."""
    from hepkit_renorm.gammaloop_backend import IncompleteClass
    from toy_two_loop.test_toy_gammaloop import make_backend, make_computer, stand_in, toy_store

    binary, _ = stand_in(tmp_path, monkeypatch, "toy_order2.json.gz")
    store = toy_store(order1)
    backend = make_backend(order1, store, binary.binary, tmp_path / "work")
    graphs = _graphs(order1, make_computer(order1, store, backend))
    (c_prime,) = [g for g in graphs if g.loops == 1]
    original = backend._enumeration_keys

    def moved(fields):
        known, zero = original(fields)
        return known - {c_prime.key}, zero | {c_prime.key}

    monkeypatch.setattr(backend, "_enumeration_keys", moved)
    with pytest.raises(IncompleteClass, match="VanishingGraphNotZero"):
        backend.prepare_many([g for g in graphs if g.loops == 2], order1.model, _request())


def test_a_vanishing_graph_whose_record_is_not_ok_refuses_its_class(split, order1, tmp_path, monkeypatch):
    """Verification of python-line, N8: a generated graph the enumeration lists as vanishing whose records are not
    ``ok`` (here its diagrams time out) leaves its zero unshown: the class is refused by name
    (``VanishingGraphUnverified``), never served without it."""
    from hepkit_renorm.gammaloop_backend import DiagramOutcome, IncompleteClass
    from toy_two_loop.test_toy_gammaloop import make_backend, make_computer, stand_in, toy_store

    binary, _ = stand_in(tmp_path, monkeypatch, "toy_order2.json.gz")
    store = toy_store(order1)
    backend = make_backend(order1, store, binary.binary, tmp_path / "work")
    graphs = _graphs(order1, make_computer(order1, store, backend))
    (c_prime,) = [g for g in graphs if g.loops == 1]
    original, forest = backend._enumeration_keys, backend._run_forest

    def moved(fields):
        known, zero = original(fields)
        return known - {c_prime.key}, zero | {c_prime.key}

    def timed_out(diagrams, outcomes):
        records = forest(diagrams, outcomes)
        for gid, d in diagrams.items():
            if d.key == c_prime.key:
                outcomes[gid] = DiagramOutcome(gid, "failed", "TimedOut", "the graph's wall limit (test)")
        return records

    monkeypatch.setattr(backend, "_enumeration_keys", moved)
    monkeypatch.setattr(backend, "_run_forest", timed_out)
    with pytest.raises(IncompleteClass, match="VanishingGraphUnverified") as info:
        backend.prepare_many([g for g in graphs if g.loops == 2], order1.model, _request())
    assert "VanishingGraphNotZero" not in str(info.value)


def test_the_antighost_vertices_of_the_remainders_reach_the_enumeration(split, tmp_path, monkeypatch):
    """Review of gl_adapter, F2: the writer writes a remainder stored on ``src_X`` classes as a functional of
    ``src_X~ = src_X + d agh_X`` (its ``agh_X`` vertices; the writer's SU(2) x U(1) toy of ``test_remainders.py``).
    :func:`insertion_families` takes the families from the model handed: the class ``(X, gh_X)`` at order 2 then has
    the one-loop graph with the ``agh_X`` vertex (12 graphs, 11 without), and the back-end maps every generated
    diagram onto the enumeration (no ``UnknownGraph``); with the store's own families the same back-end refuses the
    class by name before the forest."""
    import copy

    import test_remainders as tr
    from test_bases import TOY
    from test_gammaloop_backend import StandIn

    from hepkit_renorm import model_from_dict
    from hepkit_renorm.brst import BRST
    from hepkit_renorm.diagrams import enumerate_graphs, graph_propagators, store_families
    from hepkit_renorm.gammaloop_backend import GammaLoopBackend, GammaLoopError, IncompleteClass, insertion_families
    from hepkit_renorm.matching import OrderContext

    spec = {k: v for k, v in copy.deepcopy(TOY).items() if k not in ("potential", "parameters")}
    model = model_from_dict(spec)
    brst = BRST(model)
    els = {e.name: e for e in OrderContext(model, brst=brst).all_order(1).elements}
    names = ("gh_X_gh_X_src_X_b1", "gh_X_gh_X_src_X_e1", "gh_X_gh_Y_src_X_b1", "gh_X_gh_Y_src_X_b2")
    store = tr._agh_store(model, brst, {(0, 0): tr._agh_stored(model, els, names)})
    written = tr._agh_insertion(model, store)
    families = insertion_families(model, store, written, 2)
    (hat,) = [f for f in families if f.name == "hatDelta1"]
    assert {("gh_X", "gh_X", "agh_X"), ("gh_X", "agh_X", "gh_Y")} <= set(hat.rules)
    plain = tuple(store_families(model, store, 2))
    cls = ("X", "gh_X")
    props = graph_propagators(model, store)
    rich = enumerate_graphs(model, cls, families, props, order=2, insertions=1)
    poor = enumerate_graphs(model, cls, plain, props, order=2, insertions=1)
    extra = [t for t in rich.topologies if t.key not in {u.key for u in poor.topologies}]
    assert (len(rich.topologies), len(poor.topologies), len(extra)) == (12, 11, 1)
    assert extra[0].loops == 1 and any("agh_X" in fl for _, fl in extra[0].vertices)
    binary = StandIn(tmp_path / "binary", monkeypatch)
    binary.serve({}, "agh", capabilities={"max_vacuum_loops": 3, "options": ["records", "wall-limit"]})
    with pytest.raises(GammaLoopError, match="no vertex families handed"):  # N1: one families source, handed
        GammaLoopBackend(model, store, binary.binary, tmp_path / "n", order=2, insertion_model=written, processes=2)
    ok = GammaLoopBackend(
        model, store, binary.binary, tmp_path / "a", order=2, insertion_model=written, families=families, processes=2
    )
    assert ok.families == families
    # the verification's N1: the caller enumerates with other (plain) families and never asks for the antighost
    # graph the back-end generates: refused by name (NotAsked), never left out of the class sum
    with pytest.raises(IncompleteClass, match="NotAsked") as info:
        ok.prepare_many(poor.records(model, props), model, _request())
    ((_, _, unasked),) = [x for x in info.value.graphs if x[2][0].reason == "NotAsked"]
    assert [o.id for o in unasked] == [str(extra[0].key)]
    recs = rich.records(model, props)
    with pytest.raises(IncompleteClass) as info:  # no records in the stand-in: NoRecord, but no UnknownGraph
        ok.prepare_many(recs, model, _request())
    reasons = {o.reason for _, _, os_ in info.value.graphs for o in os_}
    assert "UnknownGraph" not in reasons and ok.statistics["unknown_graphs"] == 0
    bad = GammaLoopBackend(
        model, store, binary.binary, tmp_path / "b", order=2, insertion_model=written, families=plain, processes=2
    )
    with pytest.raises(IncompleteClass, match="UnknownGraph"):
        bad.prepare_many(poor.records(model, props), model, _request())


def test_wall_limits_per_class_exclusions_per_binary_and_the_handed_model(split, order1, tmp_path, monkeypatch):
    """Review of gl_adapter, M2, items 8 and Q1: a class gets its own ``--wall-limit`` (``wall_limits``), the others the
    default; the exclusion E5 applies to the binaries known to carry the defect (:data:`DEFECT_BINARIES`) and to none
    that declares it fixed or is unknown; at order 2 the back-end refuses to run without a handed insertion model and
    refuses a version-1 one; a handed model read back from its file gives the same values as the object."""
    from hepkit_renorm.fingerprint import Fingerprinter
    from hepkit_renorm.gammaloop_backend import GammaLoopBackend, GammaLoopError, binary_exclusions, wall_limit_of
    from hepkit_renorm.matching import feynman_gauge
    from hepkit_renorm.output import WriterOptions, insertion_model
    from toy_two_loop import model as toy
    from toy_two_loop.test_toy_gammaloop import (
        make_backend,
        make_computer,
        stand_in,
        toy_store,
        written_insertion_model,
    )

    assert binary_exclusions({"gammaloop_id": "gl-6bbaec7d40cf-clean-devoptim-ufo"}) == ("E5",)
    assert binary_exclusions({"gammaloop_id": "gl-6bbaec7d40cf-clean-devoptim-ufo", "fixed_defects": ["E5"]}) == ()
    with pytest.raises(GammaLoopError, match="defects are unknown"):  # N11: an unknown binary that declares nothing
        binary_exclusions({"gammaloop_id": "gl-0123456789ab-clean-devoptim-ufo"})
    assert binary_exclusions({"gammaloop_id": "gl-0123456789ab-clean-devoptim-ufo", "fixed_defects": []}) == ("E5",)
    assert binary_exclusions({"gammaloop_id": "gl-0123456789ab-clean-devoptim-ufo", "fixed_defects": ["E5"]}) == ()
    assert binary_exclusions({"gammaloop_id": "gl-394dd0e1b89c-clean-devoptim-ufo"}) == ()
    binary, _ = stand_in(tmp_path, monkeypatch, "toy_order2.json.gz")
    store = toy_store(order1)
    backend = make_backend(order1, store, binary.binary, tmp_path / "w1", wall_limits={toy.TOY_CLASS: 7200})
    assert backend.exclusions == ("E5",)  # the stand-in reports the recorded binary's id (contract 13: E5)
    graphs = _graphs(order1, make_computer(order1, store, backend))
    backend.prepare_many(graphs, order1.model, _request())
    assert all("--wall-limit 7200" in c for c in binary.calls())
    # N4 / N7: the legs of a class in any order name the same class; an unknown field, a class of ghost number 2 and
    # two keys of one class are refused by name, never ignored
    reverse = make_backend(
        order1, store, binary.binary, tmp_path / "w5", wall_limits={tuple(reversed(toy.TOY_CLASS)): 5400}
    )
    assert wall_limit_of(reverse, toy.TOY_CLASS) == wall_limit_of(reverse, tuple(reversed(toy.TOY_CLASS))) == 5400
    ghost = toy.GHOST
    for bad, match in (
        ({("Nope", "E"): 60}, "not fields of the model"),
        ({(ghost, ghost): 60}, "ghost number 2"),
        ({toy.TOY_CLASS: 60, tuple(reversed(toy.TOY_CLASS)): 70}, "two keys of the class"),
    ):
        with pytest.raises(ValueError, match=match):
            make_backend(order1, store, binary.binary, tmp_path / "w6", wall_limits=bad)
    with pytest.raises(GammaLoopError, match="no insertion model was handed"):
        GammaLoopBackend(order1.model, store, binary.binary, tmp_path / "w2", order=2)
    v1 = insertion_model(order1.model, store, WriterOptions(schema="v1", substitutions=feynman_gauge(order1.model)))
    with pytest.raises(GammaLoopError, match="schema"):
        make_backend(order1, store, binary.binary, tmp_path / "w3", written=v1)
    path = written_insertion_model(order1.model, store).write(tmp_path / "toy_order2_insertions.json")
    from_file = make_backend(order1, store, binary.binary, tmp_path / "w4", written=str(path))
    fp = Fingerprinter(order1.model, dimension=6, seed=3, values=toy.VALUES)
    smp = fp.samples(list(toy.TOY_CLASS), 2)

    def values(be):
        return [
            {rk: v.tolist() for rk, v in be.evaluate(pg, fp, smp).coefficients.items()}
            for pg in be.prepare_many(graphs, order1.model, _request())
        ]

    assert values(from_file) == values(backend)


def test_fixed_defects_and_the_loop_momentum_rule_by_the_binary_capabilities(split, order1, tmp_path, monkeypatch):
    """Preparing gl_cli contract 14 on recorded records (the coordinator, 2026-12-02): a binary's ``"fixed_defects"``
    lifts its exclusions (and a malformed field is refused); until binaries declare it, the CLI binary of ``engine``
    ``394dd0e1b`` is known to carry the fix of E5 (``FIXED_BINARIES``, temporary). The loop-momentum rule is sent
    (``--loop-momentum-rule on``, the default; ``off`` on request) only when the binary lists the option; its value is
    in the back-end's identity (``cache_id``, the run report's back-end identity) and statistics; for a binary of
    contract 13 nothing is sent and the identity is unchanged; asking for the rule there is refused by name."""
    from hepkit_renorm.gammaloop_backend import (
        LOOP_MOMENTUM_RULE_OPTION,
        GammaLoopError,
        binary_exclusions,
        fixed_defects,
    )
    from test_gammaloop_backend import StandIn, recorded
    from toy_two_loop.test_toy_gammaloop import make_backend, make_computer, toy_store

    old = "gl-6bbaec7d40cf-clean-devoptim-ufo"
    assert fixed_defects({"gammaloop_id": "gl-394dd0e1b89c-clean-devoptim-ufo"}) == {"E5"}
    assert binary_exclusions({"gammaloop_id": "gl-394dd0e1b89c-clean-devoptim-ufo"}) == ()
    assert fixed_defects({"gammaloop_id": old}) == frozenset()
    assert fixed_defects({"gammaloop_id": old, "fixed_defects": ["E5"]}) == {"E5"}
    with pytest.raises(GammaLoopError, match="fixed_defects"):
        fixed_defects({"gammaloop_id": old, "fixed_defects": "E5"})
    doc, records = recorded("toy_order2.json.gz")
    store = toy_store(order1)
    base = ["records", "symbolic-couplings", "resume", "wall-limit"]

    def backend(name, options, **kw):
        binary = StandIn(tmp_path / f"binary_{name}", monkeypatch)
        caps = {"max_vacuum_loops": 3, "options": options}
        if name == "declared":
            caps["fixed_defects"] = ["E5"]
        binary.serve(records, doc["gammaloop_id"], blank=tuple(doc["blank"]), capabilities=caps)
        be = make_backend(order1, store, binary.binary, tmp_path / name, **kw)
        be.prepare_many(_graphs(order1, make_computer(order1, store, be)), order1.model, _request())
        return be, binary.calls()

    plain, calls = backend("v13", base)
    assert plain.loop_momentum_rule is None and plain.exclusions == ("E5",)
    assert not any(LOOP_MOMENTUM_RULE_OPTION in c for c in calls) and ":lmr" not in plain.cache_id
    assert plain.statistics["loop_momentum_rule"] is None
    on, calls = backend("v14", [*base, LOOP_MOMENTUM_RULE_OPTION])
    assert on.loop_momentum_rule is True and all("--loop-momentum-rule on" in c for c in calls)
    assert on.cache_id == plain.cache_id + ":lmr1" and on.statistics["loop_momentum_rule"] is True
    off, calls = backend("v14off", [*base, LOOP_MOMENTUM_RULE_OPTION], loop_momentum_rule=False)
    assert all("--loop-momentum-rule off" in c for c in calls) and off.cache_id.endswith(":lmr0")
    declared, _ = backend("declared", base)
    assert declared.exclusions == () and declared.fixed_defects == {"E5"}
    with pytest.raises(GammaLoopError, match="offers no --loop-momentum-rule"):
        backend("asked", base, loop_momentum_rule=True)


def test_a_binary_of_contract_14_by_its_capabilities_and_run_fields(split, order1, tmp_path, monkeypatch):
    """gl_cli contract 14 from its text (no v14 binary yet; the toy's recorded records given the v14 fields): the
    capabilities schema ``capabilities/2`` (``key_form`` an object per scheme, ``fixed_defects``, the options
    ``loop-momentum-rule`` and ``max-split-gammas``) is read; every record must name the routing values the back-end
    ran with (``loop_momentum_rule``, ``max_split_gammas``), another value refuses its graph by name; BMHV records say
    ``key_form`` ``"bmhv_canonical/1"``; an unknown capabilities schema, and ``capabilities/2`` with a ``key_form``
    string, are refused by name. Values equal the exact toy records."""
    import json as _json

    from hepkit_renorm.gammaloop_backend import GammaLoopError, IncompleteClass
    from test_gammaloop_backend import StandIn, recorded
    from toy_two_loop.test_toy_gammaloop import check_exact, evaluate, make_backend, toy_store

    doc, records = recorded("toy_order2.json.gz")
    v14 = {
        k: {**v, "loop_momentum_rule": True, "max_split_gammas": 1000, "key_form": "bmhv_canonical/1"}
        for k, v in records.items()
    }
    caps = {
        "schema": "gammaloop.renormalize.capabilities/2",
        "max_vacuum_loops": 3,
        "key_form": {"conventional": "raw_dummies_renamed/1", "bmhv": "bmhv_canonical/1"},
        "fixed_defects": ["E1", "E2", "E5"],
        "options": ["records", "symbolic-couplings", "resume", "wall-limit", "loop-momentum-rule", "max-split-gammas"],
    }
    store = toy_store(order1)

    def backend(name, recs, capabilities):
        binary = StandIn(tmp_path / f"binary_{name}", monkeypatch)
        binary.serve(recs, doc["gammaloop_id"], blank=tuple(doc["blank"]), capabilities=capabilities)
        return make_backend(order1, store, binary.binary, tmp_path / name), binary

    be, binary = backend("v14", v14, caps)
    assert be.exclusions == () and be.fixed_defects == {"E1", "E2", "E5"} and be.loop_momentum_rule is True
    assert be.run_fields["loop_momentum_rule"] is True and be.run_fields["max_split_gammas"] == 1000
    check_exact(*evaluate(order1, store, be))
    assert be.statistics["key_forms"] == {"bmhv_canonical/1": 2}
    assert all("--loop-momentum-rule on" in c for c in binary.calls())
    for field, value in (("max_split_gammas", 12), ("loop_momentum_rule", False)):
        bad = {k: {**v, field: value} for k, v in v14.items()}
        be, _ = backend(f"bad_{field}", bad, caps)
        with pytest.raises(IncompleteClass, match=f"run field {field}"):
            evaluate(order1, store, be)
    with pytest.raises(GammaLoopError, match="capabilities/3"):
        backend("v15", v14, {**caps, "schema": "gammaloop.renormalize.capabilities/3"})
    with pytest.raises(GammaLoopError, match="an object per scheme"):
        backend("v14str", v14, {**caps, "key_form": "bmhv_canonical/1"})
    assert _json.dumps(caps)  # the shape used, for the record


def test_the_insertion_model_forms_the_back_end_reads(split, order1, tmp_path, monkeypatch):
    """The coordinator's decision of 2026-12-02 (``S/driver_orders/FOR_ADAPTERS.md`` item 11): the back-end declares the
    insertion-model forms it reads (``insertion_model_forms``, the coupling form only), on its factory and on every
    back-end; a model in the internal-parameter form is refused by name (:class:`InsertionModelFormError`, naming
    the form it got and the forms it reads), never with a ``KeyError`` from the translator: recognised by the driver's
    label (``form``), by the writer's options, and in a file read back by its ``lagrangian`` block."""
    import copy

    from hepkit_renorm import driver
    from hepkit_renorm.gammaloop_backend import (
        INSERTION_MODEL_FORMS,
        GammaLoopBackend,
        InsertionModelFormError,
        insertion_model_form,
    )
    from toy_two_loop.test_toy_gammaloop import make_backend, stand_in, toy_store, written_insertion_model

    import hepkit_renorm.gammaloop_backend as glb

    glb._register()
    assert INSERTION_MODEL_FORMS == {"coupling"} and driver.LOOP_BACKENDS["gammaloop"].insertion_model_forms == {
        "coupling"
    }
    binary, _ = stand_in(tmp_path, monkeypatch, "toy_order2.json.gz")
    store = toy_store(order1)
    written = written_insertion_model(order1.model, store)
    assert insertion_model_form(written, written) == "coupling"
    be = make_backend(
        order1, store, binary.binary, tmp_path / "ok", written=SimpleNamespace(model=written, form="coupling")
    )
    assert isinstance(be, GammaLoopBackend) and be.insertion_model_forms == {"coupling"}
    for name, handed in (
        ("label", SimpleNamespace(model=written, form="coefficient_parameters")),
        ("options", copy.copy(written)),
        ("file", None),
    ):
        if name == "options":
            handed.options = SimpleNamespace(coefficient_parameters=True, native_colour=written.options.native_colour)
        if name == "file":
            data = copy.deepcopy(written.data)
            data.setdefault("extensions", {}).setdefault("hepkit_renorm", {})["lagrangian"] = {"keys": "..."}
            path = tmp_path / "parameter_form.json"
            path.write_text(json.dumps(data))
            handed = str(path)
        with pytest.raises(InsertionModelFormError, match="'coefficient_parameters' form") as info:
            make_backend(order1, store, binary.binary, tmp_path / name, written=handed)
        assert info.value.form == "coefficient_parameters" and info.value.reads == {"coupling"}
