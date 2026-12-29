"""What the GammaLoop back-end refuses, and what its module keeps for orders above one
(:mod:`hepkit_renorm.gammaloop_backend`; the records are those of ``test_gammaloop_backend.py``, served by its stand-in
binary).

* an order above one: refused by the back-end, by its factory and by the driver before any computation; a target above
  the order and a finite part read in ``D != 4``, by whatever way: refused, because the constant of the direct method is
  projected to four dimensions (``Capabilities.hatted_constant``); a finite part that nobody asked for: refused, not
  zero;
* what one graph has to have to be served: the requests and graphs that the back-end refuses at order one;
* the capabilities of a binary (schema, key form, Lorentz schemes, defects, the options for the loop-momentum rule and
  the wall limit);
* a graph that the generator and the package's enumeration do not both have, a graph that has to vanish, a graph
  excluded by name before the forest: each refuses its class or graph, never a zero;
* pure functions for orders above one: the loop factor of the inserted couplings
  (:func:`~hepkit_renorm.gammaloop_backend.inserted_order_factor`), the tag of a coupling moved into the key
  (:func:`~hepkit_renorm.gammaloop_backend.tag_powers`), the families of an insertion model and its form;
* the order-2 class ``B B`` of the Standard Model: skipped, since its records are those of the tagged method.
"""

from __future__ import annotations

import json
from types import SimpleNamespace

import pytest
from symbolica import E, Expression

from test_gammaloop_backend import (  # noqa: F401  (glb, split, stand_in and tree are fixtures)
    StandIn,
    backend_for,
    class_records,
    glb,
    recorded,
    split,
    stand_in,
    tree,
)

pytestmark = [
    pytest.mark.requires_licence,
    pytest.mark.filterwarnings("ignore:This process .* is multi-threaded:DeprecationWarning"),
]
HIGGS = ("H", "Hdag")


def written_insertion_model(model, store):
    """The format-2 insertion model of ``store`` as the driver writes it for the back-end (one ``insertion_model``
    call; the back-end never writes one). Written here, in the tests only."""
    from hepkit_renorm.matching import feynman_gauge
    from hepkit_renorm.output import WriterOptions, insertion_model

    return insertion_model(model, store, WriterOptions(schema="v2", substitutions=feynman_gauge(model)))


# ---------------------------------------------------------------------------------------------- orders and targets
@pytest.mark.parametrize("order", [2, 3])
def test_an_order_above_one_is_refused_by_name(tree, glb, stand_in, tmp_path, order):
    """The back-end, its factory and the driver each refuse an order above one before anything runs (no work directory,
    no call of the binary, no output directory)."""
    from hepkit_renorm import driver
    from hepkit_renorm.driver import BackendCapabilityError, RunOptions, RunOptionsError

    sm, store = tree
    stand_in.serve({})
    with pytest.raises(glb.GammaLoopError, match=f"order {order}: the GammaLoop back-end serves order 1 only"):
        glb.GammaLoopBackend(sm, store, stand_in.binary, tmp_path / "work", order=order)
    options = RunOptions(output=tmp_path / "out", loop_backend="gammaloop", gammaloop=stand_in.binary, order=order)
    with pytest.raises(RunOptionsError, match=f"order {order}: the GammaLoop back-end serves order 1 only"):
        driver.LOOP_BACKENDS["gammaloop"](sm, store, order, options)
    with pytest.raises(BackendCapabilityError, match=f"order {order} needs .*-loop graphs.*reaches one-loop graphs"):
        driver._static_checks(options)
    assert not (tmp_path / "work").exists() and not (tmp_path / "out").exists() and not stand_in.argv()


def test_what_is_no_order_and_an_unknown_exclusion_are_refused(tree, glb, stand_in, tmp_path):
    sm, store = tree
    stand_in.serve({})
    for order in (0, "1"):
        with pytest.raises(ValueError, match="integer >= 1"):
            glb.GammaLoopBackend(sm, store, stand_in.binary, tmp_path / "w", order=order)
    with pytest.raises(ValueError, match="unknown exclusions"):
        glb.GammaLoopBackend(sm, store, stand_in.binary, tmp_path / "w", exclusions=("E9",))
    with pytest.raises(ValueError, match="no insertion model"):
        glb.GammaLoopBackend(sm, store, stand_in.binary, tmp_path / "w", insertion_model="model.json")


def test_a_target_above_the_order_is_refused_before_any_computation(glb, stand_in, tmp_path):
    """The remainders of a target above the order are fitted from the hatted parts of ``c[1, 1]`` in ``D = 6, 8, 10``,
    which the constant of the direct method does not have: read all the same they would give a remainder without these
    parts and no message. The package's own back-end has them and is not refused; nor is a target equal to the order."""
    from hepkit_renorm import driver
    from hepkit_renorm.driver import BackendCapabilityError, RunOptions

    def check(name, target):
        binary = stand_in.binary if name == "gammaloop" else None
        return driver._static_checks(RunOptions(output=tmp_path, loop_backend=name, gammaloop=binary, target=target))

    assert glb.FACTORY_CAPABILITIES.hatted_constant is False
    with pytest.raises(BackendCapabilityError, match="target 2 above order 1: the loop back-end 'gammaloop' returns"):
        check("gammaloop", 2)
    assert check("gammaloop", 1) and check("gammaloop", None) and check("python", 2)


def test_a_finite_part_is_read_in_four_dimensions_only(sm):
    """:class:`~hepkit_renorm.loopdata.ResolvedLoopData` over a back-end that declares ``hatted_constant = False``: the
    poles in any ``D`` and the finite part in ``D = 4`` are served, the finite part in ``D = 6`` is refused, numbers and
    polynomials alike. With ``hatted_constant = True`` the same data are served in ``D = 6`` and are not zero there."""
    from dataclasses import replace

    import numpy as np

    from hepkit_renorm.backend import BookkeepingError
    from hepkit_renorm.brst import BRST
    from hepkit_renorm.class_results import ClassComputer
    from hepkit_renorm.fingerprint import Fingerprinter
    from hepkit_renorm.laurent import Readout
    from hepkit_renorm.loopdata import ResolvedLoopData
    from hepkit_renorm.loops import OneLoopBackend
    from hepkit_renorm.matching import OrderContext
    from hepkit_renorm.store import tree_store

    class Projected(OneLoopBackend):
        capabilities = replace(OneLoopBackend.capabilities, hatted_constant=False)

    fields, brst = ("B", "gh_B"), BRST(sm)
    store, space = tree_store(sm, brst), OrderContext(sm, brst=brst).space
    for backend, refused in ((Projected(), True), (OneLoopBackend(), False)):
        data = ResolvedLoopData(ClassComputer(sm, store, 1, backend=backend), space)
        for dimension in (4, 6):
            fp = Fingerprinter(sm, dimension=dimension, seed=7)
            smp = data.computer.samples(fp, fields, 2, salt=1, physical=dimension == 4)
            # served in both; the pole of this class is purely hatted, so it is zero in D = 4
            assert np.any(data.values("pole", fields, fp, smp)) == (dimension != 4)
            for what in ("breaking", Readout.finite(), Readout.kf(1, 1)):
                if refused and dimension != 4:
                    with pytest.raises(BookkeepingError, match="in D = 6: the back-end returns the finite part"):
                        data.values(what, fields, fp, smp)
                    with pytest.raises(BookkeepingError, match="in D = 6: the back-end returns the finite part"):
                        data.parametric(what, fields, fp, space, smp)
                else:
                    assert np.any(data.values(what, fields, fp, smp))
                    assert data.parametric(what, fields, fp, space, smp).terms
    finite = {str(r): r.reads_finite() for r in (Readout.pole(1), Readout.finite(), Readout.at_eta_eps(0))}
    finite |= {str(r): r.reads_finite() for r in (Readout.at_eta_eps(-1), Readout.kf(1, 1), Readout.kf(1, 2))}
    assert [k for k, v in finite.items() if v] == ["finite()", "at_eta_eps(0)", "kf(1, 1)"]


GHOST = ("B", "gh_B")
"""The class whose finite part has hatted parts in every graph: its constant without them is another number in
``D = 6``."""


def _finite_parts(data, computer, graph, prepared, fp, smp):
    """Every way to the finite part ``c[1, 1]`` of :data:`GHOST`, each as a function without arguments: one graph
    (``evaluate``, ``local_uv``), the class sum (``ClassComputer`` and ``ClassResult``) and the resolved data."""
    from hepkit_renorm.backend import local_uv

    backend, model, zero = computer.backend, computer.model, (0,) * smp.n
    result = computer.compute(GHOST, fp, smp)
    return {
        "evaluate": lambda: backend.evaluate(prepared, fp, smp).N1,
        "local_uv": lambda: local_uv(graph, model, fp, smp, backend).coefficient(1, 1),
        "ClassResult.N1": lambda: result.N1,
        "ClassResult.compare": lambda: result.compare(zero, r=1),
        "ClassResult.by_structure": lambda: next(iter(result.by_structure().values())).N1,
        "ClassComputer.laurent": lambda: computer.laurent(GHOST, fp, smp).N1,
        "ResolvedLoopData.laurent": lambda: next(iter(data.laurent(GHOST, fp, smp).values())).N1,
        "ResolvedLoopData.structures": lambda: next(iter(data.structures(GHOST, fp, smp, False).values()))[()].N1,
        "ResolvedLoopData.values": lambda: data.values("breaking", GHOST, fp, smp),
        "ResolvedLoopData.parametric": lambda: data.parametric("breaking", GHOST, fp, data.space, smp),
    }


@pytest.fixture(scope="module")
def ghost_backend(split, tree, tmp_path_factory):  # noqa: F811
    """The back-end over the kept records of :data:`GHOST`, and the driver's registry as it was."""
    from hepkit_renorm import driver

    saved = dict(driver.LOOP_BACKENDS)
    import hepkit_renorm.gammaloop_backend as module

    folder = tmp_path_factory.mktemp("ghost")
    with pytest.MonkeyPatch.context() as patch:
        stand_in = StandIn(folder / "binary", patch)
        _, records = recorded("one_loop_ghost1.json.gz")
        yield backend_for(module, tree, stand_in, folder, [GHOST], records)
    driver.LOOP_BACKENDS.clear()
    driver.LOOP_BACKENDS.update(saved)


WAYS = (
    "evaluate",
    "local_uv",
    "ClassResult.N1",
    "ClassResult.compare",
    "ClassResult.by_structure",
    "ClassComputer.laurent",
    "ResolvedLoopData.laurent",
    "ResolvedLoopData.structures",
    "ResolvedLoopData.values",
    "ResolvedLoopData.parametric",
)


@pytest.mark.parametrize("way", WAYS)
def test_no_way_gives_a_finite_part_without_its_hatted_parts(tree, ghost_backend, way):
    """In ``D = 6`` the constant of a record is not the finite part, since its hatted parts are missing: every way to it
    refuses by name, and still gives the pole. In ``D = 4`` every way serves it."""
    from hepkit_renorm.backend import BookkeepingError
    from hepkit_renorm.brst import BRST
    from hepkit_renorm.class_results import ClassComputer
    from hepkit_renorm.fingerprint import Fingerprinter
    from hepkit_renorm.loopdata import ResolvedLoopData
    from hepkit_renorm.matching import OrderContext

    sm, store = tree
    computer = ClassComputer(sm, store, 1, backend=ghost_backend)
    data = ResolvedLoopData(computer, OrderContext(sm, brst=BRST(sm)).space)
    graph = class_records(sm, store, GHOST)[0]
    prepared = ghost_backend.prepare(graph, sm)
    for dimension in (6, 4):
        fp = Fingerprinter(sm, dimension=dimension, seed=7)
        smp = computer.samples(fp, GHOST, 2, salt=1, physical=dimension == 4)
        ways = _finite_parts(data, computer, graph, prepared, fp, smp)
        assert tuple(ways) == WAYS
        assert computer.laurent(GHOST, fp, smp).N0.any() == (dimension == 6)  # the pole of this class is purely hatted
        if dimension == 6:
            with pytest.raises(BookkeepingError, match="in D = 6: the back-end returns the finite part"):
                ways[way]()
        elif way == "ClassResult.compare":
            assert ways[way]() is False  # served: the finite part is not zero
        else:
            value = ways[way]()
            assert value.terms if way == "ResolvedLoopData.parametric" else value.any()


def test_a_coefficient_that_no_record_holds_is_not_zero(tree, ghost_backend):
    """The constant of a record is ``c[1, 1]``. A record says nothing of ``c[0, 0]``, so that reading it or comparing it
    with zero is refused in ``D = 4`` too, and does not say that it vanishes."""
    from hepkit_renorm.backend import BookkeepingError
    from hepkit_renorm.class_results import ClassComputer
    from hepkit_renorm.fingerprint import Fingerprinter

    sm, store = tree
    computer = ClassComputer(sm, store, 1, backend=ghost_backend)
    fp = Fingerprinter(sm, seed=7)
    result = computer.compute(GHOST, fp, computer.samples(fp, GHOST, 2, salt=1, physical=True))
    assert result.compare(result.N1, r=1) and result.N1.any()
    for read in (lambda: result.laurent.coefficient(0, 0), lambda: result.compare((0,) * result.samples.n, r=0, k=0)):
        with pytest.raises(BookkeepingError, match=r"c\[0, 0\] needs complete finite parts"):
            read()


def test_the_workers_and_the_cache_keep_why_a_finite_part_is_missing(tree, ghost_backend, tmp_path):
    """The values of :data:`GHOST` in ``D = 6`` from two worker processes, then from the cache: the same poles as from
    one process, and the finite part refused each time (a value read back without its reason would be a zero)."""
    import numpy as np

    from hepkit_renorm.backend import BookkeepingError
    from hepkit_renorm.class_results import ClassComputer, ResultCache
    from hepkit_renorm.fingerprint import Fingerprinter

    sm, store = tree
    fp = Fingerprinter(sm, dimension=6, seed=7)
    plain = ClassComputer(sm, store, 1, backend=ghost_backend)
    smp = plain.samples(fp, GHOST, 2, salt=1)
    want = plain.compute(GHOST, fp, smp)
    cache = ResultCache(tmp_path / "cache")
    computer = ClassComputer(sm, store, 1, backend=ghost_backend, cache=cache, processes=2)
    for cached in (0, len(want.graphs)):
        got = computer.compute(GHOST, fp, smp)
        assert got.cached == cached and want.N0.any() and np.array_equal(got.N0, want.N0)
        for graph in got.graphs:
            with pytest.raises(BookkeepingError, match=r"c\[1, 1\] in D = 6: the back-end returns the finite part"):
                graph.laurent.coefficient(1, 1)
        with pytest.raises(BookkeepingError, match=r"c\[1, 1\] in D = 6"):
            got.compare(want.N0, r=1)


def test_a_finite_part_that_nobody_asked_for_is_refused_not_zero(split, tree, glb, stand_in, tmp_path):
    """The records of a class of ghost number zero hold its poles only (``not_requested``): in ``D = 4`` too its finite
    part is refused by name, never handed out as zero."""
    from hepkit_renorm.backend import BookkeepingError
    from hepkit_renorm.brst import BRST
    from hepkit_renorm.class_results import ClassComputer
    from hepkit_renorm.fingerprint import Fingerprinter
    from hepkit_renorm.loopdata import ResolvedLoopData
    from hepkit_renorm.matching import OrderContext

    sm, store = tree
    _, records = recorded("one_loop.json.gz")
    backend = backend_for(glb, tree, stand_in, tmp_path, [HIGGS], records)
    computer = ClassComputer(sm, store, 1, backend=backend)
    data = ResolvedLoopData(computer, OrderContext(sm, brst=BRST(sm)).space)
    fp = Fingerprinter(sm, seed=7)
    smp = computer.samples(fp, HIGGS, 2, salt=1)
    assert fp.dimension == 4 and data.values("pole", HIGGS, fp, smp).any()
    for read in (lambda: data.values("breaking", HIGGS, fp, smp), lambda: computer.compute(HIGGS, fp, smp).N1):
        with pytest.raises(BookkeepingError, match="of ghost number zero: its record says 'not_requested'"):
            read()


# ---------------------------------------------------------------------------------------------- one graph
def test_what_one_graph_has_to_have_to_be_served(split, tree, glb, stand_in, tmp_path):
    """The requests and graphs that the back-end itself refuses at order one, by :meth:`supports` and by name in
    :meth:`prepare_many`, before a diagram is generated: complete finite parts, another order, a graph without its key,
    a vertex with a Laurent coupling, and inserted vertices whose orders do not add up. The graph as it is is served."""
    from dataclasses import replace

    from hepkit_renorm.backend import ONE_LOOP, LoopRequest

    sm, store = tree
    _, records = recorded("one_loop.json.gz")
    backend = backend_for(glb, tree, stand_in, tmp_path, [HIGGS], records)
    graph = class_records(sm, store, HIGGS)[0]
    first, *rest = graph.vertices
    singular = replace(graph, vertices=(replace(first, laurent={(0, -1): first.value}), *rest))
    inserted = replace(graph, vertices=(replace(first, order=1), *rest))
    for changed, request, match in (
        (graph, replace(ONE_LOOP, exact=True), "complete finite parts"),
        (graph, LoopRequest(order=2), "order 2 .this GammaLoop back-end serves order 1"),
        (replace(graph, key=None), ONE_LOOP, "no topology key"),
        (singular, ONE_LOOP, "vertex 0 .* has a Laurent coupling"),
        (inserted, ONE_LOOP, "inserted vertices of total order 1 in a 1-loop graph of order 1"),
    ):
        assert not backend.supports(changed, request)
        with pytest.raises(NotImplementedError, match=match):
            backend.prepare_many([changed], sm, request)
    assert not backend.statistics["diagrams"] and stand_in.calls() == []
    assert backend.supports(graph) and backend.prepare_many([graph], sm)[0].data


# ---------------------------------------------------------------------------------------------- the binary
def test_the_capabilities_a_binary_has_to_have(tree, glb, stand_in, tmp_path):
    """The schema of the capabilities, the direct method among the Lorentz schemes and its key form are asked for by
    name before the back-end is built."""
    sm, store = tree
    form = {"bmhv_direct": "bmhv_direct/1"}
    for n, (capabilities, match) in enumerate(
        (
            ({"schema": "gammaloop.renormalize.capabilities/1"}, "of schema 'gammaloop.renormalize.capabilities/1'"),
            ({"schema": "gammaloop.renormalize.capabilities/3"}, "of schema 'gammaloop.renormalize.capabilities/3'"),
            ({"key_form": "bmhv_direct/1"}, "an object per scheme"),
            ({"lorentz_schemes": ["conventional", "bmhv"]}, "does not offer the Lorentz scheme bmhv_direct"),
            ({"key_form": {"bmhv_direct": "bmhv_direct/2"}}, "in the key form 'bmhv_direct/2'"),
            ({"key_form": {"bmhv": "bmhv_blocks/2"}}, "in the key form None"),
            ({"record_schema": "gammaloop.renormalize.record/2"}, "records of schema 'gammaloop.renormalize.record/2'"),
        )
    ):
        stand_in.serve({}, capabilities={"key_form": form, **capabilities})
        with pytest.raises(glb.GammaLoopError, match=match):
            glb.GammaLoopBackend(sm, store, stand_in.binary, tmp_path / f"w{n}")


def test_fixed_defects_and_the_loop_momentum_rule_by_the_binary_capabilities(split, tree, glb, stand_in, tmp_path):
    """A binary's ``"fixed_defects"`` lifts its exclusions (and a malformed field is refused); a binary that declares
    nothing is judged by the two lists of the module or refused. The loop-momentum rule is sent (``--loop-momentum-rule
    on``, the default; ``off`` on request) only when the binary lists the option; its value is in the back-end's
    identity (``cache_id``) and statistics; asking for the rule where the binary does not list it is refused."""
    fixed, exclusions = glb.fixed_defects, glb.binary_exclusions
    known, unknown = "gl-6bbaec7d40cf-clean-devoptim-ufo", "gl-0123456789ab-clean-devoptim-ufo"
    repaired = "gl-394dd0e1b89c-clean-devoptim-ufo"
    assert exclusions({"gammaloop_id": known}) == ("E5",) and fixed({"gammaloop_id": known}) == frozenset()
    assert exclusions({"gammaloop_id": known, "fixed_defects": ["E5"]}) == ()
    with pytest.raises(glb.GammaLoopError, match="defects are unknown"):  # an unknown binary, nothing declared
        exclusions({"gammaloop_id": unknown})
    assert exclusions({"gammaloop_id": unknown, "fixed_defects": []}) == ("E5",)
    assert exclusions({"gammaloop_id": unknown, "fixed_defects": ["E5"]}) == ()
    assert exclusions({"gammaloop_id": repaired}) == () and fixed({"gammaloop_id": repaired}) == {"E5"}
    with pytest.raises(glb.GammaLoopError, match="fixed_defects"):
        fixed({"gammaloop_id": known, "fixed_defects": "E5"})

    sm, store = tree
    _, records = recorded("one_loop.json.gz")
    base = ["records", "wall-limit"]

    def backend(name, options, **kw):
        stand_in.serve(records, capabilities={"options": options})
        be = glb.GammaLoopBackend(sm, store, stand_in.binary, tmp_path / name, classes=[HIGGS], **kw)
        before = len(stand_in.calls())
        assert be.prepare_many(class_records(sm, store, HIGGS), sm)
        return be, stand_in.calls()[before:]

    plain, calls = backend("plain", base)
    assert plain.loop_momentum_rule is None and plain.statistics["loop_momentum_rule"] is None
    assert calls and not any("--loop-momentum-rule" in c for c in calls) and ":lmr" not in plain.cache_id
    on, calls = backend("on", [*base, "loop-momentum-rule"])
    assert on.loop_momentum_rule is True and all("--loop-momentum-rule on" in c for c in calls)
    assert on.cache_id == plain.cache_id + ":lmr1" and on.statistics["loop_momentum_rule"] is True
    off, calls = backend("off", [*base, "loop-momentum-rule"], loop_momentum_rule=False)
    assert all("--loop-momentum-rule off" in c for c in calls) and off.cache_id.endswith(":lmr0")
    with pytest.raises(glb.GammaLoopError, match="offers no --loop-momentum-rule"):
        backend("asked", base, loop_momentum_rule=True)


def test_wall_limits_per_class(split, tree, glb, stand_in, tmp_path):
    """A class gets its own ``--wall-limit`` (``wall_limits``), the others the default (none at order 1). The legs of a
    class in any order name the same class; an unknown field, a class of ghost number 2 and two keys of one class are
    refused by name, never ignored, and so is a limit for a binary without the option."""
    sm, store = tree
    _, records = recorded("one_loop.json.gz")
    classes = [HIGGS, ("G", "G", "G")]
    stand_in.serve(records)
    backend = glb.GammaLoopBackend(
        sm, store, stand_in.binary, tmp_path / "w", classes=classes, wall_limits={("Hdag", "H"): 7200}
    )
    assert backend.wall_limit is None and glb.wall_limit_of(backend, HIGGS) == 7200
    for fields in classes:
        assert backend.prepare_many(class_records(sm, store, fields), sm)
    limited = {backend._set_class[label] for label in _labels_with(stand_in.calls(), "--wall-limit 7200")}
    free = {backend._set_class[label] for label in _labels_with(stand_in.calls(), "")} - limited
    assert (limited, free) == ({HIGGS}, {("G", "G", "G")})
    for bad, match in (
        ({("Nope", "H"): 60}, "not fields of the model"),
        ({("gh_B", "gh_B"): 60}, "ghost number 2"),
        ({HIGGS: 60, tuple(reversed(HIGGS)): 70}, "two keys of the class"),
    ):
        with pytest.raises(ValueError, match=match):
            glb.GammaLoopBackend(sm, store, stand_in.binary, tmp_path / "bad", wall_limits=bad)
    stand_in.serve(records, capabilities={"options": ["records"]})
    with pytest.raises(glb.GammaLoopError, match="has no --wall-limit"):
        glb.GammaLoopBackend(sm, store, stand_in.binary, tmp_path / "none", wall_limits={HIGGS: 60})


def _labels_with(calls, option):
    """The graph sets whose ``renormalize`` command holds ``option``."""
    commands = [c for call in calls for c in call.split("; ") if c.startswith("renormalize ") and option in c]
    return {c.split()[c.split().index("-p") + 1] for c in commands}


# ---------------------------------------------------------------------------------------------- graphs
def test_an_excluded_graph_is_refused_before_the_forest(split, tree, glb, stand_in, tmp_path, monkeypatch):
    """A diagram that an exclusion names (here: every diagram with a quark line, by a rule of this test) is ``refused``
    with the reason ``Excluded<name>`` and never reaches the binary (no DOT written); the other graphs are served."""
    sm, store = tree
    _, records = recorded("one_loop.json.gz")

    def rule(written, model, diagram, loops, names=()):
        fields = {f for v in diagram.vertices for f in written.reverse_map.vertex(v.interaction).fields}
        return "E5" if "Q" in fields else ""

    monkeypatch.setattr(glb, "exclusion", rule)
    backend = backend_for(glb, tree, stand_in, tmp_path, [HIGGS], records)
    graphs = class_records(sm, store, HIGGS)
    with pytest.raises(glb.IncompleteClass, match="ExcludedE5") as info:
        backend.prepare_many(graphs, sm)
    out = [o for _, _, some in info.value.graphs for o in some]
    assert out and {(o.status, o.reason) for o in out} == {("refused", "ExcludedE5")}
    dots = {p.stem for p in (backend.workdir / "sets").glob("*/dots/*.dot")}
    assert dots and dots.isdisjoint(o.id for o in out) and len(dots) + len(out) == backend.statistics["diagrams"]
    bad = {name for _, name, _ in info.value.graphs}
    good = [g for g in graphs if (g.name or str(g.key)) not in bad]
    assert good and any(pg.data for pg in backend.prepare_many(good, sm))


def test_a_generated_graph_the_enumeration_lacks_refuses_its_class(split, tree, glb, stand_in, tmp_path):
    """The enumeration's families lack the breaking vertices that the written model has, so the generator makes diagrams
    whose graphs the enumeration does not have: the whole class is refused by name (``rejected`` / ``UnknownGraph``)
    BEFORE any forest call, never summed without them."""
    from hepkit_renorm.diagrams import store_families

    sm, store = tree
    fields = ("B", "gh_B")
    families = store_families(sm, store, 1)
    poor = tuple(f for f in families if f.name != "Delta1")
    assert len(poor) == len(families) - 1
    _, records = recorded("one_loop_ghost1.json.gz")
    backend = backend_for(glb, tree, stand_in, tmp_path, [fields], records, families=poor)
    with pytest.raises(glb.IncompleteClass, match="UnknownGraph") as info:
        backend.prepare_many(class_records(sm, store, fields), sm)
    assert {(o.status, o.reason) for _, _, some in info.value.graphs for o in some} == {("rejected", "UnknownGraph")}
    assert backend.statistics["unknown_graphs"] > 0 and stand_in.calls() == []
    assert set(backend.incomplete()) == {fields}


@pytest.mark.parametrize("shown", [True, False])
def test_a_graph_the_enumeration_calls_vanishing_must_be_shown_zero(
    split, tree, glb, stand_in, tmp_path, monkeypatch, shown
):
    """A generated graph that the package's enumeration lists as vanishing is accepted only if the engine's records give
    it zero. Here a graph is declared vanishing whose records are not zero: the class is refused by name
    (``VanishingGraphNotZero``); when its records are not ``ok`` (here its diagrams time out) its zero is not shown and
    the class is refused too (``VanishingGraphUnverified``)."""
    sm, store = tree
    _, records = recorded("one_loop.json.gz")
    graphs = class_records(sm, store, HIGGS)
    probe = backend_for(glb, tree, stand_in, tmp_path, [HIGGS], records, name="probe")
    victim = next(pg.graph for pg in probe.prepare_many(graphs, sm) if any(per for _, per in pg.data))
    backend = backend_for(glb, tree, stand_in, tmp_path, [HIGGS], records)
    original, forest = backend._enumeration_keys, backend._run_forest

    def moved(fields):
        known, zero = original(fields)
        return known - {victim.key}, zero | {victim.key}

    def timed_out(diagrams, outcomes):
        out = forest(diagrams, outcomes)
        for gid, d in diagrams.items():
            if d.key == victim.key:
                outcomes[gid] = glb.DiagramOutcome(gid, "failed", "TimedOut", "the graph's wall limit (test)")
        return out

    monkeypatch.setattr(backend, "_enumeration_keys", moved)
    if not shown:
        monkeypatch.setattr(backend, "_run_forest", timed_out)
    with pytest.raises(glb.IncompleteClass) as info:
        backend.prepare_many([g for g in graphs if g.key != victim.key], sm)
    reasons = {o.reason for _, _, some in info.value.graphs for o in some}
    assert reasons == {"VanishingGraphNotZero" if shown else "VanishingGraphUnverified"}


def test_a_graph_without_a_diagram_and_without_an_evaluator_is_refused(
    split, tree, glb, stand_in, tmp_path, monkeypatch
):
    """A graph without a generated diagram that the package cannot evaluate either is refused (``NoDiagram``), never
    zero (the graph that the package shows to be zero, or not zero, is in ``test_gammaloop_backend.py``)."""
    from hepkit_renorm.loops import OneLoopBackend

    sm, store = tree
    _, records = recorded("one_loop.json.gz")
    backend = backend_for(glb, tree, stand_in, tmp_path, [HIGGS], records)
    graph = next(pg.graph for pg in backend.prepare_many(class_records(sm, store, HIGGS), sm) if pg.data)
    backend.outcomes[HIGGS].pop(graph.key)
    monkeypatch.setattr(OneLoopBackend, "supports", lambda self, graph, request: False)
    with pytest.raises(glb.IncompleteClass, match="NoDiagram") as info:
        backend.prepare_many([graph], sm)
    ((_, _, outcomes),) = info.value.graphs
    assert [(o.status, o.reason) for o in outcomes] == [("failed", "NoDiagram")]
    assert "no evaluator" in outcomes[0].detail


# ---------------------------------------------------------------------------------------------- insertion models
def test_the_antighost_vertices_of_the_remainders_reach_the_enumeration(split):
    """The writer writes a remainder stored on ``src_X`` classes as a functional of ``src_X~ = src_X + d agh_X`` (its
    ``agh_X`` vertices; the writer's SU(2) x U(1) toy of ``test_remainders.py``). :func:`insertion_families` takes the
    families from the model handed: the class ``(X, gh_X)`` at order 2 then has the one-loop graph with the ``agh_X``
    vertex (12 graphs, 11 without)."""
    import copy

    import test_remainders as tr
    from test_bases import TOY

    from hepkit_renorm import model_from_dict
    from hepkit_renorm.brst import BRST
    from hepkit_renorm.diagrams import enumerate_graphs, graph_propagators, store_families
    from hepkit_renorm.gammaloop_backend import insertion_families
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


def test_the_form_of_an_insertion_model(sm, tmp_path):
    """:func:`~hepkit_renorm.gammaloop_backend.insertion_model_form`: a model in the internal-parameter form is
    recognised by the driver's label (``form``), by the writer's options, and in a file read back by its ``lagrangian``
    block; the back-end reads the coupling form only (:data:`INSERTION_MODEL_FORMS`, declared on its factory)."""
    import copy

    from hepkit_renorm.brst import BRST
    from hepkit_renorm.gammaloop_backend import INSERTION_MODEL_FORMS, _factory, insertion_model_form
    from hepkit_renorm.output import WrittenModel
    from hepkit_renorm.store import tree_store

    assert INSERTION_MODEL_FORMS == {"coupling"} == _factory.insertion_model_forms
    written = written_insertion_model(sm, tree_store(sm, BRST(sm)))
    assert insertion_model_form(written, written) == "coupling"
    assert insertion_model_form(SimpleNamespace(form="coefficient_parameters"), written) == "coefficient_parameters"
    other = copy.copy(written)
    other.options = SimpleNamespace(coefficient_parameters=True)
    assert insertion_model_form(other, other) == "coefficient_parameters"
    data = copy.deepcopy(written.data)
    data.setdefault("extensions", {}).setdefault("hepkit_renorm", {})["lagrangian"] = {"keys": "..."}
    read = WrittenModel.from_json(json.dumps(data), sm)
    assert insertion_model_form(None, read) == "coefficient_parameters"


# ---------------------------------------------------------------------------------------------- pure functions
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


# ---------------------------------------------------------------------------------------------- the Standard Model
SM_POINTS = [
    {"g": 1, "gp": 1, "g_s": 1, "lambda": "5/7", "m2": "3/11"},
    {"g": 2, "gp": 1, "g_s": 3, "lambda": "2/3", "m2": "1/5"},
    {"g": 1, "gp": 2, "g_s": 5, "lambda": "1/9", "m2": "7/3"},
]


TAGGED_ORDER_TWO = pytest.mark.skip(
    reason="the class B B at order 2 needs records of the tagged method, which this back-end no longer reads (order 1 "
    "of the direct method only); the numbers and the recorded file are kept"
)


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


@TAGGED_ORDER_TWO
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


@TAGGED_ORDER_TWO
def test_the_finite_counterterm_insertions_of_b_b(split, sm, tmp_path, monkeypatch):
    """Skipped now. The 16 one-loop graphs of the SM class ``B B`` at order 2,
    each with ONE finite restoring counterterm ``DeltaS^(1)`` inserted (its coupling written by the package's writer
    from the frozen order-1 store), over the binary's records (``sm_b_b_order2_insertions.json.gz``, 55 component
    diagrams): their stratum after ``in_order`` is the slice's verified insertion half ``190/81 gp^4 + 2/3 g^2 gp^2 +
    88/27 g_s^2 gp^2`` of the transverse ``(0, 1)`` coefficient at two coupling points (Yukawa couplings 0), with no
    ``m2`` term: the sign and size of the inserted finite coupling, which no toy test sees."""
    from hepkit_renorm.backend import LoopRequest
    from hepkit_renorm.class_results import ClassComputer
    from hepkit_renorm.gammaloop_backend import GammaLoopBackend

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
