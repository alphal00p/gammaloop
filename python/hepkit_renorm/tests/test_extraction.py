"""The symbolic counterterm extraction of HepKIT (``FeynmanDiagram.extract_counterterm``, Rust crate
``feynkit-counterterm``) against independent references.

* The toolkit's golden cases (``loops_toolkit_golden.json``, the stand-alone ``bmhvkit.loop.uv_pole``): the
  integrands of ``test_loops.py`` (QED-like and chiral vertices on ``B``, ``E``) rebuilt as a HepKIT model in format
  version 2 and generated with split Lorentz spaces; ``N0`` in ``D = 4`` and ``6`` and, for the chiral cases, ``P N1``
  in ``D = 4`` must equal the golden values.
* The one-family model: the one-loop graphs HepKIT generates from the shipped version-2 model, graph by graph and
  per class, against the package's exact loop back-end (:mod:`extraction_support`). ``N0`` must agree everywhere and
  the projected ``N1`` of the ghost-number-1 classes too; the package also tags internal contractions of the unsplit
  metric, so ``N1`` of ghost-number-0 graphs may differ by construction (the default run checks the classes below; the
  complete run over all 253 classes is marked slow).

Colour: the generated numerators are passed unchanged; the writer realises the package's generators by the
transposed matrices and writes ``f`` with two indices exchanged (:mod:`hepkit_renorm.output`), which
:func:`extraction_support.to_package` reads back. ``test_quark_gluon_vertex_ratio`` checks the convention against the
textbook value.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
from conftest import DATA
from symbolica import Expression, S

import extraction_support as es
from hepkit_renorm import tensors as tn
import written_model_support as wms

pytestmark = pytest.mark.requires_licence

SHIPPED = Path(__file__).parents[1] / "models/generated/sm_one_family_bmhv.json"


@pytest.fixture(scope="module")
def hepkit():
    from symbolica.community import hepkit

    if not hasattr(hepkit.FeynmanDiagram, "extract_counterterm"):
        pytest.skip("the installed HepKIT has no symbolic counterterm extraction (wheel of this branch needed)")
    return hepkit


# ---------------------------------------------------------------------------------------------- toolkit cases
# Legs (B, E~, E): the rule is the vertex function in the leg order of the package graphs, (B, Ebar, E).
VEC = "Gamma(idx(1,1),idx(1,2),idx(1,3))"
CHI = "Gamma(Bar(idx(1,1)),idx(1,2),dummy(1))*ProjM(dummy(1),idx(1,3))"


def toy_model(hepkit, kind: str, photon: str):
    """The shipped model reduced to ``B``, ``E`` with one vertex ``i V`` (``V = gamma^mu`` or ``gammabar^mu P_L``,
    row the ``Ebar`` leg) and the photon propagator ``-i g / k^2`` (``massless``), ``-i g / (k^2 - m2)``
    (``massive``) or ``-i m2 g / (k^2 - m2)^2`` (``squared``, the square through ``edge_powers``)."""
    doc = json.loads(SHIPPED.read_text())
    doc["particles"] = [p for p in doc["particles"] if p["name"] in {"B", "E", "E~"}]
    doc["propagators"] = [p for p in doc["propagators"] if p["particle"] in {"B", "E"}]
    for p in doc["particles"]:
        if p["name"] == "B" and photon != "massless":
            p["mass_squared"] = "m2"  # the line mass FeynKit reads; the loader checks the denominator against it
    for p in doc["propagators"]:
        if p["particle"] == "B" and photon != "massless":
            p["denominator"] = "((P(idx(1,1)))^2+(-1)*m2)"
            if photon == "squared":
                p["numerator"] = "(-1)*1𝑖*m2*Metric(idx(1,2),idx(1,1))"
    doc["lorentz_structures"] = [{"name": "LTOY", "spins": [3, 2, 2], "structure": VEC if kind == "vec" else CHI}]
    doc["couplings"] = [{"name": "GCTOY", "expression": "1𝑖", "orders": [["GB", 1]], "value": None}]
    doc["vertex_rules"] = [
        {
            "name": "TOY",
            "particles": ["B", "E~", "E"],
            "color_structures": ["1"],
            "lorentz_structures": ["LTOY"],
            "couplings": [["GCTOY"]],
            "loop_order": 0,
            "role": "tree",
            "grassmann_order": [1, 2],
        }
    ]
    doc.pop("operators", None)
    doc["extensions"] = {}
    return hepkit.Model.from_json(json.dumps(doc))


# (name, vertex kind, photon, package legs, HepKIT process (incoming, outgoing), external index -> leg position)
CASES = [
    ("qed_self_energy", "vec", "massless", ["Ebar", "E"], (["E"], ["E"]), {0: 1, 1: 0}),
    ("chiral_self_energy", "chi", "massless", ["Ebar", "E"], (["E"], ["E"]), {0: 1, 1: 0}),
    ("qed_self_energy_massive_photon", "vec", "massive", ["Ebar", "E"], (["E"], ["E"]), {0: 1, 1: 0}),
    ("qed_self_energy_squared_massive_photon", "vec", "squared", ["Ebar", "E"], (["E"], ["E"]), {0: 1, 1: 0}),
    ("qed_vacuum_polarisation", "vec", "massless", ["B", "B"], (["B"], ["B"]), {0: 0, 1: 1}),
    ("chiral_vacuum_polarisation", "chi", "massless", ["B", "B"], (["B"], ["B"]), {0: 0, 1: 1}),
    ("qed_vertex", "vec", "massless", ["B", "Ebar", "E"], (["B", "E"], ["E"]), {0: 0, 1: 2, 2: 1}),
    ("chiral_vertex", "chi", "massless", ["B", "Ebar", "E"], (["B", "E"], ["E"]), {0: 0, 1: 2, 2: 1}),
    ("qed_box", "vec", "massless", ["B"] * 4, (["B", "B"], ["B", "B"]), {0: 0, 1: 1, 2: 2, 3: 3}),
    ("chiral_box", "chi", "massless", ["B"] * 4, (["B", "B"], ["B", "B"]), {0: 0, 1: 1, 2: 2, 3: 3}),
]


def _cyclic_order(diagram) -> tuple[int, ...]:
    """The external indices in the order of the loop, starting at external 0, in the direction of external 1's
    neighbour of smaller index."""
    ext = {e.id: e.external_index for e in diagram.edges if e.is_external}
    at_vertex = {}
    for h in diagram.half_edges:
        if h.edge.id in ext:
            at_vertex[h.vertex] = ext[h.edge.id]
    adjacency: dict[int, list[int]] = {}
    for e in diagram.internal_edges:
        vs = [h.vertex for h in diagram.half_edges if h.edge.id == e.id]
        adjacency.setdefault(vs[0], []).append(vs[1])
        adjacency.setdefault(vs[1], []).append(vs[0])
    start = next(v for v, x in at_vertex.items() if x == 0)
    order, previous, current = [0], None, start
    nxt = min(adjacency[start], key=lambda v: at_vertex[v])
    while nxt != start:
        order.append(at_vertex[nxt])
        previous, current = current, nxt
        nxt = next(v for v in adjacency[current] if v != previous)
    return tuple(order)


@pytest.mark.parametrize("case", CASES, ids=[c[0] for c in CASES])
def test_toolkit_golden_cases(sm, hepkit, case):
    from hepkit_renorm.fingerprint import Fingerprinter

    name, kind, photon, fields, (inc, out), index = case
    golden = json.loads((DATA / "loops_toolkit_golden.json").read_text())["cases"][name]
    model = toy_model(hepkit, kind, photon)
    diagrams = model.process(inc, out).generate_diagrams(
        loops=1,
        total_loop_order=1,
        lorentz_spaces="split",
        grassmann_signs="wick",
        grassmann_leg_order=sorted(index, key=index.get),
        self_energy=None,
        tadpoles=None,
        zero_snails=None,
        progress=None,
    )
    if name.endswith("box"):
        # The golden value is one box: the external legs in the cyclic order 1, 2, 3, 4 around the loop, one
        # orientation of the fermion loop.
        diagrams = [d for d in diagrams if _cyclic_order(d) == (0, 1, 2, 3)][:1]
    assert len(diagrams) >= 1
    couplings = {"m2": sm.param("m2"), "GCTOY": tn.I}
    for D in (4, 6):
        fp = Fingerprinter(sm, dimension=D, seed=7)
        smp = fp.samples(fields, 4)
        labels = wms.leg_labels(sm, fp.legs(fields))
        n0 = np.zeros(4, dtype=np.int64)
        pn1 = np.zeros(4, dtype=np.int64)
        for d in diagrams:
            powers = {e.id: 2 for e in d.internal_edges if e.particle_name == "B"} if photon == "squared" else None
            lau = d.extract_counterterm(edge_powers=powers)
            assert lau.poles_independent_of(Expression.parse("feynkit_counterterm::mUV"))
            legs = es.DiagramLegs.of(d, index)
            n0 = (
                n0 + fp.evaluate(wms.numeric(es.to_package(lau.n0().to_expression(), labels, legs, couplings)), smp)
            ) % fp.field.p
            if D == 4:
                pn1 = (
                    pn1
                    + fp.evaluate(
                        wms.numeric(es.to_package(lau.n1(projected=True).to_expression(), labels, legs, couplings)), smp
                    )
                ) % fp.field.p
        want0 = fp.evaluate(Expression.parse(golden["N0"]), smp) % fp.field.p
        assert np.array_equal(n0, want0), (name, D)
        if D == 4 and golden["PN1"] is not None:
            assert np.array_equal(pn1, fp.evaluate(Expression.parse(golden["PN1"]), smp) % fp.field.p), name


# ---------------------------------------------------------------------------------------------- one-family model
@pytest.fixture(scope="module")
def one_family(sm):
    from hepkit_renorm.brst import BRST
    from hepkit_renorm.diagrams import graph_propagators, store_families
    from hepkit_renorm.output import WrittenModel
    from hepkit_renorm.store import tree_store

    if not SHIPPED.exists():
        pytest.skip("the shipped model is outside this checkout")
    store = tree_store(sm, BRST(sm))
    return WrittenModel.from_json(SHIPPED.read_text(), sm), store_families(sm, store, 1), graph_propagators(sm, store)


SAMPLE = [
    (("G", "G"), 0),
    (("Q", "Qbar"), 0),
    (("H", "Hdag"), 0),
    (("G", "Q", "Qbar"), 0),
    (("G", "G", "G"), 0),
    (("G", "gh_G"), 1),
    (("W", "gh_W"), 1),
    (("gh_G", "Q", "Qbar"), 1),
]


@pytest.mark.parametrize("fields, ghost", SAMPLE, ids=[f"g{g}_" + "_".join(f) for f, g in SAMPLE])
def test_one_family_classes(sm, hepkit, one_family, fields, ghost):
    written, families, propagators = one_family
    res = es.class_comparison(
        sm, written, families, propagators, fields, ghost, tuples_per_class=1
    )
    assert res.graphs > 0 and not res.errors
    assert not res.n0_failures and not res.class_n0_failures
    assert res.rk_compared > 0 and not res.rk_failures and not res.class_rk_failures  # every c[r, k] (tag_alpha_py F5)
    if ghost == 1:
        assert not res.n1_failures and not res.class_n1_failures


@pytest.mark.slow
def test_one_family_all_classes(sm, hepkit, one_family):
    """Every class of ghost number 0 and 1, one component tuple each (about an hour on one core)."""
    from hepkit_renorm.classes import leg_classes

    written, families, propagators = one_family
    failures = []
    for ghost in (0, 1):
        for cls in leg_classes(sm, ghost):
            res = es.class_comparison(
                sm,
                written,
                families,
                propagators,
                tuple(cls.fields),
                ghost,
                tuples_per_class=1,
            )
            bad_rk = res.rk_failures or res.class_rk_failures  # every c[r, k] (tag_alpha_py F5)
            if res.errors or res.n0_failures or (ghost == 1 and res.n1_failures) or bad_rk:
                failures.append((cls.fields, ghost, res.errors, res.n0_failures, res.n1_failures, res.rk_failures[:3]))
    assert not failures


def _vertex_graph_ratio(hepkit, sm, written, text: str):
    model = hepkit.Model.from_json(text)
    if getattr(model, "schema_version", 1) != 2:
        pytest.skip("the installed HepKIT does not read format version 2")
    diagrams = model.process(["D", "D~"], ["G"]).generate_diagrams(
        loops=1,
        total_loop_order=1,
        role_counts={"breaking": (0, 0)},
        lorentz_spaces="split",
        grassmann_signs="wick",
        self_energy=None,
        tadpoles=None,
        zero_snails=None,
        progress=None,
    )
    n0 = {}
    for d in diagrams:
        internal = [e.particle_name for e in d.edges if not e.is_external]
        if not set(internal) <= {"D", "D~", "G"}:
            continue
        kind = "non-abelian" if internal.count("G") == 2 else "abelian"
        assert kind not in n0
        n0[kind] = d.extract_counterterm().n0().to_expression()
    assert set(n0) == {"non-abelian", "abelian"}
    ratio = n0["non-abelian"] / n0["abelian"]
    params = wms.file_parameters(sm, written.data, written.reverse_map)
    for c in written.data["couplings"]:
        ratio = ratio.replace(S(f"UFO::{c['name']}"), wms.ufo_scalar(c["expression"], params))
    return ratio.expand()


def test_quark_gluon_vertex_ratio(sm, hepkit):
    """The colour convention of the writer (stage C review, finding A): through the generator, Idenso and the
    extraction, the non-abelian over the abelian one-loop graph of the ``D Dbar G`` vertex of the written tree model
    is the textbook ``(3/2) C_A / (C_F - C_A/2) = -27`` (Feynman gauge, ``N = 3``); the standard QCD UFO model gives
    the same through this route. Negative control: the same file with ``f`` written unexchanged (the earlier
    writer) gives ``+27``."""
    import re

    from hepkit_renorm.brst import BRST
    from hepkit_renorm.orders import feynman_gauge
    from hepkit_renorm.output import WriterOptions, tree_model

    tree = tree_model(sm, WriterOptions(schema="v2", substitutions=feynman_gauge(sm)), brst=BRST(sm))
    text = tree.json_string(None)
    assert _vertex_graph_ratio(hepkit, sm, tree, text) == Expression.num(-27)
    unexchanged = re.sub(r"f\(([^,()]+),([^,()]+),([^,()]+)\)", r"f(\1,\3,\2)", text)
    assert unexchanged != text
    assert _vertex_graph_ratio(hepkit, sm, tree, unexchanged) == Expression.num(27)


def test_requests_beyond_one_loop_are_refused(hepkit):
    from symbolica import S

    diagram = hepkit.Model.phi4().process(["phi", "phi"], ["phi", "phi"]).generate_diagrams(loops=1).diagrams[0]
    with pytest.raises(hepkit.CountertermError, match="not implemented"):
        diagram.extract_counterterm(
            loop_order=2, dimension=S("d"), hat_dimension=S("dh"), epsilon=S("eps"), tag=S("eta")
        )


def test_invalid_inputs_raise_counterterm_errors(hepkit):
    """Inputs that used to raise a ``PanicException`` (not an ``Exception``), run without bound or fail with a
    misleading message raise ``CountertermError`` with the reason."""
    from symbolica import E, S

    model = hepkit.Model.from_json(SHIPPED.read_text())
    diagrams = model.process(["B"], ["B"]).generate_diagrams(
        loops=1, total_loop_order=1, role_counts={"breaking": (0, 0)}, lorentz_spaces="split",
        grassmann_signs="wick", self_energy=None, tadpoles=None, zero_snails=None, progress=None)
    diagram = next(d for d in diagrams if {e.particle_name for e in d.internal_edges} <= {"E", "E~"})
    # Two upper colour indices i: Spenso cannot build the network.
    bad = E("spenso::t(spenso::coad(8,rv::a),spenso::cof(3,rv::i),spenso::dind(spenso::cof(3,rv::j)))"
            "*spenso::t(spenso::coad(8,rv::b),spenso::cof(3,rv::i),spenso::dind(spenso::cof(3,rv::k)))")
    with pytest.raises(hepkit.CountertermError, match="not self-dual"):
        diagram.extract_counterterm(numerator=bad * diagram.numerator_expression().to_expression())
    # Dimension symbols that are not the model's own: named in full.
    with pytest.raises(hepkit.CountertermError, match="rv::d"):
        diagram.extract_counterterm(dimension=S("rv::d"), hat_dimension=S("rv::dh"))
    # A lower split limit than the chiral loop needs.
    with pytest.raises(hepkit.CountertermError, match="limit 0"):
        diagram.extract_counterterm(max_split_gammas=0)
