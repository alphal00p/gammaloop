"""The writer and a BRST source whose field has no vertex (finding W1 of the GammaLoop adapter package): the
two-loop toy's ``S0`` holds the source term ``src_X d gh_X`` while ``X`` couples to nothing, so ``src_X`` is written
(it has a vertex) and names its field in ``source_of``; that field must be laid out although it has no vertex of its
own (:func:`hepkit_renorm.output._layout`). Before, ``write_model`` and ``insertion_model`` stopped with ``KeyError:
'X'`` and the toy could be written only without its source term."""

from __future__ import annotations

import pytest

from hepkit_renorm.matching import feynman_gauge
from hepkit_renorm.output import WriterOptions, WrittenModel, insertion_model, write_model

pytestmark = pytest.mark.filterwarnings("ignore:This process .* is multi-threaded:DeprecationWarning")


@pytest.fixture(scope="module")
def toy():
    from toy_two_loop import model as tm

    order1 = tm.derive_order1()
    store = tm.order1_store(order1)
    store.target = 2
    return order1.model, tm.tree_store(order1.model, order1.brst), store


@pytest.mark.parametrize("schema", ["v1", "v2"])
def test_a_source_whose_field_has_no_vertex_is_written_and_read_back(toy, schema):
    """The toy's tree model and its insertion model of order 2 (``hatDelta1``) are written with ``src_X`` in place:
    ``X`` is a particle with its propagator and no vertex, ``src_X`` names it as ``source_of``; the document read back
    (:meth:`~hepkit_renorm.output.WrittenModel.from_json`) equals the written one, data and reverse map, and HepKIT
    loads every vertex rule."""
    model, tree, store = toy
    assert any("src_X" in c for e in tree for c in e.coefficient(0).leg_classes())
    options = WriterOptions(schema=schema, substitutions=feynman_gauge(model))
    for written in (write_model(model, tree, options), insertion_model(model, store, options)):
        names = {p["name"]: p for p in written.data["particles"]}
        assert "X" in names and names["src_X"]["source_of"] == "X" and names["src_X"]["propagating"] is False
        assert not any("X" in v["particles"] for v in written.data["vertex_rules"])
        assert any("src_X" in v["particles"] for v in written.data["vertex_rules"])
        back = WrittenModel.from_json(written.json_string(), model)
        assert back.data == written.data and back.reverse_map == written.reverse_map
        assert len(written.load().vertex_rules) == len(written.data["vertex_rules"])
    ops = {v.get("operator") for v in insertion_model(model, store, options).data["vertex_rules"]}
    assert "hatDelta1" in ops


def test_a_non_abelian_remainder_store_is_written_in_the_parameter_form_and_read_back():
    """Verification N3: the renormalised model of a target-2 store of a NON-ABELIAN model in the internal-parameter
    form (the driver's default at target 2) stopped with ``WriterError`` on the auxiliary entry ``deltaS1_eta`` when it
    had a part on a gauge-source class: the stored entry has no antighost class, while the basis elements carry their
    ``src_A~`` image (the writer now decomposes an auxiliary B* entry continued in ``src_A~``, as it writes the
    remainders). Chiral SU(2) (``tests/data/chiral_su2.toml``, provenance there) with a synthetic order-1 store:
    ``deltaS1_eta`` at ``(1, -1)`` = ``g_s^2 Q`` with ``Q = gh_G_src_G_b1`` stored as the order loop stores it (antighost
    class dropped). Written in both forms; read back BY VALUE: the coordinates the document holds, times the basis
    definitions it holds, equal the stored coefficient continued in ``src_A~`` (certified zero test at a point of
    ``g_s``)."""
    from conftest import DATA
    from symbolica import Expression

    from hepkit_renorm import load_model
    from hepkit_renorm.bases import shift_gauge_sources
    from hepkit_renorm.brst import BRST
    from hepkit_renorm.fingerprint import is_zero
    from hepkit_renorm.functional import LocalFunctional
    from hepkit_renorm.matching import OrderContext
    from hepkit_renorm.orders import _stored, counterterm_model, loop_factor
    from hepkit_renorm.store import Role, StoreEntry, tree_store

    model = load_model(DATA / "chiral_su2.toml")
    brst = BRST(model)
    ctx = OrderContext(model, 1, brst=brst)
    (q,) = [e for e in ctx.all_order(0).elements if e.name == "gh_G_src_G_b1"]
    assert any("agh_G" in c for c in LocalFunctional.integrate(q.functional).leg_classes())
    g2 = model.param("g_s") ** 2
    value = _stored(model, LocalFunctional.integrate(q.functional.scale(g2)))
    assert not any("agh_G" in c for c in value.leg_classes())
    z = LocalFunctional(model.fields)

    def lf(f):
        return LocalFunctional.integrate(f.scale(loop_factor(1)))

    st = tree_store(model, brst)
    st.target = 2
    st.add(StoreEntry("deltaS1", 1, Role.CT_SINGULAR, {(0, -1): z}, "synthetic"))
    st.add(StoreEntry("deltaS1_eta", 1, Role.CT_SINGULAR, {(1, -1): lf(value)}, "synthetic", "B", False))
    st.add(
        StoreEntry("E1", 1, Role.CT_FINITE, {(0, 0): lf(LocalFunctional.integrate(value.scale(-1)))}, "synthetic", "B")
    )
    st.add(StoreEntry("hatDelta1", 1, Role.BREAKING, {(0, 0): z}, "synthetic", "B"))
    st.add(StoreEntry("Lambda1", 1, Role.BREAKING, {(0, -1): z}, "synthetic", "B", False))
    for cp in (True, False):
        w = counterterm_model(
            model, st, WriterOptions(schema="v2", substitutions=feynman_gauge(model), coefficient_parameters=cp)
        )
        back = WrittenModel.from_json(w.json_string(), model)
        assert back.data == w.data and len(w.load().vertex_rules) == len(w.data["vertex_rules"])
    w = counterterm_model(
        model, st, WriterOptions(schema="v2", substitutions=feynman_gauge(model), coefficient_parameters=True)
    )
    ext = WrittenModel.from_json(w.json_string(), model).data["extensions"]["hepkit_renorm"]
    coords = ext["auxiliary"]["deltaS1_eta"]["coefficients"]
    assert set(coords) == {"gh_G_src_G_b1"} and set(coords["gh_G_src_G_b1"]) == {"t1em1"}
    point = 7
    total = z
    for alpha, per in coords.items():
        c = Expression.parse(per["t1em1"].replace("g_s", f"({point})"))
        definition = LocalFunctional(model.fields, Expression.parse(ext["basis"][alpha]["definition"]), _canonical=True)
        total = LocalFunctional.integrate(total + definition.scale(c))
    expected = shift_gauge_sources(model, value)
    expected = LocalFunctional(model.fields, expected.expr.replace(model.param("g_s"), Expression.num(point)))
    assert is_zero(model, LocalFunctional.integrate(total - expected))
    wrong = LocalFunctional(model.fields, value.expr.replace(model.param("g_s"), Expression.num(point)))
    assert not is_zero(model, LocalFunctional.integrate(total - wrong))  # without the continuation: not equal
