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
