"""Reading checks of :class:`~hepkit_renorm.recorded_backend.RecordedLaurentBackend` (no graph is evaluated here; the
served values are tested on the two-loop toy in ``toy_two_loop/test_toy_recorded.py``).

The documents are variants of the toy's record file ``toy_two_loop/records_order2.json``."""

from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest

from hepkit_renorm.backend import BookkeepingError
from hepkit_renorm.laurent import NonLocalReadout
from hepkit_renorm.recorded_backend import (
    FORMAT,
    MalformedRecords,
    NotRecorded,
    RecordedLaurentBackend,
    UnrecordedGraph,
    UnrecordedSetting,
)

RECORDS = Path(__file__).resolve().parent / "toy_two_loop" / "records_order2.json"


@pytest.fixture(scope="module")
def document():
    return json.loads(RECORDS.read_text())


def _variant(document, mutate):
    doc = copy.deepcopy(document)
    mutate(doc)
    return doc


def test_the_errors_are_bookkeeping_errors():
    assert issubclass(NotRecorded, BookkeepingError) and issubclass(MalformedRecords, ValueError)
    assert issubclass(UnrecordedGraph, NotRecorded) and issubclass(UnrecordedSetting, NotRecorded)


def test_a_path_and_a_mapping_give_the_same_back_end(document):
    a, b = RecordedLaurentBackend(RECORDS), RecordedLaurentBackend(document)
    assert a.cache_id == b.cache_id and a.capabilities == b.capabilities
    assert sorted(a.graph_names) == sorted(g["name"] for g in document["graphs"])


def test_capabilities_follow_the_request_block(document):
    def a_three(doc):
        doc["request"].update(orders=[2, 3], bookkeeping="A")

    be = RecordedLaurentBackend(_variant(document, a_three))
    assert be.capabilities.max_order == 3 and be.capabilities.bookkeepings == frozenset({"A"})
    assert be.capabilities.exact_finite is False
    assert be.cache_id != RecordedLaurentBackend(document).cache_id


def test_another_format_or_structure_is_refused(document):
    with pytest.raises(ValueError, match="format"):
        RecordedLaurentBackend(_variant(document, lambda d: d.update(format="something else")))
    assert document["format"] == FORMAT

    def three_fields(doc):
        doc["structures"]["gbar"]["fields"] = ["gh_X", "E", "E"]

    with pytest.raises(ValueError, match="only metric"):
        RecordedLaurentBackend(_variant(document, three_fields))

    def no_order(doc):
        doc["request"]["orders"] = []

    with pytest.raises(ValueError, match="no order"):
        RecordedLaurentBackend(_variant(document, no_order))


def test_a_graph_with_more_loops_than_the_recorded_orders_is_refused(document):
    def three_loops(doc):
        doc["graphs"][0]["loops"] = 3

    with pytest.raises(ValueError, match="loops"):
        RecordedLaurentBackend(_variant(document, three_loops))


def test_check_c1_admits_zeta3_at_order_three_only(document):
    """C1 on the records: ``zeta3`` at a pole key is admitted when every recorded order admits it (order 3), a
    logarithm never; at order 2 neither."""

    def with_monomial(name, orders):
        def mutate(doc):
            doc["request"]["orders"] = orders
            doc["graphs"][0]["transcendental"] = {name: {"1,1": {"gbar": {"re": "1", "im": "0"}}}}

        return mutate

    RecordedLaurentBackend(_variant(document, with_monomial("zeta3", [3])))
    with pytest.raises(NonLocalReadout, match="zeta3"):
        RecordedLaurentBackend(_variant(document, with_monomial("zeta3", [2])))
    with pytest.raises(NonLocalReadout, match="'L'"):
        RecordedLaurentBackend(_variant(document, with_monomial("L", [3])))


def test_a_class_that_is_not_the_fields_of_the_legs_is_refused(document):
    """A graph's ``class`` must be the fields of its legs: the two leg orders' labels exchanged are refused."""

    def exchanged(doc):
        a, b = (g for g in doc["graphs"] if g["label"] == "(a)")
        a["class"], b["class"] = b["class"], a["class"]

    with pytest.raises(MalformedRecords, match="is not the fields of its legs"):
        RecordedLaurentBackend(_variant(document, exchanged))


@pytest.mark.parametrize(
    "mutate, what",
    [
        (lambda d: d.pop("provenance"), "no provenance block"),
        (lambda d: d.pop("conventions"), "no conventions block"),
        (lambda d: d["conventions"].update(units=" "), "no conventions block"),
        (lambda d: d["provenance"].update(command=""), "no command"),
        (lambda d: d["provenance"].update(package_commit=""), "no package commit"),
        (lambda d: d["provenance"].update(package_commit="unknown"), "no package commit"),
        (
            lambda d: [d["provenance"].pop(k) for k in list(d["provenance"]) if k.endswith("_sha256")],
            "SHA-256",
        ),
        (lambda d: d["provenance"].update(generator_sha256="abc"), "SHA-256"),
    ],
)
def test_records_without_their_metadata_are_refused(document, mutate, what):
    """Records without the conventions (units) or the provenance (command, package commit, a source by its SHA-256)
    are refused when read."""
    with pytest.raises(MalformedRecords, match=what):
        RecordedLaurentBackend(_variant(document, mutate))
