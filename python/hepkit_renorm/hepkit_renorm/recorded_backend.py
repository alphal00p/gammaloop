"""A loop back-end that serves recorded per-graph Laurent data and integrates nothing.

:class:`RecordedLaurentBackend` implements the :class:`~hepkit_renorm.backend.LoopBackend` protocol for a fixed set
of graphs whose local ultraviolet data were computed elsewhere (exact references) and written to a record file. It
looks a graph up, checks that the graph, the model, the parameter point and the request are exactly the recorded
ones, and returns the recorded keys ``c[r, k]`` on the samples. A graph, model, parameter value or request it has no
record for is refused (:class:`UnrecordedGraph`, :class:`UnrecordedSetting`); it never computes a value. It exists so
that the order loop and the comparisons of other back-ends can run on a reference whose integrals are known exactly
(the two-loop toy of report 02_method sec:m-beyond: ``tests/toy_two_loop/records_order2.json``), without a
multi-loop integrator in Python.

Records (version 1)
-------------------
A JSON document (or the same as a mapping)::

    {"format": "hepkit_renorm recorded Laurent data, version 1",
     "model": <Model.name>, "parameters": {<parameter>: "<rational>", ...},
     "request": {"orders": [l, ...], "bookkeeping": "A" | "B", "exact": false, "records": false, "form": ...},
     "structures": {<name>: {"metric": "g" | "gbar" | "ghat", "fields": [X, Y], "derivatives": 0 | 1}, ...},
     "graphs": [{"name": ..., "class": [...], "loops": L, "symmetry_factor": ..., "wick_sign": ...,
                 "superficial_degree": ..., "legs": [...], "vertices": [...], "propagators": [...],
                 "keys": {"r,k": {<structure>: {"re": "<rational>", "im": "<rational>"}, ...}, ...},
                 "transcendental": {<monomial>: {"r,k": {...}}, ...}}, ...],
     "conventions": {"units": "<text>", ...},
     "provenance": {"command": "<text>", "package_commit": "<commit>", "<source>_sha256": "<sha256>", ...}}

``keys`` are the data of one graph in the units of its own loop number (:mod:`hepkit_renorm.laurent`):
``K_f T G = (i/(16 pi^2))^L sum c[r, k] eta^r / eps^k`` (for a forest-form record, ``G`` includes its forest:
``K_f T Rbar_eta G``), with ``c[r, k] = sum_s (re_s + i im_s) V_s``, ``V_s`` the vertex function
(:meth:`~hepkit_renorm.fingerprint.Fingerprinter.functional`) of the structure ``s``: the local functional
``metric(mu, nu) X d_mu d_nu Y`` (``derivatives`` = the position of the field that carries the two derivatives). A
structure of this form is all a scalar two-point record needs; other forms are refused when the records are read.
``transcendental`` holds the parts of named monomials (:attr:`Laurent.transcendental <hepkit_renorm.laurent.Laurent>`)
in the same form.

Checks on the records (when they are read)
------------------------------------------
* **Support of the keys.** The listed keys are the whole support: every listed key has a non-zero coefficient, and
  a record without exact finite parts (``exact: false``) lists only pole keys ``k >= 1`` (``r >= 0``). The served
  :class:`~hepkit_renorm.laurent.Laurent` has exactly the listed keys.
* **C1 per graph** (``GENERAL_BOOKKEEPING`` 2.9; :func:`~hepkit_renorm.class_results.check_local` repeats it on the
  served values): for a bookkeeping-B record without exact finite parts, a pole key ``k >= 1`` may carry only the
  monomials of :meth:`Constants.allowed <hepkit_renorm.laurent.Constants.allowed>` at every recorded order; a record
  that does not is refused (:class:`~hepkit_renorm.laurent.NonLocalReadout`, naming the graph).
* One record per graph; known structures; ``1 <= loops <=`` the highest recorded order; a graph's ``class`` is the
  list of the fields of its ``legs`` (checked again when the graph is served).
* **Metadata.** ``conventions`` names the units (``units``, a non-empty text); ``provenance`` names the command that
  made the records, the commit of the package it ran on (``package_commit``, at least seven hexadecimal digits) and
  at least one source by its SHA-256 (a key ``<source>_sha256``, 64 hexadecimal digits). Records without them are
  refused: a served number must say where it comes from.
* Every refusal of this reading is :class:`MalformedRecords` (a ``ValueError``), apart from C1.

What is served (and refused)
----------------------------
* :attr:`capabilities`: ``max_order`` the highest recorded order, ``bookkeepings`` the recorded one,
  ``exact_finite`` the recorded flag, ``hatted_constant`` True: the listed keys are the whole support of a record, its
  structures with the hatted metric ``ghat`` among them. :attr:`cache_id` names the records by their SHA-256, so the
  per-graph cache of :class:`~hepkit_renorm.class_results.ResultCache` never mixes two record sets.
* :meth:`prepare` refuses (:class:`UnrecordedSetting`) a model of another name, a request whose order is not
  recorded, another bookkeeping, a request for exact finite parts or per-element records the records do not have;
  and (:class:`UnrecordedGraph`) a graph without a record: none of the same name, or one whose legs, vertices
  (origin, order, dimension, legs, ends, outgoing momenta, value, Laurent coupling), propagators (fields, labels,
  numerator, denominators), symmetry factor, loop number, Wick sign or superficial degree differ from the record.
  Expressions (vertex values and couplings, numerators, masses, labels) are compared as values: the recorded
  canonical form, parsed, minus the graph's expression expands to zero. A dummy label inside a vertex value would
  therefore make an equal value look different and refuse the graph (the safe side); the recorded graphs have none.
* :meth:`evaluate` refuses (:class:`UnrecordedSetting`) a fingerprinter of another model or whose value of a recorded
  parameter differs from the record, and samples of another class or leg order; a record whose ``class`` no longer
  matches its legs (changed after reading) is refused there and in :meth:`prepare` (:class:`MalformedRecords`).
* :meth:`supports` is ``True`` exactly when :meth:`prepare` would serve the graph under the request (the checks that
  need the model, the Wick sign and the degree, are left to :meth:`prepare`).

The form (``"forest"`` or ``"vertex"`` of :func:`~hepkit_renorm.diagrams.store_families`) is not visible to a
back-end: a record of the forest form holds forest values; the vertex form is a graph-count cross-check only.
"""

from __future__ import annotations

import hashlib
import json
import os
from collections.abc import Mapping
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

import numpy as np
from symbolica import Expression

from . import tensors as tn
from .backend import ONE_LOOP, BookkeepingError, Capabilities, LoopBackend, LoopRequest, PreparedGraph
from .fingerprint import Fingerprinter, Samples
from .functional import Density, LocalFunctional, Occurrence
from .graphs import ExternalEnd, GraphRecord
from .laurent import Constants, Laurent, NonLocalReadout
from .spec import Model

__all__ = [
    "FORMAT",
    "MalformedRecords",
    "NotRecorded",
    "RecordedLaurentBackend",
    "UnrecordedGraph",
    "UnrecordedSetting",
]

FORMAT = "hepkit_renorm recorded Laurent data, version 1"
"""The format string of the records this module reads."""

_METRICS = ("g", "gbar", "ghat")


class MalformedRecords(ValueError):
    """Records that cannot be served as they are written (module docstring, "Checks on the records")."""


class NotRecorded(BookkeepingError):
    """A request that a :class:`RecordedLaurentBackend` has no record for."""


class UnrecordedGraph(NotRecorded):
    """A graph without a record (none of its name, or one that differs from it; the message says what differs)."""


class UnrecordedSetting(NotRecorded):
    """A model, parameter value, request or class of samples other than the recorded ones."""


def _fraction(text: str) -> Fraction:
    return Fraction(str(text))


def _parse_key(text: str) -> tuple[int, int]:
    r, k = (int(x) for x in text.split(","))
    return r, k


def _same(recorded: str, actual: Expression) -> bool:
    """The recorded canonical form, parsed, equals ``actual`` as a value."""
    return (Expression.parse(recorded) - actual).expand() == Expression.num(0)


_HEX = frozenset("0123456789abcdef")


def _hexadecimal(text: object, length: int) -> bool:
    return isinstance(text, str) and len(text) >= length and set(text[:length]) <= _HEX


def _check_metadata(records: Mapping) -> None:
    """The conventions and provenance blocks (module docstring, "Metadata")."""
    conventions = records.get("conventions")
    if not isinstance(conventions, Mapping) or not str(conventions.get("units", "")).strip():
        raise MalformedRecords("the records have no conventions block with their units ('conventions': {'units': ...})")
    prov = records.get("provenance")
    if not isinstance(prov, Mapping):
        raise MalformedRecords("the records have no provenance block")
    if not str(prov.get("command", "")).strip():
        raise MalformedRecords("the provenance names no command that made the records")
    if not _hexadecimal(prov.get("package_commit"), 7):
        raise MalformedRecords(f"the provenance names no package commit: {prov.get('package_commit')!r}")
    hashes = {k: v for k, v in prov.items() if k.endswith("_sha256")}
    if not hashes or not all(_hexadecimal(v, 64) and len(v) == 64 for v in hashes.values()):
        raise MalformedRecords(f"the provenance names no source by its SHA-256 (64 hexadecimal digits): {hashes}")


def _check_class(doc: Mapping) -> None:
    """A graph's ``class`` is the list of the fields of its legs."""
    fields = [leg["field"] for leg in doc["legs"]]
    if list(doc["class"]) != fields:
        raise MalformedRecords(
            f"graph {doc.get('name')!r}: its class {list(doc['class'])} is not the fields of its legs {fields}"
        )


@dataclass(frozen=True)
class _Record:
    """One graph of the records, with its keys as complex rationals per structure."""

    index: int
    doc: Mapping
    loops: int
    keys: Mapping[tuple[int, int], Mapping[str, tuple[Fraction, Fraction]]]
    transcendental: Mapping[str, Mapping[tuple[int, int], Mapping[str, tuple[Fraction, Fraction]]]]

    @property
    def name(self) -> str:
        return self.doc["name"]

    @property
    def fields(self) -> tuple[str, ...]:
        return tuple(self.doc["class"])


def _coefficients(name: str, per_key: Mapping, structures: Mapping, exact: bool) -> dict:
    out: dict[tuple[int, int], dict[str, tuple[Fraction, Fraction]]] = {}
    for text, per in per_key.items():
        r, k = _parse_key(text)
        if r < 0:
            raise MalformedRecords(f"graph {name!r}: key {text} has a negative power of eta")
        if not exact and k < 1:
            raise MalformedRecords(
                f"graph {name!r}: key {text} is a finite key, but the records have no exact finite parts "
                "(exact: false): the support of the keys must be pole keys k >= 1"
            )
        entry = {}
        for s, value in per.items():
            if s not in structures:
                raise MalformedRecords(f"graph {name!r}: key {text}: unknown structure {s!r}")
            re, im = _fraction(value.get("re", "0")), _fraction(value.get("im", "0"))
            if re or im:
                entry[s] = (re, im)
        if not entry:
            raise MalformedRecords(
                f"graph {name!r}: key {text} is listed with a zero coefficient (the support lists only non-zero keys)"
            )
        out[(r, k)] = entry
    return out


class RecordedLaurentBackend(LoopBackend):
    """Serves the recorded keys of a fixed set of graphs (module docstring); computes nothing.

    ``records``: the record document (a mapping) or the path of its JSON file."""

    def __init__(self, records: Mapping | str | os.PathLike) -> None:
        if not isinstance(records, Mapping):
            records = json.loads(Path(records).read_text())
        if records.get("format") != FORMAT:
            raise MalformedRecords(f"not a record file of this format: {records.get('format')!r} (expected {FORMAT!r})")
        _check_metadata(records)
        self.records = records
        self.digest = hashlib.sha256(json.dumps(records, sort_keys=True).encode()).hexdigest()
        req = records["request"]
        self.orders = tuple(sorted(int(x) for x in req["orders"]))
        self.bookkeeping = req["bookkeeping"]
        self.exact = bool(req.get("exact", False))
        self.per_element_records = bool(req.get("records", False))
        self.form = req.get("form", "")
        if not self.orders or self.bookkeeping not in ("A", "B"):
            raise MalformedRecords("the records name no order or no bookkeeping 'A' / 'B'")
        self.model_name = records["model"]
        self.parameters = {name: _fraction(v) for name, v in records.get("parameters", {}).items()}
        self.structures = dict(records["structures"])
        for s, spec in self.structures.items():
            if (
                spec.get("metric") not in _METRICS
                or len(spec.get("fields", ())) != 2
                or spec.get("derivatives") not in (0, 1)
            ):
                raise MalformedRecords(f"structure {s!r}: only metric(mu, nu) X d_mu d_nu Y forms are read: {spec}")
        self.capabilities = Capabilities(
            max(self.orders), frozenset({self.bookkeeping}), self.exact, hatted_constant=True
        )
        self._records: list[_Record] = []
        seen = set()
        for index, doc in enumerate(records["graphs"]):
            name = doc["name"]
            loops = int(doc["loops"])
            if not 1 <= loops <= max(self.orders):
                raise MalformedRecords(f"graph {name!r}: {loops} loops, outside 1..{max(self.orders)}")
            _check_class(doc)
            keys = _coefficients(name, doc.get("keys", {}), self.structures, self.exact)
            trans = {
                t: _coefficients(name, per, self.structures, self.exact)
                for t, per in doc.get("transcendental", {}).items()
            }
            self._check_c1(name, trans)
            ident = (name, tuple(doc["class"]), json.dumps(doc["vertices"], sort_keys=True))
            if ident in seen:
                raise MalformedRecords(f"graph {name!r} of class {doc['class']} is recorded twice")
            seen.add(ident)
            self._records.append(_Record(index, doc, loops, keys, trans))
        self._functionals: dict[tuple[str, str], tuple[object, LocalFunctional]] = {}

    def _check_c1(self, name: str, trans: Mapping) -> None:
        """Check C1 on a record (module docstring)."""
        if self.bookkeeping != "B" or self.exact:
            return
        for order in self.orders:
            allowed = Constants.allowed(order)
            bad = sorted(t for t, per in trans.items() if t not in allowed and any(k >= 1 for _, k in per))
            if bad:
                raise NonLocalReadout(
                    f"graph {name or 'unnamed'}: the recorded pole data contain {bad}, not admitted at order {order} "
                    f"(allowed: {sorted(allowed)}); check C1 refuses the record"
                )

    # ------------------------------------------------------------------ identity
    @property
    def cache_id(self) -> str:
        return f"{type(self).__qualname__}[{self.digest[:16]}]"

    @property
    def graph_names(self) -> list[str]:
        """The names of the recorded graphs (with repetitions for several leg orders)."""
        return [r.name for r in self._records]

    def _check_request(self, request: LoopRequest) -> None:
        if request.order not in self.orders:
            raise UnrecordedSetting(
                f"order {request.order}: the records are of order {list(self.orders)} only (no record of this order)"
            )
        if request.bookkeeping != self.bookkeeping:
            raise UnrecordedSetting(
                f"bookkeeping {request.bookkeeping}: the records are of bookkeeping {self.bookkeeping} only"
            )
        if request.exact and not self.exact:
            raise UnrecordedSetting("the request asks for exact finite parts; the records hold pole keys only")
        if request.records and not self.per_element_records:
            raise UnrecordedSetting("the request asks for per-element records; the records hold graph values only")

    def _check_model(self, model: Model) -> None:
        if model.name != self.model_name:
            raise UnrecordedSetting(f"model {model.name!r}: the records are of the model {self.model_name!r}")

    def _differences(self, graph: GraphRecord, doc: Mapping) -> list[str]:
        """What differs between a graph and a record (empty if nothing)."""
        out: list[str] = []

        def legs(actual, recorded, where: str) -> None:
            if len(actual) != len(recorded):
                out.append(f"{where}: {len(actual)} legs, recorded {len(recorded)}")
                return
            for j, (a, r) in enumerate(zip(actual, recorded)):
                if a.field != r["field"] or a.momentum != r["momentum"] or len(a.labels) != len(r["labels"]):
                    out.append(f"{where} leg {j}: ({a.field}, p{a.momentum}) recorded ({r['field']}, p{r['momentum']})")
                elif not all(_same(x, y) for x, y in zip(r["labels"], a.labels)):
                    out.append(f"{where} leg {j}: labels differ")

        legs(graph.legs, doc["legs"], "graph")
        if Fraction(graph.symmetry_factor) != _fraction(doc["symmetry_factor"]):
            out.append(f"symmetry factor {graph.symmetry_factor}, recorded {doc['symmetry_factor']}")
        if graph.loops != int(doc["loops"]):
            out.append(f"{graph.loops} loops, recorded {doc['loops']}")
        if len(graph.vertices) != len(doc["vertices"]):
            out.append(f"{len(graph.vertices)} vertices, recorded {len(doc['vertices'])}")
        else:
            for v, (vert, rec) in enumerate(zip(graph.vertices, doc["vertices"])):
                where = f"vertex {v} ({vert.origin})"
                ends = [
                    ["external", e.leg] if isinstance(e, ExternalEnd) else ["propagator", e.propagator, e.side]
                    for e in vert.ends
                ]
                if (vert.origin, vert.order, Fraction(vert.dimension)) != (
                    rec["origin"],
                    rec["order"],
                    _fraction(rec["dimension"]),
                ):
                    out.append(f"{where}: origin, order or dimension differ from the record ({rec['origin']})")
                legs(vert.legs, rec["legs"], where)
                if ends != rec["ends"] or sorted(vert.outgoing) != rec["outgoing"]:
                    out.append(f"{where}: ends or outgoing momenta differ")
                if not _same(rec["value"], vert.value):
                    out.append(f"{where}: the vertex value differs from the recorded value")
                laurent = rec.get("laurent")
                if (vert.laurent is None) != (laurent is None):
                    out.append(f"{where}: Laurent coupling present on one side only")
                elif laurent is not None:
                    got = {f"{r},{e}": x for (r, e), x in vert.laurent.items()}
                    if set(got) != set(laurent) or not all(_same(laurent[k], got[k]) for k in got):
                        out.append(f"{where}: the Laurent coupling differs from the record")
        if len(graph.propagators) != len(doc["propagators"]):
            out.append(f"{len(graph.propagators)} propagators, recorded {len(doc['propagators'])}")
        else:
            for e, (prop, rec) in enumerate(zip(graph.propagators, doc["propagators"])):
                where = f"propagator {e}"
                if list(prop.fields) != rec["fields"] or len(prop.denominators) != len(rec["denominators"]):
                    out.append(f"{where}: fields or denominators differ")
                    continue
                if [len(side) for side in prop.labels] != [len(side) for side in rec["labels"]] or not all(
                    _same(x, y) for rs, side in zip(rec["labels"], prop.labels) for x, y in zip(rs, side)
                ):
                    out.append(f"{where}: labels differ")
                if not _same(rec["numerator"], prop.numerator):
                    out.append(f"{where}: the numerator differs")
                for (m, n), (rm, rn) in zip(prop.denominators, rec["denominators"]):
                    if n != rn or not _same(rm, m):
                        out.append(f"{where}: a denominator differs")
        return out

    def _match(self, graph: GraphRecord, model: Model | None = None) -> _Record:
        """The record of ``graph`` (raises :class:`UnrecordedGraph`, module docstring)."""
        candidates = [r for r in self._records if r.name == graph.name]
        if not candidates:
            raise UnrecordedGraph(
                f"no record of the graph {graph.name or 'unnamed'!r} "
                f"(class {[leg.field for leg in graph.legs]}); recorded: {sorted(set(self.graph_names))}"
            )
        why = []
        for rec in candidates:
            _check_class(rec.doc)
            diff = self._differences(graph, rec.doc)
            if model is not None and not diff:
                table = model.fields
                if graph.grassmann_sign(table) != int(rec.doc["wick_sign"]):
                    diff.append(f"Wick sign {graph.grassmann_sign(table)}, recorded {rec.doc['wick_sign']}")
                if graph.superficial_degree(table) != _fraction(rec.doc["superficial_degree"]):
                    diff.append("superficial degree differs from the record")
            if not diff:
                return rec
            why.append(f"record {rec.index} (class {list(rec.fields)}): " + "; ".join(diff))
        raise UnrecordedGraph(f"graph {graph.name!r} differs from its record(s): " + " | ".join(why))

    # ------------------------------------------------------------------ protocol
    def supports(self, graph: GraphRecord, request: LoopRequest = ONE_LOOP) -> bool:
        """True if :meth:`prepare` would serve ``graph`` under ``request`` (module docstring)."""
        try:
            self._check_request(request)
            self._match(graph)
        except NotRecorded:
            return False
        return True

    def prepare(self, graph: GraphRecord, model: Model, request: LoopRequest = ONE_LOOP) -> PreparedGraph:
        """The record of ``graph`` after the checks of the module docstring (nothing is computed)."""
        self._check_request(request)
        self._check_model(model)
        rec = self._match(graph, model)
        return PreparedGraph(graph, rec.loops, graph.superficial_degree(model.fields), 0, rec)

    def _functional(self, model: Model, name: str) -> LocalFunctional:
        cached = self._functionals.get((model.name, name))
        if cached is not None and cached[0] is model.fields:
            return cached[1]
        spec = self.structures[name]
        x, y = spec["fields"]
        mu, nu = tn.fresh(tn.LORENTZ), tn.fresh(tn.LORENTZ)
        occ = [Occurrence(x), Occurrence(y)]
        occ[spec["derivatives"]] = Occurrence(occ[spec["derivatives"]].field, (), (mu, nu))
        functional = LocalFunctional.integrate(Density.monomial(model.fields, tn.HEADS[spec["metric"]](mu, nu), *occ))
        self._functionals[(model.name, name)] = (model.fields, functional)  # holds the table: its identity is checked
        return functional

    def _check_point(self, fp: Fingerprinter) -> None:
        if fp.model.name != self.model_name:
            raise UnrecordedSetting(
                f"fingerprinter of the model {fp.model.name!r}: the records are of {self.model_name!r}"
            )
        values = fp.values
        for name, value in self.parameters.items():
            key = fp.model.param(name).get_name()
            if values.get(key) != fp.field(value):
                raise UnrecordedSetting(
                    f"parameter {name}: the fingerprinter's value is not the recorded {value} (the records hold the "
                    "graph values at the recorded parameter point only)"
                )

    def evaluate(self, prepared: PreparedGraph, fingerprinter: Fingerprinter, samples: Samples) -> Laurent:
        """The recorded keys on the samples (module docstring)."""
        rec = prepared.data
        if not isinstance(rec, _Record) or self._records[rec.index] is not rec:
            raise ValueError("the prepared graph was not prepared by this back-end")
        fp = fingerprinter
        _check_class(rec.doc)
        self._check_point(fp)
        legs = [(leg.field, leg.momentum) for leg in samples.legs]
        if legs != [(r["field"], r["momentum"]) for r in rec.doc["legs"]]:
            raise UnrecordedSetting(f"samples of the legs {legs}: the record is of {list(rec.fields)}")
        p = fp.field.p
        values: dict[str, np.ndarray] = {}

        def channel(per_key: Mapping) -> dict[tuple[int, int], np.ndarray]:
            out = {}
            for rk, per in per_key.items():
                total = np.zeros(samples.n, dtype=object)
                for s, (re, im) in per.items():
                    if s not in values:
                        values[s] = fp.functional(self._functional(fp.model, s), samples).astype(object)
                    total = total + values[s] * fp.rep.complex(re, im)
                out[rk] = (total % p).astype(np.int64)
            return out

        coefficients = channel(rec.keys)
        transcendental = {t: channel(per) for t, per in rec.transcendental.items()}
        return Laurent(rec.loops, fp.field, samples.n, coefficients, transcendental, self.exact)
