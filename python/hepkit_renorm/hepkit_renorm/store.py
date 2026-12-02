"""The order store: the local functionals that define the model at each loop order, tagged with their role.

At order ``l`` the recipe of report 02_method (sec:m-algorithm, sec:m-beyond) generates diagrams from a model that
contains, besides the tree-level action, the counterterms of all lower orders and the vertices of the breaking.
The store is the single place that holds these functionals; the model writer (:mod:`hepkit_renorm.output`) turns
its entries into vertex rules, and the order loop adds one set of entries per order. At one loop the store holds
only order 0 (``S_0`` and ``Delta_1``); the interfaces are those of every order.

Entries (:class:`StoreEntry`)
-----------------------------
An entry is a local functional with a loop order ``L``, a role (:class:`Role`) and a double series in the
evanescent tag ``eta`` and the regulator ``epsilon`` (``d = 4 - 2 epsilon``)::

    C = sum_(r, e) eta^r epsilon^e C_(r, e)          (``laurent = {(r, e): C_(r, e)}``)

with keys :data:`LaurentKey` ``(r, e)``: ``r >= 0`` and ``e`` any integer, neither bounded by the loop order (the
eta-lifted remainders of bookkeeping B* carry keys ``(n, 0)`` with ``n`` up to ``T - L`` for the target order
``T``, and exact data may carry ``e > 0``). A plain integer key ``e`` means ``(0, e)``, everywhere: on input, in
:meth:`StoreEntry.coefficient` and in look-ups of :attr:`StoreEntry.laurent`. Each coefficient ``C_(r, e)`` is a
local functional over the model's fields that is free of ``epsilon`` and of ``eta`` (the powers of the tag are the
key's ``r``), so that the fingerprinter, the zero tests and the matching need no value for ``eta``: the fingerprinter
has no value for :data:`EVANESCENT_TAG` and raises ``KeyError`` on a coefficient that contains it, and the
constructor refuses such a coefficient (``ValueError`` naming the entry and the key).
A coefficient may contain the dimension symbol ``d`` (the writer re-expands ``d = 4 - 2 epsilon``). Evanescent
structures (hatted metrics, gammas, momenta) are not a role: they are a property of the coefficients, derived where
needed.

``vertex``: ``True`` for an entry that becomes vertices (of the model file or of the insertion model); ``False`` for
an auxiliary entry that is kept for checks and diagnostics only and is never a vertex family (``deltaS<L>_eta``,
``Lambda<L>``).

Roles:

=================  ====================================================================================
``tree``           ``S_0`` (classical action, gauge fixing, ghosts and BRST sources); loop order 0
``breaking``       ghost-number-one insertions used only in Slavnov-Taylor diagrams: ``Delta_1`` at order 0,
                   ``b_d deltaS^(L)``, ``b_d DeltaS^(L)``, ``S_q`` pieces and ``hatDelta^(L)`` at order ``L >= 1``
``ct_singular``    ``deltaS^(L)``: the singular (MS-bar) counterterms, invariant and evanescent; ``L >= 1``
``ct_finite``      ``DeltaS^(L)``: the finite Slavnov-Taylor-restoring counterterms (and ``E^(L)``); ``L >= 1``
=================  ====================================================================================

Entries per order ``L >= 1`` (bookkeeping A: report tab:m-bookkeeping; bookkeeping B* (``bk`` B): the remainders are
stored as exact eta-lifts to the depth the target needs; ``T`` is the target order of the run,
:attr:`OrderStore.target`; units ``(1/(16 pi^2))^L`` inside the coefficients):

=========================  ============  ====  ========  ==========================  ===============================
entry                      role          bk    vertex    keys ``(r, e)``             written
=========================  ============  ====  ========  ==========================  ===============================
``deltaS<L>``              ct_singular   ""    yes       ``(0, -L..-1)``             always (``-pole(j)`` of the
                                                                                     ghost-0 class sums)
``DeltaS<L>``              ct_finite     ""    yes       ``(0, 0)``                  always (restoring solve)
``bd_deltaS<L>``,          breaking      A     yes       ``(0, -L..-1)``,            always (``b_d`` of the above)
``bd_DeltaS<L>``                                         ``(0, 0)``
``Sq<L>``                  breaking      A     yes       ``(0, -L..0)``              ``L >= 2``
``hatDelta<L>``            breaking      B     yes       ``(n, 0)``,                 ``T > L`` (insertion model);
                                                         ``0 <= n <= T - L``;        at ``L = 1``, ``[0]`` = eq:m-LP
                                                         ``(0, 0)`` hatted only
``E<L>``                   ct_finite     B     yes       ``(n, 0)``,                 ``T > L`` (insertion model)
                                                         ``0 <= n <= T - L``
``deltaS<L>_eta``          ct_singular   B     **no**    ``(r, -k)``,                ``T > L`` (``-kf(r, k)`` of the
                                                         ``1 <= k <= L``, exactly    ghost-0 class sums)
                                                         ``r - k <= T - L``
``Lambda<L>``              breaking      B     **no**    ``(r, -k)``,                ``T > L`` (``kf(r, k)`` of the
                                                         ``1 <= k <= L``, exactly    ghost-1 class sums)
                                                         ``r - k <= T - L``
=========================  ============  ====  ========  ==========================  ===============================

The vertices of an entry are its vertex functions (report 03b sec:dictionary): for a ``tree`` entry the classes
with at least three legs or with a BRST source (the other two-point classes are the quadratic form, inverted into
propagators); for every other role all classes, two-point ones included.

Decomposition on the all-order basis
------------------------------------
The model file writes every counterterm and insertion coefficient as coordinates on one all-order operator basis
(stable names ``<class>_<form><n>``, form ``b`` for the barred representative of a four-dimensional element, ``e``
for a hatted element). The writer computes the coordinates of an order-1 entry itself; for an entry of loop order
``>= 2`` the order step may record them in :attr:`StoreEntry.coefficients`::

    laurent[(r, e)] == sum_alpha coefficients[(r, e)][alpha] * Q_alpha        (exact, on fingerprints)

with one mapping (basis name -> exact rational coefficient in loop-factor units, free of ``epsilon``, ``eta`` and
``d``) per Laurent key of the entry. An entry with a decomposition has Laurent coefficients free of ``d`` (a
``d``-dependent coefficient is re-expanded into ``epsilon`` keys first), so both sides are ``d``-free and the identity
holds in every dimension. The basis elements it uses are :class:`BasisRecord` s of :attr:`OrderStore.basis` (name,
digest, canonical definition, ghost number, form, hermiticity kind, sterile leg, flavour legs; every field that the
definition decides is checked against it), and :meth:`StoreEntry.check_decomposition` checks the identity with the
package's zero test on every leg class of the difference, in every dimension of :data:`DECOMPOSITION_DIMENSIONS`
(the evanescent fit dimensions of orders ``>= 2``). Order-1 entries never carry a decomposition, so every one-loop
store is unchanged.

Remainder classes
-----------------
A stored bookkeeping-B* remainder (``E<L>``, ``hatDelta<L>``) is a vertex on every leg class on which it was
computed and zero on every other class, so a class that was never computed cannot be told from a zero remainder.
:attr:`OrderStore.remainder_classes` records, per remainder entry, the leg classes that were computed (computed
zeros included): for ``E<L>`` at least the ghost-0 classes with an order-``L`` 1PI graph, for ``hatDelta<L>`` at
least the ghost-1 classes with an order-``L`` 1PI graph or a non-zero tree side (``b_d deltaS^(L)``, the quadratic
pieces and ``b_d DeltaS^(L)`` in the stored window). A class is a field multiset of at least two legs, of the ghost
number of its entry (0 for ``E<L>``, 1 for ``hatDelta<L>``), without an antighost or auxiliary leg; the store refuses
any other. The class-coverage check compares these lists with the sets it enumerates; the store only keeps them.

Serialisation: :meth:`OrderStore.to_dict` stores every coefficient as the canonical Symbolica string of its
density, under the key ``"e"`` for ``r = 0`` and ``"r,e"`` otherwise (e.g. ``"-1"``, ``"2,0"``, ``"1,-1"``);
``"vertex"`` is written only when it is ``False``, ``"target"`` only when it is not 1, and ``"coefficients"``,
``"basis"``, ``"remainder_classes"`` and ``"driver_record"`` (the order loop's block, :attr:`OrderStore.driver_record`) only when present, so a one-loop store is written byte for byte as before.
:meth:`OrderStore.from_dict` restores it exactly over the fields of the model and accepts only the canonical
spelling of a key, so the key spelling is unique and the output canonical; explicitly written default values
(``"target": 1``, ``"vertex": true``, ``"bookkeeping": ""``) are read and not written back.
"""

from __future__ import annotations

import hashlib
import json
import re
from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from enum import Enum
from typing import TYPE_CHECKING

from symbolica import AtomType, Expression, S

from . import tensors as tn
from .fields import FieldTable
from .fingerprint import is_zero
from .functional import Density, LocalFunctional
from .spec import Model

if TYPE_CHECKING:
    from .exact import PrimeField

__all__ = [
    "DECOMPOSITION_DIMENSIONS",
    "EVANESCENT_TAG",
    "BasisRecord",
    "DecompositionError",
    "LaurentCoefficients",
    "LaurentKey",
    "OrderStore",
    "Role",
    "StoreEntry",
    "laurent_key",
    "tree_store",
]

EVANESCENT_TAG = S("hepkit_renorm::eta", is_real=True)
"""The evanescent tag ``eta`` of report sec:m-beyond (symbolic in written model files; in the store its powers are
the first component of a :data:`LaurentKey`)."""

LaurentKey = tuple[int, int]
"""``(r, e)``: the coefficient of ``eta^r epsilon^e`` (``r >= 0``, ``e`` any integer)."""

_KEY_TEXT = re.compile(r"(?:(?P<r>[1-9][0-9]*),)?(?P<e>0|-?[1-9][0-9]*)")


def _is_int(x: object) -> bool:
    return isinstance(x, int) and not isinstance(x, bool)


def laurent_key(key: int | tuple[int, int]) -> LaurentKey:
    """The :data:`LaurentKey` of ``key``: an integer ``e`` is ``(0, e)``; a pair ``(r, e)`` needs ``r >= 0``."""
    if _is_int(key):
        return (0, key)
    if isinstance(key, tuple) and len(key) == 2 and all(_is_int(x) for x in key):
        if key[0] < 0:
            raise ValueError(f"the power of eta in a store key is non-negative, got {key!r}")
        return (key[0], key[1])
    raise TypeError(f"a store key is an integer e or a pair (r, e) of integers, got {key!r}")


def _key_text(key: LaurentKey) -> str:
    return str(key[1]) if key[0] == 0 else f"{key[0]},{key[1]}"


def _parse_key(text: str) -> LaurentKey:
    m = _KEY_TEXT.fullmatch(text)
    if m is None:
        raise ValueError(f"not a canonical store key: {text!r} (expected 'e' or 'r,e' with r >= 1)")
    return (int(m["r"] or 0), int(m["e"]))


class LaurentCoefficients(Mapping[LaurentKey, LocalFunctional]):
    """The coefficients of an entry (or their decompositions on the basis), keyed by :data:`LaurentKey` in
    ascending ``(r, e)`` order (read-only).

    Look-ups accept a plain ``e`` for ``(0, e)``; iteration yields the pairs."""

    __slots__ = ("_data",)

    def __init__(self, items: Iterable[tuple[LaurentKey, LocalFunctional]]) -> None:
        self._data = dict(sorted(items, key=lambda kv: kv[0]))

    def __getitem__(self, key: int | LaurentKey) -> LocalFunctional:
        return self._data[laurent_key(key)]

    def __contains__(self, key: object) -> bool:
        try:
            return laurent_key(key) in self._data  # type: ignore[arg-type]
        except (TypeError, ValueError):
            return False

    def __iter__(self) -> Iterator[LaurentKey]:
        return iter(self._data)

    def __len__(self) -> int:
        return len(self._data)

    def __repr__(self) -> str:
        return f"LaurentCoefficients({self._data!r})"


class DecompositionError(ValueError):
    """A Laurent coefficient of a store entry differs from its recorded decomposition on the basis."""


DECOMPOSITION_DIMENSIONS = (6, 8, 10)
"""The dimensions ``D`` in which :meth:`StoreEntry.check_decomposition` tests a decomposition (the evanescent fit
dimensions of orders ``>= 2``). Every dimension must be at least 6 (at ``D = 4`` every hatted element vanishes) and one
at least 8 (a class with four hatted vector objects needs four hatted dimensions to separate its hatted structures)."""

_FORMS = ("b", "e")
_HERMITIAN = ("self", "pair", "complex")
_PROJECTED_HEADS = frozenset(h.get_name() for h in (tn.gbar, tn.ghat, tn.gammabar, tn.gammahat, tn.eps))
_FULL_HEADS = (tn.g, tn.gamma, tn.sp, tn.p)
_NO_CLASS_LEG = ("antighost", "auxiliary")


def _split_no_class_legs(model: Model, f: LocalFunctional) -> tuple[LocalFunctional, LocalFunctional]:
    """``f`` split into its monomials without and with an antighost or auxiliary leg."""
    monos = f.monomials()
    kinds = [any(model.fields[x].kind in _NO_CLASS_LEG for x in m.fields()) for m in monos]
    kept = [m for m, bad in zip(monos, kinds) if not bad]
    held = [m for m, bad in zip(monos, kinds) if bad]
    return (
        LocalFunctional.integrate(Density.from_monomials(f.fields, kept)),
        LocalFunctional.integrate(Density.from_monomials(f.fields, held)),
    )


def _source_image(model: Model, f: LocalFunctional) -> LocalFunctional:
    """``f[src_A -> src_A + d agh]`` (:func:`hepkit_renorm.bases.shift_gauge_sources`)."""
    from .bases import shift_gauge_sources  # the bases import the store

    return shift_gauge_sources(model, f)


def _digest(definition: str) -> str:
    return hashlib.sha256(definition.encode()).hexdigest()[:12]


def _factors(term: Expression) -> list[Expression]:
    if term.get_type() == AtomType.Mul:
        return list(term)
    return [term]


def _split_lorentz(term: Expression) -> bool:
    """True if every Lorentz label of a product term sits in a barred or hatted object (``gbar``, ``ghat``,
    ``gammabar``, ``gammahat``, ``eps``) and the term has no full object (``g``, ``gamma``, ``sp``, ``p``)."""
    if any(tn.contains_head(term, h) for h in _FULL_HEADS):
        return False
    projected = set()
    for factor in _factors(term):
        base = next(iter(factor)) if factor.get_type() == AtomType.Pow else factor
        if base.get_type() == AtomType.Fn and base.get_name() in _PROJECTED_HEADS:
            projected.update(lab.to_canonical_string() for lab in tn.labels_in(base))
    return all(lab.to_canonical_string() in projected for lab in tn.labels_in(term) if tn.label_space(lab) == "lorentz")


def _form_of(definition: Expression) -> str | None:
    """The form of a canonical density (``MODEL_REPRESENTATION`` 1.4, syntactic): ``"e"`` if every monomial
    contains a hatted object, ``"b"`` if it is a barred representative (no monomial with a hatted object, every
    Lorentz label in a barred object, no full object), ``None`` otherwise."""
    terms = list(definition) if definition.get_type() == AtomType.Add else [definition]
    hatted = [tn.is_evanescent(t) for t in terms]
    if all(hatted):
        return "e"
    if not any(hatted) and all(_split_lorentz(t) for t in terms):
        return "b"
    return None


_EXACT_NUMBER = re.compile(r"-?(?:\d+(?:/\d+)?)?(?:[+-]?\d*\U0001d456(?:/\d+)?)?")
"""The canonical string of an exact (complex) rational number (``3/7``, ``-2``, ``1/3-𝑖``, ``-2𝑖/3``)."""


def _exact(value: Expression) -> bool:
    """True if every number in ``value`` is an exact (complex) rational: no float."""
    stack = [value]
    while stack:
        e = stack.pop()
        t = e.get_type()
        if t == AtomType.Num:
            text = e.to_canonical_string()
            if not text or _EXACT_NUMBER.fullmatch(text) is None:
                return False
        elif t in (AtomType.Mul, AtomType.Add, AtomType.Pow, AtomType.Fn):
            stack.extend(e)
    return True


def _decomposition_dimensions(dimensions: Sequence[int]) -> tuple[int, ...]:
    dims = tuple(sorted(set(dimensions)))
    if not dims or not all(_is_int(x) for x in dims) or dims[0] < 6 or dims[-1] < 8:
        raise ValueError(
            f"a decomposition is checked in dimensions >= 6, one of them >= 8 (default {DECOMPOSITION_DIMENSIONS}), "
            f"got {tuple(dimensions)!r}"
        )
    return dims


@dataclass(frozen=True)
class BasisRecord:
    """One element ``Q_alpha`` of the all-order operator basis, as the store keeps it.

    ``name``: the stable name ``alpha`` (non-empty, no whitespace, no ``__``); ``definition``: the canonical
    Symbolica string of its density (a :class:`~hepkit_renorm.functional.LocalFunctional` over the model's fields);
    ``ghost_number``: the ghost number of every leg class of the definition; ``form``: ``"b"`` (barred
    representative of a four-dimensional element: no hatted object, every Lorentz index barred) or ``"e"`` (hatted
    element: every monomial contains a hatted object), checked against the definition on construction;
    ``hermitian``: the hermiticity kind, as ``hermiticity`` of :class:`hepkit_renorm.bases.AllOrderElement`, which
    fixes the flavour components and the coefficient type: ``"self"`` (ghost number 0, a self-conjugate class: one
    hermitian matrix of components, ``i <= j``), ``"pair"`` (ghost number 0, a class and its conjugate class: the two
    hermitian combinations, real coefficients, all ``i, j``) or ``"complex"`` (ghost number not 0: complex
    coefficients, all ``i, j``); checked against the ghost number and the leg classes; ``sterile``: the fermion leg that is the sterile component (ghost number
    1 only), or ``None``; ``flavour_legs``: the fields of the legs that carry an open flavour index, in the order of
    the flavour component indices. :meth:`check_fields` checks the ghost number, the sterile leg and the flavour legs
    against the definition's leg classes. :attr:`digest` (12 hexadecimal digits of the sha256 of ``definition``) is
    derived, never given."""

    name: str
    definition: str
    ghost_number: int
    form: str
    hermitian: str
    sterile: str | None = None
    flavour_legs: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        if not isinstance(self.name, str) or not self.name or "__" in self.name or re.search(r"\s", self.name):
            raise ValueError(f"a basis name is a non-empty string without whitespace and without '__': {self.name!r}")
        if not isinstance(self.definition, str) or not self.definition:
            raise ValueError(f"basis element {self.name!r}: the definition is a non-empty string")
        parsed = Expression.parse(self.definition)
        if parsed.to_canonical_string() != self.definition:
            raise ValueError(f"basis element {self.name!r}: the definition is not a canonical Symbolica string")
        if not _is_int(self.ghost_number):
            raise ValueError(f"basis element {self.name!r}: the ghost number is an integer, got {self.ghost_number!r}")
        if self.form not in _FORMS:
            raise ValueError(f"basis element {self.name!r}: form is one of {_FORMS}, got {self.form!r}")
        if (self.hermitian == "complex") != (self.ghost_number != 0):
            raise ValueError(
                f"basis element {self.name!r}: hermiticity 'complex' is the kind of every element of ghost number not "
                f"0 and of no other, got {self.hermitian!r} at ghost number {self.ghost_number}"
            )
        form = _form_of(parsed)
        if form != self.form:
            what = "neither barred nor hatted" if form is None else f"of form {form!r}"
            raise ValueError(f"basis element {self.name!r}: form {self.form!r}, but the definition is {what}")
        if self.hermitian not in _HERMITIAN:
            raise ValueError(f"basis element {self.name!r}: hermitian is one of {_HERMITIAN}, got {self.hermitian!r}")
        if self.sterile is not None and (not isinstance(self.sterile, str) or not self.sterile):
            raise ValueError(f"basis element {self.name!r}: sterile is a field name or None, got {self.sterile!r}")
        legs = tuple(self.flavour_legs)
        if not all(isinstance(x, str) and x for x in legs):
            raise ValueError(f"basis element {self.name!r}: flavour legs are field names, got {self.flavour_legs!r}")
        object.__setattr__(self, "flavour_legs", legs)

    @property
    def digest(self) -> str:
        """12 hexadecimal digits of the sha256 of :attr:`definition`."""
        return _digest(self.definition)

    @classmethod
    def from_functional(
        cls,
        name: str,
        functional: LocalFunctional,
        ghost_number: int,
        form: str,
        hermitian: str,
        sterile: str | None = None,
        flavour_legs: Iterable[str] = (),
    ) -> BasisRecord:
        """The record of ``functional`` (its canonical density string is the definition)."""
        return cls(
            name,
            functional.expr.to_canonical_string(),
            ghost_number,
            form,
            hermitian,
            sterile,
            tuple(flavour_legs),
        )

    def functional(self, fields: FieldTable) -> LocalFunctional:
        """The element as a local functional over ``fields`` (restored exactly, as the store's coefficients)."""
        return LocalFunctional(fields, Expression.parse(self.definition), _canonical=True)

    def check_fields(self, fields: FieldTable) -> None:
        """The record against ``fields`` and its own definition: every field it names (sterile leg, flavour legs,
        fields of the definition) is in ``fields``; the definition is not zero; every leg class of the definition has
        the record's ghost number; ``"self"`` only on self-conjugate leg classes, ``"pair"`` only on others; the sterile
        leg is a fermion leg of every leg class, at ghost number 1 only; the flavour legs are legs with a flavour
        index of every leg class (a sub-multiset)."""
        named = ([self.sterile] if self.sterile is not None else []) + list(self.flavour_legs)
        unknown = [x for x in named if x not in fields]
        if unknown:
            raise ValueError(f"basis element {self.name!r} names fields the model does not have: {unknown}")
        f = self.functional(fields)
        if f.is_zero():
            raise ValueError(f"basis element {self.name!r} is zero")
        try:
            classes = f.leg_classes()
        except KeyError as exc:
            raise ValueError(
                f"basis element {self.name!r}: its definition has a field the model does not have"
            ) from exc
        for cls in classes:
            ghost = sum(fields[x].ghost_number for x in cls)
            if ghost != self.ghost_number:
                raise ValueError(
                    f"basis element {self.name!r}: ghost number {self.ghost_number}, but its leg class {cls} has "
                    f"ghost number {ghost}"
                )
            if self.hermitian != "complex":
                self_conjugate = sorted(fields[x].conjugate for x in cls) == sorted(cls)
                if self_conjugate != (self.hermitian == "self"):
                    raise ValueError(
                        f"basis element {self.name!r}: hermiticity {self.hermitian!r}, but its leg class {cls} is "
                        f"{'' if self_conjugate else 'not '}self-conjugate"
                    )
        if self.sterile is not None:
            if self.ghost_number != 1:
                raise ValueError(f"basis element {self.name!r}: a sterile leg exists only at ghost number 1")
            if fields[self.sterile].kind not in ("fermion", "fermion_bar"):
                raise ValueError(f"basis element {self.name!r}: the sterile leg {self.sterile!r} is not a fermion")
            outside = [cls for cls in classes if self.sterile not in cls]
            if outside:
                raise ValueError(
                    f"basis element {self.name!r}: the sterile leg {self.sterile!r} is not a leg of {outside[0]}"
                )
        unflavoured = [x for x in self.flavour_legs if not _flavoured(fields, x)]
        if unflavoured:
            raise ValueError(f"basis element {self.name!r}: flavour legs {unflavoured} carry no flavour index")
        for cls in classes:
            rest = list(cls)
            for x in self.flavour_legs:
                if x not in rest:
                    raise ValueError(
                        f"basis element {self.name!r}: the flavour legs {self.flavour_legs} are not legs of {cls}"
                    )
                rest.remove(x)

    def to_dict(self) -> dict:
        return {
            "name": self.name,
            "digest": self.digest,
            "definition": self.definition,
            "ghost_number": self.ghost_number,
            "form": self.form,
            "hermitian": self.hermitian,
            "sterile": self.sterile,
            "flavour_legs": list(self.flavour_legs),
        }

    @classmethod
    def from_dict(cls, doc: Mapping) -> BasisRecord:
        record = cls(
            doc["name"],
            doc["definition"],
            doc["ghost_number"],
            doc["form"],
            doc["hermitian"],
            doc["sterile"],
            tuple(doc["flavour_legs"]),
        )
        if doc["digest"] != record.digest:
            raise ValueError(
                f"basis element {record.name!r}: digest {doc['digest']!r} does not match its definition "
                f"({record.digest})"
            )
        return record


def _flavoured(fields: FieldTable, name: str) -> bool:
    slots = fields[name].slots
    return bool(slots) and slots[-1].space.kind == "flavour"


class _ReadOnly(Mapping):
    """A read-only view of a dict, in its order (picklable, unlike ``types.MappingProxyType``)."""

    __slots__ = ("_data",)

    def __init__(self, data: dict) -> None:
        self._data = data

    def __getitem__(self, key):
        return self._data[key]

    def __iter__(self) -> Iterator:
        return iter(self._data)

    def __len__(self) -> int:
        return len(self._data)

    def __repr__(self) -> str:
        return f"{dict(self._data)!r}"


_FORBIDDEN_IN_COEFFICIENT = {"eta": EVANESCENT_TAG, "d": tn.d}


def _coordinates(entry: str, key: LaurentKey, coords: Mapping[str, Expression]) -> _ReadOnly:
    """Basis name -> exact coefficient, in ascending name order, read-only, zeros dropped."""
    items = []
    for name, value in coords.items():
        if not isinstance(name, str) or not name:
            raise ValueError(f"entry {entry!r}, key {key}: a basis name is a non-empty string, got {name!r}")
        if _is_int(value):
            value = Expression.num(value)
        if not isinstance(value, Expression):
            raise TypeError(f"entry {entry!r}, key {key}, {name!r}: a coefficient is an Expression, got {value!r}")
        if not _exact(value):
            raise ValueError(f"entry {entry!r}, key {key}, {name!r}: a coefficient is exact (no float), got {value}")
        symbols = value.get_all_symbols()
        for label, symbol in _FORBIDDEN_IN_COEFFICIENT.items():
            if symbol in symbols:
                raise ValueError(
                    f"entry {entry!r}, key {key}, {name!r}: a basis coefficient is free of {label} (the powers of "
                    f"eta and epsilon are the key, the basis elements carry no d), got {value}"
                )
        if value != 0:
            items.append((name, value))
    return _ReadOnly(dict(sorted(items, key=lambda kv: kv[0])))


class Role(str, Enum):
    """Role of a store entry (module docstring)."""

    TREE = "tree"
    BREAKING = "breaking"
    CT_SINGULAR = "ct_singular"
    CT_FINITE = "ct_finite"


@dataclass(frozen=True)
class StoreEntry:
    """One functional of the store: ``sum eta^r epsilon^e laurent[(r, e)]`` of loop order ``loop_order`` and role
    ``role``.

    ``laurent`` maps keys ``(r, e)`` or plain ``e`` (= ``(0, e)``) to coefficients; it is stored as
    :class:`LaurentCoefficients`. ``name`` identifies the entry (it becomes the ``operator`` of the vertices written
    from it), ``description`` is free text (provenance). ``bookkeeping``: ``""`` for an entry of every bookkeeping of
    the higher orders, ``"A"`` or ``"B"`` for one that only that bookkeeping inserts (report sec:m-beyond,
    tab:m-bookkeeping: ``b_d deltaS^(L)`` and ``b_d DeltaS^(L)`` in A, the remainders ``hatDelta^(L)``, ``E^(L)`` in
    B). ``vertex``: ``False`` for an auxiliary entry that never becomes a vertex (module docstring).

    ``coefficients``: ``None``, or the decomposition of every Laurent coefficient on the all-order basis
    (module docstring): ``{(r, e): {basis name: exact coefficient}}`` with exactly the keys of ``laurent``, each
    coefficient exact (rational numbers only), in loop-factor units and free of ``eta``, ``epsilon`` and ``d``; zero
    coefficients are dropped. Only entries of loop order ``>= 2`` carry one (the writer computes the order-1
    coordinates itself), and only when their Laurent coefficients are free of ``d``. Checked by
    :meth:`check_decomposition`.
    """

    name: str
    loop_order: int
    role: Role
    laurent: Mapping[LaurentKey | int, LocalFunctional]
    description: str = ""
    bookkeeping: str = ""
    vertex: bool = True
    coefficients: Mapping[LaurentKey | int, Mapping[str, Expression]] | None = None

    def __post_init__(self) -> None:
        if not self.name:
            raise ValueError("a store entry needs a name")
        if self.loop_order < 0:
            raise ValueError("the loop order is a non-negative integer")
        role = Role(self.role)
        object.__setattr__(self, "role", role)
        if not isinstance(self.vertex, bool):
            raise TypeError("vertex is a bool")
        items = [(laurent_key(k), v) for k, v in self.laurent.items()]
        keys = [k for k, _ in items]
        if len(set(keys)) != len(keys):
            raise ValueError(f"entry {self.name!r} gives one key twice (a plain e is the key (0, e)): {keys}")
        if role is Role.TREE and self.loop_order != 0:
            raise ValueError("tree entries have loop order 0")
        if role in (Role.CT_SINGULAR, Role.CT_FINITE) and self.loop_order < 1:
            raise ValueError("counterterm entries have loop order >= 1")
        if role is Role.TREE and set(keys) - {(0, 0)}:
            raise ValueError("tree entries have no regulator or tag dependence")
        if not items:
            raise ValueError("an entry needs at least one Laurent coefficient")
        if self.bookkeeping not in ("", "A", "B"):
            raise ValueError("bookkeeping is '', 'A' or 'B'")
        tables = {id(f.fields) for _, f in items}
        if len(tables) != 1:
            raise ValueError("all Laurent coefficients of an entry must live over the same field table")
        tagged = [k for k, f in items if EVANESCENT_TAG in f.expr.get_all_symbols()]
        if tagged:
            raise ValueError(
                f"entry {self.name!r}: the Laurent coefficients {tagged} contain the evanescent tag eta; a coefficient "
                "is free of eta (its powers are the first component of the key (r, e))"
            )
        object.__setattr__(self, "laurent", LaurentCoefficients(items))
        if self.coefficients is not None:
            if self.loop_order < 2:
                raise ValueError(
                    f"entry {self.name!r}: only entries of loop order >= 2 carry a basis decomposition (the writer "
                    "computes the order-1 coordinates itself)"
                )
            coeffs = [(laurent_key(k), v) for k, v in self.coefficients.items()]
            ckeys = [k for k, _ in coeffs]
            if len(set(ckeys)) != len(ckeys):
                raise ValueError(f"entry {self.name!r} decomposes one key twice: {ckeys}")
            if set(ckeys) != set(keys):
                raise ValueError(
                    f"entry {self.name!r}: the decomposition must have exactly the Laurent keys {sorted(keys)}, got "
                    f"{sorted(ckeys)}"
                )
            if not all(isinstance(v, Mapping) for _, v in coeffs):
                raise TypeError(f"entry {self.name!r}: each key of the decomposition maps basis names to coefficients")
            with_d = [k for k, f in items if tn.d in f.expr.get_all_symbols()]
            if with_d:
                raise ValueError(
                    f"entry {self.name!r}: the Laurent coefficients {with_d} contain d; a decomposition needs "
                    "d-free coefficients (re-expand d = 4 - 2 epsilon into the keys first)"
                )
            object.__setattr__(
                self, "coefficients", LaurentCoefficients((k, _coordinates(self.name, k, v)) for k, v in coeffs)
            )

    def basis_names(self) -> list[str]:
        """The basis names the decomposition uses (empty without one), sorted."""
        if self.coefficients is None:
            return []
        return sorted({name for coords in self.coefficients.values() for name in coords})

    def check_decomposition(
        self,
        model: Model,
        basis: Mapping[str, BasisRecord],
        *,
        dimensions: Sequence[int] = DECOMPOSITION_DIMENSIONS,
        field: PrimeField | None = None,
    ) -> None:
        """Check ``laurent[k] == sum_alpha coefficients[k][alpha] Q_alpha`` for every key ``k`` with the package's
        zero test of the difference (:func:`hepkit_renorm.fingerprint.is_zero`: on every leg class of the
        difference, the BMHV simplifier, then exact fingerprints over the prime field in every dimension of
        ``dimensions``, each ``>= 6`` and one ``>= 8``), with ``Q_alpha`` the elements of ``basis`` (normally
        :attr:`OrderStore.basis`), each checked against the fields. Both sides are ``d``-free, so the identity must
        hold in every dimension. Raises :class:`DecompositionError` naming the entry and the first key that differs,
        ``ValueError`` if the entry has no decomposition, names an element ``basis`` lacks, lives over other fields
        than ``model``, or the dimensions are too low.

        A bookkeeping-B* remainder (bookkeeping ``"B"``, a vertex: ``E<L>``, ``hatDelta<L>``) is a functional of
        ``src_A~ = src_A + d agh`` stored through its classes without an antighost or auxiliary leg
        (``GENERAL_BOOKKEEPING`` 2.2), while every basis element carries its antighost image: its coefficient is
        compared as ``F[src_A -> src_A + d agh]`` (:func:`hepkit_renorm.bases.shift_gauge_sources` of those classes,
        as the writer continues it), and a class with an antighost or auxiliary leg that the entry holds itself must
        be exactly that image."""
        dims = _decomposition_dimensions(dimensions)
        if self.coefficients is None:
            raise ValueError(f"entry {self.name!r} has no basis decomposition")
        if model.fields is not self.fields:
            raise ValueError(f"entry {self.name!r} lives over another field table than the model")
        missing = [n for n in self.basis_names() if n not in basis]
        if missing:
            raise ValueError(f"entry {self.name!r}: the decomposition names elements the basis lacks: {missing}")
        fields = self.fields
        for n in self.basis_names():
            basis[n].check_fields(fields)
        elements = {n: basis[n].functional(fields) for n in self.basis_names()}
        remainder = self.bookkeeping == "B" and self.vertex
        for key, coords in self.coefficients.items():
            total = Density(fields)
            for name, c in coords.items():
                total = total + elements[name].scale(c)
            stored = self.laurent[key]
            differences = [LocalFunctional.integrate(stored - total)]
            if remainder:
                kept, held = _split_no_class_legs(model, stored)
                image = _source_image(model, kept)
                # the coefficient continued in src_A~; the antighost classes it holds itself must be that image
                differences = [LocalFunctional.integrate(image - total)]
                if not held.is_zero():
                    _, image_held = _split_no_class_legs(model, image)
                    differences.append(LocalFunctional.integrate(held - image_held))
            for difference in differences:
                if not is_zero(model, difference, field=field, dimensions=dims):
                    raise DecompositionError(
                        f"entry {self.name!r}: the Laurent coefficient {key} differs from its decomposition on the "
                        "basis" + (" (compared in src_A~, GENERAL_BOOKKEEPING 2.2)" if remainder else "")
                    )

    @property
    def fields(self) -> FieldTable:
        return next(iter(self.laurent.values())).fields

    @property
    def keys(self) -> tuple[LaurentKey, ...]:
        """The keys ``(r, e)`` with a coefficient, ascending."""
        return tuple(self.laurent)

    @property
    def powers(self) -> tuple[int, ...]:
        """The powers of ``epsilon`` with a coefficient, ascending, for an entry without a power of ``eta``
        (``ValueError`` otherwise: such an entry is read through :attr:`keys`)."""
        if any(r for r, _ in self.laurent):
            raise ValueError(f"entry {self.name!r} has keys with a power of eta {self.keys}: use keys, not powers")
        return tuple(e for _, e in self.laurent)

    def coefficient(self, r: int | LaurentKey, e: int | None = None, /) -> LocalFunctional:
        """``C_(r, e)`` (zero if absent); ``coefficient(e)`` and ``coefficient((r, e))`` are accepted too. The
        arguments are positional only (a lone keyword ``r`` would be read as the power of ``epsilon``)."""
        key = laurent_key(r) if e is None else laurent_key((r, e))
        return self.laurent.get(key, LocalFunctional(self.fields))

    def leg_classes(self) -> list[tuple[str, ...]]:
        """Union of the leg classes of the coefficients, in canonical order."""
        found = {c for f in self.laurent.values() for c in f.leg_classes()}
        order = self.fields.order
        return sorted(found, key=lambda c: [order(x) for x in c])

    def to_dict(self) -> dict:
        out = {
            "name": self.name,
            "loop_order": self.loop_order,
            "role": self.role.value,
            "description": self.description,
            "laurent": {_key_text(k): f.expr.to_canonical_string() for k, f in self.laurent.items()},
        }
        if self.bookkeeping:
            out["bookkeeping"] = self.bookkeeping
        if not self.vertex:
            out["vertex"] = False
        if self.coefficients is not None:
            out["coefficients"] = {
                _key_text(k): {n: c.to_canonical_string() for n, c in coords.items()}
                for k, coords in self.coefficients.items()
            }
        return out

    @classmethod
    def from_dict(cls, fields: FieldTable, doc: Mapping) -> StoreEntry:
        # the strings are the entries' own canonical expressions: restored as they are (re-normalising a canonical
        # density need not be idempotent, see functional.Density)
        laurent = {
            _parse_key(k): LocalFunctional(fields, Expression.parse(v), _canonical=True)
            for k, v in doc["laurent"].items()
        }
        vertex = doc.get("vertex", True)
        if not isinstance(vertex, bool):
            raise ValueError(f"entry {doc['name']!r}: 'vertex' is a JSON boolean, got {vertex!r}")
        coefficients = doc.get("coefficients")
        if coefficients is not None:
            coefficients = {
                _parse_key(k): {n: Expression.parse(c) for n, c in coords.items()} for k, coords in coefficients.items()
            }
        return cls(
            doc["name"],
            int(doc["loop_order"]),
            Role(doc["role"]),
            laurent,
            doc.get("description", ""),
            doc.get("bookkeeping", ""),
            vertex,
            coefficients,
        )


@dataclass
class OrderStore:
    """The entries of all orders computed so far, in insertion order (names are unique).

    ``target``: the target order ``T`` the entries were computed for: the depth of the bookkeeping-B* remainders
    (keys ``(n, 0)``, ``n <= T - L``) and of the auxiliary entries depends on it, so a store written for ``T`` is
    truncated for any higher target. 1 for a one-loop run; checked on construction and again on writing.

    :attr:`basis`: the :class:`BasisRecord` s that the decompositions of the entries use (added with
    :meth:`add_basis` before the entries that use them). :attr:`remainder_classes`: per bookkeeping-B* remainder
    entry, the leg classes it was computed on, computed zeros included (module docstring; recorded with
    :meth:`record_classes`). Both are read-only views, written only when non-empty."""

    fields: FieldTable
    _entries: dict[str, StoreEntry] = field(default_factory=dict)
    target: int = 1
    _basis: dict[str, BasisRecord] = field(default_factory=dict)
    _remainder_classes: dict[str, tuple[tuple[str, ...], ...]] = field(default_factory=dict)
    _driver_record: dict = field(default_factory=dict)

    def __post_init__(self) -> None:
        self._check_target()

    @property
    def driver_record(self) -> dict:
        """The order loop's block of the store (``hepkit_renorm.driver``, module docstring 'Fit records'): per
        remainder entry and class the fit and verification dimensions and the status, the failed checks of every
        order; a JSON-compatible mapping kept as given (a copy), written under ``"driver_record"`` only when not empty.
        A store without it is read with an empty record (the driver treats its remainders as "not recorded")."""
        return json.loads(json.dumps(self._driver_record))

    def set_driver_record(self, record: Mapping) -> None:
        """Replace the driver's block (JSON-compatible; checked by a JSON round trip)."""
        if not isinstance(record, Mapping):
            raise TypeError(f"the driver record is a mapping, got {type(record).__name__}")
        self._driver_record = json.loads(json.dumps(dict(record)))

    def _check_target(self) -> None:
        if not _is_int(self.target) or self.target < 1:
            raise ValueError(f"the target order of a store is an integer >= 1, got {self.target!r}")

    @property
    def basis(self) -> Mapping[str, BasisRecord]:
        """The basis records, by name, in the order they were added (read-only)."""
        return _ReadOnly(self._basis)

    @property
    def remainder_classes(self) -> Mapping[str, tuple[tuple[str, ...], ...]]:
        """Remainder entry name -> the leg classes it was computed on, canonical (read-only)."""
        return _ReadOnly({n: self._remainder_classes[n] for n in self._entries if n in self._remainder_classes})

    def add_basis(self, record: BasisRecord) -> None:
        """Add one basis record. Adding a record equal to one already present does nothing; another record under
        the same name (or another name for the same definition) is refused."""
        if not isinstance(record, BasisRecord):
            raise TypeError(f"a basis record is a BasisRecord, got {type(record).__name__}")
        old = self._basis.get(record.name)
        if old is not None:
            if old != record:
                raise ValueError(f"basis element {record.name!r} is already recorded with another content")
            return
        same = [r.name for r in self._basis.values() if r.definition == record.definition]
        if same:
            raise ValueError(f"basis element {record.name!r} has the definition of {same[0]!r}")
        record.check_fields(self.fields)
        self._basis[record.name] = record

    def record_classes(self, name: str, classes: Iterable[Sequence[str]]) -> None:
        """Record the leg classes on which the remainder entry ``name`` (an entry of bookkeeping B that is a
        vertex) was computed, computed zeros included. Each class is a field multiset (any order; stored in the
        canonical field order); the list is stored in canonical order and may not repeat a class. Recording a
        second time replaces the list."""
        self._remainder_classes[name] = self._classes(name, classes)

    def _classes(self, name: str, classes: Iterable[Sequence[str]]) -> tuple[tuple[str, ...], ...]:
        entry = self._entries.get(name)
        if entry is None:
            raise ValueError(f"remainder classes of {name!r}: no such store entry")
        if entry.bookkeeping != "B" or not entry.vertex:
            raise ValueError(f"remainder classes of {name!r}: only a bookkeeping-B entry that is a vertex has them")
        if isinstance(classes, str):
            raise TypeError(f"remainder classes of {name!r}: a list of field multisets, got a string")
        ghost = 1 if entry.role is Role.BREAKING else 0
        order = self.fields.order
        out = []
        for cls in classes:
            if isinstance(cls, str) or not all(isinstance(x, str) for x in cls) or not cls:
                raise ValueError(f"remainder classes of {name!r}: a class is a non-empty list of field names: {cls!r}")
            unknown = [x for x in cls if x not in self.fields]
            if unknown:
                raise ValueError(f"remainder classes of {name!r}: unknown fields {unknown} in {tuple(cls)}")
            if len(cls) < 2:
                raise ValueError(f"remainder classes of {name!r}: a class has at least two legs: {tuple(cls)}")
            excluded = [x for x in cls if self.fields[x].kind in _NO_CLASS_LEG]
            if excluded:
                raise ValueError(
                    f"remainder classes of {name!r}: a class has no antighost or auxiliary leg: {excluded} in "
                    f"{tuple(cls)}"
                )
            g = sum(self.fields[x].ghost_number for x in cls)
            if g != ghost:
                raise ValueError(
                    f"remainder classes of {name!r}: the class {tuple(cls)} has ghost number {g}, the entry "
                    f"({entry.role.value}) {ghost}"
                )
            out.append(tuple(sorted(cls, key=order)))
        if len(set(out)) != len(out):
            raise ValueError(f"remainder classes of {name!r}: a class is given twice")
        return tuple(sorted(out, key=lambda c: (len(c), [order(x) for x in c])))

    def _check(self) -> None:
        """The invariants of the store, checked again on writing."""
        self._check_target()
        for entry in self._entries.values():
            missing = [n for n in entry.basis_names() if n not in self._basis]
            if missing:
                raise ValueError(f"entry {entry.name!r}: the decomposition names elements the basis lacks: {missing}")
        for name, classes in self._remainder_classes.items():
            if self._classes(name, classes) != classes:
                raise ValueError(f"remainder classes of {name!r} are not canonical")

    def add(self, entry: StoreEntry) -> None:
        if entry.name in self._entries:
            raise ValueError(f"duplicate store entry {entry.name!r}")
        if entry.fields is not self.fields:
            raise ValueError(f"entry {entry.name!r} lives over another field table")
        missing = [n for n in entry.basis_names() if n not in self._basis]
        if missing:
            raise ValueError(
                f"entry {entry.name!r}: the decomposition names elements the store's basis lacks: {missing} "
                "(add the basis records first)"
            )
        self._entries[entry.name] = entry

    def check_decompositions(
        self,
        model: Model,
        *,
        dimensions: Sequence[int] = DECOMPOSITION_DIMENSIONS,
        field: PrimeField | None = None,
    ) -> None:
        """:meth:`StoreEntry.check_decomposition` on :attr:`basis` for every entry that has a decomposition."""
        for entry in self._entries.values():
            if entry.coefficients is not None:
                entry.check_decomposition(model, self._basis, dimensions=dimensions, field=field)

    def entry(self, name: str) -> StoreEntry:
        return self._entries[name]

    def entries(
        self,
        max_loop_order: int | None = None,
        roles: Iterable[Role] | None = None,
        bookkeeping: str | None = None,
        vertex: bool | None = None,
    ) -> list[StoreEntry]:
        """Entries with ``loop_order <= max_loop_order`` (all if ``None``), a role in ``roles`` (all if ``None``),
        if ``bookkeeping`` is given an entry of that bookkeeping or of both, and if ``vertex`` is given an entry with
        that ``vertex`` flag, in insertion order."""
        wanted = None if roles is None else {Role(r) for r in roles}
        return [
            e
            for e in self._entries.values()
            if (max_loop_order is None or e.loop_order <= max_loop_order)
            and (wanted is None or e.role in wanted)
            and (bookkeeping is None or e.bookkeeping in ("", bookkeeping))
            and (vertex is None or e.vertex is vertex)
        ]

    def __iter__(self):
        return iter(self._entries.values())

    def __len__(self) -> int:
        return len(self._entries)

    def loop_orders(self) -> list[int]:
        return sorted({e.loop_order for e in self._entries.values()})

    def tree_action(self) -> LocalFunctional:
        """The sum of the ``tree`` entries: the functional whose quadratic part defines the propagators."""
        out = LocalFunctional(self.fields)
        for e in self.entries(roles=[Role.TREE]):
            out = LocalFunctional.integrate(out + e.coefficient(0))
        return out

    def to_dict(self) -> dict:
        self._check()
        out: dict = {}
        if self._basis:
            out["basis"] = [r.to_dict() for r in self._basis.values()]
        out["entries"] = [e.to_dict() for e in self._entries.values()]
        if self.target != 1:
            out["target"] = self.target
        classes = self.remainder_classes
        if classes:
            out["remainder_classes"] = {n: [list(c) for c in cs] for n, cs in classes.items()}
        if self._driver_record:
            out["driver_record"] = self.driver_record
        return out

    @classmethod
    def from_dict(cls, model: Model, doc: Mapping) -> OrderStore:
        target = doc.get("target", 1)
        store = cls(model.fields, target=target)
        for d in doc.get("basis", ()):
            store.add_basis(BasisRecord.from_dict(d))
        for d in doc["entries"]:
            store.add(StoreEntry.from_dict(model.fields, d))
        for name, classes in doc.get("remainder_classes", {}).items():
            store.record_classes(name, classes)
        record = doc.get("driver_record")
        if record is not None:
            store.set_driver_record(record)
        return store

    def to_json(self) -> str:
        return json.dumps(self.to_dict(), indent=1)

    @classmethod
    def from_json(cls, model: Model, text: str) -> OrderStore:
        return cls.from_dict(model, json.loads(text))


def tree_store(model: Model, brst=None) -> OrderStore:
    """The order-0 store: ``S0`` (role ``tree``) and ``Delta1`` = ``s S_0`` (role ``breaking``), from
    :class:`hepkit_renorm.brst.BRST` (``brst`` may be passed to reuse its cached objects)."""
    from .brst import BRST

    b = brst if brst is not None else BRST(model)
    store = OrderStore(model.fields)
    store.add(
        StoreEntry(
            "S0",
            0,
            Role.TREE,
            {0: b.action},
            "tree-level action S_0 = classical + gauge fixing + ghosts + BRST sources",
        )
    )
    store.add(StoreEntry("Delta1", 0, Role.BREAKING, {0: b.breaking}, "tree-level breaking Delta_1 = s S_0"))
    return store
