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
local functional over the model's fields that is free of ``epsilon`` and is meant to be free of ``eta`` (the powers
of the tag are the key's ``r``), so that the fingerprinter, the zero tests and the matching need no value for
``eta``: the fingerprinter has no value for :data:`EVANESCENT_TAG` and raises ``KeyError`` on a coefficient that
contains it. (The constructor does not refuse such a coefficient yet: some writer tests still use one as a stand-in.)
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

Serialisation: :meth:`OrderStore.to_dict` stores every coefficient as the canonical Symbolica string of its
density, under the key ``"e"`` for ``r = 0`` and ``"r,e"`` otherwise (e.g. ``"-1"``, ``"2,0"``, ``"1,-1"``);
``"vertex"`` is written only when it is ``False`` and ``"target"`` only when it is not 1, so a one-loop store is
written byte for byte as before. :meth:`OrderStore.from_dict` restores it exactly over the fields of the model and
accepts only the canonical spelling of a key, so the key spelling is unique and the output canonical; explicitly
written default values (``"target": 1``, ``"vertex": true``, ``"bookkeeping": ""``) are read and not written back.
"""

from __future__ import annotations

import json
import re
from collections.abc import Iterable, Iterator, Mapping
from dataclasses import dataclass, field
from enum import Enum

from symbolica import Expression, S

from .fields import FieldTable
from .functional import LocalFunctional
from .spec import Model

__all__ = [
    "EVANESCENT_TAG",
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
    """The coefficients of an entry, keyed by :data:`LaurentKey` in ascending ``(r, e)`` order (read-only).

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
    """

    name: str
    loop_order: int
    role: Role
    laurent: Mapping[LaurentKey | int, LocalFunctional]
    description: str = ""
    bookkeeping: str = ""
    vertex: bool = True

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
        object.__setattr__(self, "laurent", LaurentCoefficients(items))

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
        return cls(
            doc["name"],
            int(doc["loop_order"]),
            Role(doc["role"]),
            laurent,
            doc.get("description", ""),
            doc.get("bookkeeping", ""),
            vertex,
        )


@dataclass
class OrderStore:
    """The entries of all orders computed so far, in insertion order (names are unique).

    ``target``: the target order ``T`` the entries were computed for: the depth of the bookkeeping-B* remainders
    (keys ``(n, 0)``, ``n <= T - L``) and of the auxiliary entries depends on it, so a store written for ``T`` is
    truncated for any higher target. 1 for a one-loop run; checked on construction and again on writing."""

    fields: FieldTable
    _entries: dict[str, StoreEntry] = field(default_factory=dict)
    target: int = 1

    def __post_init__(self) -> None:
        self._check_target()

    def _check_target(self) -> None:
        if not _is_int(self.target) or self.target < 1:
            raise ValueError(f"the target order of a store is an integer >= 1, got {self.target!r}")

    def add(self, entry: StoreEntry) -> None:
        if entry.name in self._entries:
            raise ValueError(f"duplicate store entry {entry.name!r}")
        if entry.fields is not self.fields:
            raise ValueError(f"entry {entry.name!r} lives over another field table")
        self._entries[entry.name] = entry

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
        self._check_target()
        out: dict = {"entries": [e.to_dict() for e in self._entries.values()]}
        if self.target != 1:
            out["target"] = self.target
        return out

    @classmethod
    def from_dict(cls, model: Model, doc: Mapping) -> OrderStore:
        target = doc.get("target", 1)
        store = cls(model.fields, target=target)
        for d in doc["entries"]:
            store.add(StoreEntry.from_dict(model.fields, d))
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
