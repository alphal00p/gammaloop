"""The two-loop toy of report 02_method sec:m-beyond as a package model and order store (scout_toy 4.1).

Model (:func:`toy_model`, the spec route): ``gauge X = U(1)`` (it only provides the ghost ``gh_X``, the antighost
``agh_X`` and their free propagator; nothing is charged), four real massless gauge singlets ``E, F, H, S`` and the
parameters ``gF, gA, gB, gD``. The spec cannot express cubic singlet vertices, so the toy's vertices are store
entries (:func:`tree_store`):

- ``S0`` (role ``tree``) = ``BRST(model).action`` plus the cubic vertices ``gF F H H`` (D: the end of the bubble),
  ``gA S dE.dF`` (A: the ``k.p`` vertex, ``E`` external) and ``gB agh_X gh_X S`` (B: closes the ghost line);
- ``DeltaToy`` (role ``breaking``, order 0) = ``gD ghat(mu, nu) gh_X H d_mu d_nu H`` (C: the toy's ghost-number-1
  hatted breaking; ad hoc, not ``s S_0``: the toy is not a BRST model).

The parameters are dimensionless pure numbers for the ``T`` grading (scout_toy 4.4): the families are built with
``parameters={}`` (:func:`families`), so that the actual dimensions of the rules are those of their fields and
momenta (A 5, B 3, D 3, C 5) and the subgraph and the two-loop graph have degree 2. They do not appear in a
renormalisable ``S_0``, so the parameter space cannot grade them: they are fixed at the rational values
:data:`VALUES` (:func:`context`).

Order 1 (:func:`derive_order1`): the class ``(F, gh_X)`` holds the subgraph ``gamma`` (the ``H H`` bubble between
``D`` and ``C``). Its data come from :class:`~hepkit_renorm.loops.OneLoopBackend` (rule alpha, ``T <= omega``)
through :class:`~hepkit_renorm.loopdata.ResolvedLoopData`; ``N0`` is
:func:`~hepkit_renorm.loopdata.localise` of ``Readout.pole(1)`` and ``P N1`` of ``Readout.finite()`` on physical
samples in four dimensions (as the driver reads ``X_1``), both on the candidates of the class
(:func:`~hepkit_renorm.bases.candidates`, reduced). The toy has no Slavnov-Taylor solve; its restoring counterterm
is the four-dimensional ghost-number-0 functional ``DeltaS1 = r gbar(mu, nu) X_mu d_nu F`` whose ``b`` is ``-P N1``
(``b X_mu = d_mu gh_X``; ``r`` read off the localised ``P N1``, the identity asserted). With it the entries are
written exactly as :func:`hepkit_renorm.orders.order_entries` writes them (loop factor ``1/(16 pi^2)``, ``pi``
symbolic), on the class of the subgraph:

- ``bd_deltaS1`` (``breaking``, A) at ``eps^-1``: ``-N0`` (the toy has no ``deltaS1`` of ghost number 0 whose
  ``b_d`` it would be: ``-N0/eps`` is the ghost-number-1 pole counterterm itself);
- ``bd_DeltaS1`` (``breaking``, A): ``b_d DeltaS1 = -P N1``, barred;
- ``hatDelta1`` (``breaking``, B): eq:m-LP, ``Evan[N1] + Evan b_d DeltaS1`` with ``Evan[N1] =``
  :func:`~hepkit_renorm.matching.match_remainder` (``N1 - V_X`` with ``X = -b DeltaS1``, on the evanescent basis)
  and ``Evan b_d DeltaS1 = 0``: ``Evan N1``, hatted.

``DeltaS1`` itself is not stored (the toy has no ``DeltaS1`` vertex, so no class (b) at order 2; scout_toy 3.1).
:func:`dummy_delta_s1` is a ghost-number-0 ``deltaS1`` with every two-point structure of the toy fields and ``F H
H``; it exists only to show that ghost-number-0 counterterms enter no graph of the class ``(E, gh_X)``.

Every stored entry is written in the coordinates of its objects: hatted objects hatted (``ghat``), barred objects
barred (``gbar``), never "full minus barred" (``MODEL_REPRESENTATION.md`` 1.4, ``GENERAL_BOOKKEEPING.md`` 2.5); the
package's rule derivation splits a full metric into barred plus hatted and cannot see the difference, the GammaLoop
route inserts a full metric as full (``test_toy_order1.py``, the stored-form tests). Units, constants and the map to
the oracle's and the engine's keys: :mod:`toy_two_loop`, section "Conventions".

The store is the report's bookkeeping B at order 1 (the entries of :func:`hepkit_renorm.orders.order_entries` as of
``1f608756a``), not a B\\* store (``GENERAL_BOOKKEEPING.md``): no target header, no ``(1, 0)`` record of
``hatDelta*^(1)`` (zero here: no key with ``r - k = 1`` and no ``eps^1`` tree term), no ``E^(1)`` records (zero on
every ghost-number-0 class of the toy: ``S0`` has no hatted object), no ``DeltaS1`` entry, a dummy in place of a real
ghost-number-0 ``deltaS1``, no ``Lambda_1`` / ``deltaS1_eta`` auxiliaries. For the order-2 graphs of ``(E, gh_X)`` at
target 2 the two are equivalent (GB 3.1: ``E^(1) = 0``, the keys of the subgraph are exactly ``(0, 1)``, ``(1, 1)``,
no positive-power tree term), so ``hatDelta1`` is ``hatDelta*^(1)[0]``. A B\\* store of the toy at target 3 comes from
the package ``remainders``, not from this fixture.
"""

from __future__ import annotations

import functools
from dataclasses import dataclass
from fractions import Fraction
from math import floor

from hepkit_renorm import model_from_dict
from hepkit_renorm import tensors as tn
from hepkit_renorm.bases import BasisElement, Reducer, candidates
from hepkit_renorm.brst import BRST
from hepkit_renorm.class_results import ClassComputer
from hepkit_renorm.classes import dimension_bound
from hepkit_renorm.diagrams import graph_propagators, store_families
from hepkit_renorm.exact import default_field
from hepkit_renorm.fingerprint import Fingerprinter
from hepkit_renorm.functional import Density, LocalFunctional, Occurrence
from hepkit_renorm.laurent import Readout
from hepkit_renorm.loopdata import LocalForm, ResolvedLoopData, localise
from hepkit_renorm.matching import OrderContext, RemainderResult, match_remainder
from hepkit_renorm.orders import loop_factor, prune
from hepkit_renorm.spec import Model
from hepkit_renorm.store import OrderStore, Role, StoreEntry

TOY_DOC = {
    "name": "toy_two_loop",
    "gauge": {"X": {"group": "U(1)", "coupling": "e"}},
    "scalars": {n: {"complex": False} for n in ("E", "F", "H", "S")},
    "parameters": {"gF": {}, "gA": {}, "gB": {}, "gD": {}},
    "gauge_fixing": {"kind": "linear_covariant", "xi": "xi"},
}
"""The spec of the toy (scout_toy 4.1)."""

GHOST, ANTIGHOST = "gh_X", "agh_X"
SUBGRAPH_CLASS = ("F", GHOST)
"""The class of the one-loop subgraph ``gamma`` (order 1)."""
TOY_CLASS = ("E", GHOST)
"""The class of the two-loop toy graph (order 2)."""

VALUES = {"gF": Fraction(2), "gA": Fraction(3), "gB": Fraction(5), "gD": Fraction(7), "e": Fraction(1), "xi": 1}
"""The fixed parameter values (module docstring); ``e`` enters no graph, ``xi = 1`` is Feynman gauge."""

FIT_DIMENSION = 6
"""The dimension of the external samples of the unprojected fits (``D > 4``: hatted components non-zero)."""


@functools.lru_cache(maxsize=None)
def toy_model() -> Model:
    """The toy model (module docstring)."""
    return model_from_dict(TOY_DOC)


def _labels(n: int):
    return [tn.fresh(tn.LORENTZ) for _ in range(n)]


def tree_store(model: Model, brst: BRST, *, breaking: bool = True) -> OrderStore:
    """The order-0 store of the toy: ``S0`` with the three cubic vertices and the breaking ``DeltaToy`` (left out
    with ``breaking=False``: then the class ``(E, gh_X)`` has at order 2 only the graphs of the order-1 entries)."""
    tab = model.fields
    g = {n: model.param(n) for n in ("gF", "gA", "gB", "gD")}
    mu, nu = _labels(2)
    cubic = (
        Density.monomial(tab, g["gF"], Occurrence("F"), Occurrence("H"), Occurrence("H"))
        + Density.monomial(tab, g["gA"], Occurrence("S"), Occurrence("E", (), (mu,)), Occurrence("F", (), (mu,)))
        + Density.monomial(tab, g["gB"], Occurrence(ANTIGHOST), Occurrence(GHOST), Occurrence("S"))
    )
    delta = Density.monomial(
        tab, g["gD"] * tn.HEADS["ghat"](mu, nu), Occurrence(GHOST), Occurrence("H"), Occurrence("H", (), (mu, nu))
    )
    store = OrderStore(tab)
    store.add(
        StoreEntry(
            "S0", 0, Role.TREE, {0: brst.action + LocalFunctional.integrate(cubic)}, "S_0 + the toy's cubic vertices"
        )
    )
    if breaking:
        store.add(
            StoreEntry(
                "DeltaToy",
                0,
                Role.BREAKING,
                {0: LocalFunctional.integrate(delta)},
                "the toy breaking gh_X H ghat dd H",
            )
        )
    return store


def families(model: Model, store: OrderStore, order: int, bookkeeping: str = "B", *, form: str = "forest"):
    """:func:`~hepkit_renorm.diagrams.store_families` with dimensionless parameters (module docstring)."""
    return store_families(model, store, order, bookkeeping, form=form, parameters={})


def computer(model: Model, store: OrderStore, order: int, bookkeeping: str = "B", *, form: str = "forest"):
    """A :class:`~hepkit_renorm.class_results.ClassComputer` on the toy's families (one-loop back-end)."""
    return ClassComputer(
        model,
        store,
        order,
        families=families(model, store, order, bookkeeping, form=form),
        propagators=graph_propagators(model, store),
        bookkeeping=bookkeeping,
        form=form,
    )


def context(model: Model, brst: BRST, values: dict | None = None) -> OrderContext:
    """The order-1 context of the toy, every parameter fixed at :data:`VALUES` (or at ``values``)."""
    return OrderContext(model, 1, brst=brst, fixed=VALUES if values is None else values)


def class_elements(ctx: OrderContext, cls: tuple[str, ...], *, hats: bool) -> list[BasisElement]:
    """Independent candidates of a class at every momentum degree up to the dimension bound
    (:func:`~hepkit_renorm.bases.candidates`): the four-dimensional ones, and with ``hats`` also the hatted ones
    (hatted derivatives and field components), reduced by the exact rank of fingerprints in ``D = 6, 8`` jointly, as
    :func:`~hepkit_renorm.matching.evanescent_basis` reduces its hatted candidates."""
    model = ctx.model
    ghost = sum(model.fields[n].ghost_number for n in cls)
    dim = sum((model.fields[n].dimension for n in cls), Fraction(0))
    cands = []
    for hatted in (False, True) if hats else (False,):
        for degree in range(floor(dimension_bound(model, ghost) - dim) + 1):
            for mono in candidates(model, cls, degree, hats=hatted, hatted_fields=hatted):
                f = LocalFunctional.integrate(Density.from_monomials(model.fields, [mono]))
                if not f.is_zero():
                    cands.append((degree, "hatted" if hatted else "four-dimensional", f))
    fps = [Fingerprinter(model, default_field(), D, seed=ctx.seed) for D in (6, 8)]
    reducer = Reducer([(fp, fp.samples(list(cls), len(cands) + ctx.margin, salt=41)) for fp in fps])
    kept = [c for c in cands if reducer.offer(c[2])]
    return [
        BasisElement(f"T{k + 1}[{' '.join(cls)}]", f, tuple(cls), (tuple(cls),), degree, kind, str(f.expr))
        for k, (degree, kind, f) in enumerate(kept)
    ]


@dataclass
class Order1:
    """What the order-1 step of the toy derives on the class of the subgraph (module docstring)."""

    model: Model
    brst: BRST
    context: OrderContext
    data: ResolvedLoopData
    n0: LocalForm
    """``localise(Readout.pole(1))``: ``N0`` (``V_F = c[0, 1]``), unprojected, in ``D = 6``."""
    n1: LocalForm
    """``localise(Readout.kf(1, 1))``: ``N1`` (``V_F = c[1, 1]``), unprojected, in ``D = 6``."""
    pn1: LocalForm
    """``localise(Readout.finite(), physical=True)`` in four dimensions on four-dimensional elements: ``P N1``."""
    restoring: LocalFunctional
    """The toy's ``DeltaS1`` (four-dimensional, ``b DeltaS1 = -P N1``)."""
    remainder: RemainderResult
    """``match_remainder``: ``Evan[N1]`` on the evanescent basis of the class."""
    entries: list[StoreEntry]
    """``bd_deltaS1``, ``bd_DeltaS1``, ``hatDelta1`` (module docstring)."""

    def entry(self, name: str) -> StoreEntry:
        return next(e for e in self.entries if e.name == name)


def restoring_functional(ctx: OrderContext, pn1: LocalForm) -> LocalFunctional:
    """The toy's ``DeltaS1 = r gbar(mu, nu) X_mu d_nu F`` with ``b DeltaS1 = -P N1``: ``P N1`` is ``r gbar(mu, nu)
    gh_X d_mu d_nu F`` on its class, and ``b`` of ``gbar X_mu d_nu F`` is ``gbar d_mu gh_X d_nu F = -gbar gh_X d_mu
    d_nu F`` after integration by parts. Raises ``ValueError`` if the localised ``P N1`` has another structure (the
    identity ``b DeltaS1 = -P N1`` itself is asserted by the tests)."""
    model = ctx.model
    tab = model.fields
    mu, nu = _labels(2)
    gbar = tn.HEADS["gbar"]
    unit = LocalFunctional.integrate(
        Density.monomial(tab, gbar(mu, nu), Occurrence(GHOST), Occurrence("F", (), (mu, nu)))
    )
    used = [e for e in pn1.elements if pn1.coefficients.get(e.name)]
    if len(used) != 1 or not (used[0].functional - unit).is_zero():
        raise ValueError(f"P N1 is not a multiple of gbar gh_X dd F: {[e.origin for e in used]}")
    r = ctx.space.expression(pn1.coefficients[used[0].name])
    structure = Density.monomial(tab, gbar(mu, nu), Occurrence("X", (mu,)), Occurrence("F", (), (nu,)))
    return LocalFunctional.integrate(structure.scale(r))


def derive_order1(*, processes: int = 1, values: dict | None = None) -> Order1:
    """The order-1 step of the toy on the class ``(F, gh_X)`` (module docstring), the parameters at :data:`VALUES`
    or at ``values`` (a dict like :data:`VALUES`)."""
    model = toy_model()
    brst = BRST(model)
    store = tree_store(model, brst)
    ctx = context(model, brst, values)
    data = ResolvedLoopData(computer(model, store, 1), ctx.space, processes=processes)
    hatted = class_elements(ctx, SUBGRAPH_CLASS, hats=True)
    four = class_elements(ctx, SUBGRAPH_CLASS, hats=False)
    cls = [SUBGRAPH_CLASS]
    n0 = localise(ctx, data, Readout.pole(1), hatted, cls, dimension=FIT_DIMENSION, complex_values=True)
    n1 = localise(ctx, data, Readout.kf(1, 1), hatted, cls, dimension=FIT_DIMENSION, complex_values=True)
    pn1 = localise(ctx, data, Readout.finite(), four, cls, dimension=4, physical=True, complex_values=True)
    restoring = restoring_functional(ctx, pn1)
    remainder = match_remainder(ctx, data, restoring, cls)
    lf = loop_factor(1)

    def scaled(f: LocalFunctional) -> LocalFunctional:
        return LocalFunctional.integrate(f.scale(lf))

    bd_delta = prune(model, LocalFunctional.integrate(brst.b_d(restoring)))
    evan = LocalFunctional.integrate(brst.b_d(restoring)).evanescent(model.simplifier())
    hat = prune(model, LocalFunctional.integrate(remainder.functional() + evan))
    entries = [
        StoreEntry(
            "bd_deltaS1",
            1,
            Role.BREAKING,
            {-1: scaled(LocalFunctional.integrate(n0.functional(ctx).scale(-1)))},
            "the toy's ghost-number-1 pole counterterm -N0/eps (insertion of bookkeeping A)",
            "A",
        ),
        StoreEntry(
            "bd_DeltaS1",
            1,
            Role.BREAKING,
            {0: scaled(bd_delta)},
            "b_d DeltaS1 = -P N1 (insertion of bookkeeping A)",
            "A",
        ),
        StoreEntry(
            "hatDelta1",
            1,
            Role.BREAKING,
            {0: scaled(hat)},
            "evanescent remainder Evan N1 (eq:m-LP; insertion of bookkeeping B)",
            "B",
        ),
    ]
    return Order1(model, brst, ctx, data, n0, n1, pn1, restoring, remainder, entries)


def dummy_delta_s1(model: Model) -> StoreEntry:
    """A ghost-number-0 ``deltaS1`` (``ct_singular``, ``eps^-1``) with every two-point structure of the toy fields
    and ``F H H`` (module docstring)."""
    tab = model.fields
    (a,) = _labels(1)
    two = Density(tab, 0)
    for n in ("E", "F", "H", "S"):
        two = two + Density.monomial(tab, 1, Occurrence(n), Occurrence(n, (), (a, a)))
        two = two + Density.monomial(tab, 1, Occurrence(n), Occurrence(n))
    two = two + Density.monomial(tab, 1, Occurrence(ANTIGHOST), Occurrence(GHOST, (), (a, a)))
    two = two + Density.monomial(tab, 1, Occurrence("F"), Occurrence("H"), Occurrence("H"))
    return StoreEntry("deltaS1", 1, Role.CT_SINGULAR, {-1: LocalFunctional.integrate(two)}, "dummy deltaS1 of the toy")


def order1_store(order1: Order1) -> OrderStore:
    """The store after order 1: ``S0``, ``DeltaToy``, the three entries of :func:`derive_order1` and the dummy
    ``deltaS1``."""
    store = tree_store(order1.model, order1.brst)
    for entry in order1.entries:
        store.add(entry)
    store.add(dummy_delta_s1(order1.model))
    return store
