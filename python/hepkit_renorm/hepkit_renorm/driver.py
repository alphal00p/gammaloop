"""The order loop of the recipe from a model specification to the renormalised model (report 02_method
sec:m-algorithm steps 1-10, sec:m-beyond), with a run report.

:func:`renormalise` takes a :class:`~hepkit_renorm.spec.Model` (or a specification file) and a target loop order
and runs, for ``l = 1 .. order``:

====  =====================  ===========================================================================================
step  name                   what is computed (module)
====  =====================  ===========================================================================================
1     ``action``             ``S_0``, ``s``, the sources, ``Delta_1 = s S_0`` (:mod:`~hepkit_renorm.brst`); checks
                             ``ST(S_0) = Delta_1`` and that ``Delta_1`` is evanescent
2     ``tree_model``         the tree-level regularised model file (:func:`~hepkit_renorm.output.tree_model`),
                             loaded in HepKIT
3     ``classes``            the leg classes of ghost number 0, 1, 2 (:mod:`~hepkit_renorm.classes`)
4     ``bases``              ``Q``, ``N`` and the d-dimensional singular basis (:mod:`~hepkit_renorm.bases`)
5     ``graphs``             the graphs of every class of ghost number 0 and 1 from the order store
                             (:mod:`~hepkit_renorm.diagrams`)
6     ``poles``              ghost-number-0 poles from the graphs (``D = 6``, full spinors), resolved in the parameters
                             and matched onto the singular basis (:func:`~hepkit_renorm.loopdata.localise`), then the
                             singular counterterm, renormalisation constants, evanescent part, closure
                             (:func:`~hepkit_renorm.matching.match_singular`); beta functions and anomalous dimensions
7     ``pole_identity``      ghost-number-1 poles from the graphs against ``-V_{b_d deltaS}`` on every class
                             (:func:`~hepkit_renorm.matching.pole_identity`)
8     ``breaking``           ``P N1`` of the ghost-number-1 classes (``D = 4``, physical spinors) matched onto ``N``:
                             ``X_l``; ``b X_l = 0`` and the anomaly analysis (:func:`~hepkit_renorm.matching.
                             match_breaking`)
9     ``restoring``          ``b DeltaS^(l) = -X_l`` with the normalisation conditions (:mod:`~hepkit_renorm.st_solve`)
10    ``store``, ``model``   the order store entries of order ``l`` (:mod:`~hepkit_renorm.orders`) and the renormalised
                             model file (:func:`~hepkit_renorm.orders.counterterm_model`), loaded in HepKIT
====  =====================  ===========================================================================================

Nothing in the loop is specific to a model or to ``l = 1``: the classes, bases, graphs, signs, supports and
normalisation sets are derived; the store holds the entries of every order (the families of the graphs of order
``l`` are the entries of loop order ``< l``). What exists only at one loop is reported by
:func:`missing_for_order` and raises :class:`OrderNotSupported` before any computation.

Outputs (in ``RunOptions.output``)
----------------------------------
* ``<name>_tree.json``: the tree-level regularised model (HepKIT JSON, Feynman gauge);
* ``<name>_renormalised.json``: the renormalised model (tree level, counterterms ``deltaS^(L)``, ``DeltaS^(L)``,
  breaking insertions; :mod:`~hepkit_renorm.output` describes the encoding);
* ``<name>_store.json``: the order store (exact, :meth:`~hepkit_renorm.store.OrderStore.from_json`);
* ``<name>_order_data.json``: per order the matched loop data as exact local functionals (:data:`ORDER_DATA`);
* ``run_report.json`` and ``run_report.txt``: what was computed, every check with its result, the results
  (constants, beta functions, evanescent coefficients, ``X_l`` on ``N``, ``r_alpha`` on ``Q``, existence
  conditions) and the timings (:class:`RunReport`);
* ``<name>_summary.txt``: the results of every order alone, readable (:meth:`RunReport.summary`): constants, beta
  functions and anomalous dimensions (flavour tensors written as sums over their structures), the evanescent
  coefficients and the non-zero ``r_alpha`` with the operators they multiply;
* with ``RunOptions.mass_basis`` (models with flavour matrices only): ``<name>_tree_mass_basis.json`` and
  ``<name>_renormalised_mass_basis.json``, the same models with the flavour matrices in the mass-basis
  parametrisation (:func:`~hepkit_renorm.output.mass_basis`; for the Standard Model ``y_u``, ``y_e`` diagonal and
  ``y_d = V diag`` with ``V`` the CKM matrix in the standard parametrisation), an output restriction only.

Flavour (models with flavour matrices, DESIGN.md)
-------------------------------------------------
Flavour stays symbolic in every step: the classes, graphs and bases are those of the multiplets, a basis element or a
graph carries a flavour structure (a word in the matrices, traces), and the results are flavour tensors. Constants,
beta functions and anomalous dimensions are reported as ``{structure: coefficient}`` (``"1"`` the trivial structure;
:meth:`~hepkit_renorm.matching.SingularResult.matrices`); without flavour matrices they stay scalar strings. The run
adds the checks of DESIGN.md sec. 13 (V9) that do not depend on the model: the spurion covariance of every entry of
order ``l`` and of ``X_l`` (:func:`~hepkit_renorm.flavour_checks.covariance`) and, with ``RunOptions.reference`` (a
finished run of the same specification with one generation), the reduction on diagonal matrices to the sum over the
families (:func:`~hepkit_renorm.flavour_checks.diagonal_reduction`). The gauge anomaly tensor is checked for every
model. Model-specific checks (the literature beta functions of the Standard Model) are tests on the outputs
(``tests/test_driver_flavour.py``).

The per-graph cache (:class:`~hepkit_renorm.class_results.ResultCache`) is ``RunOptions.cache`` (default
``<output>/graph_cache``): a rerun with the same model reuses every graph value.

Loop back-ends
--------------
The graphs of every order are evaluated by the loop back-end named by ``RunOptions.loop_backend`` (command line
``--loop-backend``), one of :data:`LOOP_BACKEND_NAMES`:

* ``"python"`` (the default): :class:`~hepkit_renorm.loops.OneLoopBackend`, the package's own one-loop back-end;
* ``"gammaloop"``: GammaLoop's UV forest through its command-line binary ``RunOptions.gammaloop`` (``--gammaloop``).

A name is usable only once a factory is registered under it (:data:`LOOP_BACKENDS`,
:func:`register_loop_backend`). Only ``"python"`` is registered by the driver itself; the module of another name
(:data:`LOOP_BACKEND_MODULES`; ``"gammaloop"``: ``hepkit_renorm.gammaloop_backend``) registers its back-end when it
is imported, and :func:`loop_backend_factory` imports it on first use when it exists, so the command line needs no
import of its own. A run that names a back-end with neither a registration nor a module is refused by that name
(:class:`RunOptionsError`) before any computation, as is ``RunOptions.gammaloop`` with a back-end other than
``"gammaloop"``. The factory builds the back-end of each order ``l`` from the model, the order store (entries of
order ``< l``), ``l`` and the options; the step ``graphs`` of the run report names the back-end and its
:attr:`~hepkit_renorm.backend.LoopBackend.cache_id` (the identity in the cache keys). Choosing ``"python"``
explicitly gives the same outputs as the default.

Units and conventions of the results: the report's. Renormalisation constants ``delta Z_Phi`` and ``delta p``
without the factor ``(1/(16 pi^2))^l / eps`` (bare ``Phi_0 = Z^(1/2) Phi``, ``p_0 = mu^(w_p eps) (p + delta p)``,
``w_p`` the derived loop weight); ``beta_p = mu dp/dmu = sum_l 2 l delta p^(l) / (16 pi^2)^l`` and ``gamma_Phi =
(1/2) mu d ln Z_Phi / d mu = -sum_l l delta Z_Phi^(l) / (16 pi^2)^l`` (leading poles; the coefficients are given in
units of ``(1/(16 pi^2))^l``); ``X_l`` and ``r_alpha`` in units of ``(1/(16 pi^2))^l``.
"""

from __future__ import annotations

import functools
import importlib
import importlib.util
import json
import os
import platform
import time
from collections.abc import Callable
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
from symbolica import Expression

from .backend import LoopBackend
from .brst import BRST
from .class_results import ClassComputer, ResultCache
from .classes import leg_classes
from .exact import default_field
from .fingerprint import is_zero
from .flavour_checks import FlavourCheck, covariance, diagonal_reduction, reference_mismatch
from .functional import LocalFunctional
from .loopdata import ResolvedLoopData, localise, recorded
from .loops import OneLoopBackend
from .matching import (
    BREAKING,
    POLE,
    FunctionalData,
    MatchingError,
    OrderContext,
    anomalous_dimensions,
    beta_functions,
    feynman_gauge,
    match_breaking,
    match_singular,
    pole_identity,
)
from .orders import OrderResult, counterterm_model, loop_factor, update_store
from .output import WriterOptions, mass_basis, tree_model
from .parametric import Polynomial
from .spec import Model, builtin_model, load_model
from .st_solve import AnomalyError, ExistenceError, solve_restoring, standard_normalisation
from .store import LaurentKey, OrderStore, Role, StoreEntry, tree_store

__all__ = [
    "LOOP_BACKENDS",
    "LOOP_BACKEND_MODULES",
    "LOOP_BACKEND_NAMES",
    "ORDER_DATA",
    "Check",
    "LoopBackendFactory",
    "OrderNotSupported",
    "ReferenceRun",
    "RunOptions",
    "RunOptionsError",
    "RunReport",
    "RunResult",
    "Step",
    "flavour_checks",
    "loop_backend_factory",
    "missing_for_order",
    "register_loop_backend",
    "renormalise",
    "resolve_model",
]


ORDER_DATA = (
    "per order l: C with deltaS^(l) = (1/(16 pi^2))^l C / eps (from the ghost-number-0 poles) and X_l in "
    "units of (1/(16 pi^2))^l (from P N1 of the ghost-number-1 classes), as canonical Symbolica strings of "
    "their densities: LocalFunctional(model.fields, Expression.parse(s), _canonical=True)"
)


class OrderNotSupported(NotImplementedError):
    """The target order needs pieces that are not implemented (:func:`missing_for_order`)."""


class RunOptionsError(ValueError):
    """The options cannot apply to the model (raised before any computation)."""


def missing_for_order(order: int) -> list[str]:
    """What the order loop lacks at loop order ``order`` (empty for ``order = 1``)."""
    if order <= 1:
        return []
    return [
        (
            "a loop back-end for L >= 2 loops (OneLoopBackend refuses L != 1; the LoopBackend interface and the "
            "l-loop graph enumeration with counterterm insertions exist)"
        ),
        (
            "the subtraction of subdivergences (forest of divergent subgraphs, loops.divergent_subgraphs, and the "
            "R-bar operation are not applied)"
        ),
        (
            "the readout of graphs with L < l loops (counterterm insertions) in units (i/(16 pi^2))^l and of the "
            "general Laurent coefficients c[r, k] (ResolvedLoopData reads N0 = c[0, 1], N1 = c[1, 1])"
        ),
        (
            "the quadratic Slavnov-Taylor pieces [S_q(C)]^(L) of the order-l breaking Delta^[l] (not built into the "
            "store)"
        ),
        (
            "the bookkeeping-B remainder hatDelta^(L) on every class (matching.match_remainder exists, is run on "
            "request only and was validated on two classes)"
        ),
    ]


# ---------------------------------------------------------------------------------------------- options and report
@dataclass
class RunOptions:
    """Options of :func:`renormalise`.

    ``output``: directory of the outputs; ``cache``: per-graph cache directory (default ``<output>/graph_cache``,
    ``False`` for none); ``processes``: forked workers for the graph evaluation; ``normalisation``: ``"full"`` or
    ``"minimal"`` (:func:`~hepkit_renorm.st_solve.standard_normalisation`); ``fermion_kinetic``: the
    representative with fermion kinetic counterterms; ``fallback``: relax a normalisation condition that admits no
    solution; ``pole_identity``: check the ghost-number-1 poles (the most expensive loop pass); ``cohomology``: the
    dimension of the cohomology of ``b`` on ``N`` (slow); ``schema``: of the written model; ``seed``: of every
    random choice (samples, points); ``name``: base name of the files (default: the model name); ``mass_basis``:
    also write the models in the mass-basis parametrisation of the flavour matrices (models with flavour matrices
    only); ``reference``: the output directory of a finished run of the same specification with one generation
    (its ``run_report.json`` names the model), against which the results are checked on diagonal flavour matrices
    (module docstring, 'Flavour'); ``loop_backend``: the name of the loop back-end, one of
    :data:`LOOP_BACKEND_NAMES` with a registered back-end (module docstring, 'Loop back-ends'); ``gammaloop``: the
    GammaLoop command-line binary of the back-end ``"gammaloop"`` (refused with any other back-end)."""

    output: Path | str = "renormalised"
    order: int = 1
    cache: Path | str | bool | None = None
    processes: int = field(default_factory=lambda: os.cpu_count() or 1)
    normalisation: str = "full"
    fermion_kinetic: bool = False
    fallback: bool = True
    pole_identity: bool = True
    cohomology: bool = False
    schema: str = "v1"
    seed: int = 0
    name: str | None = None
    mass_basis: bool = False
    reference: Path | str | None = None
    loop_backend: str = "python"
    gammaloop: Path | str | None = None
    log: Callable[[str], None] | None = None


# ---------------------------------------------------------------------------------------------- loop back-ends
LoopBackendFactory = Callable[[Model, OrderStore, int, "RunOptions"], LoopBackend]
"""Builds the loop back-end of order ``l``: ``factory(model, store, l, options)`` (module docstring, 'Loop
back-ends')."""

LOOP_BACKEND_NAMES = ("python", "gammaloop")
"""The names a run may give as ``RunOptions.loop_backend`` (the choices of ``--loop-backend``)."""


def _python_backend(model: Model, store: OrderStore, order: int, options: RunOptions) -> LoopBackend:
    return OneLoopBackend()


LOOP_BACKENDS: dict[str, LoopBackendFactory] = {"python": _python_backend}
"""The registered back-ends by name (:func:`register_loop_backend`); a name of :data:`LOOP_BACKEND_NAMES` without an
entry here is refused unless its module (:data:`LOOP_BACKEND_MODULES`) registers one when imported."""

LOOP_BACKEND_MODULES: dict[str, str | None] = {"python": None, "gammaloop": "hepkit_renorm.gammaloop_backend"}
"""The module of each name that registers its back-end on import (:func:`register_loop_backend` at module level);
:func:`loop_backend_factory` imports it when the name is not registered yet and the module exists (``None``: the
driver registers the back-end itself)."""


def _module_exists(module: str) -> bool:
    try:
        return importlib.util.find_spec(module) is not None
    except ModuleNotFoundError:  # a parent package is missing
        return False


def register_loop_backend(name: str, factory: LoopBackendFactory) -> None:
    """Register ``factory`` under ``name``, one of :data:`LOOP_BACKEND_NAMES` that has no back-end yet (a registered
    back-end is never replaced silently: :class:`ValueError`)."""
    if name not in LOOP_BACKEND_NAMES:
        raise ValueError(f"unknown loop back-end name {name!r}; the names are {list(LOOP_BACKEND_NAMES)}")
    if name in LOOP_BACKENDS:
        raise ValueError(f"a loop back-end is already registered under {name!r}")
    LOOP_BACKENDS[name] = factory


def loop_backend_factory(options: RunOptions) -> LoopBackendFactory:
    """The factory of ``options.loop_backend``, importing the name's module (:data:`LOOP_BACKEND_MODULES`) first when
    the name is not registered and the module exists; :class:`RunOptionsError` for an unknown name, a name without a
    registered back-end after that, or ``options.gammaloop`` with a back-end other than ``"gammaloop"``."""
    name = options.loop_backend
    if name not in LOOP_BACKEND_NAMES:
        raise RunOptionsError(f"unknown loop back-end {name!r}; the names are {list(LOOP_BACKEND_NAMES)}")
    module = LOOP_BACKEND_MODULES.get(name)
    if name not in LOOP_BACKENDS and module is not None and _module_exists(module):
        importlib.import_module(module)  # registers the back-end; an error inside the module is not masked
        if name not in LOOP_BACKENDS:
            raise RunOptionsError(
                f"the loop back-end {name!r} is not available: its module {module} registered no back-end "
                f"under that name (registered: {sorted(LOOP_BACKENDS)})"
            )
    if name not in LOOP_BACKENDS:
        found = f"; module {module} not found" if module is not None else ""
        raise RunOptionsError(
            f"the loop back-end {name!r} is not available: no back-end is registered under that "
            f"name (registered: {sorted(LOOP_BACKENDS)}{found})"
        )
    if options.gammaloop is not None and name != "gammaloop":
        raise RunOptionsError(
            f"a GammaLoop binary ({options.gammaloop}) is given, but the loop back-end is {name!r}; "
            "it applies to the back-end 'gammaloop' only"
        )
    return LOOP_BACKENDS[name]


@dataclass
class Check:
    """One check: ``passed`` with a short ``detail`` (numbers compared, counts)."""

    name: str
    passed: bool
    detail: str = ""
    order: int = 0


@dataclass
class Step:
    """One step of the run: ``seconds`` and a summary of what it computed."""

    name: str
    seconds: float
    summary: dict[str, Any] = field(default_factory=dict)
    order: int = 0


@dataclass
class RunReport:
    """What was computed, every check and its result, the results and the timings (module docstring)."""

    model: str
    order: int
    options: dict[str, Any]
    steps: list[Step] = field(default_factory=list)
    checks: list[Check] = field(default_factory=list)
    results: dict[str, Any] = field(default_factory=dict)
    outputs: dict[str, str] = field(default_factory=dict)
    status: str = "running"
    error: str = ""
    environment: dict[str, str] = field(default_factory=dict)

    @property
    def passed(self) -> bool:
        return self.status == "done" and all(c.passed for c in self.checks)

    def to_dict(self) -> dict[str, Any]:
        return {
            "model": self.model,
            "order": self.order,
            "status": self.status,
            "error": self.error,
            "all_checks_passed": self.passed,
            "options": self.options,
            "environment": self.environment,
            "outputs": self.outputs,
            "steps": [asdict(s) for s in self.steps],
            "checks": [asdict(c) for c in self.checks],
            "results": self.results,
        }

    def text(self) -> str:
        """A readable summary (the JSON report holds everything)."""
        lines = [
            f"hepkit_renorm run report: model {self.model}, target order {self.order}",
            f"status: {self.status}" + (f" ({self.error})" if self.error else ""),
            f"checks: {sum(c.passed for c in self.checks)} of {len(self.checks)} passed",
            "",
            "steps:",
        ]
        for s in self.steps:
            lines.append(
                f"  [l={s.order}] {s.name:<16} {s.seconds:9.1f} s  "
                + ", ".join(f"{k}={v}" for k, v in s.summary.items() if not isinstance(v, (dict, list)))
            )
        lines += ["", "checks:"]
        for c in self.checks:
            lines.append(f"  [{'PASS' if c.passed else 'FAIL'}] [l={c.order}] {c.name}: {c.detail}")
        lines += self._results_lines()
        lines += ["", "outputs:"] + [f"  {k}: {v}" for k, v in self.outputs.items()]
        return "\n".join(lines) + "\n"

    def summary(self) -> str:
        """The results of every order alone (constants, beta functions, anomalous dimensions, evanescent and
        restoring coefficients with their operators, existence conditions)."""
        head = [
            f"hepkit_renorm results: model {self.model}, target order {self.order}, status {self.status}",
            f"checks: {sum(c.passed for c in self.checks)} of {len(self.checks)} passed (run_report.txt)",
            (
                "flavour tensors: sum over the structures W of coefficient x W ('1' the trivial structure; "
                "[w]_(i,j) a matrix word from start leg i to end leg j, Tr(w) a trace)"
            ),
        ]
        return "\n".join(head + self._results_lines()) + "\n"

    def _results_lines(self) -> list[str]:
        lines: list[str] = []
        for l_key, res in self.results.items():
            if not isinstance(res, dict):
                continue
            lines += ["", f"results of order {l_key}:"]
            for title, key in (
                ("renormalisation constants (units (1/(16 pi^2))^l / eps)", "constants"),
                ("beta functions (units (1/(16 pi^2))^l)", "beta"),
                ("anomalous dimensions (units (1/(16 pi^2))^l)", "gamma"),
                ("evanescent counterterm coefficients [b_d-closed]", "evanescent"),
                ("restoring counterterm r_alpha (non-zero)", "restoring"),
                ("existence conditions", "existence"),
            ):
                block = res.get(key)
                if not block:
                    continue
                lines.append(f"  {title}:")
                items = block.items() if isinstance(block, dict) else enumerate(block)
                for k, v in items:
                    lines += _result_lines(k, v)
                operators = {k: v for k, v in res.get(f"{key}_operators", {}).items() if k in block}
                if operators:
                    lines.append("    operators:")
                    lines += [f"      {k} = {v}" for k, v in operators.items()]
            if "breaking" in res:
                lines.append(f"  breaking X_l: {res['breaking'].get('nonzero', '?')} non-zero components on N")
        return lines

    def write(self, directory: Path) -> None:
        (directory / "run_report.json").write_text(json.dumps(self.to_dict(), indent=1, default=str))
        (directory / "run_report.txt").write_text(self.text())


def _result_lines(key, value) -> list[str]:
    """``key: value`` with a flavour tensor ``{structure: coefficient}`` written as ``sum (coefficient) W``."""
    if not isinstance(value, dict):
        return [f"    {key}: {value}"]
    if not value:
        return [f"    {key}: 0"]
    terms = [f"({c})" if w == "1" else f"({c}) {w}" for w, c in value.items()]
    return [f"    {key} = " + "\n        + ".join(terms)]


@dataclass
class RunResult:
    """The outcome: the model, the order store, the results of every order, the written model and the report."""

    model: Model
    brst: BRST
    store: OrderStore
    orders: list[OrderResult]
    contexts: list[OrderContext]
    written: object
    report: RunReport
    loop_data: list[ResolvedLoopData]


def resolve_model(spec: Model | str | os.PathLike) -> Model:
    """A model from a :class:`Model`, a specification file (``.toml``) or the name of a built-in specification."""
    if isinstance(spec, Model):
        return spec
    path = Path(spec)
    if path.suffix == ".toml" or path.exists():
        return load_model(path)
    return builtin_model(str(spec))


# ---------------------------------------------------------------------------------------------- formatting
def _expr(ctx: OrderContext, poly: Polynomial) -> str:
    return str(ctx.space.expression(poly)) if poly else "0"


def _unit(entry: StoreEntry, k: LaurentKey) -> LocalFunctional:
    """The Laurent coefficient ``k = (r, e)`` of a store entry without its loop factor ``(1/(16 pi^2))^L``."""
    return LocalFunctional.integrate(entry.coefficient(k).scale(loop_factor(-entry.loop_order)))


def _class_name(c) -> str:
    return " ".join(c)


def _tensors(ctx: OrderContext, tensors: dict[str, dict[str, Polynomial]], flavour: bool) -> dict[str, Any]:
    """Constants (beta functions, anomalous dimensions) for the report: ``{name: {structure: expression}}`` for a
    model with flavour matrices or complex parameters, ``{name: expression}`` (the trivial structure) otherwise."""
    if flavour:
        return {k: {w: _expr(ctx, p) for w, p in per.items()} for k, per in tensors.items()}
    return {k: _expr(ctx, per.get("1", {})) for k, per in tensors.items()}


def _check_detail(check: FlavourCheck, what: str) -> str:
    return f"{check.classes} classes ({check.nonzero} non-zero) {what}" + (
        f"; failed: {[_class_name(c) for c in check.failed]}" if check.failed else ""
    )


@dataclass
class ReferenceRun:
    """A finished run of the same specification with one generation (``RunOptions.reference``): its model (named
    in its ``run_report.json``), order store and order data. The store and the order data are read when first used:
    Symbolica prints the factors of a product in the order in which the process created their symbols, so reading
    the reference before the run's own symbols exist would change the printed couplings of the written models."""

    model: Model
    directory: Path
    store_path: Path
    order_data_path: Path

    @classmethod
    def load(cls, directory: Path | str, model: Model) -> ReferenceRun:
        """The run in ``directory``, checked to be finished and to be the one-generation run of ``model``'s
        specification (:func:`~hepkit_renorm.flavour_checks.reference_mismatch`; raises :class:`RunOptionsError`)."""
        d = Path(directory)
        report = json.loads((d / "run_report.json").read_text())
        if report.get("status") != "done":
            raise RunOptionsError(f"the reference run in {d} is not finished (status {report.get('status')})")
        ref = resolve_model(report["model"])
        mismatch = reference_mismatch(model, ref)
        if mismatch:
            raise RunOptionsError(
                f"the reference run in {d} is not the one-generation run of {model.name}: " + "; ".join(mismatch)
            )
        outputs = report.get("outputs", {})
        store = d / Path(outputs.get("store", f"{ref.name}_store.json")).name
        data = d / Path(outputs.get("order_data", f"{ref.name}_order_data.json")).name
        missing = [str(f) for f in (store, data) if not f.is_file()]
        if missing:
            raise RunOptionsError(f"the reference run in {d} lacks {missing}")
        return cls(ref, d, store, data)

    @functools.cached_property
    def store(self) -> OrderStore:
        return OrderStore.from_json(self.model, self.store_path.read_text())

    @functools.cached_property
    def order_data(self) -> list[dict[str, Any]]:
        return json.loads(self.order_data_path.read_text())["orders"]

    def breaking(self, order: int) -> LocalFunctional:
        """``X_order`` of the reference (its order data)."""
        doc = next(o for o in self.order_data if o["order"] == order)
        return LocalFunctional(self.model.fields, Expression.parse(doc["X"]), _canonical=True)


def flavour_checks(
    model: Model,
    store: OrderStore,
    order: int,
    breaking: LocalFunctional,
    reference: ReferenceRun | None = None,
    *,
    seed: int = 0,
    dimensions: tuple[int, ...] = (4, 6),
) -> tuple[list[Check], dict[str, Any]]:
    """The model-independent flavour checks of order ``order`` (module docstring, 'Flavour'), exact fingerprints in
    each dimension of ``dimensions``:

    * spurion covariance of every store entry of the order (each Laurent coefficient) and of ``X_l``
      (:func:`~hepkit_renorm.flavour_checks.covariance`);
    * with ``reference``: ``S_0``, ``Delta_1``, the entries of the order and ``X_l`` on diagonal flavour matrices
      against the one-generation results (:func:`~hepkit_renorm.flavour_checks.diagonal_reduction`), with one
      non-zero family and with ``N_f`` different families at random values of the parameters (Feynman gauge).
      ``DeltaS^(l)``, ``b_d DeltaS^(l)`` and ``X_l`` are compared in full (their classes without flavoured legs are
      closed fermion loops), the other entries in their flavour-dependent part.

    Returns the checks and a summary of their counts."""
    checks: list[Check] = []
    summary: dict[str, Any] = {}
    entries = [(e.name, _unit(e, k)) for e in store if e.loop_order == order for k in sorted(e.laurent)]
    for name, f in entries + [(f"X{order}", breaking)]:
        cov = [covariance(model, f, dimension=D, seed=seed + 3) for D in dimensions]
        checks.append(
            Check(
                f"spurion covariance of {name}",
                all(c.passed for c in cov) and any(c.nonzero for c in cov),
                "; ".join(_check_detail(c, f"in D = {D}") for c, D in zip(cov, dimensions))
                + "; random GL(N_f) rotation of every flavoured multiplet, matrices as spurions",
                order,
            )
        )
        summary[f"covariance {name}"] = [asdict(c) for c in cov]
    if reference is None:
        return checks, summary
    rng = np.random.default_rng(seed + 11)
    fixed = feynman_gauge(model)
    scalars = {
        n: fixed.get(n, int(rng.integers(2, 1000)))
        for n in [f.coupling for f in model.factors.values()] + list(model.parameters)
        if not model.is_matrix(n)
    }
    nf, matrices = model.generations, list(model.flavour_matrices)
    families = {
        "one family": [{y: int(rng.integers(2, 1000)) if k == 0 else 0 for y in matrices} for k in range(nf)],
        f"{nf} families": [{y: int(rng.integers(2, 1000)) for y in matrices} for _ in range(nf)],
    }
    strict = {f"DeltaS{order}", f"bd_DeltaS{order}", f"X{order}"}  # orders.order_entries names
    names = {e.name for e in reference.store}
    items = [
        (e.name, _unit(e, k), _unit(reference.store.entry(e.name), k))
        for e in store
        if e.loop_order in (0, order) and e.name in names
        for k in sorted(e.laurent)
    ]
    items.append((f"X{order}", breaking, reference.breaking(order)))
    for name, f, f1 in items:
        mode = "sum" if name in strict else "flavour"
        red = {
            (D, what): diagonal_reduction(
                model, reference.model, f, f1, scalars, fams, bosonic=mode, dimension=D, seed=seed
            )
            for D in dimensions
            for what, fams in families.items()
        }
        checks.append(
            Check(
                f"{name} on diagonal matrices = sum over the families of the one-generation result",
                all(c.passed for c in red.values()),
                (
                    "classes without flavoured legs in full"
                    if mode == "sum"
                    else "classes without flavoured legs in their flavour-dependent part"
                )
                + "; "
                + "; ".join(_check_detail(c, f"(D = {D}, {what})") for (D, what), c in red.items())
                + f"; reference {reference.model.name} in {reference.directory}",
                order,
            )
        )
        summary[f"reduction {name}"] = {f"D={D}, {what}": asdict(c) for (D, what), c in red.items()}
    return checks, summary


# ---------------------------------------------------------------------------------------------- the run
class _Run:
    def __init__(self, model: Model, options: RunOptions, reference: ReferenceRun | None = None) -> None:
        self.model = model
        self.opt = options
        self.reference = reference
        self.backend_factory = loop_backend_factory(options)
        self.flavour = bool(model.flavour_matrices) or any(not p.real for p in model.parameters.values())
        self.out = Path(options.output)
        self.out.mkdir(parents=True, exist_ok=True)
        self.name = options.name or model.name
        cache = options.cache
        if cache is None:
            cache = self.out / "graph_cache"
        self.cache = ResultCache(cache) if cache else None
        opts = {k: str(v) for k, v in asdict(options).items() if k != "log"}
        self.report = RunReport(
            model.name,
            options.order,
            opts,
            environment={
                "python": platform.python_version(),
                "host": platform.node(),
                "processes": str(options.processes),
            },
        )
        self.order = 0
        self.order_data: list[dict[str, Any]] = []

    # ------------------------------------------------------------------ bookkeeping
    def log(self, text: str) -> None:
        if self.opt.log is not None:
            self.opt.log(text)

    def step(self, name: str, fn: Callable[[], dict[str, Any]]):
        self.log(f"[l={self.order}] {name} ...")
        t0 = time.time()
        summary = fn() or {}
        dt = time.time() - t0
        self.report.steps.append(Step(name, round(dt, 2), summary, self.order))
        self.log(f"[l={self.order}] {name} done in {dt:.1f} s")
        self.report.write(self.out)
        return summary

    def check(self, name: str, passed: bool, detail: str = "") -> bool:
        self.report.checks.append(Check(name, bool(passed), detail, self.order))
        self.log(f"    check {name}: {'passed' if passed else 'FAILED'} {detail}")
        return bool(passed)

    def results(self, l: int) -> dict[str, Any]:
        return self.report.results.setdefault(str(l), {})

    # ------------------------------------------------------------------ steps of order 0
    def tree(self) -> None:
        model = self.model

        def action():
            self.brst = BRST(model)
            S0, D1 = self.brst.action, self.brst.breaking
            st = LocalFunctional.integrate(self.brst.slavnov_taylor(S0) - D1)
            self.check("ST(S_0) = Delta_1", is_zero(model, st), "exact zero test (D = 4, 6, 8) of ST(S_0) - s S_0")
            self.check(
                "Delta_1 is non-zero and evanescent",
                not D1.is_zero()
                and is_zero(model, LocalFunctional.integrate(D1.four_dimensional_limit(model.simplifier()))),
                f"{len(D1.leg_classes())} classes; its four-dimensional limit vanishes",
            )
            field_ = default_field()
            self.check(
                "gauge anomaly tensor vanishes",
                field_.is_zero(model.anomaly_tensor(field_)),
                f"D^abc = sum_L Tr(T^a {{T^b, T^c}}) - sum_R ... over all fermion multiplets and "
                f"{model.generations} generation(s), exact over GF({field_.p})",
            )
            return {
                "fields": len(model.fields),
                "S0_classes": len(S0.leg_classes()),
                "Delta1_classes": len(D1.leg_classes()),
            }

        self.step("action", action)

        def tree_file():
            self.store = tree_store(model, self.brst)
            written = tree_model(model, self._writer_options(), brst=self.brst)
            path = written.write(self.out / f"{self.name}_tree.json")
            loaded = written.load()
            self.report.outputs["tree_model"] = str(path)
            d = written.data
            self.check(
                "tree model loads in HepKIT",
                len(loaded.vertex_rules) == len(d["vertex_rules"]),
                f"{len(d['particles'])} particles, {len(d['vertex_rules'])} vertex rules",
            )
            out = {
                "particles": len(d["particles"]),
                "vertex_rules": len(d["vertex_rules"]),
                "couplings": len(d["couplings"]),
            }
            if self.opt.mass_basis:
                mb = tree_model(model, self._writer_options(mass=True), brst=self.brst)
                out["mass_basis_vertex_rules"] = self._write_mass_basis(mb, "tree")
            return out

        self.step("tree_model", tree_file)

    def _writer_options(self, mass: bool = False, operators: bool = False) -> WriterOptions:
        """Writer options of this run; ``mass``: the mass-basis restriction; ``operators``: the operator records of
        the counterterm model (format version 2 only)."""
        return WriterOptions(
            schema=self.opt.schema,
            substitutions=self._gauge(),
            operators=self._operators() if operators else {},
            mass_basis=mass_basis(self.model) if mass else None,
        )

    def _write_mass_basis(self, written, kind: str) -> int:
        """Write a mass-basis model (``kind`` ``tree`` or ``renormalised``), check that it loads; its rule count."""
        path = written.write(self.out / f"{self.name}_{kind}_mass_basis.json")
        loaded = written.load()
        self.report.outputs[f"{kind}_model_mass_basis"] = str(path)
        n = len(written.data["vertex_rules"])
        meta = written.data.get("extensions", {}).get("hepkit_renorm", {}).get("flavour") or written.data.get(
            "flavour", {}
        )  # format version 2 keeps the writer's flavour metadata in the extension
        basis = meta.get("mass_basis")
        self.check(
            f"{kind} model in the mass basis loads in HepKIT",
            len(loaded.vertex_rules) == n,
            f"{n} vertex rules, {len(written.data['couplings'])} couplings; parametrisation {basis}",
        )
        return n

    def _gauge(self) -> dict[str, int]:
        return feynman_gauge(self.model)

    # ------------------------------------------------------------------ order l
    def run_order(self, l: int) -> tuple[OrderResult, OrderContext, ResolvedLoopData]:
        model, brst = self.model, self.brst
        self.order = l
        res = self.results(l)
        ctx = OrderContext(model, l, brst=brst, seed=self.opt.seed)

        def classes():
            out = {}
            for g in (0, 1, 2):
                cl = leg_classes(model, g)
                out[f"ghost_number_{g}"] = len(cl)
                out[f"structures_{g}"] = sum(ctx.n_structures(c) for c in cl)
            self.check(
                "classes derived",
                out["ghost_number_0"] > 0 and out["ghost_number_1"] > 0,
                f"{out['ghost_number_0']} / {out['ghost_number_1']} / {out['ghost_number_2']} classes of "
                "ghost number 0 / 1 / 2",
            )
            return out

        self.step("classes", classes)

        def bases():
            out = {
                "Q": len(ctx.Q),
                "N": len(ctx.N),
                "singular": len(ctx.singular.elements),
                "evanescent": len(ctx.singular.evanescent),
            }
            nq = sum(ctx.n_structures(c) for c in leg_classes(model, 0))
            nn = sum(ctx.n_structures(c) for c in leg_classes(model, 1))
            self.check(
                "Q and N complete",
                len(ctx.Q) == nq and len(ctx.N) == nn,
                f"|Q| = {len(ctx.Q)}, |N| = {len(ctx.N)}; structure counts of their classes (Lorentz and "
                f"group structures x independent flavour structures) {nq}, {nn}",
            )
            return out

        self.step("bases", bases)

        computer = ClassComputer(model, self.store, l, backend=self.backend_factory(model, self.store, l, self.opt))
        data = ResolvedLoopData(computer, ctx.space, processes=self.opt.processes, cache=self.cache, seed=self.opt.seed)
        g0, g1 = ctx.classes(0), ctx.classes(1)

        def graphs():
            per = {}
            vanishing = 0
            for c in g0 + g1:
                enum, recs, _, _ = data.graphs(c)
                per[_class_name(c)] = len(recs)
                vanishing += len(enum.vanishing)
            n0 = sum(per[_class_name(c)] for c in g0)
            n1 = sum(per[_class_name(c)] for c in g1)
            res["graphs_per_class"] = per
            return {
                "graphs_ghost_number_0": n0,
                "graphs_ghost_number_1": n1,
                "vanishing_odd_automorphism": vanishing,
                "families": [f.name for f in computer.families],
                "loop_backend": self.opt.loop_backend,
                "cache_id": computer.backend.cache_id,
            }

        self.step("graphs", graphs)

        # 5-6: poles and the singular counterterm
        state: dict[str, Any] = {}

        def poles():
            form = localise(ctx, data, POLE, ctx.singular.elements, g0, dimension=6, salt=51)
            # the poles are N0 = -V_C with deltaS^(l) = (1/(16 pi^2))^l C / eps (matching.FunctionalData)
            C = LocalFunctional.integrate(form.functional(ctx).scale(-1))
            state["C"] = C
            self.check(
                "ghost-number-0 poles in the span of the singular basis",
                True,
                f"{form.rows} exact equations on {len(g0)} classes (D = 6, full spinors), coefficients "
                f"polynomials on their graded supports; reconstructed at {len(form.primes)} prime(s), "
                "confirmed at a further prime",
            )
            try:
                singular = match_singular(ctx, FunctionalData(brst, counterterm=C))
            except MatchingError as exc:
                self.check(
                    "four-dimensional limit of deltaS is b-closed and spanned by the directions", False, str(exc)
                )
                raise
            self.check(
                "four-dimensional limit of deltaS is b-closed",
                True,
                f"all {singular.closure_rank} relations of b on the Q coefficients hold",
            )
            self.check(
                "deltaS spanned by field and parameter directions",
                not singular.unmatched_directions,
                f"{len(singular.directions)} derived directions; unmatched: {singular.unmatched_directions}",
            )
            state["singular"] = singular
            res["constants"] = _tensors(ctx, singular.matrices(), self.flavour)
            res["beta"] = _tensors(ctx, beta_functions(singular), self.flavour)
            res["gamma"] = _tensors(ctx, anomalous_dimensions(singular), self.flavour)
            res["evanescent"] = {
                k: f"{_expr(ctx, v)} [{'closed' if cl else 'not closed'}]" for k, (v, cl) in singular.evanescent.items()
            }
            res["evanescent_operators"] = {e.name: e.origin for e in ctx.singular.evanescent}
            res["singular_coefficients"] = {k: _expr(ctx, v) for k, v in singular.coefficients.items() if v}
            return {
                "nonzero_singular_coefficients": len(res["singular_coefficients"]),
                "evanescent_nonzero": len(singular.evanescent),
                "closure_rank": singular.closure_rank,
                "loop_evaluations": data.stats.evaluations,
                "cache_hits": data.stats.cached,
            }

        self.step("poles", poles)
        singular = state["singular"]

        identity = None
        if self.opt.pole_identity:

            def poles1():
                nonlocal identity
                data.prefetch(recorded(lambda d: pole_identity(ctx, singular, d), ctx.space))
                identity = pole_identity(ctx, singular, data)
                self.check(
                    "pole identity (ghost-number-1 poles = -V_{b_d deltaS})",
                    identity.holds,
                    f"{len(identity.classes) - len(identity.failed)} of {len(identity.classes)} classes "
                    f"(D = {identity.dimension}, {identity.points} parameter points); failed: "
                    f"{[_class_name(c) for c in identity.failed]}",
                )
                return {
                    "classes": len(identity.classes),
                    "failed": len(identity.failed),
                    "loop_evaluations": data.stats.evaluations,
                    "cache_hits": data.stats.cached,
                }

            self.step("pole_identity", poles1)
        else:
            self.report.steps.append(Step("pole_identity", 0.0, {"skipped": "RunOptions.pole_identity = False"}, l))

        def breaking():
            form = localise(
                ctx, data, BREAKING, ctx.N.elements, g1, dimension=4, physical=True, complex_values=True, salt=53
            )
            X = form.functional(ctx)
            state["X"] = X
            self.check(
                "P N1 of the ghost-number-1 classes in the span of N",
                True,
                f"{form.rows} exact equations on {len(g1)} classes (D = 4, physical spinors, both "
                f"embeddings of i), coefficients polynomials on their graded supports; reconstructed at "
                f"{len(form.primes)} prime(s), confirmed at a further prime",
            )
            analysis = match_breaking(ctx, FunctionalData(brst, breaking=X), cohomology=self.opt.cohomology)
            state["analysis"] = analysis
            self.check("b X = 0", analysis.closed, f"on {analysis.closure_rows} rows of the ghost-number-2 classes")
            comps = analysis.anomaly.components()
            self.check(
                "no anomaly (X in b(span Q))",
                not analysis.anomaly.anomalous,
                f"rank b(span Q) = {analysis.anomaly.image_rank}; components outside: {comps}"
                + (
                    f"; cohomology dimension {analysis.anomaly.cohomology}"
                    if analysis.anomaly.cohomology is not None
                    else ""
                ),
            )
            nz = form.nonzero()
            res["breaking"] = {
                "nonzero": len(nz),
                "coefficients": {k: _expr(ctx, v) for k, v in nz.items()},
                "anomaly_components": {k: str(v) for k, v in comps.items()},
                "image_rank": analysis.anomaly.image_rank,
            }
            return {
                "nonzero_components": len(nz),
                "closed": analysis.closed,
                "anomalous": analysis.anomaly.anomalous,
                "loop_evaluations": data.stats.evaluations,
                "cache_hits": data.stats.cached,
            }

        self.step("breaking", breaking)

        def restoring():
            norm = standard_normalisation(
                model, mode=self.opt.normalisation, fallback=self.opt.fallback, fermion_kinetic=self.opt.fermion_kinetic
            )
            try:
                sol = solve_restoring(ctx, FunctionalData(brst, breaking=state["X"]), norm)
            except AnomalyError as exc:
                self.check("restoring counterterm exists", False, f"anomaly: {exc}")
                raise
            except ExistenceError as exc:
                self.check("restoring counterterm exists", False, str(exc))
                raise
            state["restoring"] = sol
            relaxed = [c.name for c in sol.conditions if c.relaxed]
            self.check(
                "restoring counterterm unique",
                sol.unique,
                f"{sol.unknowns} unknowns, {sol.allowed} allowed by the normalisation, rank {sol.rank_allowed}; "
                f"rank of b on Q {sol.rank_all}",
            )
            self.check(
                "normalisation conditions applied without relaxation",
                not relaxed,
                f"relaxed: {relaxed}"
                if relaxed
                else ", ".join(f"{c.name}: {len(c.applied)}/{c.rows}" for c in sol.conditions),
            )
            res["restoring"] = {k: _expr(ctx, v) for k, v in sol.nonzero().items()}
            origins = {e.name: e.origin for e in sol.basis.elements}
            res["restoring_operators"] = {k: origins[k] for k in res["restoring"]}
            res["existence"] = [f"{n} (testable in {[_class_name(c) for c in cls]})" for n, cls in sol.existence]
            res["normalisation"] = [asdict(c) for c in sol.conditions]
            return {
                "unknowns": sol.unknowns,
                "allowed": sol.allowed,
                "rank": sol.rank_allowed,
                "nonzero": len(sol.nonzero()),
                "existence_conditions": sol.existence_total,
            }

        self.step("restoring", restoring)
        result = OrderResult(l, singular, state["restoring"], state["analysis"], identity)

        def store():
            update_store(self.store, result)
            path = self.out / f"{self.name}_store.json"
            path.write_text(self.store.to_json())
            self.report.outputs["store"] = str(path)
            self.order_data.append(
                {"order": l, "C": state["C"].expr.to_canonical_string(), "X": state["X"].expr.to_canonical_string()}
            )
            od = self.out / f"{self.name}_order_data.json"
            od.write_text(json.dumps({"description": ORDER_DATA, "orders": self.order_data}, indent=1))
            self.report.outputs["order_data"] = str(od)
            entries = [e for e in self.store if e.loop_order == l]
            return {
                "entries": [e.name for e in entries],
                "classes": {e.name: sum(len(f.leg_classes()) for f in e.laurent.values()) for e in entries},
            }

        self.step("store", store)
        if self.model.flavour_matrices:

            def flavour():
                checks, summary = flavour_checks(model, self.store, l, state["X"], self.reference, seed=self.opt.seed)
                for c in checks:
                    self.check(c.name, c.passed, c.detail)
                return summary

            self.step("flavour_checks", flavour)
        res["loop_statistics"] = asdict(data.stats)
        return result, ctx, data

    def model_file(self):
        def write():
            written = counterterm_model(self.model, self.store, self._writer_options(operators=True))
            path = written.write(self.out / f"{self.name}_renormalised.json")
            loaded = written.load()
            self.written = written
            self.report.outputs["renormalised_model"] = str(path)
            ops: dict[str, int] = {}
            for v in written.data["vertex_rules"]:
                ops[v.get("operator", "")] = ops.get(v.get("operator", ""), 0) + 1
            self.check(
                "renormalised model loads in HepKIT",
                len(loaded.vertex_rules) == len(written.data["vertex_rules"]),
                f"{len(written.data['vertex_rules'])} vertex rules: {ops}",
            )
            out = {
                "vertex_rules": len(written.data["vertex_rules"]),
                "by_entry": ops,
                "particles": len(written.data["particles"]),
                "couplings": len(written.data["couplings"]),
            }
            if self.opt.mass_basis:
                mb = counterterm_model(self.model, self.store, self._writer_options(mass=True, operators=True))
                out["mass_basis_vertex_rules"] = self._write_mass_basis(mb, "renormalised")
            return out

        self.step("model", write)

    def _operators(self) -> dict[str, dict]:
        """The operator records of a model file in format version 2 (:attr:`WriterOptions.operators`, ignored in
        v1): per store entry its definition and, for the counterterms of order ``l``, their coefficients from the
        results of the run (renormalisation constants and evanescent coefficients of ``deltaS^(l)``, the
        ``r_alpha`` of ``DeltaS^(l)`` on the generated basis ``Q``)."""
        out = {}
        for entry in self.store:
            res, l = self.report.results.get(str(entry.loop_order), {}), entry.loop_order
            if entry.role is Role.CT_SINGULAR:
                out[entry.name] = {
                    "definition": f"deltaS^({l}) = (1/(16 pi^2))^{l} C_{l} / eps: the field and parameter "
                    "renormalisation of S_0 (Phi_0 = Z^(1/2) Phi, p_0 = mu^(w_p eps) (p + delta p)) "
                    "and the evanescent operators, with the coefficients in extensions.hepkit_renorm",
                    "units": f"(1/(16 pi^2))^{l} / eps",
                    "renormalisation_constants": res.get("constants", {}),
                    "evanescent_coefficients": res.get("evanescent", {}),
                    "singular_coefficients": res.get("singular_coefficients", {}),
                }
            elif entry.role is Role.CT_FINITE:
                out[entry.name] = {
                    "definition": f"DeltaS^({l}) = (1/(16 pi^2))^{l} sum_alpha r_alpha Q_alpha on the generated "
                    "basis Q, with the r_alpha in extensions.hepkit_renorm",
                    "units": f"(1/(16 pi^2))^{l}",
                    "coefficients": res.get("restoring", {}),
                }
            else:
                out[entry.name] = {"definition": entry.description}
        return out

    def write_summary(self) -> None:
        path = self.out / f"{self.name}_summary.txt"
        path.write_text(self.report.summary())
        self.report.outputs["summary"] = str(path)


def renormalise(spec: Model | str | os.PathLike, options: RunOptions | None = None) -> RunResult:
    """Run the order loop up to ``options.order`` from a model specification and write the outputs (module
    docstring). Raises :class:`OrderNotSupported` for an order the loop cannot reach (before any computation);
    a failing step (no anomaly-free solution, data outside the span of a basis) is recorded in the report, which is
    written, and re-raised."""
    options = options or RunOptions()
    missing = missing_for_order(options.order)
    if missing:
        raise OrderNotSupported(f"order {options.order} is not supported; missing: " + "; ".join(missing))
    loop_backend_factory(options)
    model = resolve_model(spec)
    if options.mass_basis and not model.flavour_matrices:
        raise RunOptionsError(f"the mass basis needs flavour matrices; {model.name} has none")
    if options.mass_basis:
        try:
            mass_basis(model)
        except NotImplementedError as exc:
            raise RunOptionsError(f"no mass basis for {model.name}: {exc}") from exc
    if options.reference is not None and not model.flavour_matrices:
        raise RunOptionsError(f"a one-generation reference needs a model with flavour matrices; {model.name} has none")
    reference = None if options.reference is None else ReferenceRun.load(options.reference, model)
    run = _Run(model, options, reference)
    orders, contexts, datas = [], [], []
    try:
        run.tree()
        for l in range(1, options.order + 1):
            res, ctx, data = run.run_order(l)
            orders.append(res)
            contexts.append(ctx)
            datas.append(data)
        run.model_file()
        run.report.status = "done"
    except Exception as exc:
        run.report.status = "failed"
        run.report.error = f"{type(exc).__name__}: {exc}"
        run.write_summary()
        run.report.write(run.out)
        raise
    run.write_summary()
    run.report.write(run.out)
    return RunResult(model, run.brst, run.store, orders, contexts, run.written, run.report, datas)
