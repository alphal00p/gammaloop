"""The order loop of the recipe from a model specification to the renormalised model (report 02_method
sec:m-algorithm steps 1-10, sec:m-beyond; the bookkeeping B* of ``GENERAL_BOOKKEEPING`` (GB), Revision 2.4), with a
run report and a run manifest.

:func:`renormalise` takes a :class:`~hepkit_renorm.spec.Model` (or a specification file), a loop order ``l`` and a
target order ``T >= l`` and runs, for ``l = 1 .. order``:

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
9b    ``remainders``         only when ``T > l``: the B* remainders (GB 2.3, 2.4) from the per-key class sums
                             (:func:`~hepkit_renorm.orders.fit_keys`, ghost numbers 0 and 1, the window of GB 2.7) and
                             the tree side (:func:`~hepkit_renorm.orders.tree_series` to ``eps^(T - l)``); at ``l = 1``
                             also eq:m-LP (:func:`~hepkit_renorm.matching.match_remainder`), which
                             :func:`~hepkit_renorm.orders.order_entries` checks against the hatted ``D_0``
10    ``store``, ``model``   the order store entries of order ``l`` (:func:`~hepkit_renorm.orders.update_store` with the
                             target: ``E<l>``, ``hatDelta<l>`` with keys ``(n, 0)``, ``n <= T - l``, and the auxiliary
                             keys when ``T > l``), the renormalised model file and, when the store's target is above
                             the highest order computed, the insertion model of the next order
                             (:func:`~hepkit_renorm.output.insertion_model`), both loaded in HepKIT
10b   ``coverage``           only when ``T > l``: the store just written checked insertable at ``l + 1``
                             (:func:`~hepkit_renorm.orders.check_insertable`), then check C10
                             (:func:`~hepkit_renorm.orders.check_class_coverage`) with
                             ``F^g_l`` from the graph enumeration of every class of ``leg_classes(model, g,
                             physical=False)`` and ``T_l`` from the tree side (:func:`~hepkit_renorm.orders.
                             tree_classes`), the tree part checked on every stored class
====  =====================  ===========================================================================================

At ``l = 1`` with ``T = 1`` (the default) the steps and every output byte are those of the one-loop run (no
remainder is written; the byte gates of stage E). Nothing in the loop is specific to a model: the classes, bases,
graphs, signs, supports and normalisation sets are derived; the store holds the entries of every order (the families
of the graphs of order ``l`` are the entries of loop order ``< l``).

Orders ``l >= 2`` (GB 2.1-2.9; forest form, bookkeeping B* by default)
-----------------------------------------------------------------------
Before the order-``l`` step reads anything it checks that the store can be inserted
(:func:`~hepkit_renorm.orders.check_insertable` with ``l``: recorded target ``>= l``, ``hatDelta<L>`` and ``E<L>`` (or a
valid zero-by-structure record, ``RunOptions.structural``, C10 (a')) for every ``L < l``, the B* keys, C4). Then:

1. ``graphs``: the order-``l`` graphs of every **selected** class (``RunOptions.classes``, below), each graph
   asked of the back-end first (:meth:`~hepkit_renorm.backend.LoopBackend.supports`, and its external legs checked
   to be those of the class), then prepared. A class whose graph the back-end refuses (an unsupported graph, or
   any error of its preparation, recorded with the error's name) has **no** class sum: it is recorded as refused in
   the manifest and the loop stops with :class:`ClassRefused`, after the other classes were tried, never with a zero;
2. ``readouts``: on the selected classes of each ghost number, the vertex functions ``i^(l-1) pole(j)``, ``j = 1..l``,
   and ``i^(l-1) finite()`` matched onto the basis of the fits (:func:`~hepkit_renorm.matching.match_local`; default:
   the all-order basis restricted to the classes, ``RunOptions.basis`` for a model without one), and on the
   ghost-number-1 classes the loop part of ``X_l``, ``i^(l-1) P finite()`` on ``N`` in ``D = 4`` with physical legs
   (:func:`~hepkit_renorm.loopdata.localise`); written per class to ``<name>_order<l>_classes.json`` (``C_j = -i^(l-1)
   pole(j)``: on a ghost-number-0 class the pole counterterm ``deltaS^(l)``, on a ghost-number-1 class the pole that
   the identity sets against ``V_{b_d deltaS + S_q}``);
3. the steps on the whole basis, each needing every class of the fit with an order-``l`` graph (else
   :class:`IncompleteClassSelection` naming the classes, before the step): ``poles`` (``match_singular``: ``deltaS^(l)``
   per pole order; an undetermined renormalisation constant stops the loop by
   :class:`~hepkit_renorm.matching.MatchingError`), ``pole_identity`` per ``j`` with ``[S_q(C)]^(l)``
   (:func:`~hepkit_renorm.quadratic.quadratic_pieces`) on the selected ghost-number-1 classes, ``breaking`` (``X_l`` =
   the loop part plus ``P [V_{b_d deltaS + S_q}]_{eps^0}``, :func:`~hepkit_renorm.orders.tree_finite`;
   ``match_breaking``), ``restoring``, then 9b, 10 and 10b as at order 1.

A class selection whose scope ends early stops the loop there on purpose, the later steps recorded as not run with
the selection's reason, and the run ends with status ``partial`` (command line: exit status 3): ``"through":
"readouts"`` after the readouts (how the two-loop toy of the report, which is not a BRST model, runs its order-2 step
on its one recorded class); ``"through": "poles"`` after ``poles`` (``deltaS^(l)`` on the whole ghost-number-0 basis,
so every ghost-number-0 class with an order-``l`` graph must be selected) and ``pole_identity`` on the selected
ghost-number-1 classes: a run that leaves out ghost-number-1 classes gets ``deltaS^(l)``, its constants and the pole
identity, and no ``X_l`` or ``DeltaS^(l)``, which need every class of ``N``. The first two-loop Standard-Model run
selects every class with the scope ``"all"`` (decision D12 / OD-5 of ``r4/DESIGN_R4.md``: all classes; a class over
its watchdog is listed with its reason, never dropped: a refused class stops the loop by :class:`ClassRefused`, and the
run is repeated with that class named in ``excluded`` and a scope that does not need it, cheap with the per-graph
cache); ``"poles"`` stays an option.

The graphs of order ``l`` insert the vertex entries of the orders ``L < l`` of the one store the loop holds (in the
forest form of bookkeeping B*: ``DeltaS<L>``, ``E<L>``, ``hatDelta<L>``; GB 2.1): the vertex families and the graph
computer are built from that store, every non-zero such entry is checked to have its family
(:class:`InsertionMissing`), and the step ``graphs`` records per class how many graphs carry a vertex of each
inserted entry (run report and manifest, ``graphs_with_inserted_vertices``).

The remainder fits (step 9b) are made on the classes the loop computed (at order 1 every class of the fit; at order ``l >= 2`` the selected classes and the classes without an order-``l`` graph, which
are computed zeros), and those are the classes the store records, so that C10 (a) compares what was computed with
``F^g_l`` from the graph enumeration. Zero-by-structure records (``RunOptions.structural``, C10 (a')) are checked
before any computation (an order below the target, classes of ghost number 0 of the model's list); the driver runs no
C12 itself (no back-end hands it per-graph child records yet: the records' ``witness`` is the caller's statement, and
the manifest says so).

Class selection (``RunOptions.classes``, ``--classes``)
-------------------------------------------------------
Order 1 runs on every class. Every order ``l >= 2`` of a run needs an explicit selection, never a silent default: the
string ``"all"`` (every class of ``leg_classes(model, g, physical=False)``, ``g = 0, 1``) or a document (a JSON file,
or a mapping) ``{"order": l, "ghost_number_0": "all" | [[fields...], ...], "ghost_number_1": ..., "through": "all" |
"poles" | "readouts", "reason": "...", "excluded": {...}}`` (several orders: ``{"orders": {"2": {...}, "3": {...}}}``). Classes
are field multisets; each is resolved to the class of the model's list (an unknown class or one of the other ghost
number is refused before any computation). The manifest lists the resolved classes of every order. ``excluded`` is
recorded only (a class left out with its reason, for instance one over its watchdog in a repeated run): a class
missing from a selection is missing, and every step that needs it stops by :class:`IncompleteClassSelection`.

Manifest, resume, start store
-----------------------------
``run_manifest.json`` (written at the start and after every step): the run (model, order, target, bookkeeping, the
loop back-end's name and, per order, its identity ``cache_id`` and capabilities, the class selection, the start store
and its digest, the zero-by-structure records), per order the status, the classes finished, the classes refused with
the error's name, the steps not run and why, and the run's status (``running``, ``done``, ``partial``, ``failed`` with
the error). ``RunOptions.resume`` (``--resume``) continues a run in the same output directory: the manifest there
must describe the same run (else :class:`ManifestMismatch` before any computation), and every graph value computed
before is served by the per-graph cache (required). ``RunOptions.start_store`` (``--start-store``) starts from an
order store written by an earlier run (its tree entries checked against this model's): when its recorded target is
at least ``T`` the loop continues at the first order the store does not hold; when it is lower, the orders ``L <=
T - 1`` it holds are computed again at the new target and the old entries are asserted equal on their keys (C11,
:func:`~hepkit_renorm.orders.check_prefix`): a store is never extended by adding keys.

Refusals (before any computation, :class:`OrderNotSupported` or :class:`RunOptionsError`)
-----------------------------------------------------------------------------------------
By capability only: an order ``l`` whose loop back-end does not reach ``l`` loops (:class:`BackendCapabilityError`,
the message names the loop count, e.g. "three-loop"); a back-end whose factory declares no capabilities is assumed
to reach one loop (:data:`UNDECLARED_MAX_ORDER`), so an order ``l >= 2`` with it is refused naming the back-end (its
declaration is checked again against the back-end built at the start of each order); bookkeeping A at ``l >= 2`` with a
back-end without exact finite parts ("exact finite parts"), bookkeeping A with a target above the order (the
remainders are B*'s), a target above the order with a back-end whose finite parts are projected to four dimensions or
that does not say so (``Capabilities.hatted_constant``: the remainders are made of the parts such a back-end leaves out;
checked again on the back-end built at the start of each order), orders above
:data:`MAX_ORDER` (always), an order ``l >= 2`` without a class selection, the pole
identity switched off at an order ``l >= 2`` (``--no-pole-identity``: from order 2 on it is the check of the inserted
remainders and of ``[S_q(C)]^(l)``), a verification dimension among the fit dimensions, a start store that does not
match the run or was written for a target above the run's (its store could not be written for the run's target), a
start store or an earlier order of the run whose remainders the next order would insert unverified ('Fit records'),
a start store that records failed checks of the orders it would insert (:class:`ChecksFailed`), a zero-by-structure
record that does not name ghost-number-0 classes of an order below the target. During the run: a check of an order
that fails without raising stops the run before the next order and before the insertion model is written
(:class:`ChecksFailed`); an order ``l >= 3`` whose ``deltaS^(l)`` has a transcendental part (``zeta3``) is refused at
its step ``poles``, and one whose ghost-number-1 finite parts (``X_l``) have one after its readouts
(:class:`TranscendentalTreeSide`): the tree side, ``X_l`` and the remainders of this loop are rational.

Fit records
-----------
Every remainder class of order ``l`` (the classes the store records for ``E<l>``, ``hatDelta<l>``) carries, in the
store's driver block (:data:`STORE_RECORD`, :attr:`~hepkit_renorm.store.OrderStore.driver_record`, written into
``<name>_store.json`` next to the entries by the store's own serialisation; read back by
:func:`load_store` and from a start store) and in the manifest, the fingerprint dimensions of its fit, the dimension
of its verification and its status: :data:`VERIFIED` (fitted in ``RunOptions.fit_dimensions`` and verified on
independent samples in them and in the verification dimension, which is never a fit dimension), :data:`UNVERIFIED`
(``RunOptions.fit_verification = False``, ``--no-fit-verification``: fitted only, for a two-stage production whose
verification follows class by class and then records :data:`VERIFIED` with its dimension) or :data:`EXACT` (a class of
the tree side only). An order ``l >= 2`` inserts only verified or exact classes; a class fitted but not verified, or a
store without a record (:data:`NOT_RECORDED`), is refused by :class:`UnverifiedRemainders` before any computation,
unless ``RunOptions.insert_unverified`` (``--insert-unverified``) says so, which the manifest and a check of the run
record. The block also lists the checks of every order that failed (a later order refuses to insert such an order).

Rule 1 of GB 2.9 (Revision 2.4; step ``rule1``, at every order whose fits use ``RunOptions.fit_dimensions``: an order
``l`` with ``T > l``, every order ``l >= 2``): the set of the fit dimensions and the verification dimension must
decide, per class, terms with ``h`` hatted gamma matrices and ``t`` further hatted contractions or traces
(:func:`rule1_decides`; ``(6, 8, 10)`` decides ``h <= 5`` at ``t = 0``), where ``h`` is the most hatted-capable Dirac
matrices in a basis monomial of the class and ``t = l``, one hatted trace or contraction per loop
(:func:`rule1_requirements`; a working bound, not derived from the graphs). With verified fits an insufficient set is
refused before any loop computation of the order (:class:`RuleOneRefused`, naming the classes and the smallest set
``6, 8, ...`` that decides them); with fits that are not verified it is recorded as not deciding. The record of a class
carries ``rule1 = {h, t, set, decided}``. The one-loop localisation of the poles (step ``poles`` at order 1, ``D = 6``)
does not use these options and is not covered.
At target 1 the block is empty and not written (the store's bytes are those of the one-loop run).

Outputs (in ``RunOptions.output``)
----------------------------------
* ``<name>_tree.json``: the tree-level regularised model (HepKIT JSON, Feynman gauge);
* ``<name>_renormalised.json``: the renormalised model (tree level, counterterms ``deltaS^(L)``, ``DeltaS^(L)``,
  breaking insertions; never the B* remainders; :mod:`~hepkit_renorm.output` describes the encoding);
* ``<name>_bstar_insertions.json``: when the store's target is above the highest order computed, the insertion model
  (the renormalised model plus ``E<L>``, ``hatDelta<L>`` as insertion-only operators), from which the graphs of the
  next order are generated;
* ``<name>_store.json``: the order store (exact, :meth:`~hepkit_renorm.store.OrderStore.from_json`; with ``T > 1``
  its target and the classes of every remainder entry);
* ``<name>_order_data.json``: per order the matched loop data as exact local functionals (:data:`ORDER_DATA`);
  ``<name>_order<l>_classes.json``: the readouts per class of an order ``l >= 2``;
* ``run_report.json`` and ``run_report.txt``: what was computed, every check with its result, the results
  (constants, beta functions, evanescent coefficients, ``X_l`` on ``N``, ``r_alpha`` on ``Q``, existence
  conditions) and the timings (:class:`RunReport`); ``run_manifest.json`` (above);
* ``<name>_summary.txt``: the results of every order alone, readable (:meth:`RunReport.summary`): constants, beta
  functions and anomalous dimensions (flavour tensors written as sums over their structures), the evanescent
  coefficients and the non-zero ``r_alpha`` with the operators they multiply;
* with ``RunOptions.mass_basis`` (models with flavour matrices only): ``<name>_tree_mass_basis.json`` and
  ``<name>_renormalised_mass_basis.json``, the same models with the flavour matrices in the mass-basis
  parametrisation (:func:`~hepkit_renorm.output.mass_basis`; for the Standard Model ``y_u``, ``y_e`` diagonal and
  ``y_d = V diag`` with ``V`` the CKM matrix in the standard parametrisation), an output restriction only.

Model files of a run with ``T > 1`` or an order ``l >= 2`` are written in the internal-parameter form
(``RunOptions.coefficient_parameters``, default on for such runs; :mod:`~hepkit_renorm.output`, section
"Internal-parameter form"); the one-loop run keeps today's couplings.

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
* ``"gammaloop"``: GammaLoop's UV forest through its command-line binary ``RunOptions.gammaloop`` (``--gammaloop``),
  by the direct method: order 1 with target 1.

A name is usable only once a factory is registered under it (:data:`LOOP_BACKENDS`,
:func:`register_loop_backend`). Only ``"python"`` is registered by the driver itself; the module of another name
(:data:`LOOP_BACKEND_MODULES`; ``"gammaloop"``: ``hepkit_renorm.gammaloop_backend``) registers its back-end when it
is imported, and :func:`loop_backend_factory` imports it on first use when it exists, so the command line needs no
import of its own. A back-end that the command line does not offer (the recorded data of a test, for instance) is
added under a name of its own with :func:`add_loop_backend` (:data:`ADDED_LOOP_BACKENDS`); it is never registered
under a name of :data:`LOOP_BACKEND_NAMES`, so that the run report never names the wrong back-end. A run that names
a back-end with neither a registration nor a module is refused by that name (:class:`RunOptionsError`) before any
computation, as is ``RunOptions.gammaloop`` with a back-end other than ``"gammaloop"``. The factory builds the
back-end of each order ``l`` from the model, the order store (entries of order ``< l``), ``l`` and the options; a
factory may declare the capabilities of its back-ends as its attribute ``capabilities``
(:class:`~hepkit_renorm.backend.Capabilities`), which lets the run refuse an order before any computation. The
driver knows a back-end only by its name and what it declares: the step ``graphs`` of the run report and the manifest
name the back-end and its :attr:`~hepkit_renorm.backend.LoopBackend.cache_id` (its own identity string). Choosing
``"python"`` explicitly gives the same outputs as the default.

From order 2 on, the driver makes ONE :func:`~hepkit_renorm.output.insertion_model` call per order, in format version
2 whatever the run's ``schema`` and in a FORM the back-end declares it reads (:data:`INSERTION_MODEL_FORMS`:
``"coupling"`` or ``"coefficient_parameters"``, declared in ``Capabilities.insertion_model_forms`` or a factory attribute
of that name; the run's own form when the back-end reads it, else another it reads; a back-end that declares no form,
or only forms the driver does not write, is refused before any computation; the run's own output files keep the run's
form) (step ``insertion_model``: the renormalised model plus the B* remainders of the store
the order inserts, with the writer's antighost vertices; written to ``<name>_order<l>_insertions.json``, its path and
sha256 in the manifest), before it builds the back-end, and hands that model to the factory as
``options.insertion_model``, an :class:`InsertionModel` (the :class:`~hepkit_renorm.output.WrittenModel` the writer
returned, the absolute path of the file and its sha256): the one source from which a back-end generates the order's
graphs; a back-end never writes a second one from the store, nor reads another file. The driver checks that every
vertex family the order's graphs insert (:class:`InsertionMissing`) is an operator of that model. A factory that declares no ``capabilities`` is taken to reach one loop (:data:`UNDECLARED_MAX_ORDER`). A back-end raises for a graph
it refuses, fails or times out on (the class is then recorded refused, never a zero sum).

Units and conventions of the results: the report's. Renormalisation constants ``delta Z_Phi`` and ``delta p``
without the factor ``(1/(16 pi^2))^l / eps`` (bare ``Phi_0 = Z^(1/2) Phi``, ``p_0 = mu^(w_p eps) (p + delta p)``,
``w_p`` the derived loop weight); ``beta_p = mu dp/dmu = sum_l 2 l delta p^(l) / (16 pi^2)^l`` and ``gamma_Phi =
(1/2) mu d ln Z_Phi / d mu = -sum_l l delta Z_Phi^(l) / (16 pi^2)^l`` (leading poles; the coefficients are given in
units of ``(1/(16 pi^2))^l``); ``X_l`` and ``r_alpha`` in units of ``(1/(16 pi^2))^l``. Class data of order ``l``
are amplitudes in ``(i/(16 pi^2))^l``; every fitted functional is a vertex function, ``i^(l-1)`` times the readout
(:mod:`~hepkit_renorm.matching`, 'Units'; :mod:`~hepkit_renorm.orders`, 'The convention of the class data').
"""

from __future__ import annotations

import dataclasses
import functools
import hashlib
import importlib
import importlib.util
import json
import os
import platform
import re
import time
from fractions import Fraction
from math import floor
from collections.abc import Callable, Mapping, Sequence
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
from symbolica import Expression

from .backend import Capabilities, LoopBackend
from .brst import BRST
from .class_results import ClassComputer, ResultCache
from .classes import leg_classes
from .exact import default_field
from .fingerprint import is_zero
from .flavour_checks import FlavourCheck, covariance, diagonal_reduction, reference_mismatch
from .functional import Density, LocalFunctional
from .laurent import Readout
from .loopdata import ResolvedLoopData, localise, recorded
from .loops import OneLoopBackend
from .matching import (
    BREAKING,
    FIT_DIMENSIONS,
    POLE,
    FunctionalData,
    MatchingError,
    OrderContext,
    anomalous_dimensions,
    beta_functions,
    feynman_gauge,
    match_breaking,
    match_local,
    match_remainder,
    match_singular,
    pole_identity,
    quadratic_by_pole_order,
)
from .orders import (
    ClassCoverageError,
    OrderResult,
    StructuralZero,
    check_class_coverage,
    check_insertable,
    check_prefix,
    counterterm_model,
    fit_keys,
    loop_factor,
    tree_classes,
    tree_series,
    update_store,
)
from .output import WriterOptions, insertion_model, mass_basis, tree_model
from .parametric import Polynomial
from .quadratic import quadratic_pieces
from .spec import Model, builtin_model, load_model
from .st_solve import AnomalyError, ExistenceError, solve_restoring, standard_normalisation
from .store import LaurentKey, OrderStore, Role, StoreEntry, tree_store

__all__ = [
    "ADDED_LOOP_BACKENDS",
    "LOOP_BACKENDS",
    "LOOP_BACKEND_MODULES",
    "LOOP_BACKEND_NAMES",
    "LOOP_WORDS",
    "MANIFEST",
    "MAX_ORDER",
    "ORDER_DATA",
    "STORE_RECORD",
    "UNDECLARED_MAX_ORDER",
    "BackendCapabilityError",
    "Check",
    "ChecksFailed",
    "ClassRefused",
    "ClassSelection",
    "INSERTION_MODEL_FORMS",
    "FORMS_FIELD",
    "IncompleteClassSelection",
    "RuleOneRefused",
    "InsertionMissing",
    "InsertionModel",
    "LoopBackendFactory",
    "ManifestMismatch",
    "OrderNotSupported",
    "OrderSelection",
    "ReferenceRun",
    "RunOptions",
    "RunOptionsError",
    "RunReport",
    "RunResult",
    "Step",
    "TranscendentalTreeSide",
    "UnverifiedRemainders",
    "add_loop_backend",
    "check_capabilities",
    "check_coverage",
    "flavour_checks",
    "forest_classes",
    "load_selection",
    "load_store",
    "rule1_decides",
    "rule1_minimal_set",
    "rule1_requirements",
    "rule1_bound",
    "loop_backend_factory",
    "missing_for_order",
    "register_loop_backend",
    "renormalise",
    "resolve_model",
    "run_from_store",
]


ORDER_DATA = (
    "per order l: C with deltaS^(l) = (1/(16 pi^2))^l C / eps (from the ghost-number-0 poles) and X_l in "
    "units of (1/(16 pi^2))^l (from P N1 of the ghost-number-1 classes), as canonical Symbolica strings of "
    "their densities: LocalFunctional(model.fields, Expression.parse(s), _canonical=True)"
)

MANIFEST = "run_manifest.json"
"""The file name of the run manifest (module docstring, 'Manifest, resume, start store')."""

MAX_ORDER = 4
"""The highest loop order the loop runs (the interfaces are designed for ``l = 4``; BRIEF, PI decision of
2026-11-29 15:50 UTC); any higher order is refused before any computation."""

LOOP_WORDS = {1: "one-loop", 2: "two-loop", 3: "three-loop", 4: "four-loop", 5: "five-loop"}
"""The loop count of an order, as the refusals name it."""

INSERTION_MODEL_FORMS = ("coupling", "coefficient_parameters")
"""The insertion-model forms the driver writes (module docstring, 'Loop back-ends'): ``"coupling"`` (every coupling an
expression in the model's parameters, ``WriterOptions(coefficient_parameters=False)``) and ``"coefficient_parameters"``
(the internal-parameter form). A back-end names those it reads in ``Capabilities.insertion_model_forms`` (or, while its
``Capabilities`` has no such field, in a factory attribute of that name)."""

FORMS_FIELD = "insertion_model_forms"
"""The name of the declaration of the insertion-model forms a back-end reads (:data:`INSERTION_MODEL_FORMS`)."""

UNDECLARED_MAX_ORDER = 1
"""The highest order a loop back-end whose factory declares no ``capabilities`` may be assumed to reach: one loop. A
run of a higher order with such a back-end is refused before any computation, naming the back-end (module docstring,
'Refusals')."""

STORE_RECORD = "driver_record"
"""The key of the driver's own block in a written order store (module docstring, 'Fit records'): the fit and
verification dimensions, the deciding set of rule 1 and the status of every remainder class, and the failed checks of
every order; part of the store's schema (:attr:`~hepkit_renorm.store.OrderStore.driver_record`, read and written by
:meth:`~hepkit_renorm.store.OrderStore.from_json` / ``to_json``)."""

VERIFIED = "verified"
UNVERIFIED = "fitted, not verified"
NOT_RECORDED = "not recorded"
EXACT = "exact (tree side, no loop fit)"
RULE1_NOT_RECORDED = "verified, but no rule-1 record"
RULE1_NOT_DECIDED = "verified on a set that rule 1 does not support"
"""The statuses of a remainder class in the store's driver block (module docstring, 'Fit records'); an order inserts
the classes ``VERIFIED`` and ``EXACT`` only, the others with ``RunOptions.insert_unverified``."""


class OrderNotSupported(NotImplementedError):
    """The target order needs pieces that are not available (:func:`missing_for_order`, the back-end's
    capabilities)."""


class BackendCapabilityError(OrderNotSupported):
    """The loop back-end does not reach the order, the bookkeeping or the exactness the run asks for (module
    docstring, 'Refusals'); the message names the loop count."""


class RunOptionsError(ValueError):
    """The options cannot apply to the model (raised before any computation)."""


class ManifestMismatch(RunOptionsError):
    """``--resume`` in a directory whose manifest describes another run (raised before any computation)."""


class IncompleteClassSelection(RuntimeError):
    """A step that needs every class of a fit with an order-``l`` graph meets a class the selection does not hold
    (``missing``: the classes). A missing class is never a zero."""

    def __init__(self, message: str, missing: Sequence[tuple[str, ...]] = ()) -> None:
        super().__init__(message)
        self.missing = [tuple(c) for c in missing]


class TranscendentalTreeSide(OrderNotSupported):
    """``deltaS^(l)`` of an order ``l >= 3`` has a transcendental part (``zeta3``, ...), or the finite part of a
    ghost-number-1 class that enters ``X_l`` has one: the tree side of the order identities, ``X_l`` and the
    remainders of this loop are rational (module docstring, 'Refusals'); raised at the step ``poles`` (``deltaS``)
    or after the readouts (``X_l``), never dropped."""


class ChecksFailed(RuntimeError):
    """A check of an order failed without raising (``failed``: the names of the failed checks): the next order, and the
    insertion model that would carry this order's remainders into it, are refused (module docstring, 'Refusals')."""

    def __init__(self, message: str, failed: Sequence[str] = ()) -> None:
        super().__init__(message)
        self.failed = list(failed)


class ChecksNotRecorded(RunOptionsError):
    """A start store does not record the failed checks and the C10 result of the orders an order ``l >= 2`` would
    insert (``orders``), without ``RunOptions.insert_unchecked``; raised before any computation."""

    def __init__(self, message: str, orders: Sequence[int] = ()) -> None:
        super().__init__(message)
        self.orders = list(orders)


class UnverifiedRemainders(RunOptionsError):
    """An order ``l >= 2`` would insert remainders whose fits are recorded "fitted, not verified" or are not recorded
    (``classes``: ``{entry: [class, ...]}``), without ``RunOptions.insert_unverified`` (module docstring, 'Fit
    records'); raised before any computation."""

    def __init__(self, message: str, classes: Mapping[str, Sequence] | None = None) -> None:
        super().__init__(message)
        self.classes = {k: list(v) for k, v in (classes or {}).items()}


class RuleOneRefused(RunOptionsError):
    """The fit and verification dimensions of a run do not decide the data of some classes (rule 1 of GB 2.9,
    :func:`rule1_decides`; ``classes``: ``{class: (h, t)}``); raised before any loop computation of the order."""

    def __init__(self, message: str, classes: Mapping[str, tuple[int, int]] | None = None) -> None:
        super().__init__(message)
        self.classes = dict(classes or {})


class InsertionMissing(RuntimeError):
    """A vertex entry of a lower order that the order-``l`` graphs must insert (``hatDelta<L>``, ``E<L>``,
    ``DeltaS<L>``, non-zero) has no vertex family in the graph generation (``missing``: the entry names)."""

    def __init__(self, message: str, missing: Sequence[str] = ()) -> None:
        super().__init__(message)
        self.missing = list(missing)


class ClassRefused(RuntimeError):
    """The loop back-end refused a graph of a selected class (``refused``: ``{class: "ErrorName: message"}``): those
    classes have no class sum, and the loop stops."""

    def __init__(self, message: str, refused: Mapping[tuple[str, ...], str]) -> None:
        super().__init__(message)
        self.refused = {tuple(c): r for c, r in refused.items()}


def missing_for_order(order: int) -> list[str]:
    """What the order loop lacks at loop order ``order`` for every back-end: nothing for ``1 <= order <=``
    :data:`MAX_ORDER` (an order is then refused by the chosen back-end's capabilities only,
    :func:`check_capabilities`), the reason for a higher order."""
    if order < 1:
        raise ValueError(f"the loop order is >= 1, got {order}")
    if order <= MAX_ORDER:
        return []
    return [
        f"orders above {MAX_ORDER}: the order loop, its store keys, windows and back-end requests are designed and "
        f"tested up to l = {MAX_ORDER} ({LOOP_WORDS.get(order, f'{order}-loop')} graphs are not planned)"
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
    :data:`LOOP_BACKEND_NAMES` with a registered back-end or a name added by :func:`add_loop_backend` (module
    docstring, 'Loop back-ends'); ``gammaloop``: the GammaLoop command-line binary of the back-end ``"gammaloop"``
    (refused with any other back-end).

    The order loop (module docstring): ``target``: the target order ``T >= order`` (default ``order``): the B*
    remainders of every order ``l < T`` are written to the depth ``T - l``; ``bookkeeping``: ``"B"`` (B*, the
    default) or ``"A"`` (needs a back-end with exact finite parts at ``l >= 2``); ``classes``: the class selection of
    the orders ``l >= 2`` (``"all"``, a JSON file, a mapping or a :class:`ClassSelection`; required for every such
    order); ``coefficient_parameters``: the internal-parameter form of the written models (default: on when ``T >
    1`` or ``order >= 2``); ``start_store``: an order store of an earlier run to start from; ``resume``: continue
    the run of the manifest in ``output``; ``structural``: zero-by-structure records of ``E<L>``
    (:class:`~hepkit_renorm.orders.StructuralZero`, C10 (a')), passed to the checks and recorded in the manifest;
    ``fixed``: parameter values fixed in every order step (default: Feynman gauge); ``basis``: the basis of the
    fits of an order ``l >= 2``, ``basis(ctx, ghost_number, classes)`` (default: the all-order basis restricted to
    the classes; a model without one, such as a toy, passes its own); ``lp_check``: at ``l = 1`` with ``T > 1`` also
    compute eq:m-LP, against which ``hatDelta1[0]`` is checked; ``families``: the vertex families of the graphs of an
    order ``l >= 2``, ``families(model, store, l, bookkeeping)`` (default
    :func:`~hepkit_renorm.diagrams.store_families` in the forest form; a toy whose couplings the parameter space
    cannot grade passes its own); ``fit_dimensions``: the fingerprint dimensions of the per-key and per-class fits
    (:func:`~hepkit_renorm.orders.fit_keys`, :func:`~hepkit_renorm.matching.match_local`, at ``l = 1`` the eq:m-LP fit
    :func:`~hepkit_renorm.matching.match_remainder`, at ``l >= 2`` :func:`~hepkit_renorm.matching.match_singular`;
    default :data:`~hepkit_renorm.matching.FIT_DIMENSIONS`, ``(6, 8)`` for eq:m-LP), each
    fit verified in them and two dimensions above the highest, or in ``fit_check_dimension`` when given, which is never
    one of the fit dimensions (a part of the data that vanishes only there, such as ``-(D - 6) X``, would be dropped
    unseen: :class:`RunOptionsError`); ``fit_verification``: ``False`` makes the fits without any verification (the
    store and the manifest record every remainder class "fitted, not verified"; the one-loop back-end evaluates a
    ghost-number-1 graph in ``D = 8`` many times slower than in ``D = 6``); ``insert_unverified``: an order ``l >= 2``
    inserts remainders whose fits are recorded "fitted, not verified" or not recorded at all (refused without it;
    module docstring, 'Fit records'); ``insertion_model``: set by the driver only, in the options it hands to the
    back-end factory of an order ``l >= 2``: the :class:`InsertionModel` the driver wrote for that order, the one
    source of the order's inserted vertices (module docstring, 'Loop back-ends'; a value from the caller is
    refused); ``insert_unchecked``: an order ``l >= 2`` inserts a start store that does not record the failed checks
    and the C10 result of its orders (refused without it); ``gammaloop_wall_limits``: per-class wall limits (seconds)
    of the back-end ``gammaloop``, keyed by the classes of the model's list in their leg order (checked before any
    computation; the back-end reads them from the options)."""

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
    target: int | None = None
    bookkeeping: str = "B"
    classes: Any = None
    coefficient_parameters: bool | None = None
    start_store: Path | str | None = None
    resume: bool = False
    structural: Sequence[StructuralZero] = ()
    fixed: Mapping[str, Any] | None = None
    basis: Callable[[OrderContext, int, list[tuple[str, ...]]], Any] | None = None
    lp_check: bool = True
    families: Callable[[Model, OrderStore, int, str], Sequence] | None = None
    fit_dimensions: tuple[int, ...] | None = None
    fit_check_dimension: int | None = None
    fit_verification: bool = True
    insert_unverified: bool = False
    insertion_model: InsertionModel | None = None
    insert_unchecked: bool = False
    gammaloop_wall_limits: Mapping[Any, float] | None = None


# ---------------------------------------------------------------------------------------------- loop back-ends
@dataclass(frozen=True)
class InsertionModel:
    """The insertion model of an order ``l >= 2`` as the driver hands it to the back-end factory
    (``RunOptions.insertion_model``; module docstring, 'Loop back-ends'): ``model`` the
    :class:`~hepkit_renorm.output.WrittenModel` of the driver's one format-2 :func:`~hepkit_renorm.output.insertion_model`
    call for the order (``model.data`` the document, ``model.load()`` the HepKIT model, ``model.reverse_map``),
    ``path`` the absolute path of the file it was written to, ``sha256`` the digest of that file (both in the
    manifest), ``order`` the order whose graphs it serves, ``form`` the insertion-model form it is written in (one of
    :data:`INSERTION_MODEL_FORMS` that the back-end declares it accepts). Every vertex family the order's graphs insert is an
    operator of it, the writer's antighost vertices of the B* remainders included."""

    model: Any
    path: Path
    sha256: str
    order: int
    form: str = "coupling"


LoopBackendFactory = Callable[[Model, OrderStore, int, "RunOptions"], LoopBackend]
"""Builds the loop back-end of order ``l``: ``factory(model, store, l, options)`` (module docstring, 'Loop
back-ends'); may declare its back-ends' capabilities as its attribute ``capabilities``."""

LOOP_BACKEND_NAMES = ("python", "gammaloop")
"""The names a run may give as ``RunOptions.loop_backend`` on the command line (the choices of
``--loop-backend``)."""


def _python_backend(model: Model, store: OrderStore, order: int, options: RunOptions) -> LoopBackend:
    return OneLoopBackend()


_python_backend.capabilities = OneLoopBackend.capabilities  # type: ignore[attr-defined]

LOOP_BACKENDS: dict[str, LoopBackendFactory] = {"python": _python_backend}
"""The registered back-ends by name (:func:`register_loop_backend`); a name of :data:`LOOP_BACKEND_NAMES` without an
entry here is refused unless its module (:data:`LOOP_BACKEND_MODULES`) registers one when imported."""

LOOP_BACKEND_MODULES: dict[str, str | None] = {"python": None, "gammaloop": "hepkit_renorm.gammaloop_backend"}
"""The module of each name that registers its back-end on import (:func:`register_loop_backend` at module level);
:func:`loop_backend_factory` imports it when the name is not registered yet and the module exists (``None``: the
driver registers the back-end itself)."""

ADDED_LOOP_BACKENDS: dict[str, LoopBackendFactory] = {}
"""Back-ends under names of their own that the command line does not offer (:func:`add_loop_backend`)."""

_NAME = re.compile(r"[a-z][a-z0-9_]*\Z")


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


def add_loop_backend(name: str, factory: LoopBackendFactory) -> None:
    """Add ``factory`` under a name of its own (lowercase letters, digits, ``_``), outside :data:`LOOP_BACKEND_NAMES`:
    a back-end the command line does not offer, named by that name in the run report and the manifest (module
    docstring, 'Loop back-ends'). A name of :data:`LOOP_BACKEND_NAMES` or one already added is refused
    (:class:`ValueError`)."""
    if not isinstance(name, str) or not _NAME.match(name):
        raise ValueError(f"a loop back-end name is lowercase letters, digits and '_', got {name!r}")
    if name in LOOP_BACKEND_NAMES:
        raise ValueError(
            f"{name!r} is a name of the command line ({list(LOOP_BACKEND_NAMES)}): register_loop_backend registers it"
        )
    if name in ADDED_LOOP_BACKENDS:
        raise ValueError(f"a loop back-end is already added under {name!r}")
    ADDED_LOOP_BACKENDS[name] = factory


def loop_backend_factory(options: RunOptions) -> LoopBackendFactory:
    """The factory of ``options.loop_backend``, importing the name's module (:data:`LOOP_BACKEND_MODULES`) first when
    the name is not registered and the module exists; :class:`RunOptionsError` for an unknown name, a name without a
    registered back-end after that, or ``options.gammaloop`` with a back-end other than ``"gammaloop"``."""
    name = options.loop_backend
    if name in ADDED_LOOP_BACKENDS:
        if options.gammaloop is not None:
            raise RunOptionsError(
                f"a GammaLoop binary ({options.gammaloop}) is given, but the loop back-end is {name!r}; "
                "it applies to the back-end 'gammaloop' only"
            )
        return ADDED_LOOP_BACKENDS[name]
    if name not in LOOP_BACKEND_NAMES:
        added = f" (added: {sorted(ADDED_LOOP_BACKENDS)})" if ADDED_LOOP_BACKENDS else ""
        raise RunOptionsError(f"unknown loop back-end {name!r}; the names are {list(LOOP_BACKEND_NAMES)}{added}")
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


def _loops(n: int) -> str:
    return LOOP_WORDS.get(n, f"{n}-loop")


def check_capabilities(
    name: str, capabilities: Capabilities, order: int, bookkeeping: str = "B", target: int | None = None
) -> None:
    """Refuse (:class:`BackendCapabilityError`) an order ``order`` that the back-end ``name`` with ``capabilities``
    cannot serve: more loops than ``max_order`` (the message names the loop count), at ``order >= 2`` a bookkeeping
    it does not implement, or bookkeeping A without exact finite parts; a ``target`` above the order, whose remainders
    of this order need the hatted parts of its finite part, unless the back-end declares them (``hatted_constant``)."""
    m = capabilities.max_order
    if order > m:
        raise BackendCapabilityError(
            f"order {order} needs {_loops(order)} graphs: the loop back-end {name!r} reaches {_loops(m)} graphs only "
            f"(capabilities max_order {m}). No loop back-end of this package reaches {_loops(order)} graphs: a run of "
            "this order needs one of your own, added with driver.add_loop_backend"
        )
    if target is not None and target > order and not getattr(capabilities, "hatted_constant", None):
        said = (
            "returns the finite part projected to four dimensions (capabilities hatted_constant False)"
            if getattr(capabilities, "hatted_constant", None) is False
            else "does not say whether its finite part holds the hatted parts (capabilities hatted_constant)"
        )
        raise BackendCapabilityError(
            f"target {target} above order {order}: the loop back-end {name!r} {said}, and the remainders E{order}, "
            f"hatDelta{order} of a higher target are made of these parts; use a target equal to the order, or a "
            "back-end that has them ('python' at one loop)"
        )
    if order >= 2 and bookkeeping == "A" and not capabilities.exact_finite:
        raise BackendCapabilityError(
            f"bookkeeping A at order {order} needs exact finite parts (the complete finite parts of every class, "
            f"Readout.at_eta_eps); the loop back-end {name!r} has none (exact_finite False): use bookkeeping B"
        )
    if order >= 2 and bookkeeping not in capabilities.bookkeepings:
        raise BackendCapabilityError(
            f"bookkeeping {bookkeeping} at order {order}: the loop back-end {name!r} implements "
            f"{sorted(capabilities.bookkeepings)} only"
        )


# ---------------------------------------------------------------------------------------------- class selections
_SCOPES = ("all", "poles", "readouts")


@dataclass(frozen=True)
class OrderSelection:
    """The classes of one order ``l >= 2`` (module docstring, 'Class selection'): ``classes[g]`` the resolved classes
    of ghost number ``g`` (``None``: every class); ``through``: ``"all"``, ``"poles"`` (the loop stops after
    ``deltaS^(l)`` and the pole identity) or ``"readouts"`` (it stops after the readouts), ``reason`` says why;
    ``excluded``: recorded only."""

    order: int
    classes: Mapping[int, tuple[tuple[str, ...], ...] | None]
    through: str = "all"
    reason: str = ""
    excluded: Mapping[str, Any] = field(default_factory=dict)


@dataclass(frozen=True)
class ClassSelection:
    """The class selections of the orders ``l >= 2`` of a run: ``orders[l]``; ``source``: where it was read
    (``"all"``, a path, ``"mapping"``); ``document``: the document as read (recorded in the manifest)."""

    orders: Mapping[int, OrderSelection]
    source: str
    document: Any

    def order(self, lo: int) -> OrderSelection | None:
        return self.orders.get(lo)

    @property
    def digest(self) -> str:
        return hashlib.sha256(json.dumps(self.document, sort_keys=True, default=str).encode()).hexdigest()


def _classes_of(value: Any, what: str) -> tuple[tuple[str, ...], ...] | None:
    if value is None or value == "all":
        return None
    if isinstance(value, str) or not isinstance(value, Sequence):
        raise RunOptionsError(f"{what}: 'all' or a list of classes (lists of field names), got {value!r}")
    out = []
    for c in value:
        if isinstance(c, str) or not isinstance(c, Sequence) or not c or not all(isinstance(x, str) for x in c):
            raise RunOptionsError(f"{what}: a class is a non-empty list of field names, got {c!r}")
        out.append(tuple(c))
    return tuple(out)


def _order_selection(order: int, doc: Mapping) -> OrderSelection:
    unknown = set(doc) - {"order", "ghost_number_0", "ghost_number_1", "through", "reason", "excluded"}
    if unknown:
        raise RunOptionsError(f"class selection of order {order}: unknown keys {sorted(unknown)}")
    through = doc.get("through", "all")
    if through not in _SCOPES:
        raise RunOptionsError(f"class selection of order {order}: 'through' is one of {list(_SCOPES)}, got {through!r}")
    if through != "all" and not doc.get("reason"):
        raise RunOptionsError(f"class selection of order {order}: a scope {through!r} needs its 'reason'")
    for g in (0, 1):
        if f"ghost_number_{g}" not in doc:
            raise RunOptionsError(
                f"class selection of order {order}: 'ghost_number_{g}' is missing ('all' or a list; [] for none): "
                "a selection is explicit, never a default"
            )
    return OrderSelection(
        order,
        {g: _classes_of(doc[f"ghost_number_{g}"], f"order {order}, ghost number {g}") for g in (0, 1)},
        through,
        str(doc.get("reason", "")),
        dict(doc.get("excluded", {})),
    )


def load_selection(spec: Any, orders: Sequence[int]) -> ClassSelection | None:
    """The class selection of ``RunOptions.classes`` for the orders ``orders`` (``l >= 2``; module docstring, 'Class
    selection'): ``"all"``, a path of a JSON document, a mapping or a :class:`ClassSelection`. ``None`` when ``spec``
    is ``None``. Every order of ``orders`` must be covered (:class:`RunOptionsError`)."""
    if spec is None:
        return None
    if isinstance(spec, ClassSelection):
        sel = spec
    elif isinstance(spec, str) and spec == "all":
        doc = {"orders": {str(lo): {"ghost_number_0": "all", "ghost_number_1": "all"} for lo in orders}}
        sel = _selection_from(doc, "all")
    elif isinstance(spec, Mapping):
        sel = _selection_from(dict(spec), "mapping")
    else:
        path = Path(spec)
        if not path.is_file():
            raise RunOptionsError(f"the class selection {spec!r} is neither 'all' nor a file")
        try:
            doc = json.loads(path.read_text())
        except json.JSONDecodeError as exc:
            raise RunOptionsError(f"the class selection {path} is not JSON: {exc}") from exc
        sel = _selection_from(doc, str(path))
    missing = [lo for lo in orders if sel.order(lo) is None]
    if missing:
        raise RunOptionsError(f"the class selection ({sel.source}) has no entry for the order(s) {missing}")
    return sel


def _selection_from(doc: Any, source: str) -> ClassSelection:
    if not isinstance(doc, Mapping):
        raise RunOptionsError(f"the class selection ({source}) is a JSON object, got {type(doc).__name__}")
    if "orders" in doc:
        if set(doc) - {"orders"}:
            raise RunOptionsError(f"the class selection ({source}): with 'orders' no other top-level key")
        per = {}
        for key, sub in doc["orders"].items():
            lo = int(key)
            if lo < 2:
                raise RunOptionsError(f"the class selection ({source}): order 1 always runs on every class")
            per[lo] = _order_selection(lo, sub)
        return ClassSelection(per, source, doc)
    if "order" not in doc:
        raise RunOptionsError(f"the class selection ({source}) names its order ('order') or holds 'orders'")
    lo = int(doc["order"])
    if lo < 2:
        raise RunOptionsError(f"the class selection ({source}): order 1 always runs on every class")
    return ClassSelection({lo: _order_selection(lo, doc)}, source, doc)


def _universe(model: Model, g: int) -> list[tuple[str, ...]]:
    return [tuple(c.fields) for c in leg_classes(model, g, physical=False)]


def _resolve_selection(model: Model, sel: OrderSelection) -> dict[int, list[tuple[str, ...]]]:
    """``{g: classes}`` of an order selection, each class the model's class with the same field multiset
    (:class:`RunOptionsError` for an unknown class, one of another ghost number, or a duplicate)."""
    out: dict[int, list[tuple[str, ...]]] = {}
    for g in (0, 1):
        universe = _universe(model, g)
        listed = sel.classes.get(g)
        if listed is None:
            out[g] = universe
            continue
        by_multiset = {tuple(sorted(c)): c for c in universe}
        resolved: list[tuple[str, ...]] = []
        for c in listed:
            match = by_multiset.get(tuple(sorted(c)))
            if match is None:
                try:
                    why = f"ghost number {sum(model.fields[x].ghost_number for x in c)}, not {g}"
                except KeyError:
                    why = "unknown field"
                if why.endswith(f"{g}, not {g}"):
                    why = "not a class of the model's list"
                raise RunOptionsError(
                    f"class selection of order {sel.order}, ghost number {g}: {list(c)} is refused ({why}; the "
                    "classes are those of leg_classes(model, g, physical=False))"
                )
            if match in resolved:
                raise RunOptionsError(f"class selection of order {sel.order}: {list(c)} is listed twice")
            resolved.append(match)
        out[g] = resolved
    _check_excluded(model, sel, out)
    return out


def _check_excluded(model: Model, sel: OrderSelection, selected: Mapping[int, Sequence[tuple[str, ...]]]) -> None:
    """``excluded`` of a selection (review m6 (c)): ``{"ghost_number_0": [classes], "ghost_number_1": [classes],
    "reason": "..."}``; every class a class of the model's list of that ghost number, none selected as well, a reason
    when any class is excluded (:class:`RunOptionsError`)."""
    ex = sel.excluded
    if not ex:
        return
    if not isinstance(ex, Mapping):
        raise RunOptionsError(f"class selection of order {sel.order}: 'excluded' is a mapping, got {ex!r}")
    unknown = set(ex) - {"ghost_number_0", "ghost_number_1", "reason"}
    if unknown:
        raise RunOptionsError(f"class selection of order {sel.order}: 'excluded' has unknown keys {sorted(unknown)}")
    named = False
    for g in (0, 1):
        listed = _classes_of(ex.get(f"ghost_number_{g}", []), f"order {sel.order}, excluded, ghost number {g}") or ()
        universe = {tuple(sorted(c)) for c in _universe(model, g)}
        chosen = {tuple(sorted(c)) for c in selected.get(g, ())}
        for c in listed:
            named = True
            if tuple(sorted(c)) not in universe:
                raise RunOptionsError(
                    f"class selection of order {sel.order}: the excluded {list(c)} is not a ghost-number-{g} class of "
                    "the model's list"
                )
            if tuple(sorted(c)) in chosen:
                raise RunOptionsError(f"class selection of order {sel.order}: {list(c)} is both selected and excluded")
    if named and not ex.get("reason"):
        raise RunOptionsError(f"class selection of order {sel.order}: excluded classes need their 'reason'")


# ---------------------------------------------------------------------------------------------- report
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
            if "readouts" in res:
                lines.append(f"  readouts of {len(res['readouts'])} selected classes (<name>_order<l>_classes.json)")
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
    """The outcome: the model, the order store, the results of every order, the written model and the report
    (``status`` ``done`` or ``partial``; ``manifest`` the run manifest)."""

    model: Model
    brst: BRST
    store: OrderStore
    orders: list[OrderResult]
    contexts: list[OrderContext]
    written: object
    report: RunReport
    loop_data: list[ResolvedLoopData]
    manifest: dict[str, Any] = field(default_factory=dict)
    readouts: dict[int, dict] = field(default_factory=dict)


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


def _on_class(model: Model, f: LocalFunctional, cls: Sequence[str]) -> LocalFunctional:
    """The part of ``f`` on the leg class ``cls`` (any field order)."""
    want = sorted(cls)
    return LocalFunctional.integrate(
        Density.from_monomials(model.fields, [m for m in f.monomials() if sorted(m.fields()) == want])
    )


def _canonical(f: LocalFunctional) -> str:
    return f.expr.to_canonical_string() if not f.is_zero() else "0"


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


def _digest_text(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def _utc() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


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


# ---------------------------------------------------------------------------------------------- class coverage
def forest_classes(model: Model, computer: ClassComputer) -> dict[int, list[tuple[str, ...]]]:
    """``F^g_l`` (C10 (1), GB 2.9): the classes of ``leg_classes(model, g, physical=False)``, ``g = 0, 1``, with at
    least one graph of the order of ``computer`` (its graph enumeration; nothing is evaluated)."""
    return {g: [c for c in _universe(model, g) if computer.records(c)[1]] for g in (0, 1)}


_NOT_A_STORED_LEG = ("antighost", "auxiliary")


def _storable(model: Model, cls: Sequence[str]) -> bool:
    """A class a B* entry records (the rule of :class:`~hepkit_renorm.orders.KeyFits`: at least two legs, no
    antighost or auxiliary leg; GB 2.2)."""
    return len(cls) >= 2 and not any(model.fields[x].kind in _NOT_A_STORED_LEG for x in cls)


def check_coverage(
    store: OrderStore,
    model: Model,
    brst: BRST,
    *,
    forest: Mapping[int, Mapping[int, Sequence[tuple[str, ...]]]],
    tree: Mapping[int, Sequence[tuple[str, ...]]],
    trees: Mapping[int, Mapping[int, LocalFunctional]],
    structural: Sequence[StructuralZero] = (),
) -> dict[str, Any]:
    """Step 10b of the order loop (module docstring): C10 (:func:`~hepkit_renorm.orders.check_class_coverage`) on
    ``store`` for every order ``L`` below its target, with ``forest[L][g]`` = ``F^g_L`` (:func:`forest_classes`),
    ``tree[L]`` = ``T_L`` (:func:`~hepkit_renorm.orders.tree_classes`) and ``trees[L]`` the tree side of order ``L``
    (:func:`~hepkit_renorm.orders.tree_series`, the functional the order step used), so that the tree part is checked
    on every stored class (C10 (b)), and the ghost equation (C10 (c)).

    A B* entry records only classes with at least two legs and no antighost or auxiliary leg
    (:class:`~hepkit_renorm.orders.KeyFits`, GB 2.2), so ``F^g_L`` is compared on those; a class of ``F^g_L`` outside
    them (a one-leg class such as the ghost tadpole ``(gh_X,)``) is listed in the result and must carry no part of
    any B* entry of order ``L`` (``E<L>``, ``hatDelta<L>``; the fits ran on it, so a non-zero part there would be a
    vertex no record names). Why a one-leg class needs no B* record: a vertex with one leg can never sit inside a
    one-particle-irreducible graph (its only line is a bridge: cutting it separates the vertex), and the remainders
    enter loop graphs only, never the tree side (GB 2.1; ``T^(l)`` is built from the counterterms ``C^(L)``), so no
    B* part on such a class can change any later readout; the store holds nothing for it (antighost classes are the
    ``src_A~`` images that the writer generates; GB 2.2 of Revision 2.4: a one-leg class is never inserted, and a
    non-zero part there is refused here as the symmetric-phase diagnostic GB allows: in every model run today such a
    part means an error; a recording mode comes with a model that needs it, a neutral scalar's tadpole. The refusal as
    the default is the coordinator's decision of 2026-12-02, not the PI's). Raises :class:`~hepkit_renorm.orders.ClassCoverageError`;
    returns the counts of the sets and the classes not storable."""
    storable: dict[int, dict[int, list[tuple[str, ...]]]] = {}
    outside: dict[int, dict[int, list[tuple[str, ...]]]] = {}
    tree_storable = {L: [tuple(c) for c in cs if _storable(model, c)] for L, cs in tree.items()}
    for L in sorted(set(forest) | set(tree)):
        per = forest.get(L, {})
        storable[L] = {g: [tuple(c) for c in cs if _storable(model, c)] for g, cs in per.items()}
        outside[L] = {g: [tuple(c) for c in cs if not _storable(model, c)] for g, cs in per.items()}
        outside[L]["tree"] = [tuple(c) for c in tree.get(L, ()) if not _storable(model, c)]
        keys = {tuple(sorted(c)) for cs in outside[L].values() for c in cs}
        for entry in store:
            if entry.loop_order != L or entry.bookkeeping != "B" or not entry.vertex:
                continue
            for k, f in entry.laurent.items():
                hit = [c for c in f.leg_classes() if tuple(sorted(c)) in keys]
                if hit:
                    raise ClassCoverageError(
                        f"order {L}: {entry.name}{k} has a part on {hit}, classes of F_{L} that a B* entry records "
                        "never (one-leg, antighost or auxiliary): a vertex no class record names"
                    )
    check_class_coverage(store, storable, tree_storable, model=model, brst=brst, trees=trees, structural=structural)
    rec = store.remainder_classes
    out: dict[str, Any] = {}
    for L in sorted(storable):
        out[f"F^0_{L}"] = len(storable[L].get(0, ()))
        out[f"F^1_{L}"] = len(storable[L].get(1, ()))
        for g in (0, 1, "tree"):
            if outside[L].get(g):
                name = f"T_{L}" if g == "tree" else f"F^{g}_{L}"
                out[f"{name} not storable, no B* part"] = [list(c) for c in outside[L][g]]
        out[f"T_{L}"] = len(tree_storable.get(L, ()))
        out[f"recorded E{L}"] = len(rec.get(f"E{L}", ()))
        out[f"recorded hatDelta{L}"] = len(rec.get(f"hatDelta{L}", ()))
    return out


# ---------------------------------------------------------------------------------------------- the plan of a run
@dataclass
class _Plan:
    """What a run computes, fixed before any computation: orders ``first .. order``, the target, the selections, the
    start store and the manifest's run block."""

    order: int
    target: int
    first: int
    rerun: bool
    selection: ClassSelection | None
    resolved: dict[int, dict[int, list[tuple[str, ...]]]]
    start_store: OrderStore | None
    start_text: str
    coefficient_parameters: bool
    run: dict[str, Any]
    record: dict[str, Any] = field(default_factory=dict)
    wall_limits: dict[tuple[str, ...], float] | None = None


def _static_checks(options: RunOptions) -> LoopBackendFactory:
    """The checks of the options alone (module docstring, 'Refusals'), before the model is read."""
    if not isinstance(options.order, int) or options.order < 1:
        raise RunOptionsError(f"the order is an integer >= 1, got {options.order!r}")
    missing = missing_for_order(options.order)
    if missing:
        raise OrderNotSupported(f"order {options.order} is not supported; missing: " + "; ".join(missing))
    target = options.order if options.target is None else options.target
    if not isinstance(target, int) or target < options.order:
        raise RunOptionsError(f"the target order is an integer >= the order {options.order}, got {target!r}")
    if missing_for_order(target):
        raise OrderNotSupported(f"target {target} is not supported; missing: " + "; ".join(missing_for_order(target)))
    if options.bookkeeping not in ("A", "B"):
        raise RunOptionsError(f"the bookkeeping is 'A' or 'B', got {options.bookkeeping!r}")
    if options.bookkeeping == "A" and target > options.order:
        raise RunOptionsError(
            f"bookkeeping A with target {target} > order {options.order}: the remainders E<L>, hatDelta<L> written "
            "for a higher target are those of bookkeeping B*"
        )
    if options.resume and options.cache is False:
        raise RunOptionsError("--resume needs the per-graph cache (it serves the graph values computed before)")
    if options.insertion_model is not None:
        raise RunOptionsError(
            "RunOptions.insertion_model is set by the driver for the back-end of each order >= 2 (the insertion model "
            "it writes from the store); a run does not take one from outside"
        )
    if not options.pole_identity and options.order >= 2:
        raise RunOptionsError(
            f"the pole identity cannot be skipped at order {options.order} (RunOptions.pole_identity False, "
            "--no-pole-identity): from order 2 on it is the check (C2) of the inserted remainders and of "
            "[S_q(C)]^(l), and at a target equal to the order nothing else asserts it; skip it at order 1 only"
        )
    _check_fit_options(options)
    factory = loop_backend_factory(options)
    caps = getattr(factory, "capabilities", None)
    if isinstance(caps, Capabilities):
        for lo in range(options.order, 0, -1):  # the order of the run first: the refusal names its loop count
            check_capabilities(options.loop_backend, caps, lo, options.bookkeeping, target)
        if options.order >= 2:
            _accepted_forms(options.loop_backend, caps, factory)  # refused here when it reads no form the driver writes
    elif options.order > UNDECLARED_MAX_ORDER:
        raise BackendCapabilityError(
            f"order {options.order} needs {_loops(options.order)} graphs: the loop back-end {options.loop_backend!r} "
            f"declares no capabilities (its factory has no attribute 'capabilities' holding a Capabilities), so it "
            f"may be assumed to reach {_loops(UNDECLARED_MAX_ORDER)} graphs only; a back-end that reaches more "
            "declares it on its factory (driver module docstring, 'Loop back-ends'), so that a run is refused before "
            "the hours of the lower orders, never after them"
        )
    return factory


def _accepted_forms(name: str, capabilities: Any, factory: Any) -> tuple[str, ...]:
    """The insertion-model forms (:data:`INSERTION_MODEL_FORMS`, in that order) that the back-end ``name`` declares
    it reads: ``capabilities.insertion_model_forms`` when present and not empty, else the factory's attribute of that
    name. Refuses (:class:`BackendCapabilityError`) a back-end that declares none, or only forms the driver does not
    write (module docstring, 'Loop back-ends')."""
    declared = getattr(capabilities, FORMS_FIELD, None) or getattr(factory, FORMS_FIELD, None)
    if not declared:
        raise BackendCapabilityError(
            f"the loop back-end {name!r} declares no insertion-model form ({FORMS_FIELD} on its Capabilities or its "
            f"factory): from order 2 on the driver hands it the insertion model of each order in a form it reads, one "
            f"of {list(INSERTION_MODEL_FORMS)}"
        )
    if isinstance(declared, str) or not all(isinstance(f, str) for f in declared):
        raise BackendCapabilityError(
            f"the loop back-end {name!r}: {FORMS_FIELD} is a set of form names, got {declared!r}"
        )
    forms = tuple(f for f in INSERTION_MODEL_FORMS if f in set(declared))
    if not forms:
        raise BackendCapabilityError(
            f"the loop back-end {name!r} reads the insertion-model forms {sorted(declared)} only; the driver writes "
            f"{list(INSERTION_MODEL_FORMS)}"
        )
    return forms


def _fit_dimensions(options: RunOptions) -> tuple[int, ...]:
    """The fingerprint dimensions of the fits of a run (``RunOptions.fit_dimensions`` or the default
    :data:`~hepkit_renorm.matching.FIT_DIMENSIONS`)."""
    return FIT_DIMENSIONS if options.fit_dimensions is None else tuple(options.fit_dimensions)


def _verification_dimension(options: RunOptions) -> int | None:
    """The dimension in which the fits are verified besides their own (``None``: no verification)."""
    if not options.fit_verification:
        return None
    dims = _fit_dimensions(options)
    return max(dims) + 2 if options.fit_check_dimension is None else int(options.fit_check_dimension)


# ---------------------------------------------------------------------------------------------- GB 2.9 rule 1
def rule1_decides(dimensions: Sequence[int], h: int, t: int, *, hatted: bool = True) -> bool:
    """Rule 1 of GB 2.9 (Revision 2.5): a term with ``h`` hatted objects with an open index (gamma matrices, momenta,
    metrics, polarisation slots) and ``t`` hatted scalar products, contractions or traces is a sum of hatted
    structures of rank ``k <= h`` (every ``k``: open-index bosonic objects carry rank too), each zero for ``n = D - 4 <
    k``, with a coefficient polynomial in ``n`` of degree at most ``(h - k)/2 + t``; a set of dimensions decides such
    terms iff, for every ``k``, its dimensions with ``D >= 4 + k`` outnumber that degree, where ``D = 4`` never counts
    for a term that holds a hatted object (``hatted``). Largest ``h`` decided at ``t = 0 / 1 / 2``: ``(4, 6, 8)`` 3 / 1 /
    none; ``(6, 8, 10)`` 5 / 3 / 1; ``(4, 6, 8, 10)`` 5 / 3 / 1; ``(6, 8, 10, 12)`` 7 / 5 / 3. A term ``(D - 6)(D - 8)(D
    - 10) E`` (degree 3) is decided by ``(6, 8, 10, 12)``, not by ``(6, 8, 10)``."""
    dims = [int(d) for d in set(dimensions)]
    for k in range(0, h + 1):
        low = 4 + (max(k, 1) if hatted else k)
        if sum(1 for d in dims if d >= low) <= (h - k) // 2 + t:
            return False
    return True


def rule1_bound(model: Model, cls: Sequence[str]) -> tuple[int, int, int, int]:
    """``(h, t, I, omega)`` of rule 1 (GB 2.9, Revision 2.5, (iii)) for the class data of ``cls``, which reach the
    fits as bare numbers (fingerprints of class sums): ``h <= I + omega``, ``t <= omega/2`` with ``I`` the Lorentz
    indices of the legs (sources included) and ``omega`` the superficial degree of the class (the dimension bound of its
    ghost number minus the dimensions of its legs); derived from the class, never typed."""
    from .classes import dimension_bound

    ghost = sum(model.fields[x].ghost_number for x in cls)
    lorentz = sum(1 for x in cls for s in model.fields[x].slots if s.space.kind == "lorentz")
    omega = floor(dimension_bound(model, ghost) - sum((model.fields[x].dimension for x in cls), Fraction(0)))
    omega = max(omega, 0)
    return lorentz + omega, omega // 2, lorentz, omega


def rule1_requirements(
    model: Model, classes: Sequence[Sequence[str]]
) -> dict[tuple[str, ...], tuple[int, int, int, int]]:
    """Per class (field multiset, sorted), :func:`rule1_bound`."""
    return {tuple(sorted(c)): rule1_bound(model, c) for c in classes}


def rule1_minimal_set(h: int, t: int, start: int = 6) -> tuple[int, ...]:
    """The smallest set ``start, start + 2, ...`` that decides ``(h, t)`` (:func:`rule1_decides`)."""
    dims = [start]
    while not rule1_decides(dims, h, t):
        dims.append(dims[-1] + 2)
    return tuple(dims)


def _check_fit_options(options: RunOptions) -> None:
    """The fit and verification dimensions (module docstring, 'Fit records'): the verification dimension is never one
    of the fit dimensions, and none is given when the fits are not verified (:class:`RunOptionsError`)."""
    dims = _fit_dimensions(options)
    check = options.fit_check_dimension
    if check is None:
        return
    if not options.fit_verification:
        raise RunOptionsError(
            f"a verification dimension ({check}) is given, but the fits are not verified (fit_verification False, "
            "--no-fit-verification)"
        )
    if check in dims:
        raise RunOptionsError(
            f"the verification dimension {check} is one of the fit dimensions {list(dims)}: a part of the data that "
            f"vanishes only in D = {check} (such as -(D - {check}) X, or an antisymmetrised product of more hatted "
            f"objects than D - 4) would be fitted away and verified as absent; verify in another dimension (the "
            f"default is {max(dims) + 2}) or make the fits without verification (--no-fit-verification: every "
            "remainder class is then recorded 'fitted, not verified')"
        )


def _check_structural(model: Model, records: Sequence[StructuralZero], target: int) -> None:
    """The zero-by-structure records of a run (C10 (a'), module docstring 'Class selection'): each a
    :class:`~hepkit_renorm.orders.StructuralZero` of an order ``1 <= L < target`` (``E<L>`` is written only there)
    naming at least one class, every class a ghost-number-0 class of ``leg_classes(model, 0, physical=False)`` and
    none twice. Raises :class:`RunOptionsError` before any computation. Whether the records' admission and C12
    results hold is the caller's statement (:func:`~hepkit_renorm.orders.check_insertable` refuses a record whose
    results are missing or failed)."""
    ghost0 = {tuple(sorted(c)) for c in _universe(model, 0)}
    for z in records:
        if not isinstance(z, StructuralZero):
            raise RunOptionsError(f"a zero-by-structure record is a StructuralZero, got {type(z).__name__}")
        if not 1 <= z.order < target:
            raise RunOptionsError(
                f"zero-by-structure record of order {z.order}: E<L> is written only for 1 <= L < target {target}"
            )
        if not z.classes:
            raise RunOptionsError(f"zero-by-structure record of order {z.order} names no class")
        keys = [tuple(sorted(c)) for c in z.classes]
        bad = [list(c) for c, k in zip(z.classes, keys) if k not in ghost0]
        if bad:
            raise RunOptionsError(
                f"zero-by-structure record of order {z.order}: {bad} are not ghost-number-0 classes of "
                "leg_classes(model, 0, physical=False) (C10 (a') records E<L> only)"
            )
        if len(set(keys)) != len(keys):
            raise RunOptionsError(f"zero-by-structure record of order {z.order} lists a class twice")


def _plan(
    options: RunOptions,
    model: Model,
    store: OrderStore | None = None,
    store_text: str = "",
    record: Mapping[str, Any] | None = None,
) -> _Plan:
    """The plan of a run on ``model`` (module docstring): start store (``options.start_store`` or ``store``, the store
    of :func:`run_from_store`, with ``record`` its driver block), selections, manifest run block, resume check, the
    fit records and failed checks of the orders the run inserts. Raises before any computation."""
    order = options.order
    target = options.order if options.target is None else options.target
    start, text = store, store_text
    if options.start_store is not None:
        if store is not None:
            raise RunOptionsError("a start store is given twice (options.start_store and the store argument)")
        path = Path(options.start_store)
        if not path.is_file():
            raise RunOptionsError(f"the start store {path} does not exist")
        text = path.read_text()
        try:
            start = OrderStore.from_json(model, text)
        except Exception as exc:  # noqa: BLE001 -- any reading error refuses the store by name
            raise RunOptionsError(f"the start store {path} cannot be read for {model.name}: {exc}") from exc
        record = start.driver_record
    elif start is not None and record is None:
        record = start.driver_record
    record = dict(record or {})
    first, rerun = 1, False
    if start is not None:
        held = [lo for lo in start.loop_orders() if lo >= 1]
        top = max(held, default=0)
        if held != list(range(1, top + 1)):
            raise RunOptionsError(f"the start store holds the orders {held}, not 1..{top}")
        if start.target > target and top >= 1:
            raise RunOptionsError(
                f"the start store was written for target {start.target}, above the run's target {target}: its "
                f"remainders reach the depth of target {start.target} and the store of this run could only be written "
                f"for that target (update_store refuses another), at the step 'store' after a whole order; run with "
                f"--target {start.target} (GB 2.7: a store of target {start.target} serves every order below it)"
            )
        if start.target < target and top >= 1:
            # C11: every order L <= T - 1 of the store is computed again at the new target (never extended by keys)
            if top > order:
                raise RunOptionsError(
                    f"the start store holds the orders {held} for target {start.target}: the target {target} "
                    f"recomputes all of them, so the order of the run is at least {top}, not {order}"
                )
            rerun = True
        elif top >= order:
            raise RunOptionsError(
                f"the start store holds the orders {held} for target {start.target} >= {target}: nothing to compute "
                f"up to order {order}"
            )
        else:
            first = top + 1
    computed = list(range(first, order + 1))
    higher = [lo for lo in computed if lo >= 2]
    if higher and options.classes is None:
        raise RunOptionsError(
            f"order(s) {higher} need an explicit class selection (--classes FILE or --classes all; module docstring "
            "'Class selection'): a selection is never a silent default"
        )
    selection = load_selection(options.classes, higher) if higher else None
    if options.classes is not None and not higher:
        raise RunOptionsError(
            "a class selection is given, but the run computes no order >= 2 (order 1 runs on every class)"
        )
    resolved = {lo: _resolve_selection(model, selection.order(lo)) for lo in higher} if selection else {}
    _check_structural(model, options.structural, target)
    if higher and start is not None and not rerun:
        _check_start_record(start, record, first, options)
    runs = list(range(1 if rerun else first, order + 1))
    if not options.fit_verification and not options.insert_unverified and len(runs) > 1 and target > runs[0]:
        raise UnverifiedRemainders(
            f"the fits are not verified (--no-fit-verification) and the run computes the orders {runs}: order "
            f"{runs[1]} would insert the remainders of order {runs[0]} recorded 'fitted, not verified'; verify the "
            "fits, or stop after one order, or insert them on purpose (--insert-unverified)"
        )
    coefficient_parameters = (
        (target > 1 or order >= 2) if options.coefficient_parameters is None else bool(options.coefficient_parameters)
    )
    run = {
        "model": model.name,
        "order": order,
        "target": target,
        "bookkeeping": options.bookkeeping,
        "loop_backend": options.loop_backend,
        "gammaloop": None if options.gammaloop is None else str(options.gammaloop),
        "first_order": first,
        "rerun_lower_orders": rerun,
        "start_store": None if start is None else str(options.start_store or "argument"),
        "start_store_sha256": _digest_text(text) if start is not None and text else None,
        "class_selection": None
        if selection is None
        else {
            "source": selection.source,
            "sha256": selection.digest,
            "document": selection.document,
        },
        "coefficient_parameters": coefficient_parameters,
        "structural": [asdict(z) for z in options.structural],
        "structural_witness": (
            "the caller's statement: the driver runs no C12 (no loop back-end hands it per-graph child records)"
            if options.structural
            else None
        ),
        "seed": options.seed,
        "fit_dimensions": None if options.fit_dimensions is None else list(options.fit_dimensions),
        "fit_check_dimension": options.fit_check_dimension,
        "fit_verification": options.fit_verification,
        "verification_dimension": _verification_dimension(options),
        "insert_unverified": options.insert_unverified,
        "insert_unchecked": options.insert_unchecked,
        "lp_check": options.lp_check,
    }
    out = Path(options.output)
    if options.resume:
        old = out / MANIFEST
        if not old.is_file():
            raise ManifestMismatch(f"--resume: no manifest {old}")
        previous = json.loads(old.read_text()).get("run", {})
        now = json.loads(json.dumps(run, default=str))
        diff = sorted(k for k in set(previous) | set(now) if previous.get(k) != now.get(k))
        if diff:
            raise ManifestMismatch(f"--resume: the manifest in {out} describes another run (differs in {diff})")
    wall = _wall_limits(model, options)
    run["gammaloop_wall_limits"] = None if wall is None else {" ".join(c): s for c, s in wall.items()}
    return _Plan(
        order, target, first, rerun, selection, resolved, start, text, coefficient_parameters, run, record, wall
    )


def _wall_limits(model: Model, options: RunOptions) -> dict[tuple[str, ...], float] | None:
    """``RunOptions.gammaloop_wall_limits`` checked and normalised (verification N4): ``{class: seconds}``, a class a
    tuple (or list) of field names, or their names separated by blanks, in the leg order of the model's list
    (``leg_classes(model, g, physical=False)``, ``g = 0, 1``); seconds a positive number. An unknown class, a class
    whose legs are in another order, a non-positive limit and limits for a back-end other than ``gammaloop`` are refused
    (:class:`RunOptionsError`), never ignored."""
    limits = options.gammaloop_wall_limits
    if limits is None:
        return None
    if options.loop_backend != "gammaloop":
        raise RunOptionsError(
            f"per-class wall limits are given, but the loop back-end is {options.loop_backend!r}; they apply to the "
            "back-end 'gammaloop' only"
        )
    if not isinstance(limits, Mapping):
        raise RunOptionsError(f"the per-class wall limits are a mapping class -> seconds, got {type(limits).__name__}")
    classes = [c for g in (0, 1) for c in _universe(model, g)]
    by_multiset = {tuple(sorted(c)): c for c in classes}
    out: dict[tuple[str, ...], float] = {}
    for key, seconds in limits.items():
        cls = tuple(key.split()) if isinstance(key, str) else tuple(key)
        if cls not in classes:
            same = by_multiset.get(tuple(sorted(cls)))
            why = (
                f"its legs are in another order than the model's class {list(same)}"
                if same is not None
                else "it is not a class of leg_classes(model, g, physical=False), g = 0, 1"
            )
            raise RunOptionsError(f"per-class wall limit of {list(cls)}: refused, {why}")
        if isinstance(seconds, bool) or not isinstance(seconds, (int, float)) or not seconds > 0:
            raise RunOptionsError(f"per-class wall limit of {list(cls)}: a positive number of seconds, got {seconds!r}")
        out[cls] = float(seconds)
    return out


def _unverified(store: OrderStore, record: Mapping[str, Any], below: int) -> dict[str, list[list[str]]]:
    """The remainder classes of the orders ``1 <= L < below`` of ``store`` whose fit status in the driver block
    ``record`` is neither verified nor exact: ``{entry: [[class, status], ...]}`` (an entry without a record:
    every class, status "not recorded")."""
    fits = record.get("fits", {}) if isinstance(record, Mapping) else {}
    out: dict[str, list[list[str]]] = {}
    for e in store:
        if not (1 <= e.loop_order < below and e.bookkeeping == "B" and e.vertex):
            continue
        per = fits.get(e.name)
        classes = [_class_name(c) for c in store.remainder_classes.get(e.name, ())]
        if not classes:
            # no class recorded: harmless only for an entry that is zero as written (no vertex); a non-zero one has
            # parts on classes no record names (verification N2: refused, never passed for lack of a class)
            if any(not f.is_zero() for f in e.laurent.values()):
                out[e.name] = [["(no class recorded)", NOT_RECORDED]]
            continue
        if not per:
            out[e.name] = [[c, NOT_RECORDED] for c in classes]
            continue
        bad = []
        for c in classes:
            rec = per.get(c, {})
            status = rec.get("status", NOT_RECORDED)
            if status not in (VERIFIED, EXACT):
                bad.append([c, status])
            elif "rule1" not in rec:
                # GB 2.5: every class of an insertable entry carries its rule-1 record
                bad.append([c, RULE1_NOT_RECORDED])
            elif status == VERIFIED and not rec["rule1"].get("decided"):
                bad.append([c, RULE1_NOT_DECIDED])
        if bad:
            out[e.name] = bad
    return out


def _check_start_record(start: OrderStore, record: Mapping[str, Any], first: int, options: RunOptions) -> None:
    """Before an order ``first >= 2`` inserts the orders ``< first`` of a start store: none of their checks failed
    (:class:`ChecksFailed`), and every remainder class is verified or exact unless ``options.insert_unverified``
    (:class:`UnverifiedRemainders`; module docstring, 'Fit records')."""
    failed = {L: names for L, names in record.get("failed_checks", {}).items() if int(L) < first and names}
    unchecked = [
        L
        for L in range(1, first)
        if str(L) not in record.get("failed_checks", {}) or str(L) not in record.get("coverage", {})
    ]
    if unchecked and not options.insert_unchecked:
        raise ChecksNotRecorded(
            f"the start store does not record the checks (failed checks, C10) of the order(s) {unchecked} it would "
            f"insert into order {first}: a missing record refuses (a store written by this driver at a target above its "
            "orders records both); insert it on purpose with RunOptions.insert_unchecked (--insert-unchecked)",
            unchecked,
        )
    if failed:
        raise ChecksFailed(
            f"the start store records failed checks of the orders it would insert: {failed}; order {first} is refused",
            [n for names in failed.values() for n in names],
        )
    bad = _unverified(start, record, first)
    if bad and not options.insert_unverified:
        raise UnverifiedRemainders(
            f"order {first} would insert remainders whose fits are not verified: "
            + "; ".join(f"{name}: {len(v)} class(es), e.g. {v[0][0]!r} ({v[0][1]})" for name, v in bad.items())
            + "; verify them (a verification dimension that is not a fit dimension) or insert them on purpose "
            "(RunOptions.insert_unverified, --insert-unverified)",
            {name: [c for c, _ in v] for name, v in bad.items()},
        )


# ---------------------------------------------------------------------------------------------- the run
class _Stop(Exception):
    """The scope of a class selection ends here (not an error: the run is partial)."""


class _Run:
    def __init__(self, model: Model, options: RunOptions, plan: _Plan, reference: ReferenceRun | None = None) -> None:
        if plan.wall_limits is not None:
            # the back-end reads the limits keyed by the model's class tuples (the checked, normalised form)
            options = dataclasses.replace(options, gammaloop_wall_limits=plan.wall_limits)
        self.model = model
        self.opt = options
        self.plan = plan
        self.target = plan.target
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
        self.record: dict[str, dict] = {"fits": {}, "failed_checks": {}, "coverage": {}}
        if plan.start_store is not None and not plan.rerun:
            # the orders the start store holds are kept: so is their record
            self.record = {
                "fits": dict(plan.record.get("fits", {})),
                "failed_checks": dict(plan.record.get("failed_checks", {})),
                "coverage": dict(plan.record.get("coverage", {})),
            }
        self.order_data: list[dict[str, Any]] = []
        self.readouts: dict[int, dict] = {}
        self.manifest: dict[str, Any] = {
            "manifest_version": 1,
            "description": "module docstring of hepkit_renorm.driver, 'Manifest, resume, start store'",
            "run": plan.run,
            "status": "running",
            "error": None,
            "started": _utc(),
            "updated": _utc(),
            "orders": {},
        }
        if options.resume:
            previous = json.loads((self.out / MANIFEST).read_text())
            self.manifest["resumed_from"] = {"status": previous.get("status"), "updated": previous.get("updated")}
        self.write_manifest()

    # ------------------------------------------------------------------ bookkeeping
    def log(self, text: str) -> None:
        if self.opt.log is not None:
            self.opt.log(text)

    def write_manifest(self) -> None:
        self.manifest["updated"] = _utc()
        (self.out / MANIFEST).write_text(json.dumps(self.manifest, indent=1, default=str))
        self.report.outputs["manifest"] = str(self.out / MANIFEST)

    def manifest_order(self, lo: int) -> dict[str, Any]:
        return self.manifest["orders"].setdefault(
            str(lo), {"status": "running", "steps": [], "not_run": {}, "classes": {}, "loop_backend": {}}
        )

    def step(self, name: str, fn: Callable[[], dict[str, Any]]):
        self.log(f"[l={self.order}] {name} ...")
        t0 = time.time()
        summary = fn() or {}
        dt = time.time() - t0
        self.report.steps.append(Step(name, round(dt, 2), summary, self.order))
        self.log(f"[l={self.order}] {name} done in {dt:.1f} s")
        self.report.write(self.out)
        if self.order >= 1:
            self.manifest_order(self.order)["steps"].append(name)
        self.write_manifest()
        return summary

    def check(self, name: str, passed: bool, detail: str = "") -> bool:
        self.report.checks.append(Check(name, bool(passed), detail, self.order))
        self.log(f"    check {name}: {'passed' if passed else 'FAILED'} {detail}")
        return bool(passed)

    def results(self, lo: int) -> dict[str, Any]:
        return self.report.results.setdefault(str(lo), {})

    def backend(self, lo: int) -> LoopBackend:
        """The back-end of order ``l`` from the factory, its capabilities checked (:func:`check_capabilities`) and
        recorded with its identity in the manifest. From order 2 on the factory gets, in
        ``RunOptions.insertion_model``, the :class:`InsertionModel` the driver wrote for the order
        (:meth:`write_insertion_model`)."""
        opts = self.opt
        if lo >= 2:
            families = getattr(self, "families", {}).get(lo)
            if not families:
                raise InsertionMissing(f"order {lo}: the back-end is never built without the order's vertex families")
            frozen = tuple(families)
            opts = dataclasses.replace(
                self.opt,
                insertion_model=self.insertion[lo],
                families=lambda model, store, order, bookkeeping: list(frozen),
            )
        be = self.backend_factory(self.model, self.store, lo, opts)
        check_capabilities(self.opt.loop_backend, be.capabilities, lo, self.opt.bookkeeping, self.target)
        caps = be.capabilities
        self.manifest_order(lo)["loop_backend"] = {
            "name": self.opt.loop_backend,
            "identity": be.cache_id,
            "capabilities": {
                "max_order": caps.max_order,
                "bookkeepings": sorted(caps.bookkeepings),
                "exact_finite": caps.exact_finite,
                "hatted_constant": getattr(caps, "hatted_constant", None),
            },
        }
        self.write_manifest()
        return be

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

    def adopt(self, store: OrderStore) -> None:
        """Start from ``store`` (module docstring, 'Manifest, resume, start store'): its tree entries must equal this
        model's (``S0``, ``Delta1``: certified zero test of the difference). With :attr:`_Plan.rerun` only its tree
        entries are kept (its orders are computed again at the new target and compared, C11)."""
        model = self.model
        for e in self.store:
            other = next((x for x in store if x.name == e.name and x.loop_order == 0), None)
            if other is None:
                raise RunOptionsError(f"the start store has no tree entry {e.name!r}")
            for k in sorted(set(e.keys) | set(other.keys)):
                diff = LocalFunctional.integrate(e.coefficient(k) - other.coefficient(k))
                if not (diff.is_zero() or is_zero(model, diff)):
                    raise RunOptionsError(
                        f"the start store's tree entry {e.name!r} differs from {model.name}'s (key {k})"
                    )
        if not self.plan.rerun:
            self.store = store
        self.old_store = store

    def _writer_options(
        self,
        mass: bool = False,
        operators: bool = False,
        coefficient_parameters: bool = False,
        schema: str | None = None,
    ) -> WriterOptions:
        """Writer options of this run; ``mass``: the mass-basis restriction; ``operators``: the operator records of
        the counterterm model (format version 2 only); ``coefficient_parameters``: the internal-parameter form;
        ``schema``: another schema than the run's."""
        return WriterOptions(
            schema=self.opt.schema if schema is None else schema,
            substitutions=self._gauge(),
            operators=self._operators() if operators else {},
            mass_basis=mass_basis(self.model) if mass else None,
            coefficient_parameters=coefficient_parameters,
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
    def run_order(self, lo: int) -> tuple[OrderResult, OrderContext, ResolvedLoopData]:
        if lo == 1:
            out = self._order_one()
        else:
            out = self._order_higher(lo)
        mf = self.manifest_order(lo)
        mf["status"] = "done"
        self.write_manifest()
        if self.plan.rerun and lo == max((x for x in self.old_store.loop_orders() if x >= 1), default=0):
            self._prefix(lo)
        failed = self.failed_checks(lo)
        if failed:
            mf["failed_checks"] = failed
            self.write_manifest()
        if self.target > lo:
            # the store carries remainders into a later run: it records this order's failed checks (an empty list:
            # none failed) and, from the step coverage, the C10 result; a later run refuses a store without them
            self.record["failed_checks"][str(lo)] = failed
            self._write_store()
        return out

    def failed_checks(self, lo: int | None = None) -> list[str]:
        """The names of the failed checks of order ``l`` (every order: ``None``)."""
        return [c.name for c in self.report.checks if not c.passed and (lo is None or c.order == lo)]

    def refuse_failed_checks(self, what: str) -> None:
        """:class:`ChecksFailed` when a check of the run failed without raising (module docstring, 'Refusals')."""
        failed = self.failed_checks()
        if failed:
            raise ChecksFailed(
                f"{what} is refused: {len(failed)} check(s) of the run failed without stopping it: {failed} (a "
                "failed check never carries its order's results into the next order)",
                failed,
            )

    def _prefix(self, lo: int) -> None:
        def prefix():
            check_prefix(self.old_store, self.store, model=self.model)
            self.check(
                "C11: the store rebuilt for the new target agrees with the start store on its keys",
                True,
                f"start store of target {self.old_store.target}, rebuilt for target {self.target}, orders 1..{lo}",
            )
            return {"old_target": self.old_store.target, "new_target": self.target}

        self.step("prefix", prefix)

    def _coverage(self, lo: int, computer: ClassComputer, tree: Mapping[int, LocalFunctional]) -> None:
        """Step 10b (module docstring): C10 on the store of target ``T`` after the order ``l``
        (:func:`check_coverage`)."""
        model = self.model

        def coverage():
            # the store just written can be inserted at the next order (S33, C4, the B* keys and windows)
            check_insertable(self.store, lo + 1, structural=self.opt.structural, model=model)
            self.check(
                f"the store written at order {lo} can be inserted at order {lo + 1} (check_insertable)",
                True,
                f"recorded target {self.store.target}",
            )
            self.coverage_input = getattr(self, "coverage_input", {"forest": {}, "tree": {}, "trees": {}})
            self.coverage_input["forest"][lo] = forest_classes(model, computer)
            self.coverage_input["tree"][lo] = tree_classes(model, tree, order=lo, target=self.target)
            self.coverage_input["trees"][lo] = tree
            counts = check_coverage(
                self.store,
                model,
                self.brst,
                forest=self.coverage_input["forest"],
                tree=self.coverage_input["tree"],
                trees=self.coverage_input["trees"],
                structural=self.opt.structural,
            )
            self.check(
                "C10: class coverage of the remainders (forest, tree, tree parts on every stored class)",
                True,
                "; ".join(f"{k}: {v}" for k, v in counts.items()),
            )
            self.record.setdefault("coverage", {})[str(lo)] = {
                "passed": True,
                "counts": json.loads(json.dumps(counts, default=str)),
            }
            return counts

        self.step("coverage", coverage)

    def _order_one(self) -> tuple[OrderResult, OrderContext, ResolvedLoopData]:
        model, brst = self.model, self.brst
        lo = 1
        self.order = lo
        res = self.results(lo)
        ctx = OrderContext(model, lo, brst=brst, seed=self.opt.seed, fixed=self.opt.fixed)
        self.manifest_order(lo)["classes"] = {"selection": "every class (order 1)"}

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
        if self.target > lo:
            self.rule1(lo, ctx)  # the remainder fits use the fit and verification dimensions

        computer = ClassComputer(model, self.store, lo, backend=self.backend(lo))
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
        self.manifest_order(lo)["classes"]["finished"] = [list(c) for c in g0 + g1]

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
            self.report.steps.append(Step("pole_identity", 0.0, {"skipped": "RunOptions.pole_identity = False"}, lo))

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
            self._breaking_checks(analysis, form.nonzero, ctx, res)
            return {
                "nonzero_components": res["breaking"]["nonzero"],
                "closed": analysis.closed,
                "anomalous": analysis.anomaly.anomalous,
                "loop_evaluations": data.stats.evaluations,
                "cache_hits": data.stats.cached,
            }

        self.step("breaking", breaking)
        self.step("restoring", lambda: self._restoring(ctx, state, FunctionalData(brst, breaking=state["X"]), res))
        if self.target > lo:
            result = self._remainders_one(ctx, data, state, singular, identity)
        else:
            result = OrderResult(lo, singular, state["restoring"], state["analysis"], identity)
        self.step(
            "store",
            lambda: self._store(
                lo,
                result,
                {"order": lo, "C": state["C"].expr.to_canonical_string(), "X": state["X"].expr.to_canonical_string()},
            ),
        )
        if self.target > lo:
            self._coverage(lo, computer, result.tree)
        self._flavour(lo, state["X"])
        res["loop_statistics"] = asdict(data.stats)
        return result, ctx, data

    def _breaking_checks(self, analysis, nonzero: Callable[[], Mapping], ctx: OrderContext, res: dict) -> None:
        """The checks and results of ``X_l`` (``nonzero``: its non-zero components on ``N``, read after the anomaly
        components, in the order of the one-loop run)."""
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
        nz = nonzero()
        res["breaking"] = {
            "nonzero": len(nz),
            "coefficients": {k: _expr(ctx, v) for k, v in nz.items()},
            "anomaly_components": {k: str(v) for k, v in comps.items()},
            "image_rank": analysis.anomaly.image_rank,
        }

    def _restoring(self, ctx: OrderContext, state: dict, data: FunctionalData, res: dict) -> dict[str, Any]:
        norm = standard_normalisation(
            self.model,
            mode=self.opt.normalisation,
            fallback=self.opt.fallback,
            fermion_kinetic=self.opt.fermion_kinetic,
        )
        try:
            sol = solve_restoring(ctx, data, norm)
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

    def _remainders_one(self, ctx, data, state, singular, identity) -> OrderResult:
        """Step 9b at ``l = 1`` (module docstring)."""
        model, brst, T = self.model, self.brst, self.target
        out: dict[str, Any] = {}

        def remainders():
            t0 = time.time()
            ghost0 = fit_keys(
                ctx, data, ghost_number=0, target=T, classes=self._computed_classes(ctx, 0), **self._fit_options()
            )
            self.log(f"    ghost-number-0 keys fitted on {len(ghost0.classes)} classes ({time.time() - t0:.1f} s)")
            ghost1 = fit_keys(
                ctx, data, ghost_number=1, target=T, classes=self._computed_classes(ctx, 1), **self._fit_options()
            )
            self.log(f"    ghost-number-1 keys fitted on {len(ghost1.classes)} classes ({time.time() - t0:.1f} s)")
            ds = state["restoring"].functional()
            tree = tree_series(1, self.store, brst, singular={1: singular.functional()}, restoring=ds, upto=T - 1)
            remainder = None
            if self.opt.lp_check:
                dims = {} if self.opt.fit_dimensions is None else {"dimensions": tuple(self.opt.fit_dimensions)}
                remainder = match_remainder(ctx, data, ds, list(ghost1.classes), **dims).functional()
                self.log(f"    eq:m-LP matched ({time.time() - t0:.1f} s)")
            out["result"] = OrderResult(
                1,
                singular,
                state["restoring"],
                state["analysis"],
                identity,
                remainder=remainder,
                target=T,
                ghost0=ghost0,
                ghost1=ghost1,
                tree=tree,
                model=model,
                brst=brst,
            )
            return {
                "target": T,
                "ghost_number_0_keys": sorted(map(list, ghost0.keys)),
                "ghost_number_1_keys": sorted(map(list, ghost1.keys)),
                "classes_0": len(ghost0.classes),
                "classes_1": len(ghost1.classes),
                "tree_powers": sorted(tree),
                "eq_m_lp": self.opt.lp_check,
            }

        self.step("remainders", remainders)
        return out["result"]

    def _store(self, lo: int, result: OrderResult, order_data: dict[str, Any]) -> dict[str, Any]:
        update_store(self.store, result, target=self.target)
        if result.ghost0 is not None and result.ghost1 is not None:
            self._record_fits(lo, {0: result.ghost0.classes, 1: result.ghost1.classes})
        self._write_store()
        self.order_data = [o for o in self.order_data if o["order"] != lo] + [order_data]
        od = self.out / f"{self.name}_order_data.json"
        od.write_text(json.dumps({"description": ORDER_DATA, "orders": self.order_data}, indent=1))
        self.report.outputs["order_data"] = str(od)
        entries = [e for e in self.store if e.loop_order == lo]
        out = {
            "entries": [e.name for e in entries],
            "classes": {e.name: sum(len(f.leg_classes()) for f in e.laurent.values()) for e in entries},
        }
        if self.target > 1:
            out["target"] = self.store.target
            out["remainder_classes"] = {k: len(v) for k, v in self.store.remainder_classes.items()}
        return out

    def _write_store(self) -> None:
        """Write the order store with the driver's block (:data:`STORE_RECORD`, module docstring 'Fit records') when
        it holds anything; without it the bytes are those of :meth:`~hepkit_renorm.store.OrderStore.to_json`."""
        path = self.out / f"{self.name}_store.json"
        self.store.set_driver_record({k: v for k, v in self.record.items() if v})
        path.write_text(self.store.to_json())
        self.report.outputs["store"] = str(path)

    def _flavour(self, lo: int, X: LocalFunctional) -> None:
        if not self.model.flavour_matrices:
            return

        def flavour():
            checks, summary = flavour_checks(self.model, self.store, lo, X, self.reference, seed=self.opt.seed)
            for c in checks:
                self.check(c.name, c.passed, c.detail)
            return summary

        self.step("flavour_checks", flavour)

    def _fit_options(self) -> dict[str, Any]:
        """The dimensions of the per-key and per-class fits and of their verification (``RunOptions.fit_dimensions``,
        ``RunOptions.fit_check_dimension``; empty: the defaults)."""
        out: dict[str, Any] = {}
        if self.opt.fit_dimensions is not None:
            out["dimensions"] = tuple(self.opt.fit_dimensions)
        if self.opt.fit_check_dimension is not None:
            out["check_dimension"] = int(self.opt.fit_check_dimension)
        if not self.opt.fit_verification:
            out["verify"] = False
        return out

    def _fit_info(self) -> dict[str, Any]:
        """The fit record of a class fitted with this run's options (module docstring, 'Fit records')."""
        check = _verification_dimension(self.opt)
        return {
            "fit_dimensions": list(_fit_dimensions(self.opt)),
            "verification_dimension": check,
            "status": VERIFIED if check is not None else UNVERIFIED,
        }

    def _record_fits(self, lo: int, fitted: Mapping[int, Sequence[tuple[str, ...]]]) -> None:
        """Record, per remainder entry of order ``l`` and per class the store records for it, how its value was
        obtained: the fit dimensions, the verification dimension and the status (``fitted``: the classes of the
        per-key fits of ghost number 0 and 1); a recorded class outside the fits (a class of the tree side only) is
        exact. Kept in the store's driver block and in the manifest (module docstring, 'Fit records')."""
        info = self._fit_info()
        rec = self.store.remainder_classes
        for g, name in ((0, f"E{lo}"), (1, f"hatDelta{lo}")):
            have = {tuple(sorted(c)) for c in fitted.get(g, ())}
            per = {}
            rule1 = getattr(self, "rule1_record", {}).get(lo, {})
            for c in rec.get(name, ()):
                per[_class_name(c)] = dict(info) if tuple(sorted(c)) in have else {"status": EXACT}
                match = next((v for k, v in rule1.items() if sorted(k.split()) == sorted(c)), None)
                if match is not None:
                    per[_class_name(c)]["rule1"] = match
            self.record["fits"][name] = per
        self.manifest_order(lo)["fits"] = {
            "fit_dimensions": info["fit_dimensions"],
            "verification_dimension": info["verification_dimension"],
            "status": info["status"],
            "classes": {name: sorted(self.record["fits"][name]) for name in (f"E{lo}", f"hatDelta{lo}")},
        }

    def _computed_classes(
        self, ctx: OrderContext, g: int, computer: ClassComputer | None = None, chosen: Sequence | None = None
    ) -> list[tuple[str, ...]]:
        """The classes of ghost number ``g`` on which the order step of ``ctx`` computed its class data, in the
        order of :meth:`~hepkit_renorm.matching.OrderContext.fit_classes`: at order 1 every class of the fit (the
        class data evaluate the graphs of each class they are asked for); at order ``l >= 2`` the selected classes
        ``chosen`` and the classes without an order-``l`` graph in ``computer``'s enumeration (computed zeros). The
        remainder fits are made on these and the store records them, so that C10 (a) compares them with ``F^g_l``
        (module docstring, 'Class selection')."""
        if ctx.order == 1:
            return list(ctx.fit_classes(g))
        have = {tuple(sorted(c)) for c in chosen or ()}
        return [c for c in ctx.fit_classes(g) if tuple(sorted(c)) in have or not computer.records(c)[1]]

    # ------------------------------------------------------------------ orders l >= 2
    def _basis(self, ctx: OrderContext, g: int, classes: list[tuple[str, ...]]):
        if self.opt.basis is not None:
            return self.opt.basis(ctx, g, classes)
        return ctx.all_order(g).restrict(classes)

    def _missing(self, ctx: OrderContext, computer: ClassComputer, g: int, selected: Sequence) -> list:
        """The classes of the fit of ghost number ``g`` (:meth:`~hepkit_renorm.matching.OrderContext.fit_classes`)
        with at least one graph of the order that the selection does not hold."""
        have = {tuple(sorted(c)) for c in selected}
        return [c for c in ctx.fit_classes(g) if tuple(sorted(c)) not in have and computer.records(c)[1]]

    def _not_run(self, lo: int, steps: Sequence[str], reason: str) -> None:
        mf = self.manifest_order(lo)
        for s in steps:
            mf["not_run"][s] = reason
            self.report.steps.append(Step(s, 0.0, {"not_run": reason}, lo))
        self.write_manifest()

    def _order_higher(self, lo: int) -> tuple[OrderResult, OrderContext, ResolvedLoopData]:
        model, brst = self.model, self.brst
        self.order = lo
        res = self.results(lo)
        sel = self.plan.selection.order(lo)
        chosen = self.plan.resolved[lo]
        mf = self.manifest_order(lo)
        mf["classes"] = {
            "selected": {str(g): [list(c) for c in chosen[g]] for g in (0, 1)},
            "through": sel.through,
            "reason": sel.reason,
            "excluded": sel.excluded,
            "finished": [],
            "refused": {},
        }
        self.write_manifest()
        ctx = OrderContext(model, lo, brst=brst, seed=self.opt.seed, fixed=self.opt.fixed)

        def insertable():
            if self.store.target != self.target:
                # the plan refuses a start store of a higher target and recomputes one of a lower target: the store
                # this order inserts was written for the run's target (review m6 (d): refused, never assumed)
                raise RunOptionsError(
                    f"order {lo}: the store to insert was written for target {self.store.target}, not the run's "
                    f"target {self.target}"
                )
            check_insertable(self.store, lo, structural=self.opt.structural, model=model)
            self.check(
                f"the store can be inserted at order {lo} (S33, C4; check_insertable)",
                True,
                f"recorded target {self.store.target}; remainders of the orders 1..{lo - 1}; zero-by-structure "
                f"records {[z.order for z in self.opt.structural]}",
            )
            unverified = _unverified(self.store, self.record, lo)
            if unverified and not self.opt.insert_unverified:
                raise UnverifiedRemainders(
                    f"order {lo} would insert remainders whose fits are not verified: {unverified}",
                    {k: [c for c, _ in v] for k, v in unverified.items()},
                )
            if unverified:
                mf["inserted_unverified"] = unverified
                self.check(
                    f"remainders inserted at order {lo} with fits not verified (RunOptions.insert_unverified)",
                    True,
                    "inserted on purpose, NOT a production result: "
                    + "; ".join(f"{k}: {len(v)} class(es) {sorted({s for _, s in v})}" for k, v in unverified.items()),
                )
            return {
                "target": self.store.target,
                "structural": [z.order for z in self.opt.structural],
                "inserted_unverified": {k: len(v) for k, v in unverified.items()},
            }

        self.step("insertable", insertable)
        self.rule1(lo, ctx, chosen)
        self.write_insertion_model(lo)
        # one store for the vertex families and the graph computer: its entries of orders < l (hatDelta<L>, E<L>,
        # DeltaS<L>) are the inserted vertices of the order-l graphs
        graph_store = self.store
        families = self.order_families(lo, graph_store)
        backend = self.backend(lo)
        computer = ClassComputer(
            model,
            graph_store,
            lo,
            backend=backend,
            bookkeeping=self.opt.bookkeeping,
            processes=self.opt.processes,
            families=families,
        )
        self._check_inserted(lo, computer)
        data = ResolvedLoopData(computer, ctx.space, processes=self.opt.processes, cache=self.cache, seed=self.opt.seed)

        inserted_names = {f.name for f in computer.families if f.loop_order >= 1}

        def graphs():
            per: dict[str, int] = {}
            inserted: dict[str, dict[str, int]] = {}
            refused: dict[tuple[str, ...], str] = {}
            request = data.request
            for g in (0, 1):
                for c in chosen[g]:
                    try:
                        _, recs = computer.records(c)
                        for rec in recs:
                            if sorted(leg.field for leg in rec.legs) != sorted(c):
                                raise ValueError(f"graph {rec.name}: external legs {[x.field for x in rec.legs]}")
                            if not backend.supports(rec, request):
                                raise _Unsupported(f"the back-end does not support the graph {rec.name or rec}")
                        data.graphs(c)  # the back-end prepares every graph (its own refusals)
                    except Exception as exc:  # noqa: BLE001 -- recorded by name; the loop stops below
                        refused[c] = f"{type(exc).__name__}: {exc}"
                        mf["classes"]["refused"][_class_name(c)] = refused[c]
                        self.write_manifest()
                        continue
                    per[_class_name(c)] = len(recs)
                    # the graphs of the class with an inserted vertex of a lower order, per entry
                    counts: dict[str, int] = {}
                    for rec in recs:
                        for name in sorted({v.origin for v in rec.vertices if v.origin in inserted_names}):
                            counts[name] = counts.get(name, 0) + 1
                    if counts:
                        inserted[_class_name(c)] = counts
                    mf["classes"]["finished"].append(list(c))
                    self.write_manifest()
            res["graphs_per_class"] = per
            res["graphs_with_inserted_vertices"] = inserted
            mf["classes"]["graphs_with_inserted_vertices"] = inserted
            if refused:
                raise ClassRefused(
                    f"order {lo}: the loop back-end {self.opt.loop_backend!r} refused {len(refused)} selected "
                    f"class(es), which have no class sum: "
                    + "; ".join(f"{_class_name(c)}: {r}" for c, r in refused.items()),
                    refused,
                )
            return {
                "classes": len(per),
                "graphs": sum(per.values()),
                "families": [f.name for f in computer.families],
                "loop_backend": self.opt.loop_backend,
                "cache_id": backend.cache_id,
            }

        self.step("graphs", graphs)
        self.readouts[lo] = self._readouts(lo, ctx, data, chosen, res)
        if sel.through == "readouts":
            self._not_run(
                lo,
                ["poles", "pole_identity", "breaking", "restoring", "remainders", "store", "coverage", "model"],
                f"the class selection's scope ends after the readouts: {sel.reason}",
            )
            raise _Stop(sel.reason)
        if sel.through == "all":
            self._rational_breaking(lo)
        return self._order_higher_whole(lo, ctx, computer, data, chosen, res, sel)

    def _rational_breaking(self, lo: int) -> None:
        """``X_l`` (and with it ``DeltaS^(l)`` and the remainders) is carried on the rational channel only: a
        transcendental part (``zeta3`` from three loops) of the finite readout of a ghost-number-1 class, which would
        enter ``X_l``, stops the loop by :class:`TranscendentalTreeSide` naming the classes and monomials, before
        the steps on the whole basis; it is never dropped. (At orders 1 and 2 no transcendental monomial is admitted:
        the readouts refuse one by :class:`~hepkit_renorm.laurent.NonLocalReadout`.)"""
        found = {
            _class_name(c): sorted(t for t, v in entry.get("finite_transcendental", {}).items() if v != "0")
            for c, entry in self.readouts.get(lo, {}).items()
            if entry["ghost_number"] == 1
        }
        found = {c: ts for c, ts in found.items() if ts}
        if found:
            self.manifest_order(lo)["transcendental_breaking"] = found
            self.write_manifest()
            raise TranscendentalTreeSide(
                f"order {lo}: the finite parts of the ghost-number-1 classes {sorted(found)} have transcendental parts "
                f"{found} (class: monomials), which enter X_{lo}, DeltaS^({lo}) and the remainders; the Python order loop "
                "carries X_l on the rational channel only, so the run is refused here, never with them dropped"
            )

    def rule1(self, lo: int, ctx: OrderContext, chosen: Mapping[int, Sequence] | None = None) -> None:
        """Step ``rule1`` (module docstring, 'Fit records'): the set of the fit and verification dimensions must decide,
        per class of the order's fits, the ``(h, t)`` of :func:`rule1_bound` (rule 1 of GB 2.9, Revision 2.5: the data
        are bare numbers, ``h <= I + omega``, ``t <= omega/2``). With verified fits an insufficient set is refused
        before any loop computation of the order (:class:`RuleOneRefused`, naming the classes, their bounds and the
        smallest set ``6, 8, ...`` that decides them); a class with one leg is exempt from the refusal (never inserted,
        GB 2.2; recorded); with fits that are not verified the set is recorded as not deciding (the classes are
        "fitted, not verified" anyway). Recorded per class in the manifest and the store's driver block."""

        def check():
            fits = set(_fit_dimensions(self.opt))
            check_dim = _verification_dimension(self.opt)
            deciding = sorted(fits | ({check_dim} if check_dim is not None else set()))
            classes = [
                c
                for g in (0, 1)
                for c in (chosen[g] if (self.opt.basis is not None and chosen is not None) else ctx.fit_classes(g))
            ]
            per = {}
            for c, (h, t, lorentz, omega) in sorted(rule1_requirements(self.model, classes).items()):
                per[_class_name(c)] = {
                    "h": h,
                    "t": t,
                    "lorentz_indices": lorentz,
                    "superficial_degree": omega,
                    "bound": "GB 2.9 rule 1 (iii): h <= I + omega, t <= omega/2 (class data as numbers)",
                    "set": deciding,
                    "decided": rule1_decides(deciding, h, t),
                }
            self.rule1_record = getattr(self, "rule1_record", {})
            self.rule1_record[lo] = per
            undecided = {c: (v["h"], v["t"]) for c, v in per.items() if not v["decided"]}
            bad = {c: v for c, v in undecided.items() if len(c.split()) >= 2}
            worst = max(bad.values(), key=lambda x: len(rule1_minimal_set(*x))) if bad else None
            summary = {
                "set": deciding,
                "classes": len(per),
                "not_decided": len(undecided),
                "verified": check_dim is not None,
                "one_leg_exempt": sorted(c for c in undecided if len(c.split()) < 2),
            }
            self.manifest_order(lo)["rule1"] = {
                **summary,
                "not_decided_classes": {c: list(v) for c, v in undecided.items()},
            }
            self.write_manifest()
            if bad and check_dim is not None:
                raise RuleOneRefused(
                    f"order {lo}: the fit and verification dimensions {deciding} do not decide the data of "
                    f"{len(bad)} class(es) (rule 1 of GB 2.9, r2.5: (h, t) per class, h <= I + omega, t <= omega/2: "
                    + "; ".join(f"{c} (h={h}, t={t})" for c, (h, t) in list(bad.items())[:8])
                    + (" ..." if len(bad) > 8 else "")
                    + f"); the smallest set 6, 8, ... that decides them all is {list(rule1_minimal_set(*worst))}",
                    bad,
                )
            return summary

        self.step("rule1", check)

    def order_families(self, lo: int, store: OrderStore) -> list:
        """The vertex families of the order-``l`` graphs (verification N1): the run's ``families`` option or
        :func:`~hepkit_renorm.diagrams.store_families`, on the store with every entry the insertion model of the order
        wrote in another form (``WrittenModel.written``: the B* remainders as functionals of ``src_A~``, with their
        antighost vertices) in that form, so that the driver's class computer enumerates the graphs the back-end
        generates from the handed model. The same list goes to the back-end (``options.families`` of the factory
        call): one families source for both; never empty."""
        from .diagrams import store_families

        written = dict(getattr(self.insertion[lo].model, "written", {}) or {})
        source = store
        if written:
            source = OrderStore(store.fields, target=store.target)
            for e in store:
                source.add(written.get(e.name, e))
        if self.opt.families is not None:
            families = list(self.opt.families(self.model, source, lo, self.opt.bookkeeping))
        else:
            families = list(store_families(self.model, source, lo, self.opt.bookkeeping))
        if not families:
            raise InsertionMissing(f"order {lo}: no vertex family for the order's graphs")
        self.families = getattr(self, "families", {})
        self.families[lo] = families
        self.manifest_order(lo)["families"] = {
            "source": "RunOptions.families" if self.opt.families is not None else "store_families",
            "written_forms": sorted(written),
            "names": sorted({f.name for f in families}),
        }
        self.write_manifest()
        return families

    def write_insertion_model(self, lo: int) -> None:
        """Step ``insertion_model`` of an order ``l >= 2``: ONE :func:`~hepkit_renorm.output.insertion_model` call, in
        format version 2 (the run's other writer options), on the store the order inserts, written to
        ``<name>_order<l>_insertions.json`` and loaded in HepKIT, its path and sha256 recorded in the manifest; the
        :class:`InsertionModel` is the one source from which a back-end generates the order's graphs
        (``RunOptions.insertion_model`` of the factory call; module docstring, 'Loop back-ends')."""

        def write():
            forms = _accepted_forms(
                self.opt.loop_backend, getattr(self.backend_factory, "capabilities", None), self.backend_factory
            )
            own = "coefficient_parameters" if self.plan.coefficient_parameters else "coupling"
            form = own if own in forms else forms[0]
            cp = form == "coefficient_parameters"
            ins = insertion_model(
                self.model, self.store, self._writer_options(operators=True, coefficient_parameters=cp, schema="v2")
            )
            path = ins.write(self.out / f"{self.name}_order{lo}_insertions.json").resolve()
            loaded = ins.load()
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            self.insertion = getattr(self, "insertion", {})
            self.insertion[lo] = InsertionModel(ins, path, digest, lo, form)
            self.manifest_order(lo)["insertion_model"] = {"form": form, "path": str(path), "sha256": digest}
            self.report.outputs[f"order{lo}_insertion_model"] = str(path)
            n = len(ins.data["vertex_rules"])
            self.check(
                f"insertion model of order {lo} (the vertices its graphs insert) loads in HepKIT",
                len(loaded.vertex_rules) == n,
                f"{n} vertex rules; {path.name} sha256 {digest[:16]}",
            )
            return {"vertex_rules": n, "form": form, "run_form": own, "path": str(path), "sha256": digest}

        self.step("insertion_model", write)

    def _check_inserted(self, lo: int, computer: ClassComputer) -> None:
        """Every vertex entry of the orders ``1 <= L < l`` that the order-``l`` graphs insert (the store's entries of
        the run's bookkeeping, in the forest form without ``deltaS<L>``: ``DeltaS<L>``, ``E<L>``, ``hatDelta<L>``) has
        its vertex family in ``computer``, unless all its coefficients vanish (certified zero test); else
        :class:`InsertionMissing`. Recorded in the manifest."""
        model = self.model
        have = {f.name for f in computer.families}
        missing = []
        for e in self.store.entries(max_loop_order=lo - 1, bookkeeping=self.opt.bookkeeping, vertex=True):
            if e.loop_order < 1 or e.name in have:
                continue
            if e.role == Role.CT_SINGULAR and e.bookkeeping == "":
                continue  # forest form: the singular counterterms are the forest's own subtractions
            units = [LocalFunctional.integrate(f.scale(loop_factor(-e.loop_order))) for f in e.laurent.values()]
            if all(f.is_zero() or is_zero(model, f) for f in units):
                continue
            missing.append(e.name)
        self.manifest_order(lo)["inserted_families"] = sorted(n for n in have if n not in ("S0",))
        self.write_manifest()
        written = {v.get("operator") for v in self.insertion[lo].model.data["vertex_rules"]}
        absent = sorted(f.name for f in computer.families if f.loop_order >= 1 and f.name not in written)
        if absent:
            raise InsertionMissing(
                f"order {lo}: the vertex families {absent} of the order's graphs are not operators of the insertion "
                f"model handed to the back-end ({self.insertion[lo].path.name}): it would generate other graphs",
                absent,
            )
        if missing:
            raise InsertionMissing(
                f"order {lo}: the non-zero store entries {missing} of lower orders have no vertex family in the graphs "
                f"of order {lo} (families: {sorted(have)}); the order-l graphs must insert them (GB 2.1)",
                missing,
            )

    def _readouts(self, lo, ctx, data, chosen, res) -> dict:
        """Step 2 of an order ``l >= 2`` (module docstring): per selected class the pole counterterms ``C_j``, the
        finite part and (ghost number 1) the loop part of ``X_l``, all vertex functions in ``(1/(16 pi^2))^l``."""
        model = self.model
        per_class: dict[tuple[str, ...], dict[str, Any]] = {}

        def readouts():
            for g in (0, 1):
                classes = list(chosen[g])
                if not classes:
                    continue
                basis = self._basis(ctx, g, classes)
                fit = self._fit_options()
                poles = {
                    j: match_local(ctx, data, Readout.pole(j), basis, classes=classes, **fit) for j in range(1, lo + 1)
                }
                finite = match_local(ctx, data, Readout.finite(), basis, classes=classes, **fit)
                xl = None
                if g == 1:
                    elements = [e for e in ctx.N.elements if any(tuple(x) in classes for x in e.classes)]
                    form = localise(
                        ctx, data, BREAKING, elements, classes, dimension=4, physical=True, complex_values=True, salt=53
                    )
                    xl = LocalFunctional.integrate(form.functional(ctx).scale(Expression.I ** (lo - 1)))
                for c in classes:
                    entry = {
                        "ghost_number": g,
                        "C": {
                            str(j): _canonical(_on_class(model, LocalFunctional.integrate(m.functional().scale(-1)), c))
                            for j, m in poles.items()
                        },
                        "finite": _canonical(_on_class(model, finite.functional(), c)),
                    }
                    if xl is not None:
                        entry["X_loop"] = _canonical(_on_class(model, xl, c))
                    # transcendental parts (zeta3 from three loops), per monomial, never dropped
                    trans = {
                        str(j): {
                            t: _canonical(_on_class(model, LocalFunctional.integrate(m.functional(t).scale(-1)), c))
                            for t in m.monomials
                        }
                        for j, m in poles.items()
                        if m.monomials
                    }
                    if trans:
                        entry["C_transcendental"] = trans
                    if finite.monomials:
                        entry["finite_transcendental"] = {
                            t: _canonical(_on_class(model, finite.functional(t), c)) for t in finite.monomials
                        }
                    per_class[c] = entry
                self.readout_functionals = getattr(self, "readout_functionals", {})
                self.readout_functionals[(lo, g)] = {
                    "C": {j: LocalFunctional.integrate(m.functional().scale(-1)) for j, m in poles.items()},
                    "finite": finite.functional(),
                    "X_loop": xl,
                }
            doc = {
                "description": (
                    f"readouts of order {lo} per selected class (driver module docstring, 'Orders l >= 2'): C[j] = "
                    f"-i^(l-1) pole(j), finite = i^(l-1) finite(), X_loop = i^(l-1) P finite() on N in D = 4 "
                    f"(ghost number 1), vertex functions in (1/(16 pi^2))^{lo}, canonical Symbolica strings"
                ),
                "order": lo,
                "classes": {_class_name(c): v for c, v in per_class.items()},
            }
            path = self.out / f"{self.name}_order{lo}_classes.json"
            path.write_text(json.dumps(doc, indent=1))
            self.report.outputs[f"order{lo}_classes"] = str(path)
            res["readouts"] = {_class_name(c): v for c, v in per_class.items()}
            return {"classes": len(per_class)}

        self.step("readouts", readouts)
        return per_class

    def _order_higher_whole(self, lo, ctx, computer, data, chosen, res, sel: OrderSelection):
        """Step 3 of an order ``l >= 2`` (module docstring); a selection of scope ``"poles"`` stops after the pole
        identity."""
        model, brst, T = self.model, self.brst, self.target
        state: dict[str, Any] = {}

        def complete(g: int, what: str) -> None:
            missing = self._missing(ctx, computer, g, chosen[g])
            if missing:
                self.manifest_order(lo)["classes"]["missing"] = {str(g): [list(c) for c in missing]}
                self.write_manifest()
                raise IncompleteClassSelection(
                    f"order {lo}: {what} needs every ghost-number-{g} class of the fit with an order-{lo} graph; the "
                    f"selection lacks {len(missing)}: {[_class_name(c) for c in missing]}",
                    missing,
                )

        def poles():
            complete(0, "deltaS^(l) (match_singular on the whole ghost-number-0 basis)")
            singular = match_singular(ctx, data, **self._fit_options())
            state["singular"] = singular
            channels = {j: sorted(fit.transcendental) for j, fit in singular.poles.items() if fit.transcendental}
            if channels:
                # the tree side (tree_series, tree_classes, C10 (b)) and X_l are rational in this package: a
                # transcendental pole is never dropped from them silently
                raise TranscendentalTreeSide(
                    f"order {lo}: deltaS^({lo}) has transcendental parts {channels} (pole order: monomials); the tree "
                    "side, X_l and the remainders of the Python order loop take rational poles only"
                )
            state["C"] = {j: fit.functional() for j, fit in singular.poles.items()}
            res["poles"] = {str(j): _canonical(f) for j, f in state["C"].items()}
            res["constants"] = _tensors(ctx, singular.matrices(), self.flavour)  # undetermined: MatchingError
            res["beta"] = _tensors(ctx, beta_functions(singular), self.flavour)
            res["gamma"] = _tensors(ctx, anomalous_dimensions(singular), self.flavour)
            res["diagnostics"] = dict(singular.diagnostics)
            return {"pole_orders": sorted(singular.poles), "diagnostics": dict(singular.diagnostics)}

        self.step("poles", poles)
        singular = state["singular"]
        pieces = quadratic_pieces(self.store, lo, brst)
        quadratic = quadratic_by_pole_order(pieces, lo)
        identity = None
        if self.opt.pole_identity:

            def poles1():
                nonlocal identity
                failed = {}
                for j in range(1, lo + 1):
                    current = pole_identity(
                        ctx, singular, data, pole_order=j, quadratic=quadratic, classes=list(chosen[1])
                    )
                    # the order's result carries the first pole order that fails, else the last (review m6 (a): never
                    # a passing identity when another pole order failed); every order is a check of its own
                    if identity is None or identity.holds:
                        identity = current
                    failed[j] = [_class_name(c) for c in current.failed]
                    self.check(
                        f"pole identity at eps^-{j} (ghost-number-1 poles = -V_(b_d deltaS + S_q), unprojected)",
                        current.holds,
                        f"{len(current.classes) - len(current.failed)} of {len(current.classes)} selected classes; "
                        f"failed: {failed[j]}",
                    )
                return {"failed": failed}

            self.step("pole_identity", poles1)
        if sel.through == "poles":
            self._not_run(
                lo,
                ["breaking", "restoring", "remainders", "store", "coverage", "model"],
                f"the class selection's scope ends after deltaS^({lo}) and the pole identity: {sel.reason}",
            )
            raise _Stop(sel.reason)

        def breaking():
            complete(1, "X_l and the restoring solve (every class of N)")
            xl = self.readout_functionals[(lo, 1)]["X_loop"]
            tree0 = tree_series(lo, self.store, brst, singular=state["C"], upto=0).get(0)
            X = xl
            if tree0 is not None:
                X = LocalFunctional.integrate(xl + tree0.physical(model.simplifier()))
            state["X"] = X
            analysis = match_breaking(
                ctx,
                FunctionalData(brst, breaking=X, order=lo),
                cohomology=self.opt.cohomology,
                reconstruct_coordinates=True,
            )
            state["analysis"] = analysis
            self._breaking_checks(analysis, lambda: {k: v for k, v in analysis.polynomials.items() if v}, ctx, res)
            res["breaking"]["X"] = _canonical(X)
            return {"closed": analysis.closed, "anomalous": analysis.anomaly.anomalous}

        self.step("breaking", breaking)
        self.step(
            "restoring", lambda: self._restoring(ctx, state, FunctionalData(brst, breaking=state["X"], order=lo), res)
        )
        result_box: dict[str, OrderResult] = {}
        if T > lo:

            def remainders():
                ghost0, ghost1 = (
                    fit_keys(
                        ctx,
                        data,
                        ghost_number=g,
                        target=T,
                        classes=self._computed_classes(ctx, g, computer, chosen[g]),
                        **self._fit_options(),
                    )
                    for g in (0, 1)
                )
                tree = tree_series(
                    lo, self.store, brst, singular=state["C"], restoring=state["restoring"].functional(), upto=T - lo
                )
                result_box["result"] = OrderResult(
                    lo,
                    singular,
                    state["restoring"],
                    state["analysis"],
                    identity,
                    target=T,
                    ghost0=ghost0,
                    ghost1=ghost1,
                    tree=tree,
                    quadratic=pieces,
                    model=model,
                    brst=brst,
                )
                return {"target": T, "classes_0": len(ghost0.classes), "classes_1": len(ghost1.classes)}

            self.step("remainders", remainders)
        else:
            result_box["result"] = OrderResult(
                lo,
                singular,
                state["restoring"],
                state["analysis"],
                identity,
                target=T,
                quadratic=pieces,
                model=model,
                brst=brst,
            )
        result = result_box["result"]
        order_data = {
            "order": lo,
            "C": {str(j): f.expr.to_canonical_string() for j, f in state["C"].items()},
            "X": state["X"].expr.to_canonical_string(),
        }
        self.step("store", lambda: self._store(lo, result, order_data))
        if T > lo:
            self._coverage(lo, computer, result.tree)
        self._flavour(lo, state["X"])
        res["loop_statistics"] = asdict(data.stats)
        return result, ctx, data

    # ------------------------------------------------------------------ model files
    def model_file(self):
        def write():
            cp = self.plan.coefficient_parameters
            written = counterterm_model(
                self.model, self.store, self._writer_options(operators=True, coefficient_parameters=cp)
            )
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
                mb = counterterm_model(
                    self.model, self.store, self._writer_options(mass=True, operators=True, coefficient_parameters=cp)
                )
                out["mass_basis_vertex_rules"] = self._write_mass_basis(mb, "renormalised")
            top = max((lo for lo in self.store.loop_orders()), default=0)
            if self.store.target > top:
                self.refuse_failed_checks(f"the insertion model of order {top + 1}")
                ins = insertion_model(
                    self.model, self.store, self._writer_options(operators=True, coefficient_parameters=cp)
                )
                ipath = ins.write(self.out / f"{self.name}_bstar_insertions.json")
                iloaded = ins.load()
                self.report.outputs["insertion_model"] = str(ipath)
                iops: dict[str, int] = {}
                for v in ins.data["vertex_rules"]:
                    iops[v.get("operator", "")] = iops.get(v.get("operator", ""), 0) + 1
                self.check(
                    f"insertion model of order {top + 1} loads in HepKIT",
                    len(iloaded.vertex_rules) == len(ins.data["vertex_rules"]),
                    f"{len(ins.data['vertex_rules'])} vertex rules: {iops}",
                )
                out["insertion_vertex_rules"] = len(ins.data["vertex_rules"])
                out["insertion_by_entry"] = iops
            return out

        self.step("model", write)

    def _operators(self) -> dict[str, dict]:
        """The operator records of a model file in format version 2 (:attr:`WriterOptions.operators`, ignored in
        v1): per store entry its definition and, for the counterterms of order ``l``, their coefficients from the
        results of the run (renormalisation constants and evanescent coefficients of ``deltaS^(l)``, the
        ``r_alpha`` of ``DeltaS^(l)`` on the generated basis ``Q``); the B* entries keep their own description."""
        out = {}
        for entry in self.store:
            res, lo = self.report.results.get(str(entry.loop_order), {}), entry.loop_order
            if entry.bookkeeping == "B":
                out[entry.name] = {"definition": entry.description}
            elif entry.role is Role.CT_SINGULAR:
                out[entry.name] = {
                    "definition": f"deltaS^({lo}) = (1/(16 pi^2))^{lo} C_{lo} / eps: the field and parameter "
                    "renormalisation of S_0 (Phi_0 = Z^(1/2) Phi, p_0 = mu^(w_p eps) (p + delta p)) "
                    "and the evanescent operators, with the coefficients in extensions.hepkit_renorm",
                    "units": f"(1/(16 pi^2))^{lo} / eps",
                    "renormalisation_constants": res.get("constants", {}),
                    "evanescent_coefficients": res.get("evanescent", {}),
                    "singular_coefficients": res.get("singular_coefficients", {}),
                }
            elif entry.role is Role.CT_FINITE:
                out[entry.name] = {
                    "definition": f"DeltaS^({lo}) = (1/(16 pi^2))^{lo} sum_alpha r_alpha Q_alpha on the generated "
                    "basis Q, with the r_alpha in extensions.hepkit_renorm",
                    "units": f"(1/(16 pi^2))^{lo}",
                    "coefficients": res.get("restoring", {}),
                }
            else:
                out[entry.name] = {"definition": entry.description}
        return out

    def write_summary(self) -> None:
        path = self.out / f"{self.name}_summary.txt"
        path.write_text(self.report.summary())
        self.report.outputs["summary"] = str(path)


class _Unsupported(Exception):
    """A graph the back-end does not support (:meth:`~hepkit_renorm.backend.LoopBackend.supports`)."""


def _loop(run: _Run, plan: _Plan) -> tuple[list, list, list, bool]:
    orders, contexts, datas = [], [], []
    first = 1 if plan.rerun else plan.first
    for lo in range(first, plan.order + 1):
        if lo > first:
            run.refuse_failed_checks(f"order {lo}")
        try:
            res, ctx, data = run.run_order(lo)
        except _Stop:
            run.manifest_order(lo)["status"] = "partial"
            return orders, contexts, datas, False
        orders.append(res)
        contexts.append(ctx)
        datas.append(data)
    return orders, contexts, datas, True


def _finish(run: _Run, plan: _Plan, body: Callable[[], tuple[list, list, list, bool]]) -> RunResult:
    try:
        orders, contexts, datas, complete = body()
        if complete:
            run.model_file()
        run.report.status = "done" if complete else "partial"
        run.manifest["status"] = run.report.status
    except Exception as exc:
        run.report.status = "failed"
        run.report.error = f"{type(exc).__name__}: {exc}"
        run.manifest["status"] = "failed"
        run.manifest["error"] = {"type": type(exc).__name__, "message": str(exc)}
        if run.order >= 1:
            run.manifest_order(run.order)["status"] = "failed"
        run.write_summary()
        run.report.write(run.out)
        run.write_manifest()
        raise
    run.write_summary()
    run.report.write(run.out)
    run.write_manifest()
    return RunResult(
        run.model,
        run.brst,
        run.store,
        orders,
        contexts,
        getattr(run, "written", None),
        run.report,
        datas,
        run.manifest,
        run.readouts,
    )


def load_store(model: Model, path: Path | str) -> tuple[OrderStore, dict[str, Any]]:
    """An order store written by the driver and its driver block (:data:`STORE_RECORD`; empty when the file has
    none), for :func:`run_from_store` (module docstring, 'Fit records')."""
    store = OrderStore.from_json(model, Path(path).read_text())
    return store, store.driver_record


def renormalise(spec: Model | str | os.PathLike, options: RunOptions | None = None) -> RunResult:
    """Run the order loop up to ``options.order`` (target ``options.target``) from a model specification and write
    the outputs (module docstring). Raises :class:`OrderNotSupported` or :class:`RunOptionsError` for what the run
    cannot do (before any computation); a failing step (no anomaly-free solution, data outside the span of a basis, a
    refused class, an incomplete selection, an undetermined constant) is recorded in the report and the manifest,
    which are written, and re-raised. A class selection whose scope ends early gives a result of status
    ``partial``."""
    options = options or RunOptions()
    _static_checks(options)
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
    plan = _plan(options, model)
    run = _Run(model, options, plan, reference)

    def body():
        run.tree()
        if plan.start_store is not None:
            run.adopt(plan.start_store)
        return _loop(run, plan)

    return _finish(run, plan, body)


def run_from_store(
    model: Model,
    store: OrderStore,
    options: RunOptions,
    *,
    brst: BRST | None = None,
    record: Mapping[str, Any] | None = None,
) -> RunResult:
    """The order loop from ``store`` (the entries of the orders ``< l``, its tree entries included) at the orders
    ``l .. options.order``, without the steps of order 0 (for a model whose tree vertices are store entries the
    specification cannot express, such as the two-loop toy of the report; module docstring, 'Manifest, resume,
    start store'). ``record``: the store's driver block (default: :attr:`~hepkit_renorm.store.OrderStore.driver_record`
    of ``store``; module docstring, 'Fit records'); without one every remainder class counts as "not recorded". The
    checks and refusals are those of :func:`renormalise`."""
    _static_checks(options)
    plan = _plan(options, model, store=store, store_text=store.to_json(), record=record)
    if plan.rerun:
        raise RunOptionsError(
            f"the store was written for target {store.target} < {plan.target}: its orders must be computed again "
            "at the new target (renormalise with a start store)"
        )
    run = _Run(model, options, plan)
    run.brst = brst or BRST(model)
    run.store = store

    def body():
        return _loop(run, plan)

    return _finish(run, plan, body)
