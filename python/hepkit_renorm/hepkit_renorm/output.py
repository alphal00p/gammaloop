"""The model writer: an :class:`~hepkit_renorm.store.OrderStore` as a HepKIT / FeynKit JSON model.

The package, not the JSON strings, is the source of truth for values and signs: the JSON carries the combinatorics
(particles, vertex legs, propagators, coupling orders) and values that agree with the package's rules, and the
reverse map (:class:`ReverseMap`, also embedded in the file) sends every particle and vertex rule back to the
package's field, components and vertex function. Diagram signs are never taken from the generator (see below).

Encoding in today's format (schema ``"v1"``, accepted by the installed HepKIT)
------------------------------------------------------------------------------
* **Particles.** One HepKIT particle per component of every written field. Slots of the *native colour* factor
  (the unique ``SU(3)`` factor by default, HepKIT's ``color`` 3 / -3 / 8) stay native; every other group slot
  (``SU(2)``, ...) and the flavour slot is written in components, numbered ``1..n`` in the bases of
  :mod:`hepkit_renorm.groups` (generalised Gell-Mann / 2; the real adjoint basis). Particle and antiparticle are
  the pairs of the quadratic form (``Psi``/``Psibar``, ``omega``/``omegabar``, ``H``/``H^dagger``) and, for
  sources, the sources of such pairs (``R_f``/``Rbar_f``, ``sigma``/``sigma^dagger``); real fields are
  self-conjugate. The particle side is the field of kind ``fermion``, ``ghost``, ``scalar`` or ``gauge``, and for a
  source the source of the conjugate-side field (``R_f`` is the source of ``Psibar_f``). Name: the particle-side
  field name plus the 1-based components, ``~`` appended for the antiparticle. UFO spin ``2s + 1`` from the slots
  (Lorentz 3, spinor 2, else 1) and ``-1`` for ghosts and antighosts. Fields without vertices (``b``, the source
  of an abelian ghost) are not written.
* **Grassmann workaround.** ``ghost_number`` is 0 for every particle (today's generator rejects vertices with
  three odd legs and external ghost/source chains; README of the hand-written model, item 1). Closed ghost loops
  therefore lack their ``-1`` and the ordering signs of ghosts and sources are not computed by HepKIT: signs are
  the package's (one global Wick sign from the leg orders of the vertex rules, scout notes on generation). BRST
  sources have ``propagating: false`` and no propagator; today's generator ignores the flag, so generation must
  exclude internal sources (coupling order ``SRC`` = number of external sources, a filter, a vertex bound).
* **Vertex rules.** Leg ``k`` of a rule is the ``k``-th field of the package's leg class (canonical field order),
  so the rule is ``i V`` of :func:`hepkit_renorm.rules.vertex_rule` for exactly that leg order, with all momenta
  kept (``P(mu, k)`` = incoming momentum of leg ``k``) and the non-native group / flavour labels set to the
  components of the particles. Legs of the same field carry non-decreasing components (one rule per unordered
  set of particles). The value is ``sum_{c, l} coupling[c][l] * colour_c * lorentz_l``; every coupling is ``i``
  times an exact complex rational times parameters (and, for counterterms, powers of the regulator ``eps``).
* **Lorentz structures.** ``Gamma``, ``Gamma5``, ``ProjM`` (= P_L), ``ProjP`` (= P_R), ``Metric``, ``P``,
  ``Identity`` (spinor), ``Epsilon`` (= minus the package's ``eps``, ``eps^{0123} = +1``, assuming UFO's
  ``epsilon_{0123} = +1``; not used at tree level). A four-dimensional (barred) index ``X`` is marked by the factor
  ``bmhv::bar(X)``, an evanescent (hatted) one by ``bmhv::hat(X)``, once per index; both survive today's lowering
  with renamed indices. Leg indices are ``idx(1,k)``, dummies ``dummy(n)``.
* **Colour.** ``T(a, i, jb)`` with ``i`` the quark leg and ``jb`` the antiquark leg (= the package's
  ``T(a, jb, i)``, row = barred leg), ``f``, ``d`` (= ``dsym``), ``Identity``; dummies are negative integers. The
  UFO readers of this repository (FeynKit's lowering to ``t(a, cof(i), dind(cof(jb)))``, GammaLoop) read
  ``T(a, i, jb)`` as the matrix element ``(T^a)_(i jb)``, so the package's generators are realised by the
  transposed matrices. ``T^T`` obeys ``[T^a, T^b] = -i f^abc T^c`` and ``{T^a, T^b} = delta^ab / N + d^abc T^c``:
  the package's ``f^abc`` is therefore written ``f(a, c, b)`` (= ``-f``), ``d`` and ``Identity`` as they are.
  With this every colour factor (products of ``T``, ``f``, ``d``, traces) has the package's value in the reader's
  representation; the check is the textbook ratio ``-27`` of the non-abelian to the abelian one-loop
  quark-gluon vertex graph (``tests/test_extraction.py``).
* **Propagators** (one per particle and antiparticle): ``D_{Y Ybar}(k) = i K^{-1}`` of
  :func:`hepkit_renorm.rules.propagators` for the particle ``Y`` with the labels of the ``Y`` end as
  ``idx(1,2)``, those of the ``Ybar`` end as ``idx(1,1)`` and ``k`` = ``P`` the edge momentum (along the particle
  flow, into the ``Y`` end). The antiparticle uses the same object with the ends exchanged and ``k -> -k``.
  ``gammabar + gammahat`` is written as the full ``gamma`` (``PSlash``). Internal Kronecker deltas are implicit.
* **Coupling orders.** One order per interaction type of the specification: one per gauge factor
  (``G<factor>``), one for the Yukawa couplings (``YUK``), one for the scalar self-couplings (``POT``, potential
  terms with at least two bilinears; mass terms carry no order); the power of each parameter adds to its order.
  Roles: ``DELTA`` = 1 on breaking vertices, ``SRC`` = number of source legs, ``CT`` = loop order ``L`` of a
  counterterm or breaking vertex of order ``L >= 1``, ``CTPOLE`` = 1 on singular and ``CTFIN`` = 1 on finite
  counterterm vertices. A diagram of order ``l`` has ``loops + CT = l``. Names: :class:`OrderNames`.

Printing order
--------------
Symbolica orders the terms of a sum and the factors of a product by the order in which the process created the
symbols, so the same store printed after other work gives other bytes. Format version 2 files and files with more
than one generation print in a canonical order instead: terms and factors of couplings and Laurent coefficients
sorted by their printed text (numbers first), the terms of a vertex function and the colour and Lorentz factors
of a term sorted by their canonical text before the structures are named. Their bytes depend on the store only.
Version-1 files of one generation keep Symbolica's order, so they stay byte-identical to stage A in the driver's
process (their regression target); compare such files after loading (HepKIT's canonical JSON) across processes.

Counterterms
------------
A store entry ``sum_k eps^k C_k`` is written with couplings ``sum_k eps^k c_k`` in the expression (``d`` re-expanded
as ``4 - 2 eps``), the regulator printed as ``eps`` and the evanescent tag as ``eta``. Every rule of a
counterterm entry carries its own orders (no mixing of orders inside a rule: terms with different parameter
orders become separate rules with the same particles).

Laurent keys
------------
A store entry is ``sum_(r, e) eta^r eps^e C_(r, e)`` (:data:`hepkit_renorm.store.LaurentKey`; the coefficients are free
of ``eta``): the coupling of a rule is ``sum_(r, e) eta^r eps^e c_(r, e)``, every coupling with ``eps`` or ``eta`` has
a Laurent block in ``eps`` (format version 2), and the tag stays in the coefficients of the block (``{"0": eta*...}``),
where GammaLoop identifies it. Each entry is its own operator per loop order; the keys of an entry with a power of
the tag are recorded (``laurent_keys`` in the operator annotations, ``keys`` in the reverse map). An auxiliary entry
(``vertex = False``: ``deltaS<L>_eta``, ``Lambda<L>``) is never a vertex: it is written to
``extensions.hepkit_renorm.auxiliary`` only (its Laurent coefficients as in the order store and, with the parameter
form, its coordinate table on the all-order basis). The keys of the bookkeeping-B* entries are checked against the
window of the store's target ``T`` (``E<L>``, ``hatDelta<L>``: ``(n, 0)``, ``n <= T - L``; auxiliary: ``(r, -k)``,
``1 <= k <= L``, ``r - k <= T - L``; an entry of loop order ``L >= T`` is refused: B* entries exist only for
``T > L``), and a bookkeeping-B* coupling may not contain ``eps`` (:class:`WriterError`). The Laurent coefficients of
an auxiliary entry are printed like the basis definitions (section "Internal-parameter form"): canonical density
strings whose labels do not depend on the process history.

Two files
---------
The renormalised model (:func:`write_model`, the physical file) contains ``S_0``, ``Delta_1``, ``deltaS<L>``,
``DeltaS<L>`` and the bookkeeping-A breaking entries (``bd_*<L>``, ``Sq<L>``), never the bookkeeping-B* remainders
``E<L>`` and ``hatDelta<L>``: a ``ct_finite`` rule of ``E<L>`` would enter every physical selection of finite
counterterms. The insertion model (:func:`insertion_model`, ``<name>_bstar_insertions``) is the renormalised model
plus these remainders, each its own operator per loop order (``bookkeeping: "B"``, ``insertion_only: true`` in
``extensions.hepkit_renorm.operators``; ``extensions.hepkit_renorm.insertion_model`` says it is not a physical model).

Antighost vertices of the remainders (GENERAL_BOOKKEEPING 2.2). A remainder is stored without antighost classes:
it is a functional of ``src_A~ = src_A + d agh`` (``d`` the full derivative, report eq:rhotilde), written through its
``src_A`` coordinates only. The insertion model writes every remainder as that functional
(:func:`hepkit_renorm.bases.shift_gauge_sources` of the stored entry, key by key), so a stored term
``int rho~^mu_a X^a_mu`` gives the rule of its ``src_A`` legs and, with the same coupling (the inserted-coupling rule
``i (16 pi^2)^-l v``), the rule with that leg replaced by an ``agh_A`` leg of the same momentum ``p`` and colour
label, the source's Lorentz index contracted with ``-i p_mu`` in the continuation of the stored coordinate (a hatted
or barred object that carries the index carries the momentum: ``(src_A + d agh)_W``, no full object is introduced),
then the legs in the canonical order (the sign of the permutation of the odd legs). The bare insertion action then
depends on the antighost only through ``src_A~``, and the antighost equation ``dS/d agh + d_mu dS/d src_A^mu = 0``
holds for it off the diagonal. A stored entry that already holds an antighost or auxiliary class is written only if
that class is exactly the image of its other classes (else :class:`WriterError`; never shifted twice). Per entry
and key the ``src_A`` classes and the antighost classes of their image are recorded in
``extensions.hepkit_renorm.insertion_model.antighost_images`` (an empty list: the image is a computed zero); the
block is absent when no remainder has a ``src_A`` class, so such models are written as before.

Internal-parameter form (``WriterOptions.coefficient_parameters``)
------------------------------------------------------------------
Every counterterm and insertion entry of loop order ``l >= 1`` is written on one all-order operator basis
(:func:`hepkit_renorm.bases.all_order_basis`, one per ghost number; names ``<class>_<form><n>``): its coefficients are
internal parameters ``<object><l>__<alpha>__<key>[__<kappa>][__f<i>_<j>]`` and the couplings are
``i (1/(16 pi^2))^l sum_alpha u_alpha eps^e eta^r P`` with ``u_alpha`` the unit rule of ``Q_alpha`` (the same Lorentz
and colour structures at every loop order):

* ``object``: ``C`` (``deltaS<l>``, ``DeltaS<l>``), ``E`` (``E<l>``), ``hD`` (``hatDelta<l>``), ``Sq`` (``Sq<l>``;
  closed forms in the external parameters, not bilinears in the ``C`` parameters of lower orders: overriding parts of
  ``C<L>`` does not change ``Sq<l>``); ``bd_<entry>`` (``b_d`` of an entry of the store) has no parameters of its own:
  its rules are ``b_d`` of the parametrised entry (the unit rules of ``b_d Q_alpha``) at every key of that entry after
  ``d`` is re-expanded, and the zero test checks that the stored ``bd_<entry>`` and ``b_d`` of the stored source are
  the same series in ``eps`` (both re-expanded) key by key; ``key``: ``em<k>`` (``eps^-k``), ``e0``, ``ep<k>``,
  ``t<r>`` in front for ``eta^r``; ``alpha``: the stable name, a sterile marker ``~s`` written ``_sterile``.
* The coordinates are exact: per monomial in the parameters, the coupling-free coefficient is decomposed by
  :meth:`hepkit_renorm.bases.AllOrderBasis.change_of_basis` (Gaussian rationals reconstructed over several primes),
  then the zero test of the difference (every class, ``D = 4, 6, 8, 10``) checks the result; a stored decomposition
  (``StoreEntry.coefficients``, orders ``>= 2``) must equal it. ``d`` in a coefficient is re-expanded into the keys
  first; the loop factor is taken out (expressions are free of ``pi``, ``eps``, ``eta`` and ``d``). ``deltaS<l>`` and
  ``DeltaS<l>`` share the object ``C``: after the re-expansion the singular entry must have keys ``e < 0`` only and
  the finite entry ``e >= 0`` only (a finite part of ``deltaS<l>`` would take the name ``C<l>__<alpha>__e0`` of
  ``DeltaS<l>``), else :class:`WriterError`. A ghost-number-0 entry must be hermitian key by key (its coordinates on
  the hermitian basis are real, its ``"self"`` matrices hermitian), else :class:`WriterError` naming the classes and
  their operators.
* ``kappa``: a coefficient spanning several coupling-order classes has one parameter per class (FeynKit forbids mixed
  orders in a non-tree rule), the classes as sorted ``<order><power>``; their sum ``<...>__total`` is derived and no
  coupling refers to it (switch one ``Q_alpha`` at one order off by overriding its parts).
* Flavour (several generations): operators have open flavour indices on their two flavour legs (a leg and its
  conjugate field share the index); the coefficient is a matrix of component parameters ``__f<i>_<j>``: hermiticity
  ``"self"``: ``i <= j``, the transposed component is ``complexconjugate`` of it; ``"pair"``: real components for every
  ``i, j``; ghost number 1 (``"complex"``): complex components. Their expressions use the flavour invariants
  ``F__<word>__<i>_<j>`` (one matrix product per definition: ``F__<w>__i_j = sum_k F__<w without its last letter>__i_k
  [last letter]_kj``) and ``F__Tr_<word>``.
* Parameter types: ``real`` at ghost number 0 without flavour and for ``"pair"`` components, ``complex`` otherwise;
  ``value: null``; named constants (:attr:`WriterOptions.constants`) are parameters with a value and no expression.
* Marker orders (kind ``coupling``): ``BDPOLE`` on ``b_d`` of a pole entry, ``REMB`` on the B* remainders, ``SQ`` on
  ``Sq<l>``, so that no two rules share particles and coupling orders.
* The rules of an operator whose unit rule vanishes by the Lie algebra on a class are not written; a class on which
  the store entry vanishes is not written either, nor a group of rules (operator, particles, orders) whose couplings
  vanish once the parameters take their closed forms (exactly; with coefficient matrices, at two random exact points
  where the flavour entries, their conjugates and the flavour invariants take consistent values). A B* remainder
  whose operator has an explicit ``d`` (a unit rule with ``eps^j``, ``j != 0``) is refused.
* ``extensions.hepkit_renorm.basis``: the complete basis of every ghost number written (definition, digest, form,
  classes, sterile legs, flavour legs, hermiticity, the parameters of each operator, and at ghost number 0 the
  coordinates ``tree_coefficient`` of ``S_0``, its physical chirality projected; the gauge fixing, antighost classes and
  sterile kinetic terms are outside the basis; not written for a model with several generations, which the
  ``lagrangian`` block says), ``extensions.hepkit_renorm.lagrangian``: the formula, units and the conventions.
  ``definition`` and ``origin`` are printed with labels that do not depend on the process history
  (:func:`_stable_density`: every relabelling of the dummies and every order of equal occurrences is tried, the least
  canonical string kept), so the file's bytes depend on the store and the options only.
  ``WriterOptions.basis_rules = "complete"`` gives every operator of the basis its rules with a parameter (of value
  zero where the coefficient vanishes) instead of the populated ones only (decision D23).

Flavour, complex and matrix-valued parameters (stage D; nothing of this exists with one generation and real
parameters, whose files are unchanged)
------------------------------------------------------------------------------------------------------------
Flavour is symbolic everywhere in the package and enumerated only here.

* **Particles.** The flavour slot (the last slot of a flavoured field) is written in components like the
  non-native group slots: one particle per generation, named after the group components with ``_g`` (1-based):
  ``Q1_2`` is the first SU(2) component of the second generation of ``Q``, ``Q1_2~`` its antiparticle, ``U_3``,
  ``src_Qbar2_1``. The reverse map records the flavour component like any other (``{slot: component}``). The names
  and PDG codes of the broken-phase model ``assets/models/json/sm/sm.json`` do not apply: in the unbroken BMHV model
  every Dirac fermion of the broken phase is two fields (the doublet component and the singlet, each with its sterile
  partner) and the gauge and Higgs fields are not mass eigenstates; what applies is kept (``~`` and the negative PDG
  code for the antiparticle, massless particles, the UFO spin and colour codes).
* **Parameters.** A complex scalar ``p`` is written as the external real parameters ``Re_p``, ``Im_p`` (blocks
  ``HEPKITRENORM``, ``IMHEPKITRENORM``) and the internal complex ``p = Re_p + i Im_p``; ``conj(p)`` is
  ``complexconjugate(p)``. A flavour matrix ``y`` (row multiplet first, :class:`~hepkit_renorm.spec.FlavourMatrix`)
  is written per entry: externals ``Re_y_i_j``, ``Im_y_i_j`` (blocks ``Y``, ``IMY`` in upper case, code ``[i, j]``),
  internal complex ``y_i_j``; in couplings ``y(i, j)`` is ``y_i_j`` and ``conj(y(i, j))`` is
  ``complexconjugate(y_i_j)`` (a real matrix has external real entries only). Every power of an entry counts in
  the coupling order of the matrix (``YUK``).
* **Vertices.** One rule per tuple of flavour components (with the group components), exactly as for the group
  slots: the flavour factor of every term (:func:`hepkit_renorm.flavour.split_flavour`: matrices, conjugates,
  flavour deltas; chains, traces and identity loops of a counterterm structure alike) is evaluated at the
  components of the legs by summing over its internal flavour labels, which gives a polynomial in the entries; a
  component whose flavour factors vanish is not written. Counterterm entries with matrix-valued coefficients use the
  same path (Laurent coefficients, evanescent tag, orders). Metadata: the top-level ``flavour`` block
  (generations, flavoured multiplets, the matrices with their row and column multiplets, the index convention,
  :data:`hepkit_renorm.flavour.FIELD_RENORMALISATION`, the mass basis if any).
* **Mass basis** (``WriterOptions.mass_basis``, :func:`mass_basis`): an optional restriction of the written model.
  The entries are replaced by their mass-basis parametrisation before the couplings are assembled, couplings that
  vanish are dropped and so are vertices without couplings. For the Standard Model ``y_u = diag(y_u_1, y_u_2,
  y_u_3)``, ``y_e = diag(...)`` and ``y_d = V diag(y_d_1, y_d_2, y_d_3)`` with ``V`` the CKM matrix on the doublet
  (row) index, in the standard parametrisation with the externals ``CKM_s12``, ``CKM_s23``, ``CKM_s13``,
  ``CKM_delta`` and the internals ``CKM_c12 = (1 - CKM_s12^2)^(1/2)``, ..., ``CKM_phase = exp(i CKM_delta)``,
  ``CKM_i_j`` (derivation: :func:`mass_basis`). Unitarity relations between the entries are not used to simplify
  couplings (a coupling that vanishes only by unitarity would be kept; none occurs at tree level).

Schema v1 annotations
---------------------
In ``"v1"`` files the content of the model file format version 2 is written as additional keys, which version-1
readers ignore and version-2 readers strip from a file without ``schema_version``: particle ``statistics``,
``field_kind``, ``source_of``, ``representations``, ``multiplet``; vertex ``loop_order``, ``role`` (``tree``,
``source``, ``breaking``, ``ct_singular``, ``ct_finite``), ``operator`` (the store entry), ``grassmann_order``,
``evanescent``; coupling ``laurent`` (``{"variable": "eps", "terms": {power: coefficient}}``); order ``kind``;
top-level ``regularization``, ``gauge_groups``, ``operators``. Values that v2 changes are kept under
``v2_overrides`` (the true ``ghost_number``; the Lorentz ``structure`` with ``Bar(i)`` / ``Hat(i)`` wrappers
instead of markers). The reverse map is the top-level key ``hepkit_renorm``.

Format version 2 (``schema="v2"``)
----------------------------------
The native fields of the FeynKit model file format version 2 (``docs/products/feynkit/content/model-format.typ``),
validated by a version-2 reader; the content is that of the v1 file with these differences:

* ``schema_version: 2`` is the first key. Ghosts, antighosts and BRST sources carry their true ``ghost_number``
  and ``statistics`` (Grassmann-odd ghosts, commuting spinor sources ``R_f``, anticommuting scalar sources); the
  generator computes the global Wick sign from them. Sources are declared ``field_kind: "brst_source"`` with
  ``propagating: false``; the generator keeps declared sources on external legs.
* Every vertex rule declares ``loop_order``, ``role``, ``operator`` and ``grassmann_order`` = the odd legs in
  ``particles`` order, which is the package leg order of ``i V`` (the monomial order of the format's Wick rule).
* Lorentz structures carry ``Bar(i)`` / ``Hat(i)`` wrappers instead of the markers; the four indices of
  ``Epsilon`` are barred.
* Couplings carry a ``laurent`` block whenever they belong to a counterterm or breaking entry of loop order
  ``>= 1``, to an entry with several ``eps`` powers, or contain ``eps``.
* ``regularization``: ``scheme``, ``epsilon``, ``evanescent_tag``, the symbols ``dimension`` (``d``),
  ``hat_dimension`` (``d - 4``) and ``renormalization_scale`` (options ``dimension``, ``hat_dimension``,
  ``scale``), ``renormalization_scheme``; ``gauge_groups``; particle ``representations`` and ``multiplet`` (named
  by the particle's field); ``y_charge`` / ``y_charge_right`` = ``2 q`` of the hypercharge factor (the unique
  U(1) factor, ``Q = T3 + Y/2`` in FeynKit, ``Q = T3 + Y`` in the package; the sterile partner of a chiral
  fermion has hypercharge 0); the electric ``charge`` stays 0 (unbroken phase).
* A particle whose propagator has a mass term ``k^2 - X`` (the Higgs doublet, ``X = m2``) declares
  ``mass_squared: X`` next to ``mass: ZERO``: FeynKit builds lines from the particle's (squared) mass only, and its
  loader checks the denominator against the declaration.
* Flavour: the format's ``flavour`` block ``{"families": N, "matrices": [{"name", "rows", "cols", "entries"}]}``
  with the entries as parameter names (general matrices: the entries ``y_i_j``; mass basis: the eigenvalues on the
  diagonal of a diagonal matrix, structural zeros elsewhere, and internal parameters ``y_i_j = V_ij y_j`` for a
  mixed matrix); flavoured particles name their family in ``multiplet.components.flavour``. The writer's flavour
  metadata (generations, multiplets, index convention, field renormalisation, mass basis) moves to
  ``extensions.hepkit_renorm.flavour``.
* ``operators``: one per store entry, with ``name``, ``loop_order``, ``role``, ``description``, the rules naming
  it and, when :attr:`WriterOptions.operators` gives one, a ``definition``.
* Everything else the writer records (the reverse map, the conventions, the ``eps`` powers of each entry, the
  operator coefficients of :attr:`WriterOptions.operators`, ``sterile_partners``) is in
  ``extensions.hepkit_renorm``, which a version-2 reader preserves; :meth:`ReverseMap.from_document` reads it back.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import re
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from fractions import Fraction
from pathlib import Path

import numpy as np
from symbolica import AtomType, Expression, Replacement, S

from . import tensors as tn
from .exact import default_field
from .fields import FieldInfo, FieldTable
from .fingerprint import Fingerprinter, Samples
from .flavour import FIELD_RENORMALISATION, split_flavour
from .functional import Density, LocalFunctional, Monomial, Occurrence, field_symbol
from .groups import complex_rational
from .linalg import reconstruct_rationals, split_gaussian
from .rules import VertexRule, is_vertex_class, propagators, vertex_rule
from .spec import Model
from .store import EVANESCENT_TAG, OrderStore, Role, StoreEntry, tree_store

__all__ = [
    "MassBasis",
    "OrderNames",
    "ParticleRecord",
    "PropagatorRecord",
    "ReverseMap",
    "VertexRecord",
    "WriterError",
    "WriterOptions",
    "WrittenModel",
    "component_samples",
    "insertion_model",
    "mass_basis",
    "tree_model",
    "write_model",
]

_I = "1\U0001d456"
_CONJ = "symbolica::conj"
_E = S("hepkit_renorm_output::eps")  # the regulator while couplings are assembled
_PSLASH = S("hepkit_renorm_output::PSlash")
_w = {n: S(n + "_") for n in ("a", "s", "t")}
_RESERVED = {
    "P",
    "PSlash",
    "Metric",
    "Gamma",
    "Gamma5",
    "ProjM",
    "ProjP",
    "Identity",
    "Epsilon",
    "T",
    "f",
    "d",
    "idx",
    "dummy",
    "pi",
    "ZERO",
    "Bar",
    "Hat",
}
_COLOUR_CODE = {"F": 3, "Fbar": -3, "A": 8}
_FIELD_KIND = {
    "gauge": "field",
    "fermion": "field",
    "fermion_bar": "field",
    "scalar": "field",
    "scalar_conj": "field",
    "ghost": "ghost",
    "antighost": "antighost",
    "auxiliary": "auxiliary",
    "source": "brst_source",
}
_PARTICLE_KINDS = ("gauge", "fermion", "ghost", "scalar")
_CONJUGATE_KINDS = (("fermion", "fermion_bar"), ("ghost", "antighost"), ("scalar", "scalar_conj"))


# ---------------------------------------------------------------------------------------------- options
@dataclass(frozen=True)
class OrderNames:
    """Names of the coupling orders (module docstring). ``gauge`` is a template with ``{factor}``. The marker orders
    ``bd_pole``, ``remainder`` and ``quadratic`` (kind ``coupling``) are written only with
    :attr:`WriterOptions.coefficient_parameters` (section "Internal-parameter form")."""

    gauge: str = "G{factor}"
    yukawa: str = "YUK"
    potential: str = "POT"
    breaking: str = "DELTA"
    source: str = "SRC"
    loop: str = "CT"
    singular: str = "CTPOLE"
    finite: str = "CTFIN"
    bd_pole: str = "BDPOLE"
    remainder: str = "REMB"
    quadratic: str = "SQ"


class WriterError(ValueError):
    """A store entry the writer refuses to write (the message names the entry and, where it applies, the basis
    operator)."""


@dataclass(frozen=True)
class WriterOptions:
    """Options of :func:`write_model`.

    ``schema``: ``"v1"`` (today's format, v2 content as extra keys) or ``"v2"`` (native v2 fields).
    ``native_colour``: the gauge factor written as HepKIT colour (``"auto"``: the unique SU(3) factor, if any;
    ``None``: all factors in components). ``substitutions``: values of parameters by their specification name
    (``{"xi": 1}`` for Feynman gauge). ``max_loop_order``: write only store entries up to this order.
    ``symbols``: further symbols allowed in couplings, ``{Symbolica name: UFO name}``. ``dimensions``,
    ``samples``, ``seed``: the exact zero test of every component vertex (fingerprints in each ``D`` of
    ``dimensions``, ``d = D``; a component is written if it is non-zero in one of them). ``mass_basis``: write the
    flavour matrices in this mass-basis parametrisation (:func:`mass_basis`; an output restriction) instead of
    general complex matrices.
    Format version 2 only: ``dimension``, ``hat_dimension``, ``scale``: the symbols of ``d``, ``d - 4`` and the
    renormalisation scale in the ``regularization`` block (``scale=None`` omits it); ``operators``: per store
    entry name, a mapping with an optional ``definition`` (text of the operator record) and further JSON data
    (coefficients, renormalisation constants) written to ``extensions.hepkit_renorm.operators``; it may name entries of
    the store that this file does not write (the remainders of an insertion model, auxiliary entries).

    ``insertion_model``: ``False`` writes the renormalised (physical) model, without the bookkeeping-B* remainders
    (store entries of bookkeeping ``"B"``: ``E<L>``, ``hatDelta<L>``); ``True`` writes the insertion model, the same
    model plus these remainders (:func:`insertion_model`; section "Two files").
    ``coefficient_parameters``: write every counterterm and insertion coefficient as internal parameters on the
    all-order operator basis (section "Internal-parameter form"); ``False`` writes today's couplings. ``basis_rules``:
    ``"populated"`` (vertex rules and parameters for the basis operators with a non-zero coefficient, the complete
    basis listed in the extension) or ``"complete"`` (every operator of the basis of an object's ghost number gets its
    rules, with a parameter of value zero where the coefficient vanishes). ``bases``: the all-order bases by ghost
    number (:func:`hepkit_renorm.bases.all_order_basis` of the model; computed when absent). ``constants``: named
    constants that coefficients may contain, Symbolica name -> ``(UFO name, value)``, written as internal parameters
    with a value and no expression.
    """

    schema: str = "v1"
    name: str | None = None
    native_colour: str | None = "auto"
    substitutions: Mapping[str, int | Fraction] = field(default_factory=dict)
    max_loop_order: int | None = None
    orders: OrderNames = field(default_factory=OrderNames)
    regulator: str = "eps"
    tag: str = "eta"
    symbols: Mapping[str, str] = field(default_factory=dict)
    mass_basis: MassBasis | None = None
    dimensions: tuple[int, ...] = (6, 8, 4)
    samples: int = 3
    seed: int = 0
    dimension: str = "d"
    hat_dimension: str = "dh"
    scale: str | None = "mu"
    operators: Mapping[str, Mapping] = field(default_factory=dict)
    insertion_model: bool = False
    coefficient_parameters: bool = False
    basis_rules: str = "populated"
    bases: Mapping[int, object] | None = None
    constants: Mapping[str, tuple[str, float]] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if self.schema not in ("v1", "v2"):
            raise ValueError("schema is 'v1' or 'v2'")
        if self.basis_rules not in ("populated", "complete"):
            raise ValueError("basis_rules is 'populated' or 'complete'")


# ---------------------------------------------------------------------------------------------- reverse map
@dataclass(frozen=True)
class ParticleRecord:
    """A HepKIT particle: package ``field`` with ``components`` = ``{slot position: 0-based component}`` of its
    component slots; ``antiname`` is the HepKIT conjugate."""

    name: str
    field: str
    components: tuple[tuple[int, int], ...]
    antiname: str
    pdg_code: int

    def to_dict(self) -> dict:
        return {
            "field": self.field,
            "components": [list(c) for c in self.components],
            "antiname": self.antiname,
            "pdg_code": self.pdg_code,
        }


@dataclass(frozen=True)
class VertexRecord:
    """A vertex rule: legs = ``fields`` (the package leg class, in this order) with ``components`` per leg; the
    rule is ``i V`` of the store entry ``entry`` (``sum_k eps^k`` over ``powers``) for that leg order. ``keys``: the
    store keys ``(r, e)`` of an entry with a power of the tag ``eta`` (``sum eta^r eps^e``; ``powers`` then lists the
    distinct ``e``), ``None`` for an entry without (written only when present)."""

    name: str
    entry: str
    loop_order: int
    role: str
    fields: tuple[str, ...]
    components: tuple[tuple[tuple[int, int], ...], ...]
    particles: tuple[str, ...]
    orders: tuple[tuple[str, int], ...]
    powers: tuple[int, ...]
    evanescent: bool
    keys: tuple[tuple[int, int], ...] | None = None

    def to_dict(self) -> dict:
        out = {
            "entry": self.entry,
            "loop_order": self.loop_order,
            "role": self.role,
            "fields": list(self.fields),
            "components": [[list(c) for c in leg] for leg in self.components],
            "particles": list(self.particles),
            "orders": [list(o) for o in self.orders],
            "powers": list(self.powers),
            "evanescent": self.evanescent,
        }
        if self.keys is not None:
            out["keys"] = [list(k) for k in self.keys]
        return out


@dataclass(frozen=True)
class PropagatorRecord:
    """A HepKIT propagator of ``particle``: the package ``D_{fields[0] fields[1]}`` with the ``fields[0]`` end at
    ``idx(1,2)``; ``reversed``: written as the antiparticle (``k -> -k``, ends exchanged)."""

    name: str
    particle: str
    fields: tuple[str, str]
    reversed: bool

    def to_dict(self) -> dict:
        return {"particle": self.particle, "fields": list(self.fields), "reversed": self.reversed}


@dataclass
class ReverseMap:
    """HepKIT names -> package objects. ``parameters``: UFO name -> ``(kind, reference)`` with kind
    ``coupling`` (reference: gauge factor), ``parameter`` (specification name), ``gauge_parameter``,
    ``regulator`` or ``symbol`` (Symbolica name); for complex scalars ``parameter_real`` / ``parameter_imaginary``
    (the external parts of the internal complex ``parameter``); for flavour matrices ``matrix_entry`` (reference
    ``y_u(1,2)``, 1-based) and its external parts ``matrix_entry_real`` / ``matrix_entry_imaginary``; with a mass
    basis ``mass_basis_eigenvalue`` (``y_u(k,k)``), ``mixing_parameter`` (``CKM:s12``, ...) and
    ``mixing_matrix_entry`` (``CKM(1,2)``). ``orders``: name -> description."""

    particles: dict[str, ParticleRecord] = field(default_factory=dict)
    vertices: dict[str, VertexRecord] = field(default_factory=dict)
    propagators: dict[str, PropagatorRecord] = field(default_factory=dict)
    parameters: dict[str, tuple[str, str]] = field(default_factory=dict)
    orders: dict[str, dict] = field(default_factory=dict)

    def particle(self, name: str) -> tuple[str, dict[int, int]]:
        """``(field, {slot: component})`` of a HepKIT particle."""
        rec = self.particles[name]
        return rec.field, dict(rec.components)

    def vertex(self, name: str) -> VertexRecord:
        return self.vertices[name]

    def matrix_entry(self, ufo_name: str) -> tuple[str, int, int]:
        """``(matrix, i, j)`` (0-based) of a written matrix entry or of one of its parts (``y_u_1_2``,
        ``Re_y_u_1_2``, a mass-basis eigenvalue ``y_u_1``, a mixing-matrix entry ``CKM_1_2``)."""
        kind, ref = self.parameters[ufo_name]
        if kind not in (
            "matrix_entry",
            "matrix_entry_real",
            "matrix_entry_imaginary",
            "mass_basis_eigenvalue",
            "mixing_matrix_entry",
        ):
            raise KeyError(f"{ufo_name} ({kind}) is not a matrix entry")
        name, index = ref[:-1].split("(")
        i, j = (int(x) - 1 for x in index.split(","))
        return name, i, j

    def symbol(self, model: Model, ufo_name: str) -> Expression:
        """The package symbol of a UFO parameter name."""
        kind, ref = self.parameters[ufo_name]
        if kind == "coupling":
            return model.coupling(ref)
        if kind == "parameter":
            return model.param(ref)
        if kind == "gauge_parameter":
            return model.gauge_fixing.xi
        if kind == "symbol":
            return S(ref)
        raise KeyError(f"{ufo_name} ({kind}) has no package symbol")

    def to_dict(self) -> dict:
        return {
            "particles": {k: v.to_dict() for k, v in self.particles.items()},
            "vertices": {k: v.to_dict() for k, v in self.vertices.items()},
            "propagators": {k: v.to_dict() for k, v in self.propagators.items()},
            "parameters": {k: list(v) for k, v in self.parameters.items()},
            "orders": dict(self.orders),
        }

    @classmethod
    def from_dict(cls, doc: Mapping) -> ReverseMap:
        def comps(c):
            return tuple(tuple(int(x) for x in pair) for pair in c)

        out = cls()
        for k, v in doc["particles"].items():
            out.particles[k] = ParticleRecord(k, v["field"], comps(v["components"]), v["antiname"], v["pdg_code"])
        for k, v in doc["vertices"].items():
            keys = tuple((int(r), int(e)) for r, e in v["keys"]) if "keys" in v else None
            out.vertices[k] = VertexRecord(
                k,
                v["entry"],
                v["loop_order"],
                v["role"],
                tuple(v["fields"]),
                tuple(comps(c) for c in v["components"]),
                tuple(v["particles"]),
                tuple((o, int(n)) for o, n in v["orders"]),
                tuple(v["powers"]),
                v["evanescent"],
                keys,
            )
        for k, v in doc["propagators"].items():
            out.propagators[k] = PropagatorRecord(k, v["particle"], tuple(v["fields"]), v["reversed"])
        out.parameters = {k: tuple(v) for k, v in doc["parameters"].items()}
        out.orders = dict(doc["orders"])
        return out

    @classmethod
    def from_document(cls, data: Mapping) -> ReverseMap:
        """The reverse map embedded in a written model document (a parsed JSON file): under
        ``extensions.hepkit_renorm`` in format version 2 (also after a round trip through a version-2 reader), under
        the top-level key ``hepkit_renorm`` in v1 files."""
        block = data.get("extensions", {}).get("hepkit_renorm") or data.get("hepkit_renorm")
        if block is None:
            raise KeyError("the document has no hepkit_renorm block (not written by hepkit_renorm.output)")
        return cls.from_dict(block["reverse_map"])


@dataclass
class WrittenModel:
    """The written model: ``data`` (the JSON document), its ``reverse_map``, and the sources (``model``,
    ``store``, ``options``). ``written``: the entries written in another form than the store holds them (the
    remainders of an insertion model as functionals of ``src_A~``, module docstring "Antighost vertices"), by name."""

    data: dict
    reverse_map: ReverseMap
    model: Model
    store: OrderStore
    options: WriterOptions
    written: Mapping[str, StoreEntry] = field(default_factory=dict)

    @classmethod
    def from_json(cls, text: str, model: Model) -> WrittenModel:
        """A written model read back from its JSON text (v1 or format version 2, also after a round trip through a
        version-2 reader): ``data`` and the embedded :class:`ReverseMap`; ``store`` is empty and ``options`` hold
        only the schema, so :meth:`package_rule` needs the original store."""
        data = json.loads(text)
        schema = "v2" if data.get("schema_version") == 2 else "v1"
        return cls(data, ReverseMap.from_document(data), model, OrderStore(model.fields), WriterOptions(schema=schema))

    def json_string(self, indent: int | None = 1) -> str:
        return json.dumps(self.data, indent=indent, ensure_ascii=False)

    def write(self, path: str | Path) -> Path:
        path = Path(path)
        path.write_text(self.json_string())
        return path

    def load(self):
        """The model loaded by the installed HepKIT (``symbolica.community.hepkit.Model``)."""
        from symbolica.community import hepkit

        return hepkit.Model.from_json(self.json_string(None))

    def package_rule(self, vertex: str, power: int | tuple[int, int] = 0) -> VertexRule:
        """The package's vertex rule (``V``, all momenta kept, legs in the order of the HepKIT rule) behind a written
        vertex, for the coefficient of ``eps^power`` (a key ``(r, e)``: of ``eta^r eps^e``) of its store entry; the
        components of the legs are in :attr:`VertexRecord.components` (evaluate with :func:`component_samples`)."""
        rec = self.reverse_map.vertices[vertex]
        entry = self.written.get(rec.entry) or self.store.entry(rec.entry)
        rule = vertex_rule(
            entry.coefficient(power), rec.fields, self.model.simplifier(expand_projectors=False), eliminate=None
        )
        subs = _substitution_rules(self.model, self.options)
        return replace(rule, value=_substitute(rule.value, subs))


# ---------------------------------------------------------------------------------------------- samples
def component_samples(
    fingerprinter: Fingerprinter,
    fields: Sequence[str],
    components: Sequence[Iterable[tuple[int, int]]],
    n: int,
    salt: int = 0,
) -> Samples:
    """Fingerprint samples of a leg class with the component slots fixed: leg ``j`` has its polarisation
    restricted to the component ``c`` on every slot ``s`` of ``components[j]`` (pairs ``(s, c)``); evaluating a
    vertex function on them evaluates its component ``c`` (times the random polarisation entry). The per-sample
    flavour matrices are kept; the flavour factors of the polarisations are dropped (no longer products)."""
    smp = fingerprinter.samples(list(fields), n, salt)
    pols = []
    for pol, comps in zip(smp.polarisations, components):
        mask = np.ones(pol.shape[1:], dtype=np.int64)
        for slot, c in comps:
            sel = np.zeros(pol.shape[1 + slot], dtype=np.int64)
            sel[c] = 1
            shape = [1] * (pol.ndim - 1)
            shape[slot] = -1
            mask = mask * sel.reshape(shape)
        pols.append(pol * mask[None, ...])
    return replace(smp, polarisations=tuple(pols), flavours=())


# ---------------------------------------------------------------------------------------------- symbols
@dataclass(frozen=True)
class _Symbol:
    ufo: str
    kind: str
    ref: str
    order: str | None
    orders: tuple[tuple[str, int], ...] = ()  # several coupling orders (a coefficient part of the parameter form)


def _parameter_order(model: Model, options: WriterOptions, name: str) -> str | None:
    """The coupling order of a specification parameter (module docstring)."""
    on = options.orders
    if name in {y.coupling for y in model.yukawas}:
        return on.yukawa
    if name in {t.coupling for t in model.potential if len(t.bilinears) >= 2}:
        return on.potential
    return None


def _symbol_table(model: Model, options: WriterOptions) -> dict[str, _Symbol]:
    """Symbolica name -> UFO name, kind and order of every symbol allowed in a coupling."""
    on = options.orders
    table: dict[str, _Symbol] = {}
    for name, fa in model.factors.items():
        table[model.coupling(name).get_name()] = _Symbol(fa.coupling, "coupling", name, on.gauge.format(factor=name))
    for name in model.parameters:
        order = _parameter_order(model, options, name)
        if model.is_matrix(name):
            continue  # written by its entries (_FlavourParameters)
        table[model.param(name).get_name()] = _Symbol(name, "parameter", name, order)
        if not model.parameters[name].real:
            table[_conjugate_symbol(name).get_name()] = _Symbol(f"complexconjugate({name})", "conjugate", name, order)
    table.update(_FlavourParameters(model, options).symbols)
    xi = model.gauge_fixing.xi
    if xi.get_type() == AtomType.Var:
        table[xi.get_name()] = _Symbol(xi.get_name().split("::")[-1], "gauge_parameter", "xi", None)
    table[_E.get_name()] = _Symbol(options.regulator, "regulator", "eps", None)
    table[EVANESCENT_TAG.get_name()] = _Symbol(options.tag, "regulator", "eta", None)
    table[Expression.PI.get_name()] = _Symbol("pi", "constant", "pi", None)
    for sym, ufo in options.symbols.items():
        table[sym] = _Symbol(ufo, "symbol", sym, None)
    for sym, (ufo, _) in options.constants.items():
        table[sym] = _Symbol(ufo, "named_constant", sym, None)
    for name in options.substitutions:
        if not any(s.ufo == name and s.kind in ("coupling", "parameter", "gauge_parameter") for s in table.values()):
            raise KeyError(f"cannot substitute the unknown parameter {name!r}")
    names = [s.ufo for s in table.values()]
    clash = {n for n in names if names.count(n) > 1} | (set(names) - {"pi"}) & _RESERVED
    if clash:
        raise ValueError(f"UFO names {sorted(clash)} are not unique or collide with UFO heads")
    return table


def _conjugate_symbol(name: str) -> Expression:
    """The writer's stand-in for ``conj(p)`` of a complex scalar parameter ``p`` (UFO ``complexconjugate(p)``)."""
    return S(f"hepkit_renorm_output::conj__{name}")


def _substitution_rules(model: Model, options: WriterOptions) -> list[tuple[Expression, Expression]]:
    out = []
    for sym in _symbol_table(model, options).values():
        if sym.ufo in options.substitutions and sym.kind in ("coupling", "parameter", "gauge_parameter"):
            q = Fraction(options.substitutions[sym.ufo])
            target = (
                model.gauge_fixing.xi
                if sym.kind == "gauge_parameter"
                else model.coupling(sym.ref)
                if sym.kind == "coupling"
                else model.param(sym.ref)
            )
            out.append((target, Expression.num(q.numerator) / q.denominator))
    return out


# ---------------------------------------------------------------------------------------------- flavour parameters
def _entry(name: str, *index: int) -> str:
    """UFO name of a component (0-based indices, written 1-based): ``y_u_1_2``, ``y_u_3``."""
    return name + "".join(f"_{i + 1}" for i in index)


def _record(
    name: str,
    nature: str,
    ptype: str,
    value: tuple[float, float],
    *,
    block: str | None = None,
    code: Sequence[int] | None = None,
    expression: str | None = None,
) -> dict:
    return {
        "name": name,
        "lhablock": block,
        "lhacode": None if code is None else list(code),
        "nature": nature,
        "parameter_type": ptype,
        "value": list(value),
        "expression": expression,
    }


@dataclass(frozen=True)
class MassBasis:
    """The mass-basis parametrisation of the flavour matrices, an optional restriction of the written model
    (never an assumption of the calculation): every matrix in ``diagonal`` is ``diag(y_1, ..., y_N)`` with real
    non-negative entries; every matrix ``y`` in ``mixed`` is ``V diag(y_1, ..., y_N)`` with ``V = mixed[y]`` a
    unitary matrix acting on the *row* (first) index in the standard parametrisation (N = 3: the PDG form with
    ``s12, s23, s13, delta``; N = 2: one rotation angle; module docstring). :func:`mass_basis` derives it from the
    specification."""

    diagonal: tuple[str, ...]
    mixed: Mapping[str, str] = field(default_factory=dict)

    def to_dict(self) -> dict:
        return {
            "diagonal": list(self.diagonal),
            "mixed": {y: {"unitary": v, "side": "row"} for y, v in self.mixed.items()},
        }


def mass_basis(model: Model, unitary: str = "CKM") -> MassBasis:
    """The mass basis of the flavour matrices of a model, derived from its Yukawa terms
    ``-y(i, j) fbar_i phi P f_j + h.c.`` (row multiplet ``fbar``, column multiplet ``f``).

    A unitary rotation of each flavoured multiplet changes ``y -> A_row^dagger y A_column``. The matrices with
    distinct column multiplets can each be brought to ``diag`` from the right; the matrices sharing a row multiplet
    share its rotation, which diagonalises the *first* of them (specification order). Every further matrix with that
    row is then ``V diag`` with ``V = A_row^dagger A'_row`` unitary on the row side; the rephasings that keep the
    diagonal matrices real remove ``2 N - 1`` of its phases, which leaves the standard parametrisation (N = 3: three
    angles and one phase). Standard Model specification (``y_u`` before ``y_d``, both with row ``Q``): ``y_u`` and
    ``y_e`` diagonal, ``y_d = V diag``; with ``<H> = (0, v/sqrt2)`` the mass eigenstates are ``d'_L = V^dagger d_L``
    and the charged current is ``ubar_L gamma^mu V d'_L W^+_mu``: ``V`` is the CKM matrix in the standard convention.

    Raises ``NotImplementedError`` when two matrices share a column multiplet or more than two share a row."""
    rows: dict[str, list[str]] = {}
    for name, m in model.flavour_matrices.items():
        rows.setdefault(m.row, []).append(name)
    columns = [m.column for m in model.flavour_matrices.values()]
    if len(set(columns)) != len(columns):
        raise NotImplementedError("a mass basis with two flavour matrices on one column multiplet")
    if any(len(names) > 2 for names in rows.values()):
        raise NotImplementedError("a mass basis with more than two flavour matrices on one row multiplet")
    diagonal = tuple(names[0] for names in rows.values())
    mixed = {n: unitary for names in rows.values() for n in names[1:]}
    if len(mixed) > 1:
        raise NotImplementedError("a mass basis with more than one mixing matrix")
    return MassBasis(diagonal, mixed)


def _unitary(
    name: str, n: int
) -> tuple[list[dict], list[dict], dict[tuple[int, int], tuple[Expression, Expression]], dict[str, _Symbol]]:
    """The standard parametrisation of an ``n x n`` mixing matrix: (external records, internal records, entries
    ``{(i, j): (V_ij, conj(V_ij))}`` as writer symbols, the symbol table of the entries and their conjugates)."""
    ns = "hepkit_renorm_output::"
    sym = {k: S(ns + f"{name}_{k}") for k in ("s12", "s23", "s13", "c12", "c23", "c13", "phase")}
    phase_bar = S(ns + f"conj__{name}_phase")
    angles = ("s12",) if n == 2 else ("s12", "s23", "s13")
    if n not in (2, 3):
        raise NotImplementedError(f"the standard parametrisation of a {n} x {n} mixing matrix")
    ext = [
        _record(f"{name}_{a}", "external", "real", (0.0, 0.0), block=name.upper(), code=[k + 1])
        for k, a in enumerate(angles)
    ]
    internal = [
        _record(f"{name}_c{a[1:]}", "internal", "real", (1.0, 0.0), expression=f"(1-{name}_{a}^2)^(1/2)")
        for a in angles
    ]
    table = {
        sym[k].get_name(): _Symbol(f"{name}_{k}", "mixing_parameter", f"{name}:{k}", None)
        for k in angles + tuple("c" + a[1:] for a in angles)
    }
    s12, s23, s13, c12, c23, c13, e = (sym[k] for k in ("s12", "s23", "s13", "c12", "c23", "c13", "phase"))
    if n == 2:
        v = {(0, 0): c12, (0, 1): s12, (1, 0): -s12, (1, 1): c12}
    else:
        ext.append(_record(f"{name}_delta", "external", "real", (0.0, 0.0), block=name.upper(), code=[4]))
        internal.append(
            _record(f"{name}_phase", "internal", "complex", (1.0, 0.0), expression=f"exp({_I}*{name}_delta)")
        )
        table[e.get_name()] = _Symbol(f"{name}_phase", "mixing_parameter", f"{name}:phase", None)
        table[phase_bar.get_name()] = _Symbol(f"complexconjugate({name}_phase)", "conjugate", f"{name}:phase", None)
        v = {
            (0, 0): c12 * c13,
            (0, 1): s12 * c13,
            (0, 2): s13 * phase_bar,
            (1, 0): -s12 * c23 - c12 * s23 * s13 * e,
            (1, 1): c12 * c23 - s12 * s23 * s13 * e,
            (1, 2): s23 * c13,
            (2, 0): s12 * s23 - c12 * c23 * s13 * e,
            (2, 1): -c12 * s23 - s12 * c23 * s13 * e,
            (2, 2): c23 * c13,
        }
    entries = {}
    ptype = "real" if n == 2 else "complex"
    for (i, j), expr in v.items():
        ufo = _entry(name, i, j)
        internal.append(
            _record(
                ufo,
                "internal",
                ptype,
                (1.0 if i == j else 0.0, 0.0),
                expression=_scalar_string(expr.expand(), table, canonical=True),
            )
        )
        s, sb = S(ns + ufo), S(ns + "conj__" + ufo)
        entries[(i, j)] = (s, s if n == 2 else sb)
        table[s.get_name()] = _Symbol(ufo, "mixing_matrix_entry", f"{name}({i + 1},{j + 1})", None)
        if n != 2:
            table[sb.get_name()] = _Symbol(f"complexconjugate({ufo})", "conjugate", f"{name}({i + 1},{j + 1})", None)
    return ext, internal, entries, table


class _FlavourParameters:
    """The written form of the flavour matrices (module docstring, section Flavour): the UFO parameters (real and
    imaginary parts of the entries external, complex entries internal), the writer symbols that stand for the
    entries ``y(i, j)`` and ``conj(y(i, j))`` in couplings (:meth:`letter`), or, with ``options.mass_basis``, for
    their mass-basis parametrisation; the reverse-map entries and the metadata. Empty for a model without flavour
    matrices (complex scalar parameters are written by :func:`_symbol_table` and ``_Writer.parameter_records``)."""

    _NS = "hepkit_renorm_output::"

    def __init__(self, model: Model, options: WriterOptions) -> None:
        self.model, self.options = model, options
        self.symbols: dict[str, _Symbol] = {}
        self.externals: list[dict] = []
        self.internals: list[dict] = []
        self.reverse: dict[str, tuple[str, str]] = {}
        self._letters: dict[tuple[str, bool, int, int], Expression] = {}
        basis = options.mass_basis
        if basis is not None:
            covered = set(basis.diagonal) | set(basis.mixed)
            if covered != set(model.flavour_matrices) or len(covered) != len(basis.diagonal) + len(basis.mixed):
                raise ValueError(
                    f"the mass basis must list every flavour matrix once: {sorted(model.flavour_matrices)}"
                )
        mixing: dict[str, dict[tuple[int, int], tuple[Expression, Expression]]] = {}
        for v in sorted(set(basis.mixed.values()) if basis is not None else ()):
            ext, internal, entries, table = _unitary(v, model.generations)
            self.externals += ext
            self.internals += internal
            self.symbols.update(table)
            mixing[v] = entries
            for rec in ext + internal:
                sym = table.get(S(self._NS + rec["name"]).get_name())
                self.reverse[rec["name"]] = (
                    (sym.kind, sym.ref) if sym is not None else ("mixing_parameter", f"{v}:{rec['name'][len(v) + 1 :]}")
                )
        for name in model.flavour_matrices:
            if basis is None:
                self._general(name)
            else:
                self._restricted(name, mixing.get(basis.mixed.get(name)))

    def _symbol(self, ufo: str, kind: str, ref: str, order: str | None, conjugate: bool = False) -> Expression:
        s = S(self._NS + ("conj__" if conjugate else "") + ufo)
        self.symbols[s.get_name()] = _Symbol(f"complexconjugate({ufo})" if conjugate else ufo, kind, ref, order)
        return s

    def _general(self, name: str) -> None:
        n, real = self.model.generations, self.model.parameters[name].real
        order = _parameter_order(self.model, self.options, name)
        block = name.upper()
        for i, j in itertools.product(range(n), repeat=2):
            ufo, ref = _entry(name, i, j), f"{name}({i + 1},{j + 1})"
            self._letters[(name, False, i, j)] = self._symbol(ufo, "matrix_entry", ref, order)
            self.reverse[ufo] = ("matrix_entry", ref)
            if real:
                self.externals.append(_record(ufo, "external", "real", (1.0, 0.0), block=block, code=(i + 1, j + 1)))
                continue
            self._letters[(name, True, i, j)] = self._symbol(ufo, "conjugate", ref, order, conjugate=True)
            for part, blk in (("Re", block), ("Im", "IM" + block)):
                self.externals.append(
                    _record(
                        f"{part}_{ufo}",
                        "external",
                        "real",
                        (1.0 if part == "Re" else 0.0, 0.0),
                        block=blk,
                        code=(i + 1, j + 1),
                    )
                )
                self.reverse[f"{part}_{ufo}"] = (f"matrix_entry_{'real' if part == 'Re' else 'imaginary'}", ref)
            self.internals.append(_record(ufo, "internal", "complex", (1.0, 0.0), expression=f"Re_{ufo}+{_I}*Im_{ufo}"))

    def _restricted(self, name: str, unitary: dict[tuple[int, int], tuple[Expression, Expression]] | None) -> None:
        n = self.model.generations
        order = _parameter_order(self.model, self.options, name)
        for k in range(n):
            ufo, ref = _entry(name, k), f"{name}({k + 1},{k + 1})"
            y = self._symbol(ufo, "mass_basis_eigenvalue", ref, order)
            self.externals.append(_record(ufo, "external", "real", (1.0, 0.0), block=name.upper(), code=(k + 1, k + 1)))
            self.reverse[ufo] = ("mass_basis_eigenvalue", ref)
            for i in range(n):
                for conj in (False, True):
                    if unitary is None:
                        value = y if i == k else Expression.num(0)
                    else:
                        value = unitary[(i, k)][conj] * y
                    self._letters[(name, conj, i, k)] = value

    def letter(self, name: str, conjugate: bool, i: int, j: int) -> Expression:
        """The written value of ``y(i, j)`` (``conj(y(i, j))`` if ``conjugate``) in writer symbols."""
        return self._letters[(name, conjugate, i, j)]

    def metadata(self) -> dict | None:
        """The ``flavour`` block of the document (v2 metadata), ``None`` without flavour matrices."""
        model = self.model
        if not model.flavour_matrices:
            return None
        return {
            "generations": model.generations,
            "multiplets": model.flavoured_multiplets(),
            "matrices": [
                {
                    "name": n,
                    "row": m.row,
                    "column": m.column,
                    "real": model.parameters[n].real,
                    "components": f"{n}_<row>_<column>",
                    "conjugate": f"complexconjugate({n}_<row>_<column>)",
                }
                for n, m in model.flavour_matrices.items()
            ],
            "index_convention": "L contains -y(i,j) fbar_i phi P f_j + h.c.: the first index belongs to the row "
            "multiplet (fermion_bar), the second to the column multiplet (fermion); components "
            "are 1-based",
            "field_renormalisation": FIELD_RENORMALISATION,
            "mass_basis": None if self.options.mass_basis is None else self.options.mass_basis.to_dict(),
        }


def _substitute(expr: Expression, rules: Sequence[tuple[Expression, Expression]]) -> Expression:
    for a, b in rules:
        expr = expr.replace(a, b)
    return expr.expand()


def _number(num: Expression) -> str:
    re, im = complex_rational(num)
    if im == 0:
        return f"({re})"
    if re == 0:
        return f"({im})*{_I}"
    return f"(({re})+({im})*{_I})"


def _scalar_string(expr: Expression, table: Mapping[str, _Symbol], canonical: bool = False) -> str:
    """UFO string of a coupling expression (numbers, symbols of ``table``, sums, products, powers).

    Symbolica orders the terms of a sum and the factors of a product by the order in which the process created the
    symbols, so the same expression prints differently after other work. ``canonical`` sorts terms and factors by
    their own printed text (a numerical factor first), which depends on the expression only."""
    t = expr.get_type()
    if t == AtomType.Num:
        return _number(expr)
    if t == AtomType.Var:
        name = expr.get_name()
        if name not in table:
            raise ValueError(f"symbol {name} has no UFO name (pass it in WriterOptions.symbols)")
        return table[name].ufo
    if t == AtomType.Add:
        terms = [_scalar_string(a, table, canonical) for a in expr]
        return "(" + "+".join(sorted(terms) if canonical else terms) + ")"
    if t == AtomType.Mul:
        factors = [(a.get_type() != AtomType.Num, _scalar_string(a, table, canonical)) for a in expr]
        return "*".join(text for _, text in (sorted(factors) if canonical else factors))
    if t == AtomType.Pow:
        base, ex = list(expr)
        if ex.get_type() != AtomType.Num:
            raise NotImplementedError(f"symbolic exponent in {expr}")
        return f"({_scalar_string(base, table, canonical)})^({Fraction(ex.to_canonical_string())})"
    raise NotImplementedError(f"cannot write {expr} in a coupling (complex or flavour-matrix parameters)")


def _orders_of(scalar: Expression, table: Mapping[str, _Symbol]) -> dict[str, int]:
    out: dict[str, int] = {}
    for fa in list(scalar) if scalar.get_type() == AtomType.Mul else [scalar]:
        base, n = fa, 1
        if fa.get_type() == AtomType.Pow:
            base, ex = list(fa)
            n = int(ex.to_canonical_string())
        if base.get_type() == AtomType.Var:
            sym = table.get(base.get_name())
            if sym is not None and sym.order is not None:
                out[sym.order] = out.get(sym.order, 0) + n
            if sym is not None:
                for o, m in sym.orders:
                    out[o] = out.get(o, 0) + m * n
    return out


def _laurent(expr: Expression) -> dict[int, Expression]:
    """``{k: c_k}`` of a Laurent polynomial ``sum_k c_k eps^k`` in the assembly regulator."""
    out: dict[int, Expression] = {}
    expr = expr.expand()
    for term in list(expr) if expr.get_type() == AtomType.Add else [] if expr == Expression.num(0) else [expr]:
        k = 0
        for fa in list(term) if term.get_type() == AtomType.Mul else [term]:
            if fa == _E:
                k = 1
            elif fa.get_type() == AtomType.Pow and next(iter(fa)) == _E:
                k = int(list(fa)[1].to_canonical_string())
        c = (term / _E**k).expand()
        out[k] = out[k] + c if k in out else c
    return {k: c for k, c in sorted(out.items()) if c.expand() != Expression.num(0)}


# ---------------------------------------------------------------------------------------------- structures
@dataclass
class _Printer:
    """UFO strings of Lorentz / colour / propagator structures. ``index``: label key -> leg index string;
    dummies are numbered by first appearance; barred / hatted indices are collected for the markers."""

    index: Mapping[str, str]
    colour: bool = False
    propagator: bool = False
    dummies: dict[str, str] = field(default_factory=dict)
    bar: dict[str, None] = field(default_factory=dict)
    hat: dict[str, None] = field(default_factory=dict)
    sign: int = 1

    def _dummy(self, key: str | None = None) -> str:
        n = len(self.dummies) + 1
        tok = f"-{n}" if self.colour else f"dummy({n})"
        self.dummies[key if key is not None else f"#{n}"] = tok
        return tok

    def label(self, lab: Expression) -> str:
        key = lab.to_canonical_string()
        if key in self.index:
            return self.index[key]
        if key in self.dummies:
            return self.dummies[key]
        return self._dummy(key)

    def pieces(self, fa: Expression) -> list[tuple[str, list[str], list[str]]]:
        """``[(head, index args, trailing plain args)]`` of one factor."""
        name = fa.get_name()
        args = list(fa)
        H = tn.HEADS
        lab = self.label
        if self.colour:
            if name == H["T"].get_name():
                a, r, c = (lab(x) for x in args)
                return [("T", [a, c, r], [])]
            if name == H["f"].get_name():
                # the transposed generators T^T obey [T^T, T^T] = -i f T^T: the package's f is minus the reader's
                a, b, c = (lab(x) for x in args)
                return [("f", [a, c, b], [])]
            if name == H["dsym"].get_name():
                return [("d", [lab(x) for x in args], [])]
            if name == H["delta"].get_name():
                return [("Identity", [lab(x) for x in args], [])]
            raise NotImplementedError(f"colour head {name} is not written (epsilon tensors of colour)")
        if name == H["p"].get_name():
            k = int(args[0].to_canonical_string())
            mu = lab(args[1])
            return [("P", [mu], [] if self.propagator else [str(k)])]
        if name in (H["sp"].get_name(), H["spbar"].get_name(), H["sphat"].get_name()):
            ks = [int(a.to_canonical_string()) for a in args]
            if ks[0] == ks[1] and not self.propagator:
                # p_k.p_k: two dummies and a metric (P(d,k)*P(d,k) would be read back as the power P(d,k)^2)
                d1, d2 = self._dummy(), self._dummy()
                self._mark(name, [d1, d2])
                return [("Metric", [d1, d2], []), ("P", [d1], [str(ks[0])]), ("P", [d2], [str(ks[1])])]
            d = self._dummy()
            self._mark(name, [d])
            return [("P", [d], [] if self.propagator else [str(k)]) for k in ks]
        if name in (H["g"].get_name(), H["gbar"].get_name(), H["ghat"].get_name()):
            ix = [lab(x) for x in args]
            self._mark(name, ix)
            return [("Metric", ix, [])]
        if name in (H["gamma"].get_name(), H["gammabar"].get_name(), H["gammahat"].get_name()):
            ix = [lab(x) for x in args]
            self._mark(name, ix[:1])
            return [("Gamma", ix, [])]
        if name == _PSLASH.get_name():
            return [("PSlash", [lab(x) for x in args], [])]
        simple = {H["gamma5"].get_name(): "Gamma5", H["PL"].get_name(): "ProjM", H["PR"].get_name(): "ProjP"}
        if name in simple:
            return [(simple[name], [lab(x) for x in args], [])]
        if name == H["delta"].get_name():
            kind = tn.label_space(args[0])
            return [("Identity" if kind == "spinor" else "Metric", [lab(x) for x in args], [])]
        if name == H["eps"].get_name():
            ix = [lab(x) for x in args]
            for x in ix:
                self.bar[x] = None
            self.sign = -self.sign
            return [("Epsilon", ix, [])]
        raise NotImplementedError(f"Lorentz head {name} is not written")

    def _mark(self, head: str, ix: Sequence[str]) -> None:
        short = head.split("::")[-1]
        if short.endswith("bar"):
            for x in ix:
                self.bar[x] = None
        elif short.endswith("hat"):
            for x in ix:
                self.hat[x] = None

    def render(self, pieces: Sequence[tuple[str, list[str], list[str]]], v2: bool) -> str:
        def arg(x: str) -> str:
            if not v2:
                return x
            if x in self.bar:
                return f"Bar({x})"
            if x in self.hat:
                return f"Hat({x})"
            return x

        out = [f"{h}({','.join([arg(x) for x in ix] + extra)})" for h, ix, extra in pieces]
        if not v2:
            out += [f"bmhv::bar({x})" for x in self.bar] + [f"bmhv::hat({x})" for x in self.hat]
        return "*".join(out) if out else "1"


def _factor_list(term: Expression) -> list[Expression]:
    out = []
    for fa in list(term) if term.get_type() == AtomType.Mul else [term]:
        if fa.get_type() == AtomType.Pow and next(iter(fa)).get_type() == AtomType.Fn:
            base, ex = list(fa)
            n = int(ex.to_canonical_string())
            if n < 1:
                raise NotImplementedError(f"negative power of a tensor head: {fa}")
            out.extend([base] * n)
        else:
            out.append(fa)
    return out


def _strip_deltas(expr: Expression, internal: set[str]) -> Expression:
    """``expr = R * prod(delta)`` with the Kronecker deltas of the ``internal`` labels common to all terms; returns
    ``R`` (component and colour deltas of a propagator are implicit in HepKIT)."""
    out, common = Expression.num(0), None
    for term in list(expr) if expr.get_type() == AtomType.Add else [expr]:
        keep, deltas = Expression.num(1), []
        for fa in list(term) if term.get_type() == AtomType.Mul else [term]:
            if (
                fa.get_type() == AtomType.Fn
                and fa.get_name() == tn.delta.get_name()
                and all(x.to_canonical_string() in internal for x in fa)
            ):
                deltas.append(fa.to_canonical_string())
            else:
                keep = keep * fa
        if common is None:
            common = sorted(deltas)
        elif sorted(deltas) != common:
            raise NotImplementedError("propagator not diagonal in its internal indices")
        out = out + keep
    return out


_GROUP_HEADS = {tn.T.get_name(), tn.f.get_name(), tn.dsym.get_name(), tn.epsf.get_name()}


@dataclass(frozen=True)
class _Term:
    number: Expression
    scalar: Expression
    group: Expression
    colour: tuple[Expression, ...]
    lorentz: tuple[Expression, ...]
    flavour: Expression


def _split_term(term: Expression, native: str | None, flavoured: bool = False, canonical: bool = False) -> _Term:
    """``number * scalar * flavour * group(non-native) * colour(native) * lorentz`` of one product term; the
    flavour factor (matrices, their conjugates, flavour deltas: :func:`hepkit_renorm.flavour.split_flavour`) only
    for a ``flavoured`` model. ``canonical``: the colour and Lorentz factors in the order of their canonical text
    (independent of the process history, :func:`_scalar_string`), else in Symbolica's order."""
    flavour = Expression.num(1)
    if flavoured:
        ((flavour, term),) = split_flavour(term)
    number, scalar, group = Expression.num(1), Expression.num(1), Expression.num(1)
    colour, lorentz = [], []
    for fa in _factor_list(term):
        t = fa.get_type()
        if t == AtomType.Num:
            number = number * fa
        elif t == AtomType.Var or (t == AtomType.Pow and next(iter(fa)).get_type() == AtomType.Var):
            scalar = scalar * fa
        elif t == AtomType.Fn:
            name = fa.get_name()
            if name in _GROUP_HEADS or name == tn.delta.get_name():
                space = tn.label_space(next(iter(fa)))
                if space in ("lorentz", "spinor"):
                    lorentz.append(fa)
                elif space != "flavour" and space.split(":")[1] == native:
                    colour.append(fa)
                else:
                    group = group * fa
            elif fa.get_name() in {h.get_name() for h in tn.HEADS.values()}:
                lorentz.append(fa)
            else:
                raise NotImplementedError(f"cannot write the factor {fa} (flavour-matrix or complex parameters)")
        else:
            raise ValueError(f"unexpected factor {fa} (expand first)")
    if canonical:
        colour.sort(key=Expression.to_canonical_string)
        lorentz.sort(key=Expression.to_canonical_string)
    return _Term(number, scalar, group, tuple(colour), tuple(lorentz), flavour)


def _flavour_factors(
    model: Model,
    flavour: Expression,
    extra: Mapping[str, str] | None = None,
) -> list[tuple[str | None, bool, tuple[str, str]]]:
    """The factors of a flavour factor as ``(matrix or None for a delta, conjugated, (label, label))``; the labels
    of a matrix are its ``(row, column)`` labels. ``extra``: further matrix heads (Symbolica name -> key), the
    coefficient matrices of the internal-parameter form."""
    names = {model.param(n).get_name(): n for n in model.flavour_matrices}
    names.update(extra or {})
    out = []
    for fa in _factor_list(flavour):
        if fa.get_type() == AtomType.Num:
            continue
        conj = fa.get_name() == _CONJ
        head = next(iter(fa)) if conj else fa
        keys = tuple(x.to_canonical_string() for x in head)
        if head.get_name() == tn.delta.get_name():
            out.append((None, False, keys))
        elif head.get_name() in names:
            out.append((names[head.get_name()], conj, keys))
        else:
            raise ValueError(f"{fa} is not a flavour factor")
    return out


def _flavour_value(
    factors, open_keys: Sequence[str], components: Sequence[int], generations: int, letter
) -> Expression:
    """The component of a flavour factor (:func:`_flavour_factors`) at the open labels ``open_keys`` =
    ``components``: the sum over the internal labels of the product of ``letter(matrix, conjugated, i, j)`` and of
    the deltas (chains, traces and identity loops alike)."""
    fixed = dict(zip(open_keys, components))
    internal = sorted({k for _, _, keys in factors for k in keys} - set(fixed))
    total = Expression.num(0)
    for values in itertools.product(range(generations), repeat=len(internal)):
        at = {**fixed, **dict(zip(internal, values))}
        term = Expression.num(1)
        for name, conj, (a, b) in factors:
            if name is None:
                if at[a] != at[b]:
                    term = Expression.num(0)
                    break
            else:
                term = term * letter(name, conj, at[a], at[b])
        total = total + term
    return total.expand()


def _exact_group_values(
    model: Model,
    groups: Sequence[Expression],
    open_labels: Sequence[Expression],
) -> tuple[np.ndarray, np.ndarray]:
    """Exact real and imaginary parts ``(n_terms, *component dims)`` of products of non-native group heads and
    numbers at explicit components: values in ``GF(p)`` from the group evaluator in both embeddings of ``i``
    (the Galois conjugate is :func:`tensors.conjugate`), split and rationally reconstructed over several primes."""
    conj = [tn.conjugate(g) for g in groups]

    def compute(fp):
        ev = model.group_evaluator(fp)
        rows = []
        for g, c in zip(groups, conj):
            plus = np.asarray(ev.evaluate(g, open_labels), dtype=np.int64)
            minus = np.asarray(ev.evaluate(c, open_labels), dtype=np.int64)
            rows.append(np.stack(split_gaussian(plus, minus, fp)))
        return np.stack(rows)

    values = reconstruct_rationals(compute)
    return values[:, 0], values[:, 1]


# ---------------------------------------------------------------------------------------------- layout
@dataclass(frozen=True)
class _Layout:
    """Component slots, native colour, conjugation and names of the written fields."""

    native: str | None
    expanded: Mapping[str, tuple[int, ...]]
    dims: Mapping[str, tuple[int, ...]]
    partner: Mapping[str, str]
    particle_side: Mapping[str, bool]
    flavoured: Mapping[str, bool]

    def components(self, name: str) -> list[tuple[int, ...]]:
        return list(itertools.product(*[range(n) for n in self.dims[name]]))

    def particle_name(self, name: str, comps: Sequence[int]) -> str:
        """Field name, group components (1-based digits; ``_``-separated if a dimension is >= 10), then the
        generation as ``_g`` for a flavoured field; ``~`` for the antiparticle: ``Q1_2``, ``Q1_2~``, ``U_3``."""
        base = name if self.particle_side[name] else self.partner[name]
        group = len(comps) - 1 if self.flavoured[name] else len(comps)
        if any(n >= 10 for n in self.dims[name][:group]):
            suffix = "".join(f"_{c + 1}" for c in comps[:group])
        else:
            suffix = "".join(str(c + 1) for c in comps[:group])
        suffix += "".join(f"_{c + 1}" for c in comps[group:])
        out = base + suffix
        return out if self.particle_side[name] or self.partner[name] == name else out + "~"


def _native_factor(model: Model, choice: str | None) -> str | None:
    if choice != "auto":
        if choice is not None and choice not in model.factors:
            raise KeyError(f"unknown gauge factor {choice!r}")
        if choice is not None and model.factors[choice].group != "SU(3)":
            raise ValueError("HepKIT colour is SU(3)")
        return choice
    su3 = [n for n, f in model.factors.items() if f.group == "SU(3)"]
    return su3[0] if len(su3) == 1 else None


def _is_particle_side(table: FieldTable, info: FieldInfo) -> bool:
    if info.is_source:
        return not _is_particle_side(table, table[info.source_of])
    return info.kind in _PARTICLE_KINDS


def _layout(model: Model, written: set[str], props, native: str | None) -> _Layout:
    """The layout of the written fields ``written`` (the fields of some vertex). A written BRST source names the
    particle of its field (``source_of``), so that field is laid out too, also when it has no vertex of its own (the
    two-loop toy's ``src_X``: ``X`` couples to nothing; it is then written as a particle with its propagator only)."""
    table = model.fields
    written = set(written) | {table[n].source_of for n in written if table[n].is_source}
    partner: dict[str, str] = {}
    for prop in props:
        x, y = prop.fields
        if x not in written and y not in written:
            continue
        if x != y and (x not in written or y not in written):
            kinds = {table[x].kind, table[y].kind}
            if not any(kinds == set(pair) for pair in _CONJUGATE_KINDS):
                continue  # mixing with a field without vertices (b): its lines never occur
        for a, b in ((x, y), (y, x)):
            if partner.setdefault(a, b) != b:
                raise NotImplementedError(f"mixed propagators of {a} with {partner[a]} and {b}")
    for name in sorted(written, key=table.order):
        info = table[name]
        if info.is_source:
            p = partner.get(info.source_of, info.source_of)
            partner[name] = table[p].source if table[p].source is not None else name
            partner[partner[name]] = name
        elif name not in partner:
            raise ValueError(f"field {name} has vertices but no propagator")
    expanded, dims, flavoured = {}, {}, {}
    all_fields = set(written) | set(partner.values())
    for name in all_fields:
        slots = table[name].slots
        pos = tuple(
            k for k, s in enumerate(slots) if s.space.kind == "flavour" or (s.factor is not None and s.factor != native)
        )
        flavoured[name] = bool(pos) and slots[pos[-1]].space.kind == "flavour"
        natives = [k for k, s in enumerate(slots) if s.factor is not None and s.factor == native]
        if len(natives) > 1:
            raise NotImplementedError(f"{name}: more than one native colour slot")
        expanded[name] = pos
        dims[name] = tuple(slots[k].space.dim for k in pos)
    side = {n: _is_particle_side(table, table[n]) for n in all_fields}
    for n in all_fields:
        if partner[n] != n and side[n] == side[partner[n]]:
            raise ValueError(f"cannot tell particle from antiparticle in the pair {n}, {partner[n]}")
    return _Layout(native, expanded, dims, partner, side, flavoured)


def _spin(info: FieldInfo) -> int:
    if info.kind in ("ghost", "antighost"):
        return -1
    kinds = [s.space.kind for s in info.slots]
    if "lorentz" in kinds and "spinor" in kinds:
        raise NotImplementedError(f"{info.name}: vector-spinor fields")
    return 3 if "lorentz" in kinds else 2 if "spinor" in kinds else 1


def _colour(info: FieldInfo, native: str | None) -> int:
    reps = [s.rep for s in info.slots if s.factor is not None and s.factor == native]
    return _COLOUR_CODE[reps[0]] if reps else 1


# ---------------------------------------------------------------------------------------------- writer
class _Writer:
    """One run of :func:`write_model`: layout, particles, propagators, then the vertex rules entry by entry and
    class by class (component vertices, exact zero test, coupling assembly), then the document."""

    def __init__(self, model: Model, store: OrderStore, options: WriterOptions) -> None:
        self.model, self.store, self.options = model, store, options
        self.table = _symbol_table(model, options)
        self.subs = _substitution_rules(model, options)
        self.readable = model.simplifier(expand_projectors=False)
        self.fps = [Fingerprinter(model, dimension=dim, seed=options.seed) for dim in options.dimensions]
        # vertex entries only (an auxiliary entry is never a vertex: extension block); the physical model has no
        # bookkeeping-B* remainder (section "Two files")
        self.entries = [
            e
            for e in store.entries(options.max_loop_order, vertex=True)
            if options.insertion_model or e.bookkeeping != "B"
        ]
        self.auxiliary = store.entries(options.max_loop_order, vertex=False)
        for e in self.entries + self.auxiliary:
            _check_window(store, e)
        self.native = _native_factor(model, options.native_colour)
        self.v2 = options.schema == "v2"
        self.flavour = _FlavourParameters(model, options)
        self.flavoured = bool(model.flavour_matrices)
        self.conjugates = [
            (model.param(n).conj(), _conjugate_symbol(n))
            for n, p in model.parameters.items()
            if not p.real and not model.is_matrix(n)
        ]
        self.lorentz: dict[tuple[str, tuple[int, ...]], dict] = {}
        self.couplings: dict[tuple[str, tuple], dict] = {}
        self.vertices: list[dict] = []
        self.reverse = ReverseMap()
        self.used_orders: dict[str, dict] = {}
        self.mass_squared: dict[str, str] = {}  # particle -> squared-mass parameter (format version 2)
        # Version-1 files of one generation keep the printing of stage A byte for byte (their regression target);
        # every other file prints sums and products in a canonical order (:func:`_scalar_string`).
        self.canonical = self.v2 or model.generations > 1
        self.symbol_values = []
        for name, sym in self.table.items():
            if sym.kind in ("regulator", "constant", "symbol", "named_constant"):
                digest = hashlib.sha256(repr((name, options.seed)).encode()).digest()
                symbol = Expression.PI if name == Expression.PI.get_name() else Expression.parse(name)
                self.symbol_values.append((symbol, Expression.num(2 + int.from_bytes(digest[:3], "little"))))
        # the remainders as functionals of src_A~ = src_A + d agh (module docstring, "Antighost vertices")
        self.antighost_images: dict[str, dict] = {}
        self.written: dict[str, StoreEntry] = {}
        if options.insertion_model:
            self.entries = [self.with_antighost_images(e) for e in self.entries]
            self.written = {e.name: e for e in self.entries if e is not store.entry(e.name)}
        self.form = None
        if options.coefficient_parameters:
            self.form = _ParameterForm(self)
            self.entries = self.form.entries(self.entries)

    def continued(self, entry: StoreEntry) -> StoreEntry:
        """A bookkeeping-B* entry (vertex or auxiliary) as a functional of ``src_A~`` (:meth:`with_antighost_images`
        of it taken as a vertex), without recording antighost images: what the coordinates of an auxiliary entry on
        the all-order basis describe."""
        saved = dict(self.antighost_images)
        shifted = self.with_antighost_images(replace(entry, vertex=True))
        self.antighost_images = saved
        return replace(shifted, vertex=entry.vertex)

    def with_antighost_images(self, entry: StoreEntry) -> StoreEntry:
        """A bookkeeping-B* vertex entry as a functional of ``src_A~ = src_A + d agh`` (GENERAL_BOOKKEEPING 2.2): every
        key ``F`` becomes ``F[src_A -> src_A + d agh]`` (:func:`hepkit_renorm.bases.shift_gauge_sources` of its classes
        without an antighost or auxiliary leg). A class with such a leg that the entry already holds must be exactly
        that image (:class:`WriterError` otherwise). Records the ``src_A`` classes and their image classes. Any other
        entry is returned unchanged."""
        if entry.bookkeeping != "B" or not entry.vertex:
            return entry
        from .bases import shift_gauge_sources
        from .classes import EXCLUDED_KINDS
        from .fingerprint import is_zero

        model = self.model
        fields = model.fields
        sources = {fields[name].source for name in model.factors if f"agh_{name}" in fields}
        sources.discard(None)

        def bad(cls: tuple[str, ...]) -> bool:
            return any(fields[x].kind in EXCLUDED_KINDS for x in cls)

        def on(f: LocalFunctional, keep) -> LocalFunctional:
            """The monomials of ``f`` whose leg class satisfies ``keep``."""
            monos = [m for m in f.monomials() if keep(m.fields())]
            return LocalFunctional.integrate(Density.from_monomials(f.fields, monos))

        def zero(f: LocalFunctional) -> bool:
            # symbols that are not model parameters (pi of the loop factor, named constants) at fixed integers
            expr = f.expr
            for sym, val in self.symbol_values:
                expr = expr.replace(sym, val)
            return f.is_zero() or is_zero(model, LocalFunctional(f.fields, expr))

        laurent, record = {}, {}
        for key, f in entry.laurent.items():
            excluded = [c for c in f.leg_classes() if bad(c)]
            kept = on(f, lambda c: not bad(c)) if excluded else f
            image = shift_gauge_sources(model, kept)
            for c in excluded:
                same = sorted(c)
                if not zero(
                    LocalFunctional.integrate(
                        on(f, lambda x: sorted(x) == same) - on(image, lambda x: sorted(x) == same)
                    )
                ):
                    raise WriterError(
                        f"entry {entry.name}, key {key}: the class {c} has an antighost or auxiliary leg and is not "
                        "the src_A -> src_A + d agh image of the other classes (GENERAL_BOOKKEEPING 2.2)"
                    )
            laurent[key] = image
            rows = []
            for c in kept.leg_classes():
                if not sources.intersection(c):
                    continue
                same = sorted(c)
                own = on(kept, lambda x: sorted(x) == same)
                shifted = LocalFunctional.integrate(shift_gauge_sources(model, own) - own)
                images = [x for x in shifted.leg_classes() if not zero(on(shifted, lambda y: sorted(y) == sorted(x)))]
                rows.append({"source_class": list(c), "antighost_classes": [list(x) for x in images]})
            if rows:
                record[key] = rows
        if record:
            self.antighost_images[entry.name] = {
                (str(e) if r == 0 else f"{r},{e}"): rows for (r, e), rows in sorted(record.items())
            }
        if all(laurent[k] is entry.laurent[k] for k in laurent):
            return entry
        return StoreEntry(
            entry.name,
            entry.loop_order,
            entry.role,
            laurent,
            entry.description,
            entry.bookkeeping,
            entry.vertex,
            entry.coefficients,
        )

    # ------------------------------------------------------------------ helpers of the parameter form
    def letter(self, name: str, conjugate: bool, i: int, j: int) -> Expression:
        """The written value of ``y(i, j)`` of a flavour matrix (:meth:`_FlavourParameters.letter`) or of a
        coefficient matrix of the internal-parameter form."""
        if self.form is not None and name in self.form.letters:
            if conjugate:
                raise ValueError(f"the coefficient matrix {name} appears conjugated")
            return self.form.letters[name].get((i, j), Expression.num(0))
        return self.flavour.letter(name, conjugate, i, j)

    def factor_orders(self, name: str | None) -> dict[str, int]:
        """The coupling orders of one flavour factor (a matrix: its order; a coefficient matrix: its part's)."""
        if name is None:
            return {}
        if self.form is not None and name in self.form.letters:
            return dict(self.form.head_orders[name])
        o = _parameter_order(self.model, self.options, name)
        return {o: 1} if o is not None else {}

    # ------------------------------------------------------------------ classes
    def vertex_classes(self, entry: StoreEntry) -> list[tuple[str, ...]]:
        classes = entry.leg_classes()
        if entry.role is Role.TREE:
            classes = [c for c in classes if is_vertex_class(self.model.fields, c)]
        return classes

    def run(self) -> WrittenModel:
        model = self.model
        tree = self.store.tree_action()
        props = [p for p in propagators(tree, model, self.readable)] if len(tree) else []
        written = {f for e in self.entries for c in self.vertex_classes(e) for f in c}
        self.layout = _layout(model, written, props, self.native)
        particles = self.particles()
        prop_json = self.propagators(props)
        if self.v2:
            particles = [self.with_mass_squared(rec) for rec in particles]
        for entry in self.entries:
            for cls in self.vertex_classes(entry):
                self.vertex_class(entry, cls)
        for name, sym in self.table.items():
            if sym.kind in ("coupling", "parameter", "gauge_parameter") and sym.ufo not in self.options.substitutions:
                self.reverse.parameters[sym.ufo] = (sym.kind, sym.ref)
            elif sym.kind in ("regulator", "symbol", "named_constant"):
                self.reverse.parameters[sym.ufo] = (sym.kind, name)
        if self.form is not None:
            self.reverse.parameters.update(self.form.reverse())
        for name, sym in self.table.items():
            if sym.kind == "parameter" and not model.parameters[sym.ref].real:
                for part in ("Re", "Im"):
                    self.reverse.parameters[f"{part}_{sym.ufo}"] = (
                        f"parameter_{'real' if part == 'Re' else 'imaginary'}",
                        sym.ref,
                    )
        self.reverse.parameters.update(self.flavour.reverse)
        data = self.document(particles, prop_json)
        return WrittenModel(data, self.reverse, model, self.store, self.options, dict(self.written))

    # ------------------------------------------------------------------ particles
    def particles(self) -> list[dict]:
        table, lay = self.model.fields, self.layout
        out = []
        pdg = 9000000
        names = sorted((n for n in lay.partner if lay.particle_side[n] or lay.partner[n] == n), key=table.order)
        for name in names:
            for comps in lay.components(name):
                pdg += 1
                out.append(self.particle(name, comps, pdg))
                if lay.partner[name] != name:
                    out.append(self.particle(lay.partner[name], comps, -pdg))
        return out

    def particle(self, name: str, comps: tuple[int, ...], code: int) -> dict:
        table, lay = self.model.fields, self.layout
        info = table[name]
        pname = lay.particle_name(name, comps)
        anti = lay.particle_name(lay.partner[name], comps)
        slotc = tuple(zip(lay.expanded[name], comps))
        self.reverse.particles[pname] = ParticleRecord(pname, name, slotc, anti, code)
        reps = {}
        for s in info.slots:
            if s.factor is not None:
                reps[s.factor] = s.rep
        for fac, q in info.charges.items():
            reps[fac] = str(q)
        ghost = info.ghost_number
        components = {str(table[name].slots[s].factor or "flavour"): c + 1 for s, c in slotc}
        # The FeynKit model format version 2 names a multiplet by its field; version 1 keeps the annotation.
        multiplet = (
            {"name": name, "components": components}
            if self.v2
            else {"field": name, "multiplet": info.multiplet or info.factor or name, "components": components}
        )
        rec = {
            "pdg_code": code,
            "name": pname,
            "antiname": anti,
            "spin": _spin(info),
            "color": _colour(info, lay.native),
            "mass": "ZERO",
            "width": "ZERO",
            "texname": pname,
            "antitexname": anti,
            "charge": 0.0,
            "ghost_number": ghost if self.v2 else 0,
            "lepton_number": 0,
            "y_charge": 0,
            "propagating": not info.is_source,
            "statistics": "fermionic" if info.odd else "bosonic",
            "field_kind": _FIELD_KIND[info.kind],
            "representations": reps,
            "multiplet": multiplet,
        }
        if info.is_source:
            rec["source_of"] = lay.particle_name(info.source_of, comps)
        if not self.v2 and ghost != 0:
            rec["v2_overrides"] = {"ghost_number": ghost}
        if self.v2:
            rec.update(self.hypercharge(info))
        return rec

    def hypercharge(self, info: FieldInfo) -> dict[str, str]:
        """Format version 2: ``y_charge`` = ``2 q`` of the unique U(1) factor (FeynKit's ``Q = T3 + Y/2``); a chiral
        fermion (and its sources) has ``2 q`` on its physical chirality and 0 on the sterile partner."""
        u1 = [name for name, fa in self.model.factors.items() if fa.abelian]
        if len(u1) != 1:
            return {}
        y = str(2 * Fraction(info.charges.get(u1[0], 0)))
        if info.chirality in ("L", "R") and any(s.space.kind == "spinor" for s in info.slots):
            return (
                {"y_charge": y, "y_charge_right": "0"}
                if info.chirality == "L"
                else {"y_charge": "0", "y_charge_right": y}
            )
        return {"y_charge": y}

    # ------------------------------------------------------------------ propagators
    def propagators(self, props) -> list[dict]:
        lay = self.layout
        by_fields = {p.fields: p for p in props}
        out = []
        for name in sorted(lay.partner, key=self.model.fields.order):
            if not lay.particle_side[name] and lay.partner[name] != name:
                continue
            if self.model.fields[name].is_source:
                continue
            prop = by_fields[(name, lay.partner[name])]
            strings = {False: self.propagator_strings(prop, False)}
            if lay.partner[name] != name:
                strings[True] = self.propagator_strings(prop, True)
            squared = self.squared_mass(prop) if self.v2 else None
            for comps in lay.components(name):
                for rev, (num, den) in strings.items():
                    particle = lay.particle_name(lay.partner[name] if rev else name, comps)
                    if squared is not None:
                        self.mass_squared[particle] = squared
                    pname = f"{particle}_prop"
                    out.append({"name": pname, "particle": particle, "numerator": num, "denominator": den})
                    self.reverse.propagators[pname] = PropagatorRecord(pname, particle, prop.fields, rev)
        return out

    def with_mass_squared(self, rec: dict) -> dict:
        """Format version 2: the particle record with ``mass_squared`` after ``mass`` when its propagator has a mass
        term (:meth:`squared_mass`)."""
        if rec["name"] not in self.mass_squared:
            return rec
        out = {}
        for key, value in rec.items():
            out[key] = value
            if key == "mass":
                out["mass_squared"] = self.mass_squared[rec["name"]]
        return out

    def squared_mass(self, prop) -> str | None:
        """The squared-mass parameter ``X`` of a propagator ``i N / (k^2 - X)`` with ``X != 0`` (the Higgs doublet:
        ``X = m2``), ``None`` for a massless line. FeynKit builds every line from the particle's (squared) mass and
        never reads the denominator, so a version-2 file declares ``X`` as the particle's ``mass_squared`` (its loader
        checks that the denominator is ``P^2 - X``). ``X`` must be a single parameter: the package has no other mass
        terms."""
        _, den, _ = self.propagator_parts(prop, False)
        if len(den) != 1 or den[0][1] != 1:
            raise NotImplementedError(f"propagator denominator of {prop.fields} is not a single k^2 - X")
        base = den[0][0].expand()
        k2 = base.coefficient(tn.sp(0, 0))
        constant = base.replace(tn.sp(0, 0), 0).expand()
        if constant == Expression.num(0):
            return None
        mass = (-constant / k2).expand()
        text = self.scalar_string(mass)
        if mass.get_type() != AtomType.Var or not text.isidentifier():
            raise NotImplementedError(f"the squared mass {text} of {prop.fields} is not a parameter")
        return text

    def propagator_strings(self, prop, reverse: bool) -> tuple[str, str]:
        num, den, index = self.propagator_parts(prop, reverse)
        return self.numerator_string(num.expand(), index), self.denominator_string(den)

    def propagator_parts(self, prop, reverse: bool) -> tuple[Expression, list[tuple[Expression, Fraction]], dict]:
        """Numerator, denominator factors ``(base, power)`` (``k^2 - m^2`` rather than ``m^2 - k^2``) and leg index of
        a propagator written for its particle (``reverse``: the antiparticle)."""
        table = self.model.fields
        x, y = prop.fields
        lx, ly = prop.labels
        a, s_, t_ = _w["a"], _w["s"], _w["t"]
        value = _substitute(prop.value, self.subs)
        value = value.replace(tn.gammahat(a, s_, t_), tn.gamma(a, s_, t_) - tn.gammabar(a, s_, t_))
        value = value.replace(tn.sphat(s_, t_), tn.sp(s_, t_) - tn.spbar(s_, t_))
        value = value.replace(tn.ghat(s_, t_), tn.g(s_, t_) - tn.gbar(s_, t_))
        if reverse:
            value = value.replace(tn.p(0, a), -tn.p(0, a))
        internal = {
            lab.to_canonical_string()
            for labels, f in ((lx, x), (ly, y))
            for lab, sl in zip(labels, table[f].slots)
            if sl.space.kind not in ("lorentz", "spinor")
        }
        value = _strip_deltas(value.expand(), internal).together()
        value = value.replace(tn.p(0, a) * tn.gamma(a, s_, t_), _PSLASH(s_, t_))
        x_end, y_end = ("idx(1,1)", "idx(1,2)") if reverse else ("idx(1,2)", "idx(1,1)")
        index = {lab.to_canonical_string(): x_end for lab in lx}
        index.update({lab.to_canonical_string(): y_end for lab in ly})
        num, den = Expression.num(1), []
        for fa in list(value) if value.get_type() == AtomType.Mul else [value]:
            if (
                fa.get_type() == AtomType.Pow
                and list(fa)[1].get_type() == AtomType.Num
                and Fraction(list(fa)[1].to_canonical_string()) < 0
            ):
                den.append((next(iter(fa)), -Fraction(list(fa)[1].to_canonical_string())))
            else:
                num = num * fa
        if len(den) == 1 and den[0][1] == 1:  # write k^2 - m^2, not m^2 - k^2
            c = den[0][0].expand().coefficient(tn.sp(0, 0))
            if c.get_type() == AtomType.Num and complex_rational(c)[0] < 0:
                num, den = -num, [(-den[0][0], 1)]
        return num, den, index

    def numerator_string(self, expr: Expression, index: Mapping[str, str]) -> str:
        """Propagator numerator: a sum of numbers x symbols x structures."""
        if expr == Expression.num(0):
            raise ArithmeticError("vanishing propagator")
        parts = []
        for term in list(expr) if expr.get_type() == AtomType.Add else [expr]:
            scal, heads = Expression.num(1), []
            for fa in _factor_list(term):
                if fa.get_type() == AtomType.Fn:
                    heads.append(fa)
                else:
                    scal = scal * fa
            pr = _Printer(index, propagator=True)
            pieces = [pc for h in heads for pc in pr.pieces(h)]
            if pr.bar or pr.hat:
                raise NotImplementedError("barred or hatted propagator structures")
            body = pr.render(pieces, False)
            parts.append(self.scalar_string(scal * pr.sign) + ("" if body == "1" else "*" + body))
        return "+".join(parts)

    def denominator_string(self, factors: Sequence[tuple[Expression, Fraction]]) -> str:
        """Propagator denominator: products of powers of polynomials in ``k^2`` (written ``P(idx(1,1))^2``, the
        hand-written model's form) and symbols."""
        if not factors:
            return "1"
        k2 = S("hepkit_renorm_output::k2")
        out = []
        for base, n in factors:
            base = base.replace(tn.sp(0, 0), k2).expand()
            if any(
                fa.get_type() == AtomType.Fn
                for t in (list(base) if base.get_type() == AtomType.Add else [base])
                for fa in _factor_list(t)
            ):
                raise NotImplementedError(f"propagator denominator {base}")
            text = self.scalar_string(base, {**self.table, k2.get_name(): _Symbol("(P(idx(1,1)))^2", "", "", None)})
            out.append(f"({text})" + ("" if n == 1 else f"^({n})"))
        return "*".join(out)

    # ------------------------------------------------------------------ vertices
    def written_role(self, entry: StoreEntry, cls: Sequence[str]) -> str:
        if entry.role is Role.TREE and any(self.model.fields[f].is_source for f in cls):
            return "source"
        return entry.role.value

    def role_orders(self, entry: StoreEntry, cls: Sequence[str]) -> dict[str, int]:
        on = self.options.orders
        out: dict[str, int] = {}
        nsrc = sum(self.model.fields[f].is_source for f in cls)
        if nsrc:
            out[on.source] = nsrc
        if entry.role is Role.BREAKING:
            out[on.breaking] = 1
        if entry.loop_order:
            out[on.loop] = entry.loop_order
        if entry.role is Role.CT_SINGULAR:
            out[on.singular] = 1
        if entry.role is Role.CT_FINITE:
            out[on.finite] = 1
        if self.form is not None and entry.loop_order:
            marker = self.form.marker(entry)
            if marker is not None:
                out[marker] = 1
        return out

    def vertex_class(self, entry: StoreEntry, cls: tuple[str, ...]) -> None:
        model, lay = self.model, self.layout
        table = model.fields
        rules = {}
        remainder = entry.bookkeeping == "B"
        for k in entry.keys:
            rule = vertex_rule(entry.coefficient(k), cls, self.readable, eliminate=None)
            value = _substitute(rule.value, self.subs)
            group_labels = [
                lab for leg in rule.legs for lab, sl in zip(leg.labels, table[leg.field].slots) if sl.factor is not None
            ]
            if self.form is not None and value != Expression.num(0):
                # unit rules are tested operator by operator: a part that vanishes by the Lie algebra is dropped
                value = self.form.living(entry, value, group_labels)
            # classes that vanish by the Lie algebra (e.g. four-point classes of s S_0) are dropped exactly
            if value != Expression.num(0) and not model.vanishes_modulo_group(value, group_labels, default_field()):
                if remainder and value.contains(tn.d):
                    raise WriterError(
                        f"entry {entry.name}: the vertex rule of {cls} has an explicit d (an untagged "
                        "eps in a bookkeeping-B* vertex)"
                    )
                rules[k] = replace(rule, value=value)
        if not rules:
            return
        legs = next(iter(rules.values())).legs
        open_slots = [
            (leg.labels[s], table[leg.field].slots[s].space.kind == "flavour")
            for leg in legs
            for s in lay.expanded[leg.field]
        ]
        group_pos = [n for n, (_, fl) in enumerate(open_slots) if not fl]
        flavour_pos = [n for n, (_, fl) in enumerate(open_slots) if fl]
        flavour_keys = [open_slots[n][0].to_canonical_string() for n in flavour_pos]
        decomposed = {}
        for k, rule in rules.items():
            value = _substitute(rule.value, self.conjugates) if self.conjugates else rule.value
            raw = list(value) if value.get_type() == AtomType.Add else [value]
            if self.canonical:  # the order of the terms numbers the Lorentz structures and orders a rule's lists
                raw.sort(key=Expression.to_canonical_string)
            terms = [_split_term(t, lay.native, self.flavoured, self.canonical) for t in raw]
            re, im = _exact_group_values(
                model, [t.number * t.group for t in terms], [open_slots[n][0] for n in group_pos]
            )
            extra = self.form.heads if self.form is not None else None
            factors = [_flavour_factors(model, t.flavour, extra) for t in terms]
            decomposed[k] = (terms, re, im, factors)
        flavour_values: dict[tuple[int, int, tuple[int, ...]], Expression] = {}

        def flavour_value(k: int, n: int, comps: tuple[int, ...]) -> Expression:
            key = (k, n, comps)
            if key not in flavour_values:
                flavour_values[key] = _flavour_value(
                    decomposed[k][3][n], flavour_keys, comps, model.generations, self.letter
                )
            return flavour_values[key]

        leg_index = {}
        colour_index = {}
        for j, leg in enumerate(legs, start=1):
            for lab, s in zip(leg.labels, table[leg.field].slots):
                key = lab.to_canonical_string()
                if s.space.kind in ("lorentz", "spinor"):
                    leg_index[key] = f"idx(1,{j})"
                elif s.factor is not None and s.factor == lay.native:
                    colour_index[key] = str(j)
        spins = tuple(_spin(table[f]) for f in cls)
        role = self.written_role(entry, cls)
        base_orders = self.role_orders(entry, cls)
        per_leg = [lay.components(f) for f in cls]
        for choice in itertools.product(*per_leg):
            if any(cls[i] == cls[j] and choice[i] > choice[j] for i in range(len(cls)) for j in range(i + 1, len(cls))):
                continue
            flat = tuple(c for leg_c in choice for c in leg_c)
            gflat = tuple(flat[n] for n in group_pos)
            fflat = tuple(flat[n] for n in flavour_pos)
            comps = tuple(tuple(zip(lay.expanded[f], c)) for f, c in zip(cls, choice))
            # a component whose exact group and flavour factors all vanish is zero; the others are fingerprinted
            alive = [
                k
                for k, rule in rules.items()
                if any(
                    (decomposed[k][1][(n,) + gflat] or decomposed[k][2][(n,) + gflat])
                    and (not self.flavoured or flavour_value(k, n, fflat) != Expression.num(0))
                    for n in range(len(decomposed[k][0]))
                )
                and self.nonzero(rule, comps)
            ]
            if not alive:
                continue
            acc: dict[tuple, dict] = {}
            evanescent = False
            for k in alive:
                terms, re, im, factors = decomposed[k]
                for n, term in enumerate(terms):
                    c, ci = Fraction(re[(n,) + gflat]), Fraction(im[(n,) + gflat])
                    if c == 0 and ci == 0:
                        continue
                    number = (
                        Expression.num(c.numerator) / c.denominator
                        + tn.I * Expression.num(ci.numerator) / ci.denominator
                    )
                    orders = dict(base_orders)
                    for o, m in _orders_of(term.scalar, self.table).items():
                        orders[o] = orders.get(o, 0) + m
                    if self.flavoured:
                        fval = flavour_value(k, n, fflat)
                        if fval == Expression.num(0):
                            continue
                        number = number * fval
                        for name, _, _ in factors[n]:
                            for o, m in self.factor_orders(name).items():
                                orders[o] = orders.get(o, 0) + m
                    cpr = _Printer(colour_index, colour=True)
                    colour = cpr.render([pc for fa in term.colour for pc in cpr.pieces(fa)], False)
                    lname, ev, sign = self.lorentz_structure(term.lorentz, leg_index, spins)
                    evanescent = evanescent or ev
                    r, e = k
                    coeff = (tn.I * number * sign * term.scalar * _E**e).replace(tn.d, 4 - 2 * _E)
                    if r:
                        coeff = coeff * EVANESCENT_TAG**r
                    if remainder and coeff.contains(_E):
                        raise WriterError(
                            f"entry {entry.name}: a bookkeeping-B* coupling of {cls} contains eps "
                            "(only the tag eta may appear)"
                        )
                    key = (tuple(sorted(orders.items())), colour, lname)
                    acc[key] = (acc[key] + coeff) if key in acc else coeff
            self.emit(entry, cls, choice, comps, role, acc, evanescent)

    def nonzero(self, rule: VertexRule, comps) -> bool:
        """Exact zero test at the components: fingerprints in every ``D`` of ``options.dimensions``; symbols that are
        not model parameters (the tag, ``pi``, user symbols) take deterministic random integer values
        (Schwartz-Zippel)."""
        if self.form is not None and self.form.heads.keys() & {x.get_name() for x in rule.value.get_all_symbols()}:
            # a coefficient matrix contracts the flavour labels of the legs: the components are its letters, tested
            # when the couplings are assembled (a vanishing piece is not written)
            return True
        value = rule.value if self.form is None else self.form.numeric(rule.value)
        for sym, val in self.symbol_values:
            value = value.replace(sym, val)
        value = value.expand()
        for fp in self.fps:
            smp = component_samples(fp, rule.fields, comps, self.options.samples, salt=1)
            if np.any(fp.evaluate(value, smp)):
                return True
        return False

    def lorentz_structure(
        self, factors: Sequence[Expression], leg_index: Mapping[str, str], spins: tuple[int, ...]
    ) -> tuple[str, bool, int]:
        pr = _Printer(leg_index)
        pieces = [pc for fa in factors for pc in pr.pieces(fa)]
        v1, v2 = pr.render(pieces, False), pr.render(pieces, True)
        key = (v1, spins)
        if key not in self.lorentz:
            name = f"L{len(self.lorentz) + 1}"
            rec = {"name": name, "spins": list(spins), "structure": v2 if self.v2 else v1}
            if not self.v2 and v2 != v1:
                rec["v2_overrides"] = {"structure": v2}
            self.lorentz[key] = rec
        return self.lorentz[key]["name"], bool(pr.hat), pr.sign

    def scalar_string(self, expr: Expression, table: Mapping[str, _Symbol] | None = None) -> str:
        """:func:`_scalar_string` with the writer's symbols and its printing order (``self.canonical``)."""
        return _scalar_string(expr, self.table if table is None else table, self.canonical)

    def coupling(self, expr: Expression, orders: tuple[tuple[str, int], ...], laurent: bool) -> str:
        text = self.scalar_string(expr)
        key = (text, orders)
        # format version 2: every coupling with the regulator or the tag has its Laurent block
        laurent = laurent or (self.v2 and (expr.contains(_E) or expr.contains(EVANESCENT_TAG)))
        if key not in self.couplings:
            rec = {
                "name": f"GC_{len(self.couplings) + 1}",
                "expression": text,
                "orders": [list(o) for o in orders],
                "value": None,
            }
            if laurent:
                rec["laurent"] = {
                    "variable": self.options.regulator,
                    "terms": {str(k): self.scalar_string(c) for k, c in sorted(_laurent(expr).items())},
                }
            self.couplings[key] = rec
            for o, _ in orders:
                self.used_orders.setdefault(o, {})
        return self.couplings[key]["name"]

    def emit(self, entry, cls, choice, comps, role, acc, evanescent) -> None:
        lay = self.layout
        particles = [lay.particle_name(f, c) for f, c in zip(cls, choice)]
        by_orders: dict[tuple, dict] = {}
        for (orders, colour, lname), expr in acc.items():
            expr = expr.expand()
            if expr == Expression.num(0):
                continue
            by_orders.setdefault(orders, {})[(colour, lname)] = expr
        if self.form is not None and self.options.basis_rules == "populated":
            by_orders = {o: e for o, e in by_orders.items() if not self.form.vanishes(e.values())}
            if not by_orders:
                return  # vanishes at the coefficients of the store entry
        if not by_orders:
            if self.options.mass_basis is not None:
                return  # vanishes in the mass basis
            raise ArithmeticError(f"component vertex {particles} of {entry.name} is non-zero but its terms cancel")
        laurent = entry.loop_order > 0 or entry.keys != ((0, 0),)
        base = entry.name + "_" + "_".join(p.replace("~", "bar") for p in particles)
        for n, (orders, entries) in enumerate(sorted(by_orders.items())):
            colours = list(dict.fromkeys(c for c, _ in entries))
            lorentz = list(dict.fromkeys(lz for _, lz in entries))
            matrix = [
                [self.coupling(entries[(c, lz)], orders, laurent) if (c, lz) in entries else None for lz in lorentz]
                for c in colours
            ]
            name = base if len(by_orders) == 1 else f"{base}_{n + 1}"
            if name in self.reverse.vertices:
                raise ValueError(f"the vertex name {name} is not unique")
            odd = [k for k, f in enumerate(cls) if self.model.fields[f].odd]
            self.vertices.append(
                {
                    "name": name,
                    "particles": particles,
                    "color_structures": colours,
                    "lorentz_structures": lorentz,
                    "couplings": matrix,
                    "loop_order": entry.loop_order,
                    "role": role,
                    "operator": entry.name,
                    "grassmann_order": odd,
                    "evanescent": evanescent,
                }
            )
            if self.v2:  # derived from the Hat wrappers in format version 2; kept in the reverse map
                del self.vertices[-1]["evanescent"]
            self.reverse.vertices[name] = VertexRecord(
                name,
                entry.name,
                entry.loop_order,
                role,
                tuple(cls),
                comps,
                tuple(particles),
                orders,
                _powers(entry),
                evanescent,
                _tagged_keys(entry),
            )

    # ------------------------------------------------------------------ document
    def regularization(self) -> dict:
        """The regularisation block. Format version 2 fixes ``d = 4 - 2 eps``: ``dimension`` and ``hat_dimension``
        are the symbols of ``d`` and ``d - 4`` (needed by the split lowering), ``sterile_partners`` is in the
        extension block."""
        opt = self.options
        block = {"scheme": self.model.regularisation.scheme, "epsilon": opt.regulator}
        if not self.v2:
            block["dimension"] = f"4-2*{opt.regulator}"
            block.update(
                {
                    "evanescent_tag": opt.tag,
                    "renormalization_scheme": "MSbar",
                    "sterile_partners": self.model.regularisation.sterile_partners,
                }
            )
            return block
        symbols = {"evanescent_tag": opt.tag, "dimension": opt.dimension, "hat_dimension": opt.hat_dimension}
        if opt.scale is not None:
            symbols["renormalization_scale"] = opt.scale
        names = [opt.regulator, *symbols.values()]
        parameters = {s.ufo for s in self.table.values() if s.kind != "regulator"}
        clash = sorted({n for n in names if names.count(n) > 1 or n in parameters})
        if clash:
            raise ValueError(f"regularization symbols {clash} are not distinct or name parameters")
        block.update(symbols)
        block["renormalization_scheme"] = "MSbar"
        return block

    def document(self, particles: list[dict], props: list[dict]) -> dict:
        model, opt = self.model, self.options
        on = opt.orders
        kinds = {
            on.breaking: "insertion",
            on.source: "source",
            on.loop: "loop_counterterm",
            on.singular: "role",
            on.finite: "role",
        }
        orders = []
        for k, name in enumerate(sorted(self.used_orders)):
            kind = kinds.get(name, "coupling")
            order = {"name": name, "expansion_order": 99, "hierarchy": k + 1, "kind": kind}
            if self.v2 and kind == "role":  # format version 2: a role order names the role it marks
                order["role"] = Role.CT_SINGULAR.value if name == on.singular else Role.CT_FINITE.value
            orders.append(order)
            self.reverse.orders[name] = {"kind": kind}
        params = self.parameter_records()
        operators = [
            {
                "name": e.name,
                "loop_order": e.loop_order,
                "role": e.role.value,
                "description": e.description,
                "laurent_powers": list(_powers(e)),
                **_operator_annotations(e),
                "vertex_rules": [v["name"] for v in self.vertices if v["operator"] == e.name],
            }
            for e in self.entries
        ]
        data = {
            "name": opt.name or f"{model.name}_bmhv",
            "restriction": None,
            "orders": orders,
            "parameters": params,
            "particles": particles,
            "propagators": props,
            "lorentz_structures": list(self.lorentz.values()),
            "couplings": list(self.couplings.values()),
            "vertex_rules": self.vertices,
            "regularization": self.regularization(),
            "gauge_groups": [
                {
                    "name": n_,
                    "kind": "U1" if fa.abelian else "SU",
                    "n": fa.n,
                    "coupling": fa.coupling,
                    "native": "color" if n_ == self.native else None,
                }
                for n_, fa in model.factors.items()
            ],
            "operators": operators,
            "hepkit_renorm": {
                "writer": "hepkit_renorm.output",
                "schema": opt.schema,
                "conventions": "vertex = i V (package leg order); signs from the package, not from "
                "the generator; P(mu,k) incoming momentum of leg k",
                "reverse_map": self.reverse.to_dict(),
            },
        }
        data["hepkit_renorm"].update(self.extension_blocks())
        flavour = self.flavour.metadata()
        if flavour is not None:
            data["flavour"] = flavour
        if self.v2:
            data = self.version_two(data)
        return data

    def version_two(self, data: dict) -> dict:
        """Format version 2: ``schema_version`` first; the writer's annotations (reverse map, conventions, ``eps``
        powers and coefficient data of the operators, ``sterile_partners``) in ``extensions.hepkit_renorm``."""
        opt = self.options
        unknown = set(opt.operators) - {e.name for e in self.store}
        if unknown:
            raise KeyError(
                f"WriterOptions.operators names entries that are not written and not in the store: {sorted(unknown)}"
            )

        ext = data.pop("hepkit_renorm")
        metadata = data.pop("flavour", None)
        if metadata is not None:
            data["flavour"], internals = self.flavour_block()
            data["parameters"] = data["parameters"] + internals
            ext["flavour"] = metadata
        ext["conventions"] = (
            "vertex = i V (package leg order); grassmann_order = the odd legs in that order; "
            "P(mu,k) incoming momentum of leg k"
        )
        ext["regularization"] = {"sterile_partners": self.model.regularisation.sterile_partners}
        operators, annotations = [], {}
        for op, entry in zip(data["operators"], self.entries):
            meta = dict(opt.operators.get(entry.name, {}))
            definition = meta.pop("definition", None)
            record = {k: op[k] for k in ("name", "loop_order", "role", "description")}
            if definition is not None:
                record["definition"] = str(definition)
            record["vertex_rules"] = op["vertex_rules"]
            operators.append(record)
            annotations[entry.name] = {
                "laurent_powers": op["laurent_powers"],
                **({"bookkeeping": entry.bookkeeping} if entry.bookkeeping else {}),
                **{k: v for k, v in _operator_annotations(entry).items() if k != "bookkeeping"},
                **meta,
            }
        data["operators"] = operators
        ext["operators"] = annotations
        data["extensions"] = {"hepkit_renorm": ext}
        return {"schema_version": 2, **data}

    def flavour_block(self) -> tuple[dict, list[dict]]:
        """Format version 2: the ``flavour`` block ``{"families": N, "matrices": [...]}`` and the internal parameters
        it needs. A matrix lists its entries as parameter names: the entries ``y_i_j`` of a general matrix (internal
        complex, or external for a real matrix); in the mass basis the eigenvalues ``y_k`` on the diagonal of a
        diagonal matrix (structural zeros elsewhere) and, for a mixed matrix ``V diag(y_k)``, new internal parameters
        ``y_i_j`` with the values ``V_ij y_j`` (the couplings keep the expanded form). The rest of the writer's flavour
        metadata goes to ``extensions.hepkit_renorm.flavour``."""
        model, basis = self.model, self.options.mass_basis
        n = model.generations
        matrices, internals = [], []
        for name in model.flavour_matrices:
            if basis is None:
                entries = [[_entry(name, i, j) for j in range(n)] for i in range(n)]
            elif name in basis.diagonal:
                entries = [[_entry(name, i) if i == j else None for j in range(n)] for i in range(n)]
            else:
                entries = [[_entry(name, i, j) for j in range(n)] for i in range(n)]
                for i, j in itertools.product(range(n), repeat=2):
                    value = self.flavour.letter(name, False, i, j).expand()
                    internals.append(
                        _record(
                            _entry(name, i, j),
                            "internal",
                            "complex",
                            (1.0 if i == j else 0.0, 0.0),
                            expression=self.scalar_string(value),
                        )
                    )
            matrices.append({"name": name, "rows": n, "cols": n, "entries": entries})
        return {"families": n, "matrices": matrices}, internals

    def parameter_records(self) -> list[dict]:
        """The UFO parameters: ``ZERO``, the real scalar parameters (external, block ``HEPKITRENORM``), the real and
        imaginary parts of complex scalars (``Re_p``, ``Im_p``; blocks ``HEPKITRENORM``, ``IMHEPKITRENORM``) and of
        flavour-matrix entries (``Re_y_u_1_2``, ``Im_y_u_1_2``; blocks ``Y_U``, ``IMY_U`` with code ``[i, j]``) or the
        mass-basis parameters, then the internal complex values (``p``, ``y_u_1_2``, mixing matrices)."""
        opt = self.options
        params = [_record("ZERO", "internal", "real", (0.0, 0.0))]
        internals = []
        n = 0
        for sym in self.table.values():
            if sym.kind not in ("coupling", "parameter", "gauge_parameter") or sym.ufo in opt.substitutions:
                continue
            n += 1
            if sym.kind == "parameter" and not self.model.parameters[sym.ref].real:
                params += [
                    _record(
                        f"{part}_{sym.ufo}",
                        "external",
                        "real",
                        (1.0 if part == "Re" else 0.0, 0.0),
                        block=blk,
                        code=[n],
                    )
                    for part, blk in (("Re", "HEPKITRENORM"), ("Im", "IMHEPKITRENORM"))
                ]
                internals.append(
                    _record(sym.ufo, "internal", "complex", (1.0, 0.0), expression=f"Re_{sym.ufo}+{_I}*Im_{sym.ufo}")
                )
                continue
            params.append(_record(sym.ufo, "external", "real", (1.0, 0.0), block="HEPKITRENORM", code=[n]))
        constants = [
            {
                "name": ufo,
                "lhablock": None,
                "lhacode": None,
                "nature": "internal",
                "parameter_type": "real",
                "value": [float(value), 0.0],
                "expression": None,
            }
            for ufo, value in opt.constants.values()
        ]
        form = self.form.records() if self.form is not None else []
        return params + self.flavour.externals + internals + self.flavour.internals + constants + form

    def extension_blocks(self) -> dict:
        """The writer's further blocks of ``extensions.hepkit_renorm`` (each only when it applies): ``auxiliary`` (the
        entries that are never vertices, section "Laurent keys"), ``insertion_model`` (section "Two files"),
        ``basis`` and ``lagrangian`` (section "Internal-parameter form")."""
        out: dict = {}
        if self.auxiliary:
            out["auxiliary"] = {e.name: self.auxiliary_record(e) for e in self.auxiliary}
        if self.options.insertion_model:
            out["insertion_model"] = {
                "physical": False,
                "description": "not a physical model: the renormalised model plus the bookkeeping-B* remainders "
                "E<L> (role ct_finite) and hatDelta<L> (role breaking), one operator per loop order, "
                "inserted into the graphs of the higher orders only",
                "remainders": [e.name for e in self.entries if e.bookkeeping == "B"],
            }
            if self.antighost_images:
                out["insertion_model"]["antighost_images"] = self.antighost_images
        if self.form is not None:
            out.update(self.form.extension())
        return out

    def auxiliary_record(self, entry: StoreEntry) -> dict:
        """An auxiliary store entry (``vertex = False``) in the extension: its record, its Laurent coefficients as
        canonical density strings (keys spelt as in the order store, ``"e"`` or ``"r,e"``; labels that do not depend
        on the process history, :func:`_stable_density`) and, with the parameter form, their coordinates on the
        all-order basis (``{alpha: {key: expression}}``, keys ``t<r>em<k>``)."""
        out = {
            "loop_order": entry.loop_order,
            "role": entry.role.value,
            "bookkeeping": entry.bookkeeping,
            "description": entry.description,
            "laurent": {
                (str(e) if r == 0 else f"{r},{e}"): _stable_density(entry.coefficient((r, e)))
                for r, e in sorted(entry.keys)
            },
        }
        if self.form is not None:
            out["coefficients"] = self.form.table(entry)
        return out


# ---------------------------------------------------------------------------------------------- keys and windows
def _powers(entry: StoreEntry) -> tuple[int, ...]:
    """The powers of ``eps`` of an entry (``StoreEntry.powers``; for an entry with keys ``(r, e)``, ``r > 0``, the
    distinct ``e``)."""
    return tuple(sorted({e for _, e in entry.keys}))


def _tagged_keys(entry: StoreEntry) -> tuple[tuple[int, int], ...] | None:
    """The keys ``(r, e)`` of an entry with a power of the tag, ``None`` for an entry without (records unchanged)."""
    return entry.keys if any(r for r, _ in entry.keys) else None


def _operator_annotations(entry: StoreEntry) -> dict:
    """Annotations of an operator that exist only for the new kinds of entries (none for a one-loop store): the
    bookkeeping-B* remainders are insertion-only; the keys of an entry with a power of the tag."""
    out: dict = {}
    if entry.bookkeeping == "B" and entry.vertex:
        out.update({"bookkeeping": "B", "insertion_only": True})
    keys = _tagged_keys(entry)
    if keys is not None:
        out["laurent_keys"] = [list(k) for k in keys]
    return out


def _check_window(store: OrderStore, entry: StoreEntry) -> None:
    """The keys of a bookkeeping-B* entry against the window of the store's target ``T`` (module docstring, section
    "Laurent keys"): such an entry exists only for ``T > L``; a remainder ``E<L>`` / ``hatDelta<L>`` has keys
    ``(n, 0)``, ``0 <= n <= T - L``; an auxiliary entry ``(r, -k)`` with ``1 <= k <= L`` and ``r - k <= T - L``.
    Raises :class:`WriterError` naming the entry."""
    if entry.bookkeeping != "B":
        return
    depth = store.target - entry.loop_order
    if depth < 1:
        raise WriterError(
            f"entry {entry.name}: a bookkeeping-B* entry of loop order {entry.loop_order} exists only for a store "
            f"target T > {entry.loop_order} (the target is {store.target})"
        )
    if entry.vertex:
        bad = [k for k in entry.keys if k[1] != 0 or k[0] > depth]
        what = f"(n, 0) with 0 <= n <= T - L = {depth}"
    else:
        bad = [k for k in entry.keys if not (1 <= -k[1] <= entry.loop_order and k[0] + k[1] <= depth)]
        what = f"(r, -k) with 1 <= k <= {entry.loop_order} and r - k <= T - L = {depth}"
    if bad:
        raise WriterError(f"entry {entry.name}: keys {bad} outside the window of target {store.target}: {what}")


def _key_token(key: tuple[int, int]) -> str:
    """The ``<key>`` of a parameter name: ``em<k>`` (``eps^-k``), ``e0``, ``ep<k>``, prefixed by ``t<r>`` for
    ``eta^r``."""
    r, e = key
    eps = "e0" if e == 0 else f"em{-e}" if e < 0 else f"ep{e}"
    return f"t{r}{eps}" if r else eps


def _alpha_token(alpha: str) -> str:
    """The ``<alpha>`` of a parameter name: the stable name with its sterile marker ``~s`` written ``_sterile`` (a UFO
    identifier has no ``~``); the basis record of the extension lists the parameters of each operator."""
    return alpha.replace("~s", "_sterile")


def _kappa_token(kappa: tuple[tuple[str, int], ...]) -> str:
    """The ``<kappa>`` of a parameter part: the coupling-order class as sorted ``<order><power>`` (``K0`` for none)."""
    return "".join(f"{o}{p}" for o, p in kappa) or "K0"


def _leg_position(table: FieldTable, legs: Sequence[str], name: str) -> int:
    """The flavour index (0 or 1) of an occurrence of ``name`` on an operator with flavour legs ``legs``: its own leg,
    else the leg of its conjugate field (the conjugate class of a ``"pair"`` element)."""
    if name in legs:
        return legs.index(name)
    return legs.index(table[name].conjugate)


def _terms_of(expr: Expression) -> list[Expression]:
    if expr.get_type() == AtomType.Add:
        return list(expr)
    return [] if expr == Expression.num(0) else [expr]


def _base(fa: Expression) -> Expression:
    return next(iter(fa)) if fa.get_type() == AtomType.Pow else fa


def _reexpanded(fields: FieldTable, laurent: Mapping) -> dict[tuple[int, int], LocalFunctional]:
    """``{(r, e): C}`` with ``d = 4 - 2 eps`` re-expanded into the keys (``C(d) eps^e = sum_k C_k eps^(e + k)``); the
    keys sorted, the vanishing ones dropped."""
    acc: dict[tuple[int, int], Expression] = {}
    for (r, e), f in laurent.items():
        expr = f.expr
        parts = _laurent(expr.replace(tn.d, 4 - 2 * _E)) if expr.contains(tn.d) else {0: expr}
        for k, c in parts.items():
            acc[(r, e + k)] = acc.get((r, e + k), Expression.num(0)) + c
    out = {}
    for key in sorted(acc):
        f = LocalFunctional(fields, acc[key])
        if not f.is_zero():
            out[key] = f
    return out


# ---------------------------------------------------------------------------------------------- stable printing
_OCC = S(f"{tn.NS}::occ")
_DV = S(f"{tn.NS}::dv")
_LABEL_HEADS = {tn.HEADS[h].get_name(): tn.HEADS[h] for h in ("lor", "spin", "adj", "fund", "flav")}
_NAMESPACE = re.compile(r"[A-Za-z_][A-Za-z0-9_]*::(?:\{[^}]*\}::)?")


def _numbered(label: Expression, n: int) -> Expression:
    """The label ``label`` (``lor(k)``, ``fund(F, k)``, ...) with the number ``n``."""
    return _LABEL_HEADS[label.get_name()](*list(label)[:-1], Expression.num(n))


def _stable_monomial(fields: FieldTable, m: Monomial) -> tuple[str, Expression]:
    """A form of one monomial (encoded like :mod:`hepkit_renorm.functional`: ``coefficient * occ(..) * dv(..)``) that
    depends on the monomial only, not on its labels, nor on the order of its equal occurrences, nor on the process
    history. The canonical form of :mod:`hepkit_renorm.functional` relabels the dummies with Symbolica's
    ``canonize_tensors``, whose choice follows the order in which the process created its symbols (the same element
    printed with other labels after other work); here every candidate is tried: each order of the occurrences of one
    field (with its Grassmann sign) and of the derivatives of one occurrence fixes the numbers of the labels of the
    occurrences in reading order, every permutation of the remaining labels (inside the coefficient) per space numbers
    them; the least canonical string (Symbolica's, independent of the symbol order for a fixed expression) is kept.
    Returns ``(string, expression)``."""
    occs = m.occurrences
    groups: list[list[int]] = []
    for i, o in enumerate(occs):
        if groups and occs[groups[-1][0]].field == o.field:
            groups[-1].append(i)
        else:
            groups.append([i])
    inner = list({lab.to_canonical_string(): lab for lab in tn.labels_in(m.coefficient)}.values())

    def assign(lab: Expression, table: dict, count: dict) -> None:
        key = lab.to_canonical_string()
        if key not in table:
            space = tn.label_space(lab)
            count[space] = count.get(space, -1) + 1
            table[key] = (lab, _numbered(lab, count[space]))

    best: tuple[str, Expression] | None = None
    for choice in itertools.product(*(itertools.permutations(g) for g in groups)):
        order = [i for g in choice for i in g]
        odd = [i for i in order if fields.odd(occs[i].field)]
        sign = -1 if sum(1 for a, b in itertools.combinations(odd, 2) if a > b) % 2 else 1
        for ders in itertools.product(*(list(itertools.permutations(occs[i].derivatives)) for i in order)):
            base: dict[str, tuple[Expression, Expression]] = {}
            count: dict[str, int] = {}
            for pos, i in enumerate(order):
                for lab in occs[i].slots + ders[pos]:
                    assign(lab, base, count)
            rest: dict[str, list[Expression]] = {}
            for lab in inner:
                if lab.to_canonical_string() not in base:
                    rest.setdefault(tn.label_space(lab), []).append(lab)
            spaces = sorted(rest)
            for perms in itertools.product(*(itertools.permutations(rest[s]) for s in spaces)):
                table, counter = dict(base), dict(count)
                for labs in perms:
                    for lab in labs:
                        assign(lab, table, counter)
                expr = tn.rename(m.coefficient, list(table.values())) * sign
                for pos, i in enumerate(order):
                    o = occs[i]
                    expr = expr * _OCC(
                        pos, field_symbol(o.field), *(table[x.to_canonical_string()][1] for x in o.slots)
                    )
                    for mu in ders[pos]:
                        expr = expr * _DV(pos, table[mu.to_canonical_string()][1])
                key = expr.to_canonical_string()
                if best is None or key < best[0]:
                    best = (key, expr)
    assert best is not None
    return best


def _stable_density(density: Density) -> str:
    """The canonical density string (parsable by :class:`~hepkit_renorm.functional.LocalFunctional`) of ``density``
    with the labels of :func:`_stable_monomial`: its bytes do not depend on the process history (module docstring,
    section "Internal-parameter form")."""
    total = Expression.num(0)
    for m in density.monomials():
        total = total + _stable_monomial(density.fields, m)[1]
    return total.to_canonical_string()


def _stable_origin(text: str, fields: FieldTable) -> str:
    """The ``origin`` of a basis element (a monomial printed by Symbolica, its factors and dummy labels in the order of
    the process's symbols) in a readable form that does not depend on the process history: read back over the fields
    (``occ`` names a field, ``fund`` / ``adj`` a gauge factor, every other head is of the tensor vocabulary), printed
    by :func:`_stable_density` without namespaces. A description without an occurrence (``P(K) - K``) is kept."""
    if "occ(" not in text:
        return text
    source = re.sub(r"\bocc\((\d+),(\w+)", lambda m: f"occ({m[1]},{field_symbol(m[2]).get_name()}", text)
    source = re.sub(r"\b(fund|adj)\((\w+),", lambda m: f"{m[1]}({tn.factor_symbol(m[2]).get_name()},", source)
    density = Density(fields, Expression.parse(source, default_namespace=tn.NS))
    return _NAMESPACE.sub("", _stable_density(density))


# ---------------------------------------------------------------------------------------------- parameter form
@dataclass
class _Group:
    """One flavour group of a store coefficient: the monomials with the flavour structure ``structure`` between the
    start field ``start`` and the end field ``end`` (``None`` without flavour legs), as a flavour-free functional."""

    structure: object | None
    start: str | None
    end: str | None
    functional: LocalFunctional
    orders: dict[str, int]


class _ParameterForm:
    """The internal-parameter form of one writer run (module docstring, section "Internal-parameter form").

    It replaces every counterterm and insertion entry of loop order ``>= 1`` by the same entry written on parameter
    symbols: ``sum_alpha sum_kappa P(<object><l>__<alpha>__<key>[__<kappa>]) (16 pi^2)^-l Q_alpha`` per key (a
    coefficient matrix ``P(i, j)`` on the flavour legs of a flavoured operator), so that the writer's rule assembly
    produces couplings in the parameters with the unit structures of the operators; the parameters carry the exact
    coordinates of the entry on the all-order basis (:meth:`decompose`)."""

    _NS = "hepkit_renorm_output::"

    def __init__(self, writer: _Writer) -> None:
        self.w = writer
        self.model = writer.model
        self.options = writer.options
        self.records_: dict[str, dict] = {}
        self.reverse_: dict[str, tuple[str, str]] = {}
        self.alpha: dict[str, str] = {}  # Symbolica name of a parameter symbol or head -> basis operator
        self.heads: dict[str, str] = {}  # Symbolica name of a coefficient matrix head -> letter key (itself)
        self.letters: dict[str, dict[tuple[int, int], Expression]] = {}
        self.head_orders: dict[str, tuple[tuple[str, int], ...]] = {}
        self.uses: dict[str, list[str]] = {}
        self.objects: dict[str, str] = {}
        self.ghosts: set[int] = {0}
        self.values: list[tuple[Expression, Expression]] = []
        self.head_values: list[tuple[Expression, Expression]] = []
        self.words: dict[str, tuple] = {}
        self._bases = dict(self.options.bases or {})
        self._brst = None
        self._done: dict[str, StoreEntry | None] = {}
        self.value_of: dict[str, Expression] = {}  # Symbolica name of a coefficient parameter -> its closed form
        self.closed: dict[str, Expression] = {}  # the same and the flavour invariants (numerical zero test)
        self._classes: dict[str, set] = {}
        self._expanded: dict[str, dict[tuple[int, int], LocalFunctional]] = {}
        self._points: dict[tuple[str, int], Expression] = {}

    # ------------------------------------------------------------------ bases
    def basis(self, ghost: int):
        """The all-order basis of a ghost number (:attr:`WriterOptions.bases` or computed once)."""
        from .bases import all_order_basis

        if ghost not in self._bases:
            self._bases[ghost] = all_order_basis(self.model, ghost)
        return self._bases[ghost]

    def element(self, ghost: int, name: str):
        basis = self.basis(ghost)
        return basis[basis.index(name)]

    def brst(self):
        from .brst import BRST

        if self._brst is None:
            self._brst = BRST(self.model)
        return self._brst

    # ------------------------------------------------------------------ entries
    def object_of(self, entry: StoreEntry) -> str:
        """``C`` (deltaS, DeltaS), ``E`` (``E<L>``), ``hD`` (``hatDelta<L>``), ``Sq`` (``Sq<L>``) or ``bd`` (``b_d`` of
        an entry of the store: rules from the parameters of that entry)."""
        names = {e.name for e in self.w.store}
        if entry.role is Role.BREAKING and entry.name.startswith("bd_") and entry.name[3:] in names:
            return "bd"
        if entry.role in (Role.CT_SINGULAR, Role.CT_FINITE) and entry.bookkeeping == "":
            return "C"
        if entry.role is Role.CT_FINITE and entry.bookkeeping == "B":
            return "E"
        if entry.role is Role.BREAKING and entry.bookkeeping == "B":
            return "hD"
        if entry.role is Role.BREAKING and entry.bookkeeping == "A" and entry.name.startswith("Sq"):
            return "Sq"
        raise WriterError(
            f"entry {entry.name}: no parameter object for role {entry.role.value}, bookkeeping "
            f"{entry.bookkeeping!r} (the internal-parameter form writes C, E, hD, Sq and b_d entries)"
        )

    def entries(self, entries: Sequence[StoreEntry]) -> list[StoreEntry]:
        """The entries to write: tree entries (loop order 0) unchanged, every other one on parameter symbols."""
        out = []
        for e in entries:
            if e.role is Role.TREE or e.loop_order == 0:
                out.append(e)
                continue
            p = self.parametrised(e)
            if p is not None:
                out.append(p)
        return out

    def parametrised(self, entry: StoreEntry) -> StoreEntry | None:
        if entry.name in self._done:
            return self._done[entry.name]
        obj = self.object_of(entry)
        self.objects[entry.name] = obj
        if obj == "bd":
            source = self.w.store.entry(entry.name[3:])
            src = self.parametrised(source)
            target = self.check_bd(entry, source)
            # b_d of the parametrised source at every one of its keys (d re-expanded: a key of the source that the
            # re-expansion of a d created, or a d in b_d Q_alpha), on the classes of the stored entry at that key
            images = {
                key: LocalFunctional.integrate(self.brst().b_d(f))
                for key, f in (src.laurent.items() if src is not None else ())
            }
            images = _reexpanded(entry.fields, images)
            missing = sorted(set(target) - set(images))
            if missing:
                raise WriterError(f"entry {entry.name}: keys {missing} have no counterpart in {source.name}")
            laurent = {key: self.restricted(image, target[key]) for key, image in images.items() if key in target}
            out = self.entry_like(entry, laurent)
        else:
            ghost = 1 if entry.role is Role.BREAKING else 0
            self.ghosts.add(ghost)
            self.check_keys(entry, obj)
            if ghost == 0:
                self.check_hermitian(entry)
            coords = self.decompose(entry, ghost)
            self.check_stored(entry, coords)
            laurent = {
                key: self.restricted(self.functional(entry, obj, ghost, key, parts), entry)
                for key, parts in coords.items()
            }
            out = self.entry_like(entry, laurent)
        self._done[entry.name] = out
        return out

    def entry_like(self, entry: StoreEntry, laurent: Mapping) -> StoreEntry | None:
        laurent = {k: f for k, f in laurent.items() if not f.is_zero()}
        if not laurent:
            return None
        return StoreEntry(entry.name, entry.loop_order, entry.role, laurent, entry.description, entry.bookkeeping)

    def restricted(self, functional: LocalFunctional, like) -> LocalFunctional:
        """``functional`` on the leg classes of ``like`` (an entry or a functional) only: a class on which the store
        entry vanishes (e.g. by the relations of its coefficients) is not written. With ``basis_rules="complete"``
        every class is kept."""
        if self.options.basis_rules == "complete":
            return functional
        classes = {tuple(sorted(c)) for c in like.leg_classes()}
        keep = [m for m in functional.monomials() if tuple(sorted(m.fields())) in classes]
        return LocalFunctional.integrate(Density.from_monomials(functional.fields, keep))

    def check_bd(self, entry: StoreEntry, source: StoreEntry) -> dict[tuple[int, int], LocalFunctional]:
        """The ``b_d`` entry is ``b_d`` of its source: the two series in ``eps`` (``d = 4 - 2 eps`` re-expanded in both,
        loop-factor units) agree key by key (the package's zero test of the difference). Returns the re-expanded
        ``b_d`` entry (:meth:`expanded`)."""
        from .fingerprint import is_zero

        target = self.expanded(entry)
        image = _reexpanded(
            entry.fields,
            {key: self.in_loop_units(entry, self.brst().b_d(source.coefficient(key))) for key in source.keys},
        )
        zero = LocalFunctional(entry.fields)
        for key in sorted(set(target) | set(image)):
            diff = LocalFunctional.integrate(target.get(key, zero) - image.get(key, zero))
            if not is_zero(self.model, self.numeric(diff)):
                raise WriterError(
                    f"entry {entry.name}: the coefficient of eta^{key[0]} eps^{key[1]} (d = 4 - 2 eps re-expanded) is "
                    f"not that of b_d {source.name}; it cannot be written through the parameters of {source.name}"
                )
        return target

    def check_keys(self, entry: StoreEntry, obj: str) -> None:
        """``deltaS<l>`` and ``DeltaS<l>`` share the object ``C``: after ``d`` is re-expanded the singular entry has keys
        ``e < 0`` only and the finite entry ``e >= 0`` only (``C<l>__<alpha>__e0`` is the parameter of ``DeltaS<l>``)."""
        if obj != "C":
            return
        singular = entry.role is Role.CT_SINGULAR
        bad = [k for k in self.expanded(entry) if (k[1] >= 0) == singular]
        if bad:
            what = "poles only (e < 0)" if singular else "no pole (e >= 0)"
            raise WriterError(
                f"entry {entry.name}: keys {bad} after d = 4 - 2 eps is re-expanded; the internal-parameter form "
                f"writes the {entry.role.value} entry of loop order {entry.loop_order} with {what}, the parameters "
                f"C{entry.loop_order}__<alpha>__<key> of deltaS{entry.loop_order} and DeltaS{entry.loop_order} are "
                "told apart by the key (write this store with coefficient_parameters=False, or move the part to the "
                "other entry)"
            )

    def check_hermitian(self, entry: StoreEntry) -> None:
        """A ghost-number-0 entry is hermitian key by key: its coordinates on the hermitian basis are real and its
        ``"self"`` coefficient matrices hermitian (the writer declares them so and writes the transposed component of a
        ``"self"`` matrix as the conjugate). Refused otherwise, naming the classes and their operators."""
        from .fingerprint import is_zero

        for key in entry.keys:
            c = self.numeric(entry.coefficient(key))
            diff = LocalFunctional.integrate(c - c.conjugate())
            if is_zero(self.model, diff):
                continue
            bad = []
            for cls in diff.leg_classes():
                keep = [m for m in diff.monomials() if sorted(m.fields()) == sorted(cls)]
                part = LocalFunctional.integrate(Density.from_monomials(diff.fields, keep))
                if not is_zero(self.model, part):
                    bad.append(tuple(cls))
            classes = {tuple(sorted(c)) for c in bad}
            ops = sorted(el.name for el in self.basis(0) if any(tuple(sorted(c)) in classes for c in el.classes))
            raise WriterError(
                f"entry {entry.name}, key {key}: the coefficient is not hermitian on the classes {bad} (operators "
                f"{ops}); a ghost-number-0 entry has real coordinates and hermitian 'self' matrices"
            )

    def check_stored(self, entry: StoreEntry, coords: Mapping) -> None:
        """``StoreEntry.coefficients``, when present, equal the writer's coordinates (MODEL_REPRESENTATION 5.3)."""
        if entry.coefficients is None:
            return
        if self.model.generations > 1:
            raise WriterError(
                f"entry {entry.name}: a stored decomposition of a flavoured entry (no component "
                "convention for StoreEntry.coefficients yet)"
            )
        if set(entry.coefficients) != set(coords):
            raise WriterError(
                f"entry {entry.name}: stored decomposition keys {sorted(entry.coefficients)} differ "
                f"from the computed {sorted(coords)}"
            )
        for key, parts in coords.items():
            mine: dict[str, Expression] = {}
            for (alpha, _, _), v in parts.items():
                mine[alpha] = mine.get(alpha, Expression.num(0)) + v
            stored = entry.coefficients[key]
            for alpha in set(mine) | set(stored):
                d = (mine.get(alpha, Expression.num(0)) - stored.get(alpha, Expression.num(0))).expand()
                if d != Expression.num(0):
                    raise WriterError(
                        f"entry {entry.name}, key {key}: the stored coordinate of {alpha} differs from the writer's"
                    )

    # ------------------------------------------------------------------ decomposition
    def in_loop_units(self, entry: StoreEntry, f: Density) -> LocalFunctional:
        """``f`` times ``(16 pi^2)^l`` (``l`` the loop order of ``entry``), the writer's substitutions applied."""
        scale = (Expression.num(16) * Expression.PI**2) ** entry.loop_order
        return LocalFunctional(entry.fields, _substitute(f.expr * scale, self.w.subs))

    def expanded(self, entry: StoreEntry) -> dict[tuple[int, int], LocalFunctional]:
        """The coefficients with ``d = 4 - 2 eps`` re-expanded into the keys, in loop-factor units, the writer's
        substitutions applied (computed once per entry)."""
        if entry.name not in self._expanded:
            self._expanded[entry.name] = _reexpanded(
                entry.fields, {key: self.in_loop_units(entry, f) for key, f in entry.laurent.items()}
            )
        return self._expanded[entry.name]

    def decompose(self, entry: StoreEntry, ghost: int) -> dict[tuple[int, int], dict[tuple, Expression]]:
        """``{key: {(alpha, component, kappa): coefficient}}``: the exact coordinates of every key of ``entry`` on the
        basis of ghost number ``ghost`` in loop-factor units, per flavour component of the operator (``()`` without
        flavour legs; ``"self"``: ``i <= j``) and coupling-order class ``kappa``; closed forms in the external
        parameters and the flavour invariants (:meth:`word_value`)."""
        out = {}
        if entry.bookkeeping == "B" and entry.vertex and any(k[1] != 0 for k in self.expanded(entry)):
            raise WriterError(
                f"entry {entry.name}: a bookkeeping-B* remainder has keys (n, 0) only after d = 4 - 2 "
                "eps is re-expanded"
            )
        for key, f in self.expanded(entry).items():
            parts: dict[tuple, Expression] = {}
            for group in self.groups(entry, f, ghost):
                coords = self.solve(entry, key, group.functional, ghost)
                for alpha, terms in coords.items():
                    el = self.element(ghost, alpha)
                    for comp in self.basis(ghost).components(el):
                        value = self.group_value(group, el, comp)
                        if value == Expression.num(0):
                            continue
                        for scalar, number in terms:
                            kappa = dict(group.orders)
                            for o, m in _orders_of(scalar, self.w.table).items():
                                kappa[o] = kappa.get(o, 0) + m
                            k = (alpha, comp, tuple(sorted((o, m) for o, m in kappa.items() if m)))
                            parts[k] = parts.get(k, Expression.num(0)) + number * scalar * value
            out[key] = {k: v.expand() for k, v in parts.items() if v.expand() != Expression.num(0)}
        return out

    def groups(self, entry: StoreEntry, functional: LocalFunctional, ghost: int) -> list[_Group]:
        """The flavour groups of a coefficient on the flavour-free model of the basis (one group without flavour)."""
        from .flavour import FlavourAlgebra, flavour_role

        free = self.basis(ghost).free
        model = self.model
        if model.generations == 1 or not model.flavour_matrices:
            return [_Group(None, None, None, LocalFunctional(free.fields, functional.expr), {})]
        algebra = FlavourAlgebra(model)
        found: dict[tuple, tuple] = {}
        for m in functional.monomials():
            roles = [(flavour_role(model, o.field), o) for o in m.occurrences]
            starts = [o for r, o in roles if r == "start"]
            ends = [o for r, o in roles if r == "end"]
            if len(starts) > 1 or len(ends) > 1:
                raise WriterError(
                    f"entry {entry.name}: a monomial with {len(starts) + len(ends)} flavoured legs (the "
                    "parameter form writes at most one start and one end leg)"
                )
            occs = tuple(Occurrence(o.field, o.slots[:-1] if r else o.slots, o.derivatives) for r, o in roles)
            for flav, rest in split_flavour(m.coefficient.expand()):
                st, loops = algebra.structure(flav, [o.slots[-1] for o in starts], [o.slots[-1] for o in ends])
                key = (str(st), starts[0].field if starts else None, ends[0].field if ends else None)
                if key not in found:
                    orders: dict[str, int] = {}
                    for word in [w for _, w, _ in st.chains] + list(st.traces):
                        for name, _ in word:
                            o = _parameter_order(model, self.options, name)
                            if o is not None:
                                orders[o] = orders.get(o, 0) + 1
                    found[key] = (st, orders, [])
                found[key][2].append(Monomial(rest * Expression.num(model.generations) ** loops, occs))
        return [
            _Group(st, k[1], k[2], LocalFunctional.integrate(Density.from_monomials(free.fields, monos)), orders)
            for k, (st, orders, monos) in found.items()
        ]

    def solve(
        self,
        entry: StoreEntry,
        key,
        functional: LocalFunctional,
        ghost: int,
    ) -> dict[str, list[tuple[Expression, Expression]]]:
        """``{alpha: [(parameter monomial, exact number)]}`` with ``functional = sum alpha (sum number * monomial)
        Q_alpha``: one coupling-free functional per monomial in the parameters, exact coordinates by
        :meth:`hepkit_renorm.bases.AllOrderBasis.change_of_basis`, then the zero test of the difference (every class,
        dimensions 4 to 10)."""
        from .bases import external_classes
        from .fingerprint import is_zero
        from .linalg import InconsistentSystemError

        basis = self.basis(ghost)
        free = basis.free
        groups: dict[str, list] = {}
        for term in _terms_of(functional.expr):
            scalar, rest = Expression.num(1), Expression.num(1)
            for fa in _factor_list(term) if term.get_type() == AtomType.Mul else [term]:
                b = _base(fa)
                if b.get_type() == AtomType.Var and fa.get_type() in (AtomType.Var, AtomType.Pow):
                    scalar = scalar * fa
                else:
                    rest = rest * fa
            for bad in (_E, EVANESCENT_TAG, tn.d, Expression.PI):
                if scalar.contains(bad):
                    raise WriterError(
                        f"entry {entry.name}, key {key}: a coefficient contains {bad} after the loop "
                        "factor is taken out (it must be a polynomial in the parameters)"
                    )
            groups.setdefault(scalar.to_canonical_string(), [scalar, Expression.num(0)])[1] += rest
        if not groups:
            return {}
        classes = external_classes(free, functional)
        sub = basis.restrict(classes)
        try:
            if not len(sub):
                raise InconsistentSystemError([0])
            matrix = sub.change_of_basis([LocalFunctional(free.fields, rest) for _, rest in groups.values()])
        except InconsistentSystemError as err:
            raise WriterError(
                f"entry {entry.name}, key {key}: the coefficient is not in the span of the all-order "
                f"basis of ghost number {ghost} on its classes {classes}"
            ) from err
        coords: dict[str, list[tuple[Expression, Expression]]] = {}
        total = Density(free.fields)
        remainder = entry.bookkeeping == "B" and entry.vertex
        for g, (scalar, _) in enumerate(groups.values()):
            for a, el in enumerate(sub):
                re, im = matrix[g, a]
                if re == 0 and im == 0:
                    continue
                if remainder and el.functional.expr.contains(tn.d):
                    raise WriterError(
                        f"entry {entry.name}: the basis operator {el.name} has an explicit d (its unit rule has an "
                        "eps^j, j != 0: an untagged eps in a bookkeeping-B* coupling)"
                    )
                number = (
                    Expression.num(re.numerator) / re.denominator + tn.I * Expression.num(im.numerator) / im.denominator
                )
                coords.setdefault(el.name, []).append((scalar, number))
                total = total + el.functional.scale(number * scalar)
        difference = self.numeric(LocalFunctional.integrate(functional - total))
        if not is_zero(free, difference, dimensions=(4, 6, 8, 10)):
            raise WriterError(
                f"entry {entry.name}, key {key}: the coordinates on the all-order basis do not "
                "reproduce the coefficient (zero test of the difference failed)"
            )
        return coords

    # ------------------------------------------------------------------ flavour
    def group_value(self, group: _Group, el, comp: tuple[int, ...]) -> Expression:
        """The value of a flavour group at the component ``comp`` (1-based, in the order of the operator's flavour
        legs): the product of its traces and of its chain between the components of its start and end legs."""
        st = group.structure
        if st is None:
            return Expression.num(1)
        value = Expression.num(1)
        for word in st.traces:
            value = value * self.trace_value(word)
        if not el.flavour_legs:
            if st.chains:
                raise WriterError(f"operator {el.name}: a flavour chain on an operator without flavour legs")
            return value
        table = self.model.fields

        def position(field_: str) -> int:
            return _leg_position(table, el.flavour_legs, field_)

        if not st.chains or group.start is None or group.end is None:
            raise WriterError(f"operator {el.name}: a flavour group without a chain between its flavour legs")
        ((_, word, _),) = st.chains
        start, end = comp[position(group.start)] - 1, comp[position(group.end)] - 1
        return value * self.word_value(word, start, end)

    def letter_value(self, letter, i: int, j: int) -> Expression:
        """``[y]_ij`` or ``[y^dagger]_ij = conj(y_ji)`` (0-based) in writer symbols."""
        name, dagger = letter
        if not dagger:
            return self.w.letter(name, False, i, j)
        real = self.model.parameters[name].real and self.options.mass_basis is None
        return self.w.letter(name, not real, j, i)

    def token(self, word) -> str:
        tok = "".join(n.replace("_", "") + ("H" if dg else "") for n, dg in word)
        if self.words.setdefault(tok, tuple(word)) != tuple(word):
            raise WriterError(f"the flavour words {self.words[tok]} and {word} have the same name token {tok!r}")
        return tok

    def word_value(self, word, i: int, j: int) -> Expression:
        """``[W]_ij`` (0-based): a delta for the empty word, the letter for one letter, else the flavour invariant
        ``F__<word>__<i>_<j> = sum_k F__<word without its last letter>__<i>_<k> [last letter]_kj`` (defined once)."""
        if not word:
            return Expression.num(1 if i == j else 0)
        if len(word) == 1:
            return self.letter_value(word[0], i, j)
        name = f"F__{self.token(word)}__{i + 1}_{j + 1}"
        n = self.model.generations
        if name not in self.records_:
            expr = sum(
                (self.word_value(word[:-1], i, k) * self.letter_value(word[-1], k, j) for k in range(n)),
                Expression.num(0),
            )
            self.declare(name, expr.expand(), "complex", "flavour_invariant", self.token(word))
        return S(self._NS + name)

    def trace_value(self, word) -> Expression:
        name = f"F__Tr_{self.token(word)}"
        if name not in self.records_:
            n = self.model.generations
            expr = sum((self.word_value(word, a, a) for a in range(n)), Expression.num(0))
            self.declare(name, expr.expand(), "complex", "flavour_invariant", "Tr " + self.token(word))
        return S(self._NS + name)

    # ------------------------------------------------------------------ parameters
    def declare(
        self,
        name: str,
        expr: Expression | None,
        ptype: str,
        kind: str,
        ref: str,
        orders: tuple[tuple[str, int], ...] = (),
        text: str | None = None,
    ) -> Expression:
        """An internal parameter ``name`` (record, symbol in the writer's table, reverse-map entry); its symbol."""
        if name in self.records_:
            raise WriterError(f"the parameter name {name} of {ref} is not unique: it names {self.reverse_[name][1]}")
        clash = [s.ref for s in self.w.table.values() if s.ufo == name]
        if clash:
            raise WriterError(f"the parameter name {name} of {ref} is not unique: it names the model's {clash[0]}")
        sym = S(self._NS + name)
        if kind in ("coefficient", "flavour_invariant", "coefficient_total"):
            self.w.table[sym.get_name()] = _Symbol(name, kind, ref, None, orders)
        if text is None:
            text = self.w.scalar_string(expr) if expr is not None else None
        if kind == "coefficient" and expr is not None:
            self.value_of[sym.get_name()] = expr
        if kind in ("coefficient", "flavour_invariant") and expr is not None:
            self.closed[sym.get_name()] = expr
        self.records_[name] = {
            "name": name,
            "lhablock": None,
            "lhacode": None,
            "nature": "internal",
            "parameter_type": ptype,
            "value": None,
            "expression": text,
        }
        self.reverse_[name] = (kind, ref)
        return sym

    def functional(self, entry: StoreEntry, obj: str, ghost: int, key, parts: Mapping) -> LocalFunctional:
        """The coefficient of ``key`` on parameter symbols (class docstring); declares the parameters."""
        order = entry.loop_order
        basis = self.basis(ghost)
        by_alpha: dict[str, dict[tuple, dict[tuple, Expression]]] = {}
        for (alpha, comp, kappa), v in parts.items():
            by_alpha.setdefault(alpha, {}).setdefault(kappa, {})[comp] = v
        if self.options.basis_rules == "complete":  # decision D23 (b): every operator, zero where not populated
            for el in basis:
                if el.name not in by_alpha:
                    by_alpha[el.name] = {(): {c: Expression.num(0) for c in basis.components(el)}}
        total = Density(self.model.fields)
        ptype_scalar = "complex" if ghost else "real"
        for alpha in sorted(by_alpha):
            el = self.element(ghost, alpha)
            kappas = by_alpha[alpha]
            base = f"{obj}{order}__{_alpha_token(alpha)}__{_key_token(key)}"
            flavoured = bool(el.flavour_legs) and self.model.generations > 1
            ptype = ptype_scalar if not flavoured else ("real" if el.hermiticity == "pair" else "complex")
            parts_by_comp: dict[tuple, list[str]] = {}
            for kappa in sorted(kappas):
                name = base if len(kappas) == 1 else f"{base}__{_kappa_token(kappa)}"
                ref = f"{obj}{order}:{alpha}:{_key_token(key)}" + (
                    "" if len(kappas) == 1 else f":{_kappa_token(kappa)}"
                )
                comps = kappas[kappa]
                if not flavoured:
                    sym = self.declare(name, comps[()], ptype, "coefficient", ref, kappa)
                    self.alpha[sym.get_name()] = alpha
                    self.values.append((sym, self.random(sym.get_name())))
                    total = total + self.lift(el, sym, ghost)
                    parts_by_comp.setdefault((), []).append(name)
                else:
                    head = S(self._NS + name)
                    letters: dict[tuple[int, int], Expression] = {}
                    for comp in sorted(comps):
                        cname = f"{name}__f{comp[0]}_{comp[1]}"
                        csym = self.declare(cname, comps[comp], ptype, "coefficient", f"{ref}:f{comp[0]}_{comp[1]}")
                        letters[(comp[0] - 1, comp[1] - 1)] = csym
                        if el.hermiticity == "self" and comp[0] != comp[1]:
                            conj = S(self._NS + "conj__" + cname)
                            self.w.table[conj.get_name()] = _Symbol(
                                f"complexconjugate({cname})", "conjugate", f"{ref}:f{comp[0]}_{comp[1]}", None
                            )
                            letters[(comp[1] - 1, comp[0] - 1)] = conj
                        parts_by_comp.setdefault(comp, []).append(cname)
                    self.heads[head.get_name()] = head.get_name()
                    self.letters[head.get_name()] = letters
                    self.head_orders[head.get_name()] = kappa
                    self.alpha[head.get_name()] = alpha
                    self.head_values.append((head, self.random(head.get_name())))
                    total = total + self.lift(el, head, ghost)
                self.uses.setdefault(alpha, []).append(name)
            if len(kappas) > 1:
                for comp, names in sorted(parts_by_comp.items()):
                    suffix = f"__f{comp[0]}_{comp[1]}" if comp else ""
                    ref = f"{obj}{order}:{alpha}:{_key_token(key)}:total" + (f":f{comp[0]}_{comp[1]}" if comp else "")
                    self.declare(f"{base}__total{suffix}", None, ptype, "coefficient_total", ref, text="+".join(names))
        scale = (Expression.num(16) * Expression.PI**2) ** (-order)
        return LocalFunctional.integrate(total.scale(scale))

    def random(self, name: str) -> Expression:
        digest = hashlib.sha256(repr((name, self.options.seed)).encode()).digest()
        return Expression.num(2 + int.from_bytes(digest[:3], "little"))

    def lift(self, el, coefficient: Expression, ghost: int) -> Density:
        """``coefficient * Q_alpha`` on the model's fields: for a flavoured operator in a model with several
        generations, ``coefficient`` is a matrix head applied to the flavour labels of the occurrences of its two
        flavour legs (a leg and its conjugate field share the index)."""
        from .flavour import flavour_role

        model = self.model
        if model.generations == 1 or not model.flavour_matrices:
            if el.functional.fields is model.fields:
                return el.functional.scale(coefficient)
        table = model.fields
        out = []
        for m in el.functional.monomials():
            labels = []
            occs = []
            for o in m.occurrences:
                if flavour_role(model, o.field) is None:
                    occs.append(Occurrence(o.field, o.slots, o.derivatives))
                    continue
                if not el.flavour_legs:
                    raise WriterError(f"operator {el.name}: a flavoured occurrence of {o.field} but no flavour legs")
                position = _leg_position(table, el.flavour_legs, o.field)
                lab = table[o.field].slots[-1].space.label(9_100_000 + position)
                labels.append((position, lab))
                occs.append(Occurrence(o.field, o.slots + (lab,), o.derivatives))
            c = m.coefficient
            if el.flavour_legs:
                if sorted(p for p, _ in labels) != [0, 1]:
                    raise WriterError(f"operator {el.name}: a monomial without one occurrence per flavour leg")
                at = dict(labels)
                c = c * coefficient(at[0], at[1])
            else:
                c = c * coefficient
            out.append(Monomial(c, tuple(occs)))
        return Density.from_monomials(table, out)

    # ------------------------------------------------------------------ the writer's hooks
    def marker(self, entry: StoreEntry) -> str | None:
        """The coupling-kind marker order of an entry (``BDPOLE``: ``b_d`` of a pole entry; ``REMB``: a B*
        remainder; ``SQ``: a quadratic piece), ``None`` for the others."""
        on = self.options.orders
        obj = self.objects.get(entry.name)
        if obj == "bd" and any(e < 0 for _, e in entry.keys):
            return on.bd_pole
        if obj in ("E", "hD"):
            return on.remainder
        if obj == "Sq":
            return on.quadratic
        return None

    def parameter_of(self, term: Expression) -> str | None:
        for fa in _factor_list(term) if term.get_type() == AtomType.Mul else [term]:
            b = _base(fa)
            if b.get_type() in (AtomType.Var, AtomType.Fn) and b.get_name() in self.alpha:
                return b.get_name()
        return None

    def living(self, entry: StoreEntry, value: Expression, group_labels) -> Expression:
        """A rule value without the parts of the operators whose unit rule vanishes by the Lie algebra; a B*
        remainder whose operator has an explicit ``d`` (an untagged ``eps``) is refused."""
        parts: dict[str | None, Expression] = {}
        for term in _terms_of(value.expand()):
            key = self.parameter_of(term)
            parts[key] = parts.get(key, Expression.num(0)) + term
        out = Expression.num(0)
        for key, part in parts.items():
            if key is None:
                out = out + part
                continue
            if entry.bookkeeping == "B" and part.contains(tn.d):
                raise WriterError(
                    f"entry {entry.name}: the unit rule of the basis operator {self.alpha[key]} has an "
                    "explicit d (an eps in a bookkeeping-B* coupling)"
                )
            if not self.model.vanishes_modulo_group(part, group_labels, default_field()):
                out = out + part
        return out

    def numeric(self, value):
        """A rule value (or a functional) with every parameter symbol, coefficient matrix and symbol that is not a
        model parameter (``pi``, the regulators, named constants, user symbols) replaced by a fixed integer (zero
        tests, Schwartz-Zippel; the fingerprints have values for the model parameters only)."""
        if isinstance(value, LocalFunctional):
            return LocalFunctional(value.fields, self.numeric(value.expr))
        for sym, val in self.w.symbol_values:
            value = value.replace(sym, val)
        for sym, val in self.values:
            value = value.replace(sym, val)
        for head, val in self.head_values:
            value = value.replace(head(_w["s"], _w["t"]), val)
        return value

    def records(self) -> list[dict]:
        return list(self.records_.values())

    def vanishes(self, couplings: Iterable[Expression]) -> bool:
        """True if every coupling of a rule vanishes once its coefficient parameters take their closed forms (a piece of
        a rule that cancels between operators at the computed coefficients, e.g. by the relations of an invariant
        counterterm, is not written). With coefficient matrices (several generations) the components, their
        conjugates and the flavour invariants are not independent symbols: such a coupling is evaluated exactly at two
        random points (:meth:`at_point`) instead."""
        for expr in couplings:
            value = expr
            for sym in expr.get_all_symbols():
                if sym.get_name() in self.value_of:
                    value = value.replace(sym, self.value_of[sym.get_name()])
            if value.expand() == Expression.num(0):
                continue
            if not self.letters or any(self.at_point(expr, point) != Expression.num(0) for point in (0, 1)):
                return False
        return True

    def point_value(self, name: str, point: int) -> Expression:
        """The exact value of a writer symbol at the random point ``point``: a coefficient or flavour invariant from its
        closed form, a conjugate (``complexconjugate(X)``) the conjugate of ``X``, a real parameter (a real model
        parameter, a real matrix's entry, a regulator, a constant) a random integer, every other symbol (complex
        parameters and matrix entries, mixing parameters) a random Gaussian integer."""
        key = (name, point)
        if key not in self._points:
            sym = self.w.table.get(name)
            if name in self.closed:
                value = self.at_point(self.closed[name], point)
            elif sym is not None and sym.kind == "conjugate":
                inner = sym.ufo[len("complexconjugate(") : -1]
                partner = next(n for n, t in self.w.table.items() if t.ufo == inner and t.kind != "conjugate")
                re_, im = complex_rational(self.point_value(partner, point))
                value = (
                    Expression.num(re_.numerator) / re_.denominator
                    - tn.I * Expression.num(im.numerator) / im.denominator
                )
            else:
                digest = hashlib.sha256(repr((name, point, self.options.seed)).encode()).digest()
                re_ = 1 + int.from_bytes(digest[:4], "little") % 2**24
                im = 1 + int.from_bytes(digest[4:8], "little") % 2**24
                real = sym is not None and (
                    sym.kind in ("coupling", "gauge_parameter", "regulator", "constant", "symbol", "named_constant")
                    or sym.kind == "mass_basis_eigenvalue"
                    or (sym.kind == "parameter" and self.model.parameters[sym.ref].real)
                    or (sym.kind == "matrix_entry" and self.model.parameters[sym.ref.split("(")[0]].real)
                )
                value = Expression.num(re_) if real else Expression.num(re_) + tn.I * im
            self._points[key] = value
        return self._points[key]

    def at_point(self, expr: Expression, point: int) -> Expression:
        """``expr`` (a coupling or a closed form in writer symbols) evaluated exactly at the random point ``point``
        (:meth:`point_value`)."""
        reps = [Replacement(sym, self.point_value(sym.get_name(), point)) for sym in expr.get_all_symbols()]
        return (expr.replace_multiple(reps) if reps else expr).expand()

    def reverse(self) -> dict[str, tuple[str, str]]:
        return dict(self.reverse_)

    def table(self, entry: StoreEntry) -> dict[str, dict[str, str]]:
        """The coefficient table of an auxiliary entry: ``{alpha: {<key>[__f<i>_<j>]: expression}}``."""
        ghost = 1 if entry.role is Role.BREAKING else 0
        if entry.bookkeeping == "B":
            # an auxiliary entry of a B* remainder (deltaS<L>_eta, Lambda<L>) is, like the remainder, a functional of
            # src_A~ = src_A + d agh stored through its classes without an antighost leg (GENERAL_BOOKKEEPING 2.2),
            # while every basis element carries its antighost image: its coordinates are those of the continuation
            entry = self.w.continued(entry)
        out: dict[str, dict[str, str]] = {}
        for key, parts in self.decompose(entry, ghost).items():
            summed: dict[tuple, Expression] = {}
            for (alpha, comp, _), v in parts.items():
                summed[(alpha, comp)] = summed.get((alpha, comp), Expression.num(0)) + v
            for (alpha, comp), v in sorted(summed.items()):
                suffix = f"__f{comp[0]}_{comp[1]}" if comp else ""
                out.setdefault(alpha, {})[_key_token(key) + suffix] = self.w.scalar_string(v.expand())
        return out

    def extension(self) -> dict:
        """``basis`` (the complete basis of every ghost number written, with the parameters of each operator and the
        tree-level coordinates of ``S_0``) and ``lagrangian``."""
        basis = {}
        tree, untreed = self.tree_coefficients()
        flavoured = self.model.generations > 1
        for ghost in sorted(self.ghosts):
            for el in self.basis(ghost):
                if el.name in basis:
                    raise WriterError(f"the basis name {el.name} is not unique")
                rec = {
                    "ghost_number": ghost,
                    "form": el.form,
                    "leg_class": list(el.leg_class),
                    "classes": [list(c) for c in el.classes],
                    "sterile": list(el.sterile),
                    "flavour_legs": list(el.flavour_legs),
                    "hermitian": el.hermiticity,
                    "degree": el.degree,
                    "kind": el.kind,
                    "definition": _stable_density(el.functional),
                    "origin": _stable_origin(el.origin, el.functional.fields),
                    "digest": el.digest,
                    "parameters": sorted(self.uses.get(el.name, [])),
                }
                if ghost == 0 and not flavoured:
                    rec["tree_coefficient"] = tree.get(el.name)
                basis[el.name] = rec
        lagrangian = {
            "formula": "S_ren = S_0 + sum_{l >= 1} (1/(16 pi^2))^l sum_alpha [sum_(r, e) eta^r eps^e "
            "P(<object><l>__<alpha>__<key>)] Q_alpha",
            "objects": {
                "C": "deltaS^(l) (e < 0) and DeltaS^(l) (e = 0): the action",
                "E": "E*^(l), bookkeeping B*, insertion model only",
                "hD": "hatDelta*^(l), bookkeeping B*, insertion model only",
                "Sq": "[S_q(C)]^(l), bookkeeping A: closed forms in the external parameters, not bilinears in the C "
                "parameters of the lower orders",
            },
            "keys": "em<k>: eps^-k; e0: eps^0; t<n>e0: eta^n (B* remainders); an auxiliary table uses t<r>em<k>",
            "units": "the coefficients are in loop-factor units: the couplings carry i (1/(16 pi^2))^l and the powers "
            "of eps and eta",
            "parts": "a coefficient that spans several coupling-order classes is the sum of its parts "
            "<...>__<kappa>, which the couplings use; <...>__total is their sum and no coupling uses it: "
            "to switch one Q_alpha at one order off, override its parts; the Sq<l> parameters are closed forms "
            "that do not follow such an override of C<L>, L < l (override the Sq<l> parts as well)",
            "flavour": "<...>__f<i>_<j>: the component of the coefficient matrix on the flavour legs of Q_alpha "
            "(hermitian 'self': i <= j, the transposed component is its complexconjugate; 'pair': two "
            "real matrices, every i, j; ghost number 1: complex)",
            "bd": "b_d deltaS<l>, b_d DeltaS<l> (bookkeeping A) use the parameters of deltaS<l>, DeltaS<l> with the "
            "unit rules of b_d Q_alpha",
            "tree": "tree_coefficient: the coordinate of S_0 (physical chirality projected) on each ghost-number-0 "
            "operator; S_0 keeps its own couplings in the vertex rules"
            if not flavoured
            else "tree_coefficient: not written for a model with several generations (the coordinates of S_0 would "
            "be flavour matrices on the operators' flavour legs; not implemented); S_0 keeps its own couplings in the "
            "vertex rules",
        }
        if untreed:
            lagrangian["tree_not_in_basis"] = untreed
        return {"basis": basis, "lagrangian": lagrangian}

    def tree_coefficients(self) -> tuple[dict[str, str], list[list[str]]]:
        """The coordinates of ``S_0`` on the four-dimensional and hatted elements of the ghost-number-0 basis
        (MODEL_REPRESENTATION 2.5, "Order 0"), per class unit (a class and its conjugate), every element of a unit
        (``"(0)"`` where ``S_0`` has no coordinate; the antighost terms of ``S_0`` go with the class of the gauge
        source, as in ``rhotilde``); the gauge fixing and the sterile partners are outside the basis: a fermion leg is
        projected on its physical chirality first. Also the units whose part of
        ``S_0`` is not in the span of the basis after the projection (their elements have no tree coefficient)."""
        from .bases import external_classes
        from .linalg import InconsistentSystemError

        if self.model.generations > 1:
            return {}, []
        tree = self.w.store.tree_action()
        if not len(tree):
            return {}, []
        basis = self.basis(0)
        free = basis.free
        known = {c for el in basis for c in el.classes}
        units: dict[tuple, list] = {}
        for el in basis:
            units.setdefault(tuple(sorted(el.classes)), []).append(el)
        tree = LocalFunctional(free.fields, _substitute(tree.expr, self.w.subs))
        table = free.fields

        def unit_field(name: str) -> str:
            # the antighost terms of S_0 belong to the class of the gauge source (rhotilde = rho + d omegabar)
            info = table[name]
            if info.kind == "antighost" and info.factor is not None and table[info.factor].source is not None:
                return table[info.factor].source
            return name

        by_class: dict[tuple, list] = {}
        for m in tree.monomials():
            by_class.setdefault(tuple(sorted(unit_field(f) for f in m.fields())), []).append(m)
        out: dict[str, str] = {}
        failed: list[list[str]] = []
        for unit, elements in units.items():
            monos = [m for c in unit for m in by_class.get(tuple(sorted(c)), [])]
            coords: dict = {}
            if monos:
                part = LocalFunctional.integrate(Density.from_monomials(free.fields, self.physical(monos)))
                if not part.is_zero():
                    try:
                        if not set(external_classes(free, part)) <= known:
                            raise InconsistentSystemError([0])
                        coords = self.solve(StoreEntry("S0", 0, Role.TREE, {0: part}), (0, 0), part, 0)
                    except (WriterError, InconsistentSystemError):
                        failed.append([" ".join(c) for c in unit])
                        continue
            for el in elements:
                value = sum((n * s for s, n in coords.get(el.name, [])), Expression.num(0)).expand()
                out[el.name] = self.w.scalar_string(value)
        return out, failed

    def physical(self, monos: Sequence[Monomial]) -> list[Monomial]:
        """Monomials with every chiral fermion leg projected on its physical chirality (``P psi`` for a column
        spinor, ``psibar P'`` for a row spinor)."""
        table = self.model.fields
        out = []
        for m in monos:
            c = m.coefficient
            occs = []
            for k, o in enumerate(m.occurrences):
                info = table[o.field]
                spin = [j for j, s in enumerate(info.slots) if s.space.kind == "spinor"]
                if info.kind not in ("fermion", "fermion_bar") or info.chirality not in ("L", "R") or not spin:
                    occs.append(o)
                    continue
                j = spin[0]
                old = o.slots[j]
                new = info.slots[j].space.label(9_200_000 + k)
                left = info.chirality == "L"
                if info.kind == "fermion":
                    c = c * (tn.PL if left else tn.PR)(old, new)
                else:
                    c = c * (tn.PR if left else tn.PL)(new, old)
                occs.append(Occurrence(o.field, o.slots[:j] + (new,) + o.slots[j + 1 :], o.derivatives))
            out.append(Monomial(c, tuple(occs)))
        return out


def write_model(model: Model, store: OrderStore, options: WriterOptions | None = None) -> WrittenModel:
    """Write the entries of ``store`` (up to ``options.max_loop_order``) as a HepKIT JSON model (module
    docstring) with its reverse map."""
    return _Writer(model, store, options or WriterOptions()).run()


def insertion_model(model: Model, store: OrderStore, options: WriterOptions | None = None) -> WrittenModel:
    """The bookkeeping-B* insertion model of ``store`` (section "Two files"): the renormalised model of
    :func:`write_model` with ``options`` plus the remainders ``E<L>``, ``hatDelta<L>`` (store entries of bookkeeping
    ``"B"`` that are vertices), each its own operator per loop order; named ``<name>_bstar_insertions``. Not a
    physical model: it is the model the graphs of the higher orders are generated from."""
    options = options or WriterOptions()
    name = (options.name or f"{model.name}_bmhv") + "_bstar_insertions"
    return write_model(model, store, replace(options, insertion_model=True, name=name))


def tree_model(model: Model, options: WriterOptions | None = None, brst=None) -> WrittenModel:
    """The tree-level regularised model: ``S_0`` (with gauge fixing, ghosts and sources) and ``Delta_1`` of
    :func:`hepkit_renorm.store.tree_store`, in Feynman gauge (``xi = 1``) unless ``options`` say otherwise."""
    if options is None:
        xi = model.gauge_fixing.xi
        subs = {xi.get_name().split("::")[-1]: 1} if xi.get_type() == AtomType.Var else {}
        options = WriterOptions(substitutions=subs)
    return write_model(model, tree_store(model, brst), options)
