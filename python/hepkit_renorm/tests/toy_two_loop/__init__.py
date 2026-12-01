"""The two-loop toy of report 02_method sec:m-beyond as a package fixture: the model and its order store
(:mod:`toy_two_loop.model`), the exact oracle run at test time (:mod:`toy_two_loop.oracle`), the order-1 entries, the
oracle's numbers and the absolute constants (``test_toy_order1.py``) and the order-2 graph sets
(``test_toy_generation.py``).

Conventions (the one place)
===========================
The units are the package's definitions (cited modules). Every constant below is asserted by an absolute test of
``test_toy_order1.py`` (exact complex rationals at three coupling sets, not ratios), except where marked [derived]
(argued, not computed by the package) or [read] (read in another code base, not run here).

Package units
-------------
A graph ``G`` with ``L`` loops (Feynman rules ``i V``, propagators ``i / q^2``, symmetry factor, Wick sign;
``i Gamma = sum_G G``; :mod:`hepkit_renorm.graphs`) has ``K_f T G = (i/(16 pi^2))^L sum_{r, k} c[r, k] eta^r /
eps^k`` (:mod:`hepkit_renorm.laurent`). At order ``l`` a graph with ``L < l`` loops enters the class sum with
``(-i)^(l - L)`` times its own data (:meth:`~hepkit_renorm.laurent.Laurent.in_order`): an order-``l`` coefficient
``c[r, k]`` multiplies ``(i/(16 pi^2))^l eta^r eps^-k`` in ``T Gamma``. Its vertex function is ``i^(l - 1) c[r, k]``
in ``(1/(16 pi^2))^l`` (:mod:`hepkit_renorm.matching`, "Units"), which is what the store holds, with the loop factor
``loop_factor(l) = (1/(16 pi^2))^l`` written out and ``pi`` symbolic; a store key ``(r, e)`` is the coefficient of
``eta^r eps^e``. ``c[r, k]`` is a value on fingerprint samples: metric ``diag(+1, -1, ..., -1)``, incoming momenta,
legs ``exp(-i p.x)`` (so ``d_mu -> -i p_mu``; :mod:`hepkit_renorm.fingerprint`). A structure ``V(m gh_X dd X)`` below
is the vertex function of ``m(mu, nu) gh_X d_mu d_nu X`` (``m`` = ``ghat``, ``gbar`` or the full ``g``), on a sample
``-m(p, p)`` with ``p`` the momentum of ``X``: ``V(ghat gh_X dd X) = -phat^2 = +phat_E^2`` (hatted components are
spacelike), ``V(gbar gh_X dd X) = -pbar^2 = +pbar_E^2``, with ``q_E^2`` the Euclidean square.

Oracle units (:mod:`toy_two_loop.oracle`)
-----------------------------------------
Bare integrals, no couplings: Euclidean, measure ``d^dk / pi^(d/2)`` per loop, ``d = 4 - 2 eps``, ``dh = -2 eta``.
Its squares are Euclidean; a key ``o_s(G)`` of graph ``G`` is the coefficient of ``s`` = ``pb2`` (``pbar_E^2``) or
``ph2`` (``phat_E^2``), and of ``khat_E^2``, ``k_E^2`` for the child. The map to the package is ``s_E ->
V(... dd X)`` with the same metric: ``khat_E^2 -> V(ghat gh_X dd F)``, ``k_E^2 -> V(g gh_X dd F)``, ``pb2 ->
V(gbar gh_X dd E)``, ``ph2 -> V(ghat gh_X dd E)``.

Constants (package key = constant x oracle key, per structure and key; the coupling values :data:`model.VALUES`
``gF, gA, gB, gD = 2, 3, 5, 7`` give the numbers in brackets)
---------------------------------------------------------------------------------------------------------------
- **Order 1, the child** (class ``(F, gh_X)``, one loop, its own units): ``K_1 = 2 gF gD`` [28]. So ``c[0, 1] =
  2 gF gD e0 V(ghat gh_X dd F)`` [28/3], ``c[1, 1] = 2 gF gD n1 V(g gh_X dd F)`` [14/3], ``e0 = 1/3``, ``n1 = 1/6``.
  Derivation: ``V_D = 2 gF`` (``F H H``), ``V_C = -gD (phat_1^2 + phat_2^2)`` (``ghat gh_X H dd H``; ``dd -> -p
  p``), symmetry factor ``1/2``, Wick sign ``+1``; ``i^4`` from two rules and two propagators; the Wick rotation
  gives ``i`` (measure), ``+1`` (two Minkowski denominators) and ``-1`` (the hatted square), with ``-1`` from ``V_C``
  the integrand is ``+i gF gD (lhat^2 + (l + k)hat^2)_E / (l^2 (l + k)^2)_E``; the two ``H`` terms are equal (``l ->
  -l - k``), and ``d^dk/(2 pi)^d = (1/(16 pi^2)) d^dk/pi^(d/2)`` at the pole. Checked at three coupling sets.
- **The stored order-1 entries** (bookkeeping B ``hatDelta1``, A ``bd_deltaS1``, ``bd_DeltaS1``):
  ``loop_factor(1) x K_1 x`` the oracle's ``Evan N1 = n1 khat^2``, ``-N0/eps = -e0 khat^2 / eps``, ``-P N1 = -n1
  kbar^2``: ``7/24 / pi^2 ghat gh_X dd F``, ``-7/12 / pi^2 ghat gh_X dd F`` at ``eps^-1``, ``-7/24 / pi^2 gbar gh_X dd
  F`` (``= 7/24 / pi^2 gbar d gh_X d F`` after integration by parts).
- **The cograph** (class ``(E, gh_X)``, one loop, a unit vertex ``V(m gh_X dd F)`` at order 0, its own units):
  ``K_cog = gA gB`` [15], for the three vertices ``ghat``, ``gbar``, ``g`` (the oracle's ``khat^2``, ``kbar^2``,
  ``k^2``) and both structures. Derivation: ``V_A = -gA p_E.p_F`` (``S dE.dF``), ``V_B = -gB`` (legs ``gh_X, agh_X,
  S``), ``V = -khat^2``; ``i^6`` (three rules, three propagators) ``= -1``; Wick sign ``-1`` (below); the Wick
  rotation gives ``i``, ``-1`` (three denominators), ``-1`` (``p.k``), ``-1`` (``khat^2``). Checked at three coupling
  sets.
- **Order 2** (class ``(E, gh_X)``, graphs (a), (c') and their sum, in the order's units): ``K_2 = -i K_1 K_cog = -2i
  gF gD gA gB`` [``-420 i``]. For (c') (one loop, the vertex ``hatDelta1 = loop_factor(1) K_1 Evan N1``): ``K_1
  K_cog`` in its own units times ``(-i)`` from ``in_order``; checked at three coupling sets through the package's own
  order-2 class sum. For (a) (two loops, no package back-end): its forest term is the cograph with the child's
  counterterm, ``loop_factor(1) x (-K_1 K_f T gamma)``, the same composition, and the logarithms of the bare graph
  cancel only against it, so the bare graph carries the same ``K_2``; directly: ``i^9`` (four rules, five
  propagators) x Wick ``-1`` x ``1/2`` x ``V_A V_B V_C V_D`` x the rotation, ``T(a) = i/(16 pi^2)^2 x 2 gF gD gA gB x
  oracle``, ``c = -2i gF gD gA gB x oracle`` [derived; the recorded data of ``exact_ref`` use it]. Hence at the toy's
  point the physical keys of ``S_B`` are ``c[1, 2] = -35i/6`` and ``c[1, 1] = 175i/36`` at ``V(gbar gh_X dd E)``
  (vertex functions ``i c``: ``35/6``, ``-175/36``) [derived: ``K_2`` times the report's ``1/72``, ``-5/432``].

Wick sign (the package's ``-1`` and FeynKit's ``+1`` for graph (a))
-------------------------------------------------------------------
Both are report ``eq:m-Gamma``: the parity of the permutation that takes the odd fields of the vertices to the
propagator pairs ``(gh, agh)`` followed by the external ``theta``. They differ only in the order of the two ghost
fields of the vertex ``B``: the package takes the leg order of its vertex function (``gh_X, agh_X, S``;
:meth:`~hepkit_renorm.graphs.GraphRecord.grassmann_sign`), FeynKit the order of the action monomial, antighost first
(``VertexRule::odd_leg_order``, ``crates/feynkit-model/src/model.rs``; ``feynkit-generator`` ``grassmann.rs``)
[read]. One transposition: the Wick signs are opposite, and so are the vertex functions of ``gB agh_X gh_X S`` in the
two orders (``-gB`` for ``(gh_X, agh_X)``, ``+gB`` for ``(agh_X, gh_X)``, left derivatives). The products agree:
``(-1)(-gB) = (+1)(+gB)``. Only the product of the Wick sign and the ghost vertex is meaningful; never compare a Wick
sign alone. FeynKit's default applies to the engine's hand-written toy model (``toy_model.json``: no
``grassmann_order``); a model written by the package declares ``grassmann_order`` = the odd legs in the package's leg
order and the vertex ``i V`` (:mod:`hepkit_renorm.output`), so there FeynKit's sign is the package's [read]. The sign
``-1`` of (a), (c) and (c') and ``+1`` of the child are asserted in ``test_toy_generation.py`` and
``test_toy_order1.py``.

The engine's keys (branch ``engine``, ``crates/gammalooprs/tests/uv_bmhv_toy.rs`` and
``tests/resources/uv_bmhv/toy_two_loop/``; read, not run here)
------------------------------------------------------------------------------------------------------------------
The engine evaluates DOT integrands of the same graphs (``child.dot``, ``graph_a.dot``, ``graph_c_prime.dot``) with
no couplings and no factor ``i``, Minkowski squares and propagators ``1/q^2``, and asserts ``keys(G) = -(c^L) x
o(G)`` with every square of the oracle read as the Minkowski square, ``c = -i/(16 pi^2)`` (Vakint's ``MSbar`` over the
oracle's measure, times GammaLoop's ``additional_normalization = -1``) and the coupling ``GC_HATDELTA1`` of (c') set to
``c``. In the form of DESIGN_R3 T19 and ``r3/FACTS.md`` (2026-12-01 08:39 UTC), ``keys = -i^(1 - L) c^L x R`` with
``R = i^(L - 1) x o(G)``. Hence, per structure ``s`` and key ``(r, k)``, the package's coefficient of ``V_s`` and the
engine's coefficient of ``s_M`` (Minkowski square) are related by::

    L = 1 (the child):        c_pkg = -i (16 pi^2)   x 2 gF gD          x key   = 2 gF gD x R
    L = 2 ((a), (c'), sums):  c_pkg = -i (16 pi^2)^2 x 2 gF gD gA gB    x key   = -2 gF gD gA gB x R

(at the toy's point ``-28 i (16 pi^2)`` and ``-420 i (16 pi^2)^2``). As functions of the external momentum the two
sides differ by one more sign, because ``V_s = -s_M`` on the package's samples. A key of the engine is never read
with a factor fitted at another loop number (T19). FeynKit's generated graph (a) (``bmhv_admits_a_feynkit_generated_
toy_graph``) is ``GC_A GC_B GC_D GC_DELTA`` times the DOT graph (a) (``toy_values.json``, ``feynkit_graph_a_over_
dot_graph_a``: Wick sign ``+1``, symmetry ``1/2``, and ``2`` from ``USS_HAT_23 = phat_2^2 + phat_3^2``); the engine's
toy model names its couplings differently (``GC_D`` multiplies ``F H H``, the package's ``gF`` vertex; ``GC_DELTA``
the breaking, the package's ``gD`` vertex) and writes its rules without the ``i`` of a Feynman rule, so its ``GC_*``
are not the package's parameters: compare through the DOT keys and the constants above [derived from the engine's
statements, not run].
"""
