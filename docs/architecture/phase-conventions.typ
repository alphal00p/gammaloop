= Phase conventions and forward-cut conjugation
<phase-conventions-and-forward-cut-conjugation>
This note fixes the convention for GammaLoop amplitudes and LU cross-sections and records the independent audit of right-side conjugation. It is intended for GammaLoop contributors. The supported physical setting is a Hermitian UFO theory with real propagator masses. The complex-mass scheme requires additional machinery and is outside this implementation. The companion #link("sm-conventions-audit.typ")[SM convention audit] covers derivative vertices, scalar/pseudoscalar and vector/axial structures, fermion momentum signs and the W/Z virtual and cut-state gauge contract.

== Amplitudes
<amplitudes>
GammaLoop returns the complete amputated Feynman graph, including vertex and propagator numerator factors, with the measure

$ product_(ell = 1)^L frac(d^4 k_ell, \( 2 pi \)^4) . $

We call this quantity $A_Gamma = - i cal(M)_Gamma$, following the requested convention. Its operational definition is unambiguous: for \$\\mathcal L\_{\\rm int}=-\\lambda\\phi^4/4!\$, the contact graph is $- i lambda$, and the scalar propagator is $i \/ \( q^2 - m^2 + i 0 \)$. Some texts call the same complete Feynman-rule graph $i cal(M)$. #link("https://www.damtp.cam.ac.uk/user/tong/qft/qfthtml/S3.html")[Tong, Feynman rules];.

The native CFF source-sign adapter yields the energy representation with measure $d q^0 \/ \( 2 pi i \)$. Its physical conversion is therefore $i^L \/ \( 2 pi \)^(3 L)$. The existing real source-frame signs and inverse-energy products remain in place. Integrated UV addbacks must use the same conversion for the loops integrated into their coefficients; GammaLoop's additional Vakint normalization is consequently `1`.

For a complete literal numerator of one and total denominator power $P$, a convergent Wick-rotatable integral satisfies

$ I_M = i^L \( - 1 \)^P I_E . $

Thus absence of thresholds does not make all scalar topology integrals real. Their phase can alternate with loop count. In four-point quartic topologies $P = 2 L$, the sequence is $1 \, i \, - 1 \, - i \, 1 \, dots.h$. A full UFO amplitude also contains its vertex and propagator factors. Ultraviolet subtraction can change the sign of a finite real coefficient; absence of a threshold alone is not a positivity theorem for a renormalized amplitude.

== Connected vacuum amplitudes and pressure
<connected-vacuum-amplitudes-and-pressure>
For complete connected equilibrium vacuum graphs, GammaLoop returns the sum
$A_Gamma$ with all model factors included and the overall spacetime volume
stripped. Under $t = -i tau$, that single volume factor becomes $-i beta V$, so

$ delta ln Z_E = -i beta V A_Gamma, quad delta p = frac(delta ln Z_E, beta V) = -i A_Gamma. $

This argument is independent of loop order and particle content for consistently
continued theories within GammaLoop's supported equilibrium setup. Apply $-i$
once to the complete renormalized sum; vacuum subtraction preserves the relation.
Stripped scalar integrals and arbitrary numerator replacements instead require
their own conversion. See #link("https://arxiv.org/pdf/1701.01554")[Laine--Vuorinen,
section 3.1] for the connected-vacuum expansion of the thermodynamic potential.

== The right side is an inverse-process graph
<the-right-side-is-an-inverse-process-graph>
Conjugating an independently constructed amplitude is necessary. Conjugating the raw right-hand numerator of a forward graph again generally acts on the wrong object.

Consider a vertex $V = - i g Gamma$, and define $macron(Gamma) = gamma^0 Gamma^dagger gamma^0$. In a Hermitian model, the inverse transition has vertex

\$\$
V\_{\\rm inv}=-ig^\*\\bar\\Gamma,
\\qquad
\\bar V=+ig^\*\\bar\\Gamma=-V\_{\\rm inv}.
\$\$

The inverse vertex already carries the conjugate physical coupling and appropriate spin structure. Another adjoint would give \$\\bar V\_{\\rm inv}=+ig\\Gamma\$, undoing both transformations.

In GammaLoop this distinction occurs before numerator algebra: oriented particle extraction in `graph/parse/mod.rs` selects particle/antiparticle fields; `fix_cp_vertex_rules` selects the corresponding UFO vertex; numerator generation uses that vertex's actual coupling and its ordered spin/color slots. Cut spin sums and existing fermion statistics supply their own sewing factors. A generic matrix-adjoint identity does not certify that applying it at this point is physically correct.

The independent audit used explicit Weyl matrices and actual SM vertex pairs:

#figure(
  align(center)[#table(
    columns: (27.27%, 36.36%, 36.36%),
    align: (auto,right,right,),
    table.header([Example], [Independently sewn norm], [Adjoint applied again to raw RHS],),
    table.hline(),
    [Charged scalar partners $+ y_tau P_R$, $- y_tau P_L$, normalized test kinematics], [$21$], [$0$],
    [Charged current with $V = 1 + 2 i$, common real weak factor stripped], [$105$], [$- 63 + 84 i$],
  )]
  , kind: table
  )

The first failure is a chirality error and cannot be repaired with an overall phase. Real scalar and ordinary real-coupling vector vertices hide this problem because their tensor adjoints leave their spin structures unchanged.

== Marking, contours and cut lines
<marking-contours-and-cut-lines>
The largest-time construction marks the right-side vertices with a minus sign while retaining their inverse-process values. Marked virtual propagators have the anti-causal prescription. Hermiticity then identifies the marked region with the conjugated amplitude; this statement does not assume CP invariance. #link("https://arxiv.org/pdf/1606.06348")[Anselmi, sections 2.2--3];.

For standard scalar, Dirac and covariant vector propagators, the complete phase accounting at a physical source graph is:

#figure(
  align(center)[#table(
    columns: (50%, 50%),
    align: (auto,auto,),
    table.header([Source of phase], [Right-side conversion],),
    table.hline(),
    [Each inverse-process interaction vertex], [$- 1$],
    [Each uncut propagator's explicit numerator $i$], [$- 1$, retaining its physical tensor and reversing $i 0$],
    [Each virtual energy contour, expressed through the common causal CFF representation], [$- 1$],
    [Physical cut propagator], [Replace the complete Feynman propagator by the real positive-energy on-shell measure],
  )]
  , kind: table
  )

Since $L_R = I_R - V_R + C_R$, the first three rows combine to

$ \( - 1 \)^(V_R + I_R + L_R) = \( - 1 \)^(C_R) . $

Here $C_R$ counts the connected interacting components on the right, with cut boundary hairs retained. Removing those hairs before counting would incorrectly erase a contact vertex. A contact, an exchange tree and a connected virtual-loop correction all have $C_R = 1$. Derivative-created copies of raised denominators are not extra action-level propagators for this count.

Cut-side preprocessing removes a fixed-momentum attachment vertex only when it is incident to the initial-state cut. A fixed-momentum bridge joining internal components remains in the physical side: removing its endpoint can erase a loop and make the cut-side loop-momentum bases incomplete. Channel construction uses the complete retained sides.

For a scalar line, the distribution identity is

$ frac(i, x + i 0) - frac(i, x - i 0) = 2 pi delta \( x \) \, #h(2em) frac(i, q^2 - m^2 + i 0) med arrow.r med 2 pi theta \( q^0 \) delta \( q^2 - m^2 \) . $

At the positive-energy pole this gives $2 pi \/ \( 2 E \)$. Equivalently, the clockwise cut factor $- 2 pi i$ multiplies the retained pole numerator $i \/ \( 2 E \)$. There is no residual cut-line $i$.

GammaLoop has already integrated the forward energies and retained the cut-line numerator factors in its CFF residue. Its LU conversion must account for that representation exactly once: the common residue conversion is $2 pi i$, and the right-side marking/contour factor gives $2 pi i \( - 1 \)^(C_R)$, hence $- 2 pi i$ for connected RHS. This is independent of forward loop count and cut multiplicity. It is not an additional replacement applied independently to each cut edge after CFF reduction.

The same cut-group factor multiplies bare, local UV, integrated UV, and threshold terms. The left CFF threshold has the prescription `eta-i0`, with integrated contribution `+i*pi*delta(eta)`; the right has its complex conjugate. Runtime subtracts the single-threshold helpers, so their integrated coefficients are respectively `-i*pi` and `+i*pi`. Iterated helpers use the same factors with the existing inclusion-exclusion signs; no additional conjugation is applied. Grouped cuts must have consistent marking parity. The phase formula does not by itself implement disconnected amplitudes requiring several independent energy constraints; existing CFF surface support still applies.

Computed UV-forest exports contain the same finalized physical expressions as production. They reuse the cut-group conversion and must not divide the spatial measure a second time. Comparisons preserve the factorized expression trees: they use structural equality where possible and exact signed values at sampled nonsingular rational points otherwise. These sampled checks are not a general symbolic identity proof. The independent scalar Born residue normalization is checked structurally with $pi$ left symbolic.

== Complex couplings and the complex-mass scheme
<complex-couplings-and-the-complex-mass-scheme>
Intrinsic complex couplings in a Hermitian interaction are compatible with marking. In the vendored SM, the unique conjugate-field partners `V_125` and `V_95` contain $i V_(u b)$ and $i V_(u b)^(\*)$, respectively. The parameter $V_(u b) = A lambda^3 \( rho - i eta \)$ is complex even though its Wolfenstein inputs are real. Leaving the inverse vertex value intact preserves $\| V_(u b) \|^2$. Testing whether a numerical UFO coupling has a nonzero imaginary part would wrongly reject conventional Feynman-rule factors of $i$. Model Hermiticity and correct partner assignment, rather than that numerical test, are the relevant assumptions.

By default, graph canonicalization preserves each original forward side. The optional `--symmetrize-left-right-states true` optimization identifies forward graphs under CP. Enabling it asserts that this identification is valid for the selected theory, process and coupling point; generation and runtime warm-up warn about that assumption. A scalar-parameter test cannot certify CP invariance: complex coefficients may reflect field conventions, while intrinsic phases can also be written inline as `i*g*exp(i*theta)` with real inputs. No automatic complex-coupling veto is applied to this user-controlled option.

Ordinary Hermitian sewing uses the inverse-process vertex regardless of whether its physical coupling is a named complex parameter or an inline expression, and requires the correct Hermitian partner. This sewing operation does not add a second tensor adjoint. Users enabling the CP optimization remain responsible for its validity after model-parameter updates.

Numerator-aware grouping and independent initial/final permutations remain available. With CP symmetrization disabled, these permutations do not charge-conjugate the graph or exchange its forward sides. The existing inverse-vertex reconstruction in `fix_cp_vertex_rules` is also required by ordinary oriented-graph parsing; its role is distinct from opting into whole-graph CP canonicalization.

CMS analytically continues masses and derived parameters. Its renormalized action alone is non-Hermitian; for example, the same complex field-renormalization constant applies to both charged W fields. Charge reversal therefore does not supply all conjugations required by amplitude sewing. #link("https://arxiv.org/pdf/hep-ph/0605312")[Denner--Dittmaier, equations (1)--(4)];.

An exact squared resonant amplitude contains conjugate denominators $\( s - mu^2 \)^(- 1) \( s - mu^(2 \*) \)^(- 1)$. #link("https://arxiv.org/pdf/1211.1684")[Bauer et al., equation (30)];. If a coefficient is $V f \( mu^2 \)$, the inverse vertex can contain $V^(\*) f \( mu^2 \)$, whereas its conjugated amplitude needs $V^(\*) f \( mu^2 \)^(\*)$. Conjugating the entire inverse coefficient would incorrectly undo the CKM conjugation.

Ordinary stable-particle Cutkosky delta functions are insufficient for finite-width propagators. CMS unitarity requires the appropriate mass counterterms and cuts through stable states; its fixed-order relation holds up to omitted perturbative orders. #link("https://arxiv.org/pdf/1406.6280")[Denner--Lang, equations (4.4), (4.11)--(4.12), and section 4.3];.

GammaLoop currently constructs real on-shell energies and does not implement those complex poles or CMS cutting rules. Actual complex masses produce a clear error during cross-section integrand generation or runtime warm-up, including after model updates. Used internal UFO propagators must also have the standard denominator `q² − m²`; custom denominators, including explicit `i m Γ` terms with an otherwise real mass parameter, are rejected instead of silently discarded. This check uses the current model and normalizes only denominator algebra. Unused propagators and amputated external lines do not impose a denominator constraint. A UFO's width metadata alone does not activate CMS in this implementation. No tensor-conjugation switch can supply the missing analytic continuation and counterterm prescription.

The mass check does not prove that an arbitrary UFO is Hermitian. Unpaired complex interaction coefficients, including CMS-derived coefficients in a graph whose propagator masses happen to be real, violate the supported model contract and are not comprehensively diagnosed by this check.

Amplitudes and vacuum integrals evaluate the energies $(|q|^2 + m^2)^(1 / 2)$ and the logarithms of $m^2$ on the principal branch. For negative real $m^2$, the principal logarithm and, when $|q|^2 + m^2 < 0$, the principal energy can select the opposite boundary value from the Feynman prescription. For example, the finite part in MS-bar of $integral d^d k \/ (2 pi)^d thin 1 \/ (k^2 - m^2)^2$ at $m^2 = -1$ and $mu_r = 1$ would have the opposite sign. A squared mass with negative real part is therefore refused by amplitude warm-up, by `evaluate --numerical`, by the information about an amplitude, and by a generation where it takes numbers itself. The check reads the masses in double precision: a cancellation in an expression can hide a negative square that a run in higher precision sees. The warm-up checks a `mass` that depends on a momentum at one point only: at zero loop momenta and at the external momenta of the settings when it starts, before phase-space improvement or as an earlier warm-up stored them, and without the stability rotations. It does not notice a square that is negative only at another point. Purely symbolic operations and exported standalone evaluators are not checked. A selected numerical backend may impose further restrictions.

== Acceptance and user-supplied numerators
<acceptance-and-user-supplied-numerators>
For symmetric scalar Born halves, the full cut result must equal $\| A_Gamma \|^2 d Phi_n$, with physical real flux and symmetry factors. The independent massless phase-space oracle is

$ Phi_n \( s \) = frac(s^(n - 2), 2 \( 4 pi \)^(2 n - 3) Gamma \( n \) Gamma \( n - 1 \)) . $

The acceptance suite covers multiplicities two through six, massive decay, two incoming particles, an exchange tree and left/right virtual-loop mirrors. Separate signed acceptances compare both components of the four photon/lepton ddx/ttx channels, including negative and positive NLO graph contributions. Analytic scalar threshold examples test discontinuity signs separately from Born positivity.

An explicit complete global numerator retains its full-forward meaning; it does not specify two separately supplied amplitude factors. A literal numerator-one topology need not have the phase or positivity of a squared physical UFO amplitude. No new `exact`/`scalar_only` modes are introduced. Regenerate integrands and saved compiled states after the convention change; old numerical artifacts contain the old phases.

== Generation options and generated states
<generation-options-and-generated-states>
The CLI option `--symmetrize-left-right-states` and the serialized `symmetrize_left_right_states` fields remain available, with the optimization disabled by default. The generated cross-section integrand retains the selected flag so runtime warm-up can repeat its CP-validity warning, including after model updates. The amplitude option retains its existing external-state crossing/symmetrization behavior. On the command line it sets unspecified initial- and final-state symmetrization to true, and generation rejects it if either is explicitly false. Every leg those options symmetrize becomes interchangeable with the identical legs of the other state, an outgoing leg counting as its incoming antiparticle. Anticommuting legs, fermions and Faddeev–Popov ghosts alike, take part only with `--allow-symmetrization-of-external-fermions-in-amplitudes`. Such a permutation exchanges an incoming with an outgoing momentum, so it is a crossing identification of graph bookkeeping, not a symmetry of a non-forward amplitude at fixed kinematics. Where separate initial- and final-state symmetrization admits the same legs under the same sign convention, the crossing identification keeps the sum of combinatorial graph weights: always for bosons, and for fermions and ghosts when the opt-in is given in both modes (the opt-in also drops the external fermion-ordering sign). Each representative's numerator, helicities and momenta are evaluated at its own labels, so the identification does not establish equality of amplitudes at a fixed phase-space point. The order of the group permuting interchangeable legs (the product over all sets) must fit in an unsigned 64-bit integer, so one set holds at most 20 legs; larger requests are refused before enumeration. Independent initial and final permutations remain separately selectable.

Models declare covariant W/Z cut multiplets explicitly. Generated integrands retain the physical representative used to label their vector, Goldstone and ghost cut events, keeping observable semantics consistent across bare, UV and threshold contributions.

Regenerate saved processes, integrands and compiled evaluators after these phase and model changes. No backward-compatibility layer is supplied. Recheck graph selectors when changing symmetrization options: graph labels and grouping can change, while signed physical acceptance targets remain fixed.
