//! The uncontracted-numerator input mode for SINGLE-SCALE VACUUM integrals
//! (helper VH, numerator assignment, lane rstar-kinds): the vacuum sibling of
//! [`super::evaluate_factorized`] (which takes massless propagator graphs).
//!
//! A [`FactorizedNumerator`] whose internal edges carry loop momenta only
//! (no external momentum flows through a denominator) and massive lines of
//! one mass scale; its numerator is the product of its spenso factors (gamma
//! chains, metrics, momenta), optionally closed by the caller's projector.
//! OPEN INDICES are the declared `ports` (`mink(D, ..)` slots of the factor
//! product); EXTERNAL VECTORS are the independent external momenta `p(j)`,
//! written in the factors as `Q(x, ..)` of the external leg `x` with momentum
//! `p(j)`, and the CONSTANT external vectors `Q(x, ..)` of edges `x` that are
//! not in the graph (reader rule 2; after the legs' `p(j)`, in id order). The
//! same declaration serves the propagator case (lane d6) and the R* hard parts
//! (D5 section 14), in the leg form and in the flag-free form (the hard part as
//! a vacuum graph of its own lines: slots of its absent boundary half-edges
//! are ports, reader rule 1 of the FeynKit ingress and of `validate`).
//!
//! 1. CONTRACT with idenso: `projector · PROD factors` through
//!    [`super::contract_with_idenso`] (cook, `infer_indexed`,
//!    `simplify_algebra{gamma canonical, epsilon}`, `to_dots`, uncook): every
//!    trace, chain and contraction among the factors; what is left is the
//!    scope vakint's vacuum evaluation always supported: scalar products,
//!    momenta with an open index and metrics between open indices.
//! 2. MAP to vakint's vacuum notation (linear substitution): an edge dot
//!    becomes `dot` of the edges' momenta in `k(1..L)` and `p(j)`, an edge
//!    momentum with open port i becomes the same combination with the raw
//!    index `PORT + i` (`k(l, PORT + i)`, `p(j, PORT + i)`), a metric between
//!    ports `g(PORT + i, PORT + j)`; anything else is an error.
//! 3. EVALUATE, by the back end the graph's lines select ([`vacuum_backend`],
//!    after series merging, [`vacuum_lines`]):
//!    - EVERY line massive (one mass): vakint's EXISTING vacuum path
//!      (`Vakint::evaluate`): its vacuum tensor reduction (method of the
//!      settings: FeynKit by default, feynkit `TensorReducer`) projects the
//!      loop-momentum tensors onto tensors of purely external objects, which
//!      ride along as constant coefficients; matching, the backend of the
//!      evaluation order (RustRed first by default: one to three loops from
//!      its vendored artifacts, four with its external data, five with an
//!      application package; FORM-based backends only where the order names
//!      them) and the finaliser.
//!    - ONE massive line among massless ones (the R* hard part's shape): the
//!      same vacuum tensor reduction (`Vakint::tensor_reduce`, which takes
//!      mixed-mass vacua), then per external tensor its scalar coefficient
//!      through vakint's MASSIVE CLOSURE ([`MassiveClosure`]): the massive line
//!      is cut, its momentum becomes the head `p(1)` of the massless
//!      p-integral that remains ([`VacuumCut`]: routing and cut graph derived
//!      here from the lines), which the closure reduces (its p backend) and
//!      closes with the massive line.
//!    - one massive line that no massless line depends on: a massive tadpole
//!      times a scaleless massless vacuum, exactly zero.
//! 4. The value keeps its OPEN indices; it is returned in vakint notation and
//!    mapped back to the caller's notation (`g(slot, slot)`, `Q(x, slot)`,
//!    `spenso::dot(Q(x, mink(D)), Q(y, mink(D)))`).

use std::time::Instant;

use spenso::network::{library::symbolic::ETS, tags::SPENSO_TAG};
use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::function;

use super::{Endpoint, FactorizedError, FactorizedKind, FactorizedNumerator, Result, names};
use crate::p_integral::{DirectClosureInput, MassiveClosure};
use crate::symbols::S;
use crate::utils::vakint_macros::vk_symbol;
use crate::{Vakint, VakintExpression, VakintSettings, VakintTerm};

/// First raw index of the open ports in vakint notation (`PORT + i`).
pub const PORT: i64 = 9001;

/// How the vacuum entry treats objects that are not Lorentz tensors in the
/// value's dimension `D` (module [`spectators`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum SpectatorPolicy {
    /// Lorentz ports in any Minkowski space only; anything else left after the
    /// contraction is refused (the behaviour before the options).
    #[default]
    Refuse,
    /// Spectators ride along (module [`spectators`]): ports of any slot, open
    /// Dirac words with loop momenta contracted into them, colour, objects of
    /// other Minkowski spaces (opaque through the integration). A returned
    /// open word can hold summed dummy indices `mink(D, vakint::vacuum_index(n))`,
    /// which the caller must treat as dummies.
    ///
    /// SPEED: every spectator is carried through vakint's lowering and
    /// reduction as a coefficient factor. Colour left in the numerator is the
    /// expensive case: on a three-loop node of a pure-gauge three-point graph
    /// the value took 1,363 s with colour kept (lowering 660 s, reduction
    /// 682 s, contraction 0.25 s) against 22.6 s with the colour tensors
    /// replaced by opaque scalars by the caller and 35-55 s for the forest's
    /// contracted route; a larger three-loop node took more than 80 minutes
    /// with colour kept against 63 s aliased and 112 s for the contracted
    /// route. With colour out of the numerator the entry was faster than the
    /// contracted route on the gluon and ghost graphs measured (whole two-
    /// and three-loop graphs, 1.9x to 3.6x). Callers should take colour out
    /// where they can (one value per colour structure, or opaque aliases
    /// restored after the call).
    Opaque,
}

/// Options of [`evaluate_factorized_vacuum_with`]. [`Default`]: the behaviour
/// of [`evaluate_factorized_vacuum`] (which calls it with the defaults).
#[derive(Clone, Debug)]
pub struct VacuumOptions {
    /// Idenso's algebra for the contraction before the integration and for the
    /// open words after it (e.g. another gamma scheme). The entry reads only
    /// its gamma scheme: with the BMHV scheme the loop momenta are written
    /// through their full components after the contraction, a hatted or
    /// barred loop momentum is then integrated, not refused (module
    /// [`spectators`]). `None`: [`super::oracle::default_algebra`]`(false)`, the
    /// algebra of [`evaluate_factorized_vacuum`].
    pub algebra: Option<idenso::tensor::AlgebraSettings>,
    /// [`SpectatorPolicy`]; `Refuse` by default.
    pub spectators: SpectatorPolicy,
    /// The contraction's streaming ([`Streaming::Auto`] by default).
    pub streaming: Streaming,
}

impl Default for VacuumOptions {
    fn default() -> Self {
        Self {
            algebra: None,
            spectators: SpectatorPolicy::Refuse,
            streaming: Streaming::Auto,
        }
    }
}

pub(super) fn error(detail: impl Into<String>) -> FactorizedError {
    FactorizedError::Evaluation {
        detail: format!("vacuum: {}", detail.into()),
    }
}

/// A value of [`evaluate_factorized_vacuum`] and what it was made of.
#[derive(Clone, Debug)]
pub struct VacuumValue {
    /// The Laurent expansion with the open ports and external vectors in the
    /// caller's notation.
    pub value: Atom,
    /// The same in vakint notation (raw port indices `PORT + i`, `p(j)`).
    pub vakint_value: Atom,
    /// The integrand (in epsilon): handed to `Vakint::evaluate` (family) or
    /// to `Vakint::tensor_reduce` (closure).
    pub input: Atom,
    /// The back end the lines selected.
    pub backend: VacuumBackend,
    /// The size predictor of the uncontracted network ([`distributed_lorentz_monomials`]).
    pub predicted_monomials: f64,
    /// Pieces of the streamed contraction (0: unstreamed).
    pub pieces: usize,
    /// Wall seconds of the idenso contraction and of the vakint evaluation.
    pub contract_seconds: f64,
    pub evaluate_seconds: f64,
}

/// The SIZE PREDICTOR of an uncontracted network (D5-HARD-KIND 8.2): the
/// number of Lorentz monomials a full distribution of it would create, read off
/// the expression tree in one pass without expanding: a sum that carries a
/// Minkowski slot adds its terms' counts, a sum free of one counts 1 (a scalar
/// coefficient), a product multiplies, `x^n` (n > 0) raises to n, negative or
/// symbolic powers and `denom(..)` count 1, any other function multiplies its
/// arguments' counts. Equal to the number of expanded monomials when no two of
/// them merge, an upper bound otherwise; saturates at `f64::MAX`.
pub fn distributed_lorentz_monomials(expression: AtomView<'_>) -> f64 {
    fn walk(view: AtomView<'_>) -> (f64, bool) {
        match view {
            AtomView::Num(_) | AtomView::Var(_) => (1.0, false),
            AtomView::Fun(f) => {
                let symbol = f.get_symbol();
                let name = symbol.get_name();
                if name == names::MINK {
                    return (1.0, true);
                }
                if name.ends_with("::denom") {
                    return (1.0, false);
                }
                f.iter()
                    .map(walk)
                    .fold((1.0, false), |(d, l), (x, y)| (d * x, l || y))
            }
            AtomView::Add(a) => {
                let children = a.iter().map(walk).collect::<Vec<_>>();
                if children.iter().any(|(_, l)| *l) {
                    (children.iter().map(|(d, _)| d).sum(), true)
                } else {
                    (1.0, false)
                }
            }
            AtomView::Mul(m) => m
                .iter()
                .map(walk)
                .fold((1.0, false), |(d, l), (x, y)| (d * x, l || y)),
            AtomView::Pow(p) => {
                let (base, exponent) = p.get_base_exp();
                match i64::try_from(exponent) {
                    Ok(n) if n > 0 => {
                        let (d, l) = walk(base);
                        (d.powi(n.min(i64::from(i32::MAX)) as i32), l)
                    }
                    _ => (1.0, false),
                }
            }
        }
    }
    walk(expression).0.min(f64::MAX)
}

/// The resource guard's memory bound for the contract-first order: `60 MB +
/// 350 bytes x D` (D = [`distributed_lorentz_monomials`]), the envelope of
/// the four measured R* hard Taylor polynomials of nf0 #32 (peaks 58 MB,
/// 166 MB, 10.2 GB, 20.4 GB at D = 3.4e4, 5.3e5, 3.2e7, 1.4e8; D5-HARD-KIND 8.1).
pub fn contract_first_bound_bytes(monomials: f64) -> f64 {
    60.0e6 + 350.0 * monomials
}

/// The vakint momentum `SUM c_i k(i) + SUM d_j p(j)` of every edge, with an
/// optional raw index on every vector; for an id that is not an edge of the
/// graph, its CONSTANT EXTERNAL VECTOR (reader rule 2): `p(X + 1 + position)`
/// after the graph's `X` external momenta, in the order of
/// [`FactorizedNumerator::constant_vectors`].
fn momentum(value: &FactorizedNumerator, id: i64, index: Option<i64>) -> Option<Atom> {
    let Some(edge) = value.edges.iter().find(|edge| edge.id as i64 == id) else {
        let position = value
            .constant_vectors()
            .iter()
            .position(|x| *x as i64 == id)?;
        let n = Atom::num((value.externals() + 1 + position) as i64);
        return Some(match index {
            Some(index) => function!(S.p, n, Atom::num(index)),
            None => function!(S.p, n),
        });
    };
    let loops = value.loops();
    let mut out = Atom::Zero;
    for (i, c) in edge.momentum.iter().enumerate() {
        if *c == 0 {
            continue;
        }
        let (head, n) = if i < loops {
            (S.k, i as i64 + 1)
        } else {
            (S.p, (i - loops) as i64 + 1)
        };
        let vector = match index {
            Some(index) => function!(head, Atom::num(n), Atom::num(index)),
            None => function!(head, Atom::num(n)),
        };
        out += Atom::num(*c) * vector;
    }
    Some(out)
}

/// [`momentum`] with an index ATOM on every vector (a dummy index the vector
/// shares with a spectator, under [`SpectatorPolicy::Opaque`]).
fn momentum_with_index(value: &FactorizedNumerator, id: i64, index: &Atom) -> Option<Atom> {
    let Some(edge) = value.edges.iter().find(|edge| edge.id as i64 == id) else {
        let position = value
            .constant_vectors()
            .iter()
            .position(|x| *x as i64 == id)?;
        let n = Atom::num((value.externals() + 1 + position) as i64);
        return Some(function!(S.p, n, index));
    };
    let loops = value.loops();
    let mut out = Atom::Zero;
    for (i, c) in edge.momentum.iter().enumerate() {
        if *c == 0 {
            continue;
        }
        let (head, n) = if i < loops {
            (S.k, i as i64 + 1)
        } else {
            (S.p, (i - loops) as i64 + 1)
        };
        out += Atom::num(*c) * function!(head, Atom::num(n), index);
    }
    Some(out)
}

/// `(edge id, its mink argument)` of `Q(e, mink(D, ..))` / `Q(e, mink(D))`.
pub(super) fn momentum_parts(view: AtomView<'_>) -> Option<(i64, AtomView<'_>)> {
    let AtomView::Fun(function) = view else {
        return None;
    };
    if function.get_symbol().get_name() != names::MOMENTUM || function.get_nargs() != 2 {
        return None;
    }
    let mut args = function.iter();
    let edge = i64::try_from(args.next()?).ok()?;
    Some((edge, args.next()?))
}

fn is_compact(rep: AtomView<'_>) -> bool {
    matches!(rep, AtomView::Fun(f) if f.get_symbol().get_name() == names::MINK && f.get_nargs() == 1)
}

/// [`is_compact`] in the dimension `dimension` (a scalar product in
/// another Minkowski space is never mapped onto vakint's full `dot`).
fn is_compact_in(rep: AtomView<'_>, dimension: symbolica::atom::Symbol) -> bool {
    is_compact(rep) && spectators::mink_dimension(rep) == Some(Atom::var(dimension).as_view())
}

/// The checks of the vacuum mode. A MARKED value: the record-wide rules it
/// shares with [`FactorizedNumerator::validate`] (reserved names, bounds,
/// weights, paired legs, original cycles, atoms, fields, insertions), the
/// vacuum shape rules (at least one loop; no external momentum on an
/// internal line; one mass scale, at least one massive line; Lorentz open
/// slots only; no projector power of p², which the vacuum evaluation does not
/// apply), then the general contract with the LOOP components of the
/// momenta conserved (structure, loop-momentum conservation, per-factor index
/// analysis, locality, contraction, fermion orientation, scalar prefactor and
/// masses). Not applied: conservation of the external components (they flow
/// through no internal line) and the closed-loop sign and n_f rules
/// (replaced by the vacuum mode's original-cycles rule). An unmarked value:
/// the base's rules ([`validate_vacuum_v1`]).
pub(crate) fn validate_vacuum(value: &FactorizedNumerator) -> Result<()> {
    validate_vacuum_with(value, SpectatorPolicy::Refuse)
}

/// [`validate_vacuum`] under `policy`: [`SpectatorPolicy::Opaque`] admits
/// open slots of any kind; everything else is the same.
pub(crate) fn validate_vacuum_with(
    value: &FactorizedNumerator,
    policy: SpectatorPolicy,
) -> Result<()> {
    // a value with new features: its shape refusals are the caller's
    // mistakes (`Graph`, the same "vacuum: " text), not internal failures
    let refuse = |detail: &str| FactorizedError::Graph {
        detail: format!("vacuum: {detail}"),
    };
    if !value.has_new_features() {
        return validate_vacuum_v1(value, policy);
    }
    if value.kind != FactorizedKind::Direct {
        return Err(FactorizedError::Reserved {
            feature: "the closure kind in the vacuum mode".into(),
        });
    }
    // MARKED SIDE: a marked vacuum value's own atoms get the reserved
    // namespace and wildcard walk of `validate` (the vacuum mode never calls
    // `validate`); an unmarked value is not walked (the base behaviour)
    if super::is_marked(value) {
        value.check_reserved_symbols()?;
    }
    // the bounds of `validate` (depth, ids, edge powers) and the momentum
    // coefficients, which `validate` checks in the contract's momentum rules
    value.check_marked_bounds(true)?;
    if super::is_marked(value) {
        value.check_marked_prefactor()?;
        value.check_paired_legs()?;
        value.check_vacuum_original_cycles()?;
        value.check_marked_atoms()?;
        // every caller field outside the insertions: defined, finite (the
        // entry repeats it with the settings' ε)
        value.check_marked_fields(None)?;
    }
    if !value.insertions.is_empty() {
        // The insertion rules (`Insertion`); the vacuum mode does not run the
        // whole contract (hard parts keep half-edges of a larger graph).
        let edges = value.edges.iter().map(|e| (e.id, e)).collect();
        value.check_insertions(&edges)?;
    }
    let loops = value.loops();
    if loops == 0 {
        return Err(refuse("a vacuum value has at least one loop"));
    }
    let mut mass = None::<&Atom>;
    for edge in &value.edges {
        if edge.momentum.len() != loops + value.externals() {
            return Err(refuse(&format!(
                "edge {}: momentum of the wrong length",
                edge.id
            )));
        }
        if edge.is_external() {
            continue;
        }
        if edge.momentum[loops..].iter().any(|c| *c != 0) {
            return Err(refuse(&format!(
                "edge {} carries an external momentum (not a vacuum integral)",
                edge.id
            )));
        }
        if !edge.mass_squared.is_zero() {
            match mass {
                None => mass = Some(&edge.mass_squared),
                Some(m) if *m == edge.mass_squared => {}
                Some(m) => {
                    return Err(refuse(&format!(
                        "two mass scales ({m} and {}): single-scale vacua only",
                        edge.mass_squared
                    )));
                }
            }
        }
    }
    if mass.is_none() {
        return Err(refuse(
            "no massive line: a massless vacuum integral is scaleless",
        ));
    }
    // The OPEN slots (ports no projector closes, fresh projector slots):
    // Lorentz only. Bispinor ports closed by the caller's gamma projector
    // (a Dirac line closed into a trace) are fine.
    for port in &value.open_slots()? {
        if policy == SpectatorPolicy::Refuse
            && !matches!(port.as_view(), AtomView::Fun(f) if f.get_symbol().get_name() == names::MINK && f.get_nargs() == 2)
        {
            return Err(refuse(&format!(
                "open slot {port}: only Lorentz slots mink(D, index) stay open in the vacuum scope"
            )));
        }
    }
    // the projector's power of p² (`(p²)^p2_power`, the format's step 4):
    // the vacuum evaluation does not apply it, so a marked value must not
    // carry one (an unmarked value: the base, which ignores it)
    if let Some(projector) = &value.projector
        && projector.p2_power != 0
    {
        return Err(refuse(&format!(
            "projector p2_power={}: the vacuum mode does not apply (p²)^p2_power (write p² into the projector or a factor; p2_power must be 0)",
            projector.p2_power
        )));
    }
    // MARKED SIDE: THE GENERAL CONTRACT, with momentum conservation of the
    // LOOP components only (`validate_contract(Some(loops))`): the graph's
    // structure, the loop momenta conserved at every vertex, the per-factor
    // index analysis, locality, contraction and fermion orientation, the
    // scalar prefactor fields and masses. Not applied: conservation of the
    // EXTERNAL components (a vacuum value carries the external momenta on its
    // legs and in its numerator only: no internal line carries one, so they
    // do not balance at a vertex with a leg), and the loop-sign / n_f rules of
    // the closed loops (the vacuum mode's own: `check_vacuum_original_cycles`).
    // An unmarked value: the base behaviour (not run).
    if super::is_marked(value) {
        value.validate_contract(Some(loops))?;
        // the record strings (`check_marked_strings`: what the writer refuses)
        value.check_marked_strings()?;
    }
    Ok(())
}

/// The closed-except-ports scalar of `projector · PROD factors` contracted by
/// idenso and mapped to vakint's vacuum notation (steps 1 and 2), in the
/// value's dimension symbol; and the seconds of the contraction.
pub fn contract_to_vakint_vacuum(value: &FactorizedNumerator) -> Result<(Atom, f64)> {
    contract_to_vakint_vacuum_with(value, &VacuumOptions::default())
}

/// [`contract_to_vakint_vacuum`] with `options` (its algebra and spectator
/// policy; streaming is not read here).
pub fn contract_to_vakint_vacuum_with(
    value: &FactorizedNumerator,
    options: &VacuumOptions,
) -> Result<(Atom, f64)> {
    validate_vacuum_with(value, options.spectators)?;
    let started = Instant::now();
    let contracted = value.contract_naively_with(options.algebra.as_ref())?;
    let contracted = spectators::embed_loop_momenta(value, &contracted, options.algebra.as_ref())?;
    let seconds = started.elapsed().as_secs_f64();
    Ok((
        map_to_vakint_vacuum_with(value, &contracted, options.spectators)?,
        seconds,
    ))
}

/// [`contract_to_vakint_vacuum`] with the contraction STREAMED in `pieces`
/// pieces ([`contract_streamed`]): the same scalar, and the seconds and the
/// number of pieces actually contracted.
pub fn contract_to_vakint_vacuum_streamed(
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    pieces: usize,
) -> Result<(Atom, f64, usize)> {
    contract_to_vakint_vacuum_streamed_with(settings, value, pieces, &VacuumOptions::default())
}

/// [`contract_to_vakint_vacuum_streamed`] with `options`.
pub fn contract_to_vakint_vacuum_streamed_with(
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    pieces: usize,
    options: &VacuumOptions,
) -> Result<(Atom, f64, usize)> {
    validate_vacuum_with(value, options.spectators)?;
    let started = Instant::now();
    let mut network = value.factor_product();
    if let Some(projector) = &value.projector {
        network *= &projector.tensor;
    }
    let (contracted, contracted_pieces) =
        contract_streamed_with(settings, &network, pieces, options.algebra.as_ref())?;
    let contracted = spectators::embed_loop_momenta(value, &contracted, options.algebra.as_ref())?;
    let seconds = started.elapsed().as_secs_f64();
    Ok((
        map_to_vakint_vacuum_with(value, &contracted, options.spectators)?,
        seconds,
        contracted_pieces,
    ))
}

/// Step 2 of the module documentation: an idenso-contracted network in vakint's
/// vacuum notation.
pub(super) fn map_to_vakint_vacuum(value: &FactorizedNumerator, contracted: &Atom) -> Result<Atom> {
    map_to_vakint_vacuum_with(value, contracted, SpectatorPolicy::Refuse)
}

/// [`map_to_vakint_vacuum`] under `policy`. Under every policy a loop momentum
/// in another Minkowski space is refused by name; under
/// [`SpectatorPolicy::Opaque`] loop momenta contracted into spectators become
/// vakint vectors with their index first.
pub(super) fn map_to_vakint_vacuum_with(
    value: &FactorizedNumerator,
    contracted: &Atom,
    policy: SpectatorPolicy,
) -> Result<Atom> {
    spectators::check_foreign_loop_momenta(value, contracted)?;
    let spectated;
    let contracted = if policy == SpectatorPolicy::Opaque {
        let open = value.open_slots()?;
        let explicit = spectators::explicit_words(contracted)?;
        let unslashed = spectators::unslash_loop_momenta(value, &explicit)?;
        spectated = spectators::map_spectator_momenta(value, &unslashed, &open)?;
        &spectated
    } else {
        contracted
    };
    let mapped = map_to_vakint_vacuum_policy(value, contracted, policy)?;
    if policy == SpectatorPolicy::Opaque {
        spectators::check_hidden_loop_momenta(value, &mapped)?;
    }
    Ok(mapped)
}

fn map_to_vakint_vacuum_policy(
    value: &FactorizedNumerator,
    contracted: &Atom,
    policy: SpectatorPolicy,
) -> Result<Atom> {
    if !value.has_new_features() {
        return map_to_vakint_vacuum_v1(value, contracted, policy);
    }
    match map_images_mode() {
        MapImages::Former => {
            map_new_features_policy(value, contracted, &FormerImages { value }, policy)
        }
        MapImages::Memo => {
            map_new_features_policy(value, contracted, &MemoImages::new(value), policy)
        }
        MapImages::Compare => {
            // both computations on the same input; the FORMER result is returned
            let former =
                map_new_features_policy(value, contracted, &FormerImages { value }, policy);
            let memo = map_new_features_policy(value, contracted, &MemoImages::new(value), policy);
            let equal = match (&former, &memo) {
                (Ok(a), Ok(b)) => a == b,
                (Err(a), Err(b)) => a.to_string() == b.to_string(),
                _ => false,
            };
            let counts = MAP_COMPARE.record(equal);
            eprintln!(
                "VAKINT_MAP_COMPARE equal={} fast={} fallback=0 unequal={}",
                u8::from(equal),
                counts.0,
                counts.1
            );
            former
        }
    }
}

/// How [`map_to_vakint_vacuum`] obtains the images of its callback
/// (`VAKINT_MAP_IMAGES`: `former` = computed at every occurrence, as before;
/// unset or `memo` = each distinct image computed once per call and cloned;
/// `compare` = both on every call, the former returned, one
/// `VAKINT_MAP_COMPARE` line per call on stderr). Read once per process.
#[derive(Clone, Copy, PartialEq, Eq)]
enum MapImages {
    Former,
    Memo,
    Compare,
}

fn map_images_mode() -> MapImages {
    static MODE: std::sync::OnceLock<MapImages> = std::sync::OnceLock::new();
    *MODE.get_or_init(|| match std::env::var("VAKINT_MAP_IMAGES").as_deref() {
        Ok("former") => MapImages::Former,
        Ok("compare") => MapImages::Compare,
        _ => MapImages::Memo,
    })
}

/// The COMPARE mode's running counts (equal, unequal) over the process.
struct CompareCounts(std::sync::atomic::AtomicU64, std::sync::atomic::AtomicU64);

impl CompareCounts {
    fn record(&self, equal: bool) -> (u64, u64) {
        use std::sync::atomic::Ordering::Relaxed;
        if equal {
            self.0.fetch_add(1, Relaxed);
        } else {
            self.1.fetch_add(1, Relaxed);
        }
        (self.0.load(Relaxed), self.1.load(Relaxed))
    }
}

static MAP_COMPARE: CompareCounts = CompareCounts(
    std::sync::atomic::AtomicU64::new(0),
    std::sync::atomic::AtomicU64::new(0),
);

/// The two images [`map_to_vakint_vacuum`]'s callback writes: the vakint dot
/// of two edge momenta (`dot(Σ.., Σ..)`) and an edge momentum carrying an open
/// port's raw index; `None` for an id that is neither an edge nor a constant
/// external vector (the callback's failure).
trait VacuumImages {
    fn dot(&self, a: i64, b: i64) -> Option<Atom>;
    fn ported(&self, edge: i64, index: i64) -> Option<Atom>;
}

/// The images computed at every occurrence (the former computation).
struct FormerImages<'a> {
    value: &'a FactorizedNumerator,
}

impl VacuumImages for FormerImages<'_> {
    fn dot(&self, a: i64, b: i64) -> Option<Atom> {
        match (momentum(self.value, a, None), momentum(self.value, b, None)) {
            (Some(x), Some(y)) => Some(S.dot.call((&x, &y))),
            _ => None,
        }
    }
    fn ported(&self, edge: i64, index: i64) -> Option<Atom> {
        momentum(self.value, edge, Some(index))
    }
}

/// The same images, each distinct key computed once by [`FormerImages`] and
/// cloned at its later occurrences (a pure function of the value and the
/// key: the clone is the atom the former computation builds).
struct MemoImages<'a> {
    former: FormerImages<'a>,
    dots: std::cell::RefCell<std::collections::HashMap<(i64, i64), Option<Atom>>>,
    ported: std::cell::RefCell<std::collections::HashMap<(i64, i64), Option<Atom>>>,
}

impl<'a> MemoImages<'a> {
    fn new(value: &'a FactorizedNumerator) -> Self {
        MemoImages {
            former: FormerImages { value },
            dots: Default::default(),
            ported: Default::default(),
        }
    }
}

impl VacuumImages for MemoImages<'_> {
    fn dot(&self, a: i64, b: i64) -> Option<Atom> {
        if let Some(image) = self.dots.borrow().get(&(a, b)) {
            return image.clone();
        }
        let image = self.former.dot(a, b);
        self.dots.borrow_mut().insert((a, b), image.clone());
        image
    }
    fn ported(&self, edge: i64, index: i64) -> Option<Atom> {
        if let Some(image) = self.ported.borrow().get(&(edge, index)) {
            return image.clone();
        }
        let image = self.former.ported(edge, index);
        self.ported
            .borrow_mut()
            .insert((edge, index), image.clone());
        image
    }
}

/// [`map_to_vakint_vacuum`] of a value with new features, its images from
/// `images` (the one traversal both providers share).
#[cfg(test)]
fn map_new_features(
    value: &FactorizedNumerator,
    contracted: &Atom,
    images: &impl VacuumImages,
) -> Result<Atom> {
    map_new_features_policy(value, contracted, images, SpectatorPolicy::Refuse)
}

/// [`map_new_features`] under `policy` (the leftover objects it admits).
fn map_new_features_policy(
    value: &FactorizedNumerator,
    contracted: &Atom,
    images: &impl VacuumImages,
    policy: SpectatorPolicy,
) -> Result<Atom> {
    // the open slots: the ports when there is no projector (raw index PORT + i
    // by position, as always), what a projector leaves open otherwise
    let open = value.open_slots()?;
    let port_index = |slot: AtomView<'_>| {
        open.iter()
            .position(|port| port.as_view() == slot)
            .map(|i| PORT + i as i64)
    };
    let failure = std::cell::Cell::new(None::<String>);
    let mapped = contracted.replace_map(|part, _, out| {
        let AtomView::Fun(function) = part else {
            return;
        };
        let symbol = function.get_symbol();
        let name = symbol.get_name();
        // a scalar product of two edge momenta
        if (name == names::METRIC || name == "spenso::dot") && function.get_nargs() == 2 {
            let args = function.iter().collect::<Vec<_>>();
            if let (Some((a, ra)), Some((b, rb))) =
                (momentum_parts(args[0]), momentum_parts(args[1]))
                && is_compact_in(ra, value.dimension)
                && is_compact_in(rb, value.dimension)
            {
                match images.dot(a, b) {
                    Some(image) => **out = image,
                    None => failure.set(Some(format!("a dot of unknown edges {a}, {b}"))),
                }
                return;
            }
            // a metric between two open ports
            if name == names::METRIC
                && let (Some(i), Some(j)) = (port_index(args[0]), port_index(args[1]))
            {
                **out = S.g.call((Atom::num(i), Atom::num(j)));
                return;
            }
            return;
        }
        // an edge momentum carrying an open port
        if let Some((edge, slot)) = momentum_parts(part)
            && let Some(index) = port_index(slot)
        {
            match images.ported(edge, index) {
                Some(vector) => **out = vector,
                None => failure.set(Some(format!("unknown edge {edge}"))),
            }
        }
    });
    if let Some(detail) = failure.take() {
        return Err(error(detail));
    }
    let mut leftover = None;
    mapped.as_view().visitor(&mut |part| {
        if let AtomView::Fun(function) = part {
            let symbol = function.get_symbol();
            let name = symbol.get_name();
            let refused: &[&str] = match policy {
                SpectatorPolicy::Refuse => &[
                    names::MOMENTUM,
                    "spenso::dot",
                    names::MINK,
                    names::BIS,
                    names::METRIC,
                    names::GAMMA,
                ],
                // spectators ride along (objects of other spaces are shielded
                // later); a hidden loop momentum is refused after the mapping
                SpectatorPolicy::Opaque => &[],
            };
            if refused.contains(&name) {
                leftover = Some(part.to_owned());
            }
        }
        leftover.is_none()
    });
    if let Some(part) = leftover {
        return Err(error(format!(
            "outside the vacuum scope (metrics and momenta with open indices) after idenso: {part}"
        )));
    }
    Ok(mapped)
}

/// How the vacuum entry contracts its network (D5-HARD-KIND 9.4 items 1-2).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Streaming {
    /// One idenso contraction of the whole network (the unstreamed path).
    Off,
    /// The network split into (at most) this many pieces ([`split_network`]),
    /// contracted one after another, added into one sum ([`contract_streamed`]).
    Pieces(usize),
    /// [`stream_pieces_for`] of the size predictor: `Off` when it gives one
    /// piece, else that many pieces.
    Auto,
}

/// Lorentz monomials per piece of the streaming rule.
pub const STREAM_MONOMIALS_PER_PIECE: f64 = 1.0e5;
/// Largest piece count of the streaming rule.
pub const STREAM_MAX_PIECES: usize = 32;

/// THE STREAMING RULE: the piece count for a network that distributes to
/// `monomials` Lorentz monomials ([`distributed_lorentz_monomials`]): 1 up to
/// [`STREAM_MONOMIALS_PER_PIECE`], else the smallest power of two not below
/// `monomials / STREAM_MONOMIALS_PER_PIECE`, at most [`STREAM_MAX_PIECES`].
/// (Measured, D5-HARD-KIND 9.3: nf0 #32's hard terms at D = 3.4e4 / 5.3e5 /
/// 3.2e7 / 1.4e8 get 1 / 8 / 32 / 32 pieces.)
pub fn stream_pieces_for(monomials: f64) -> usize {
    if monomials.is_nan() || monomials <= STREAM_MONOMIALS_PER_PIECE {
        return 1;
    }
    let wanted = (monomials / STREAM_MONOMIALS_PER_PIECE).ceil();
    let mut pieces = 1;
    while (pieces as f64) < wanted && pieces < STREAM_MAX_PIECES {
        pieces *= 2;
    }
    pieces
}

/// One split: a sum into the halves of its terms; a product at its largest
/// sum factor (by byte size, the first of equals) into the halves of that
/// sum's terms, each times the other factors; anything else does not split.
fn split_once(piece: &Atom) -> Option<[Atom; 2]> {
    let halves = |terms: Vec<Atom>| {
        let half = terms.len() / 2;
        (half > 0).then(|| {
            [
                Atom::add_many(terms[..half].iter()),
                Atom::add_many(terms[half..].iter()),
            ]
        })
    };
    match piece.as_view() {
        AtomView::Add(sum) => halves(sum.iter().map(|t| t.to_owned()).collect()),
        AtomView::Mul(product) => {
            let factors = product.iter().collect::<Vec<_>>();
            let mut largest = None::<(usize, usize)>;
            for (i, factor) in factors.iter().enumerate() {
                if let AtomView::Add(_) = factor {
                    let size = factor.get_byte_size();
                    if largest.is_none_or(|(_, best)| size > best) {
                        largest = Some((i, size));
                    }
                }
            }
            let (at, _) = largest?;
            let AtomView::Add(sum) = factors[at] else {
                return None;
            };
            let [a, b] = halves(sum.iter().map(|t| t.to_owned()).collect())?;
            let mut rest = Atom::num(1);
            for (i, factor) in factors.iter().enumerate() {
                if i != at {
                    rest *= factor.to_owned();
                }
            }
            Some([a * &rest, b * &rest])
        }
        _ => None,
    }
}

/// The network as a list of pieces whose sum it is: the largest piece (by byte
/// size, the first of equals) is split ([`split_once`]) until there are
/// `pieces` pieces or none splits. Deterministic: Symbolica's normal form
/// fixes the order of every sum and product.
pub fn split_network(network: &Atom, pieces: usize) -> Vec<Atom> {
    let mut list = vec![network.clone()];
    while list.len() < pieces {
        let mut largest = 0;
        for (i, piece) in list.iter().enumerate() {
            if piece.as_view().get_byte_size() > list[largest].as_view().get_byte_size() {
                largest = i;
            }
        }
        let Some([a, b]) = split_once(&list[largest]) else {
            break;
        };
        list[largest] = a;
        list.insert(largest + 1, b);
    }
    list
}

/// The STREAMED contraction (D5-HARD-KIND 9.4 items 1-2): the network split
/// into `pieces` pieces ([`split_network`]), each contracted by idenso with the
/// open slots kept ([`super::contract_with_idenso`]), one after another, in
/// order, with a resource checkpoint before every piece (the caller's budget
/// can stop the job between pieces); the contracted pieces are added into ONE
/// expanded sum (like terms combine), so that ONE tensor reduction follows.
/// The sum does not depend on the piece count. Returns the sum and the number
/// of pieces contracted.
pub fn contract_streamed(
    settings: &VakintSettings,
    network: &Atom,
    pieces: usize,
) -> Result<(Atom, usize)> {
    contract_streamed_with(settings, network, pieces, None)
}

/// [`contract_streamed`] with the caller's Idenso algebra (`None`: today's).
pub fn contract_streamed_with(
    settings: &VakintSettings,
    network: &Atom,
    pieces: usize,
    algebra: Option<&idenso::tensor::AlgebraSettings>,
) -> Result<(Atom, usize)> {
    let list = split_network(network, pieces.max(1));
    let count = list.len();
    let streamed = settings
        .with_resource_budget(|| {
            let mut sum = Atom::Zero;
            for (i, piece) in list.iter().enumerate() {
                if let Err(limit) = crate::execution::checkpoint() {
                    return Ok(Err(error(format!(
                        "streamed contraction, before piece {} of {count}: {limit}",
                        i + 1
                    ))));
                }
                let closed = match algebra {
                    None => super::contract_with_idenso(piece, false),
                    Some(algebra) => super::oracle::contract_with_idenso_settings(piece, algebra),
                };
                match closed {
                    Ok(closed) => sum += closed,
                    Err(e) => return Ok(Err(e)),
                }
            }
            Ok(Ok(sum.expand()))
        })
        .map_err(|e| error(format!("streamed contraction: {e}")))?;
    Ok((streamed?, count))
}

/// One propagator line of the vacuum topology handed to vakint.
#[derive(Clone, Debug, PartialEq)]
pub struct VacuumLine {
    pub id: usize,
    pub source: usize,
    pub target: usize,
    /// Over the loop momenta only.
    pub momentum: Vec<i64>,
    pub mass_squared: Atom,
    pub power: i64,
}

/// The lines of the vacuum graph: its internal edges with every chain of
/// lines in SERIES merged (a vertex with exactly two internal line ends whose
/// lines carry the same momentum through it and the same mass is removed, the
/// two lines become one with the summed power). This is graph normalisation
/// (vakint's matching takes one line per distinct propagator), as the merged
/// lines of D5 section 1.3; external legs carry no momentum through a vacuum
/// and do not count.
pub fn vacuum_lines(value: &FactorizedNumerator) -> Vec<VacuumLine> {
    let loops = value.loops();
    let mut lines = value
        .edges
        .iter()
        .filter(|edge| !edge.is_external())
        .map(|edge| {
            let (Endpoint::Vertex(source), Endpoint::Vertex(target)) = (edge.source, edge.target)
            else {
                unreachable!("internal edges have two vertices")
            };
            VacuumLine {
                id: edge.id,
                source,
                target,
                momentum: edge.momentum[..loops].to_vec(),
                mass_squared: edge.mass_squared.clone(),
                power: edge.power,
            }
        })
        .collect::<Vec<_>>();
    loop {
        let mut merged = false;
        let mut vertices = lines
            .iter()
            .flat_map(|line| [line.source, line.target])
            .collect::<Vec<_>>();
        vertices.sort_unstable();
        vertices.dedup();
        for v in vertices {
            let ends = lines
                .iter()
                .enumerate()
                .filter(|(_, l)| l.source == v || l.target == v)
                .collect::<Vec<_>>();
            if ends.len() != 2 || ends.iter().any(|(_, l)| l.source == l.target) {
                continue;
            }
            let (ia, a) = (ends[0].0, ends[0].1.clone());
            let (ib, b) = (ends[1].0, ends[1].1.clone());
            if a.mass_squared != b.mass_squared {
                continue;
            }
            // a into v, b out of v (reversing a line flips its momentum)
            let (a_from, a_in) = if a.target == v {
                (a.source, a.momentum.clone())
            } else {
                (a.target, a.momentum.iter().map(|c| -c).collect())
            };
            let (b_to, b_out) = if b.source == v {
                (b.target, b.momentum.clone())
            } else {
                (b.source, b.momentum.iter().map(|c| -c).collect())
            };
            if a_in != b_out {
                continue;
            }
            let line = VacuumLine {
                id: a.id.min(b.id),
                source: a_from,
                target: b_to,
                momentum: a_in,
                mass_squared: a.mass_squared.clone(),
                power: a.power + b.power,
            };
            let (first, second) = (ia.min(ib), ia.max(ib));
            lines.remove(second);
            lines[first] = line;
            merged = true;
            break;
        }
        if !merged {
            break;
        }
    }
    lines.sort_by_key(|line| line.id);
    lines
}

/// The massive closure of a vacuum graph with ONE massive line among massless
/// ones ([`vacuum_backend`]): the massive (closing) line is cut and its
/// momentum becomes the head `p(1)` of the massless p-integral of the other
/// lines.
#[derive(Clone, Debug, PartialEq)]
pub struct VacuumCut {
    /// The closing line (merged: its power is the chain's).
    pub line: VacuumLine,
    /// Every vacuum loop momentum `k(i)` (i = 1..L) and its image over the cut
    /// loop momenta `k(1..L-1)` and the head `p(1)`: a unimodular change of
    /// basis in which the closing line's momentum is `p(1)`.
    pub routing: Vec<(Atom, Atom)>,
    /// The cut graph, the massless lines with their cut momenta: when a line
    /// still carries a cut loop momentum, `topo(PROD prop(id, edge(s,t),
    /// momentum, 0, power))` of ALL of them, the lines that carry the head
    /// alone included (the cut stays one connected two-point graph, as
    /// gammalooprs's `VacuumCut` writes it); when none does (one loop),
    /// `PROD dot(p(1),p(1))^-power` (the loop-free closure input).
    pub topology: Atom,
}

/// How [`evaluate_factorized_vacuum`] integrates a vacuum graph, derived from
/// its lines (module documentation, step 3).
#[derive(Clone, Debug, PartialEq)]
pub enum VacuumBackend {
    /// Every line massive with the one mass: vakint's single-scale families.
    Family,
    /// One massive line among massless ones: the massive closure.
    Closure(VacuumCut),
    /// One massive line that no massless line depends on: exactly zero.
    Scaleless,
}

/// The back end of the lines of a vacuum graph with `loops` loops (module
/// documentation, step 3): every line massive -> family; exactly one massive
/// line -> its cut ([`VacuumCut`]); several massive lines among massless ones
/// -> an error (neither a single-scale family nor one closure).
///
/// The routing: with `m` the closing line's momentum over `k(1..L)` and `j`
/// its last loop momentum with a nonzero coefficient `s = m_j = +-1`,
/// `k(j) -> s (p(1) - SUM_{i != j} m_i k(i))` and every other `k(i)` keeps
/// its order among `k(1..L-1)`; a massless line `SUM_i c_i k(i)` becomes
/// `SUM_{i != j} (c_i - c_j s m_i) k(i) + c_j s p(1)`. A line on `p(1)` alone
/// stays a propagator of the cut graph unless the cut has no loop left.
pub fn vacuum_backend(lines: &[VacuumLine], loops: usize) -> Result<VacuumBackend> {
    let massive = lines
        .iter()
        .filter(|line| !line.mass_squared.is_zero())
        .collect::<Vec<_>>();
    if massive.len() == lines.len() {
        return Ok(VacuumBackend::Family);
    }
    let [closing] = massive.as_slice() else {
        return Err(error(format!(
            "{} massive lines among {} lines (after series merging): neither a single-scale family (every line massive) nor one closing line",
            massive.len(),
            lines.len()
        )));
    };
    let m = &closing.momentum;
    let Some(j) = m.iter().rposition(|c| *c != 0) else {
        return Err(error(format!(
            "line {}: carries no loop momentum",
            closing.id
        )));
    };
    let sign = m[j];
    if sign.abs() != 1 {
        return Err(error(format!(
            "line {}: momentum {m:?} has no unit coefficient to solve for",
            closing.id
        )));
    }
    let position = |i: usize| if i < j { i } else { i - 1 };
    let cut_loop = |i: usize| S.k.call(position(i) as i64 + 1);
    let head = S.p.call(1);
    let routing = (0..loops)
        .map(|i| {
            let image = if i == j {
                let mut image = Atom::num(sign) * &head;
                for (l, c) in m.iter().enumerate() {
                    if l != j && *c != 0 {
                        image += Atom::num(-sign * c) * cut_loop(l);
                    }
                }
                image
            } else {
                cut_loop(i)
            };
            (S.k.call(i as i64 + 1), image)
        })
        .collect::<Vec<_>>();
    let mut propagators = Atom::num(1);
    let mut loop_lines = 0;
    let mut tree = Atom::num(1);
    let propagator = |line: &VacuumLine, momentum: Atom| {
        S.prop.call((
            line.id as i64,
            S.edge.call((line.source as i64, line.target as i64)),
            momentum,
            Atom::Zero,
            Atom::num(line.power),
        ))
    };
    let mut depends = false;
    for line in lines.iter().filter(|line| line.id != closing.id) {
        let c = &line.momentum;
        let mut cut = vec![0i64; loops - 1];
        for i in (0..loops).filter(|i| *i != j) {
            cut[position(i)] = c[i] - c[j] * sign * m[i];
        }
        let on_head = c[j] * sign;
        depends |= on_head != 0;
        if cut.iter().all(|x| *x == 0) {
            if on_head.abs() != 1 {
                return Err(error(format!(
                    "line {}: momentum {c:?} vanishes or is not +-p(1) after the cut",
                    line.id
                )));
            }
            tree *= S.dot.call((&head, &head)).pow(Atom::num(-line.power));
            propagators *= propagator(line, Atom::num(on_head) * &head);
            continue;
        }
        let mut momentum = Atom::Zero;
        for (a, x) in cut.iter().enumerate() {
            if *x != 0 {
                momentum += Atom::num(*x) * S.k.call(a as i64 + 1);
            }
        }
        if on_head != 0 {
            momentum += Atom::num(on_head) * &head;
        }
        propagators *= propagator(line, momentum);
        loop_lines += 1;
    }
    if !depends {
        return Ok(VacuumBackend::Scaleless);
    }
    let topology = if loop_lines > 0 {
        S.topo.call(propagators)
    } else {
        tree
    };
    Ok(VacuumBackend::Closure(VacuumCut {
        line: (*closing).clone(),
        routing,
        topology,
    }))
}

/// `(external tensor, coefficient)` of a reduced vacuum numerator: the
/// monomials in the purely external objects (`g(i, j)`, `p(j, i)`,
/// `dot(p(a), p(b))`) and their scalar coefficients in the loop momenta.
fn external_tensors(numerator: &Atom) -> Vec<(Atom, Atom)> {
    let mut external = std::collections::BTreeSet::new();
    numerator.as_view().visitor(&mut |part| {
        if let AtomView::Fun(function) = part {
            let symbol = function.get_symbol();
            let external_dot = symbol == S.dot
                && function
                    .iter()
                    .all(|v| matches!(v, AtomView::Fun(f) if f.get_symbol() == S.p));
            if symbol == S.g || (symbol == S.p && function.get_nargs() == 2) || external_dot {
                external.insert(part.to_owned());
                return false;
            }
        }
        true
    });
    let external = external.into_iter().collect::<Vec<_>>();
    if external.is_empty() {
        vec![(Atom::num(1), numerator.clone())]
    } else {
        numerator.coefficient_list::<i8>(&external)
    }
}

/// The integrand as vakint's ONE term, read off its top-level product: the
/// entry builds it as `numerator × topo(..)`, so the topology is one factor
/// and the numerator the product of the others (exactly the pair vakint's
/// `split_integrals` returns, without its `coefficient_list` over the whole
/// expanded integrand, which dominated the entry's single-core reduction:
/// D5-HARD-KIND section 12); a bare topology is the term with numerator 1.
/// `None` for any other shape.
fn vacuum_term(input: &Atom) -> Result<Option<VakintTerm>> {
    let is_topo = |view: AtomView<'_>| matches!(view, AtomView::Fun(f) if f.get_symbol() == S.topo);
    if is_topo(input.as_view()) {
        let numerator = Atom::num(1);
        let vectors = VakintTerm::identify_vectors_in_numerator(numerator.as_view())
            .map_err(|e| error(e.to_string()))?;
        return Ok(Some(VakintTerm {
            integral: input.clone(),
            numerator,
            vectors,
        }));
    }
    let AtomView::Mul(product) = input.as_view() else {
        return Ok(None);
    };
    let mentions_topo = |view: AtomView<'_>| {
        let mut found = false;
        view.visitor(&mut |part| {
            found |= is_topo(part);
            !found
        });
        found
    };
    let (topologies, factors): (Vec<_>, Vec<_>) = product.iter().partition(|f| is_topo(*f));
    let [integral] = topologies.as_slice() else {
        return Ok(None);
    };
    if factors.iter().any(|f| mentions_topo(*f)) {
        return Ok(None);
    }
    let numerator = factors
        .iter()
        .fold(Atom::num(1), |product, factor| product * factor.to_owned());
    let vectors = VakintTerm::identify_vectors_in_numerator(numerator.as_view())
        .map_err(|e| error(e.to_string()))?;
    Ok(Some(VakintTerm {
        integral: integral.to_owned(),
        numerator,
        vectors,
    }))
}

/// Vakint's vacuum tensor reduction (dot notation) of the integrand `input`:
/// its one term ([`vacuum_term`]) reduced directly, else `Vakint::tensor_reduce`.
fn reduce_vacuum(vakint: &Vakint, settings: &VakintSettings, input: &Atom) -> Result<Atom> {
    let mut reducing = settings.clone();
    reducing.use_dot_product_notation = true;
    match vacuum_term(input)? {
        Some(term) => {
            let mut expression = VakintExpression(vec![term]);
            expression
                .tensor_reduce(vakint, &reducing)
                .map_err(|e| error(e.to_string()))?;
            Ok(expression.into())
        }
        None => vakint
            .tensor_reduce(&reducing, input.as_view())
            .map_err(|e| error(e.to_string())),
    }
}

/// The closure back end (module documentation, step 3): vakint's vacuum
/// tensor reduction of `input` ([`reduce_vacuum`]), then every external
/// tensor's coefficient through the massive closure of `cut`, all closures of
/// one value in one batch.
fn evaluate_closure(
    vakint: &Vakint,
    settings: &VakintSettings,
    input: &Atom,
    cut: &VacuumCut,
) -> Result<Atom> {
    let (tensors, inputs) = closure_inputs(vakint, settings, input, cut)?;
    let direct = matches!(cut.topology.as_view(), AtomView::Fun(f) if f.get_symbol() == S.topo);
    let values = if direct {
        MassiveClosure::evaluate_direct_batch(vakint, settings, &inputs)
            .map_err(|e| error(e.to_string()))?
    } else {
        inputs
            .iter()
            .map(|(closure, input)| {
                closure
                    .evaluate(vakint, settings, input.ordinary().as_view())
                    .map_err(|e| error(e.to_string()))
            })
            .collect::<Result<Vec<_>>>()?
    };
    let mut value = Atom::Zero;
    for (tensor, coefficient) in tensors.iter().zip(values) {
        value += tensor * coefficient;
    }
    Ok(value)
}

/// The first half of [`evaluate_closure`]: vakint's vacuum tensor reduction of
/// `input` ([`reduce_vacuum`]) and, per external tensor, the tensor and the
/// massive closure of its scalar coefficient through `cut` (not evaluated).
pub(super) type TensorClosures = (Vec<Atom>, Vec<(MassiveClosure, DirectClosureInput)>);

/// See [`TensorClosures`]: the external tensors and their closure inputs.
pub(super) fn closure_inputs(
    vakint: &Vakint,
    settings: &VakintSettings,
    input: &Atom,
    cut: &VacuumCut,
) -> Result<TensorClosures> {
    let reduced = reduce_vacuum(vakint, settings, input)?;
    let expression = VakintExpression::try_from(reduced).map_err(|e| error(e.to_string()))?;
    let mut tensors = Vec::new();
    let mut coefficients = Vec::new();
    for term in &expression.0 {
        for (tensor, coefficient) in external_tensors(&term.numerator.expand()) {
            let mut leftover = None;
            coefficient.as_view().visitor(&mut |part| {
                if let AtomView::Fun(function) = part {
                    let symbol = function.get_symbol();
                    if symbol == S.p
                        || symbol == S.g
                        || (symbol == S.k && function.get_nargs() != 1)
                    {
                        leftover = Some(part.to_owned());
                    }
                }
                leftover.is_none()
            });
            if let Some(part) = leftover {
                return Err(error(format!(
                    "the vacuum tensor reduction left {part} in a scalar coefficient"
                )));
            }
            tensors.push(tensor);
            coefficients.push(coefficient);
        }
    }
    let closure = MassiveClosure {
        momentum: S.p.call(1),
        mass_squared: cut.line.mass_squared.clone(),
        power: cut.line.power,
    };
    let inputs = coefficients
        .into_iter()
        .map(|numerator| {
            (
                closure.clone(),
                DirectClosureInput {
                    topology: cut.topology.clone(),
                    routing: cut.routing.clone(),
                    numerator,
                },
            )
        })
        .collect::<Vec<_>>();
    Ok((tensors, inputs))
}

/// `PROD prop(id, edge(s,t), momentum, mass², power)` of the vacuum lines
/// (the argument of `topo(..)` of the integrand).
pub(super) fn vacuum_topology(lines: &[VacuumLine]) -> Atom {
    let mut topology = Atom::num(1);
    for line in lines {
        let mut momentum = Atom::Zero;
        for (i, c) in line.momentum.iter().enumerate() {
            if *c != 0 {
                momentum += Atom::num(*c) * S.k.call(i as i64 + 1);
            }
        }
        topology *= S.prop.call((
            line.id as i64,
            S.edge.call((line.source as i64, line.target as i64)),
            momentum,
            line.mass_squared.clone(),
            Atom::num(line.power),
        ));
    }
    topology
}

/// Lines of equal momentum: two lines that carry the same momentum (up to its sign) with the
/// same mass without meeting at a vertex of their own (the two lines that join
/// two self-energy insertions into a ring) are one propagator to a power: one
/// of them is contracted (its two vertices become one, momentum conservation
/// holds at the joined vertex) and its power added to the other. The
/// integrand is unchanged; vakint identifies the merged form (a ring of two
/// bubbles becomes its pinched three-loop family) and neither the lines in
/// series nor the ring as such. A contraction that would make any line a
/// self-loop is not done. The input of the vacuum entry only (the closure
/// path keeps [`vacuum_lines`]).
fn merge_equal_momenta(lines: &[VacuumLine]) -> Vec<VacuumLine> {
    let mut lines = lines.to_vec();
    'merge: loop {
        for i in 0..lines.len() {
            for j in 0..lines.len() {
                if i == j {
                    continue;
                }
                let (a, b) = (&lines[i], &lines[j]);
                let negated = b.momentum.iter().map(|c| -c).collect::<Vec<_>>();
                if a.mass_squared != b.mass_squared
                    || (a.momentum != b.momentum && a.momentum != negated)
                    || a.source == a.target
                    || b.source == b.target
                {
                    continue;
                }
                // contract b: its target becomes its source
                let (keep, gone) = (b.source, b.target);
                let joined = |v: usize| if v == gone { keep } else { v };
                let self_loop = lines
                    .iter()
                    .enumerate()
                    .any(|(n, l)| n != j && joined(l.source) == joined(l.target));
                if self_loop {
                    continue;
                }
                let power = b.power;
                lines.remove(j);
                let i = if j < i { i - 1 } else { i };
                for line in &mut lines {
                    line.source = joined(line.source);
                    line.target = joined(line.target);
                }
                lines[i].power += power;
                continue 'merge;
            }
        }
        break;
    }
    lines
}

/// [`vacuum_topology`] with the lines numbered `1..n` in id order:
/// the topology of the vacuum entry's own input. The caller's ids (after
/// series merging, the smaller id of a chain) need not be contiguous, and
/// vakint requires `1..n` of a topology it does not match.
fn vacuum_topology_numbered(lines: &[VacuumLine]) -> Atom {
    let mut topology = Atom::num(1);
    // vakint numbers the lines of a topology 1..n (it requires it of a
    // topology it does not match); the lines come sorted by the caller's ids
    for (position, line) in lines.iter().enumerate() {
        let mut momentum = Atom::Zero;
        for (i, c) in line.momentum.iter().enumerate() {
            if *c != 0 {
                momentum += Atom::num(*c) * S.k.call(i as i64 + 1);
            }
        }
        topology *= S.prop.call((
            position as i64 + 1,
            S.edge.call((line.source as i64, line.target as i64)),
            momentum,
            line.mass_squared.clone(),
            Atom::num(line.power),
        ));
    }
    topology
}

/// The integrand vakint receives (module documentation): `prefactor ×
/// scalar × topo(PROD prop(id, edge(s,t), momentum, mass², power))`, `D → 4 −
/// 2ε`; and the contraction's seconds.
pub fn vakint_vacuum_input(
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    prefactor: &Atom,
) -> Result<(Atom, f64)> {
    vakint_vacuum_input_streamed(settings, value, prefactor, Streaming::Off)
        .map(|(input, seconds, _)| (input, seconds))
}

/// [`vakint_vacuum_input`] with the contraction streamed as `streaming` says
/// (`Auto` reads as `Off` here: the caller resolves it); also the number of
/// pieces contracted (0: unstreamed).
pub fn vakint_vacuum_input_streamed(
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    prefactor: &Atom,
    streaming: Streaming,
) -> Result<(Atom, f64, usize)> {
    let options = VacuumOptions {
        streaming,
        ..VacuumOptions::default()
    };
    let (input, seconds, pieces, _) = vacuum_input_with(settings, value, prefactor, &options)?;
    Ok((input, seconds, pieces))
}

/// [`vakint_vacuum_input_streamed`] with `options` (`Auto` streaming reads as
/// `Off` here: the caller resolves it), and the shield of the spectators of other dimensions (empty under
/// [`SpectatorPolicy::Refuse`]) that restores the objects of other Minkowski
/// spaces after the integration.
fn vacuum_input_with(
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    prefactor: &Atom,
    options: &VacuumOptions,
) -> Result<(Atom, f64, usize, spectators::Shield)> {
    // a marked value called here directly: the entry check too; the
    // record itself is walked by validate_vacuum
    if !matches!(value.kind, FactorizedKind::Closure(_)) {
        if super::is_marked(value) {
            // the settings' rule before any computing rule
            super::check_master_modes(settings)?;
        }
        super::check_marked_entry(
            value,
            prefactor,
            vk_symbol!(&settings.epsilon_symbol),
            Some(settings.number_of_terms_in_epsilon_expansion),
        )?;
        super::check_entry_names(value, prefactor, settings)?;
    }
    value.check_insertion_epsilon(vk_symbol!(&settings.epsilon_symbol).get_name())?;
    let (scalar, seconds, pieces) = match options.streaming {
        Streaming::Pieces(n) => {
            contract_to_vakint_vacuum_streamed_with(settings, value, n, options)?
        }
        Streaming::Off | Streaming::Auto => {
            let (scalar, seconds) = contract_to_vakint_vacuum_with(value, options)?;
            (scalar, seconds, 0)
        }
    };
    let mut shield = spectators::Shield::default();
    let scalar = match options.spectators {
        SpectatorPolicy::Refuse => scalar,
        SpectatorPolicy::Opaque => shield.apply(value, &scalar),
    };
    let topology = vacuum_topology_numbered(&merge_equal_momenta(&vacuum_lines(value)));
    let epsilon = Atom::var(vk_symbol!(&settings.epsilon_symbol));
    let in_epsilon = Atom::num(4) - Atom::num(2) * epsilon;
    let input = (prefactor * scalar * S.topo.call(topology))
        .replace(Atom::var(value.dimension))
        .with(in_epsilon);
    Ok((input, seconds, pieces, shield))
}

/// The vakint-notation value mapped back to the caller's notation: raw port
/// indices to the port slots, `p(j)` to `Q(x_j, ..)` of the external leg of
/// `p(j)` or of the constant external vector `x_j` (an edge outside the
/// graph); an external vector without either stays `p(j)`.
pub fn to_caller_notation(value: &FactorizedNumerator, vakint_value: &Atom) -> Atom {
    if !value.has_new_features() {
        return to_caller_notation_v1(value, vakint_value);
    }
    let q = symbolica::symbol!(names::MOMENTUM);
    let open = value.open_slots().unwrap_or_else(|_| value.ports.clone());
    // the representation `mink(D)` of the caller's scalar products: from the
    // first open Lorentz slot, else from the first Lorentz port (a projector
    // that closes every port leaves no open slot; the ports still name D)
    // the representation `mink(D)` of the caller's scalar products is
    // the value's own (formerly taken from the first Lorentz port: none without
    // one, and another space's for a port in another space)
    let rep = Some(function!(
        symbolica::symbol!(names::MINK),
        Atom::var(value.dimension)
    ));
    // a raw index, or a representation slot `mink(D', raw index)`
    let port = |index: AtomView<'_>| {
        let raw = match index {
            AtomView::Fun(f) if f.get_nargs() == 2 => {
                f.iter().nth(1).and_then(|i| i64::try_from(i).ok())
            }
            _ => i64::try_from(index).ok(),
        };
        raw.and_then(|i| usize::try_from(i - PORT).ok())
            .and_then(|i| open.get(i).cloned())
    };
    let constant = value.constant_vectors();
    let leg = |j: AtomView<'_>| {
        let j = i64::try_from(j)
            .ok()
            .and_then(|j| usize::try_from(j - 1).ok())?;
        match value.external_edges.get(j) {
            Some(leg) => *leg,
            None => constant.get(j - value.externals()).copied(),
        }
    };
    // vakint's index notation of an external invariant (`p(1, x)^2`,
    // settings without dot notation) closed into the caller's scalar product
    let paired =
        spectators::close_external_pairs(vakint_value, &|index| port(index).is_some(), &|j| {
            Some(function!(q, Atom::num(leg(j)? as i64), rep.clone()?))
        });
    let vakint_value = &paired;
    let mapped = vakint_value.replace_map(|part, _, out| {
        let AtomView::Fun(function) = part else {
            return;
        };
        let args = function.iter().collect::<Vec<_>>();
        if function.get_symbol() == S.g && args.len() == 2 {
            if let (Some(a), Some(b)) = (port(args[0]), port(args[1])) {
                **out = function!(ETS.metric, a, b);
            }
        } else if function.get_symbol() == S.p && args.len() == 2 {
            if let (Some(x), Some(slot)) = (leg(args[0]), port(args[1])) {
                **out = function!(q, Atom::num(x as i64), slot);
            }
        } else if function.get_symbol() == S.dot && args.len() == 2 {
            let vector = |v: AtomView<'_>| match v {
                AtomView::Fun(f) if f.get_symbol() == S.p && f.get_nargs() == 1 => {
                    leg(f.iter().next().unwrap())
                }
                _ => None,
            };
            if let (Some(x), Some(y), Some(rep)) = (vector(args[0]), vector(args[1]), rep.as_ref())
            {
                **out = function!(
                    SPENSO_TAG.dot,
                    function!(q, Atom::num(x as i64), rep),
                    function!(q, Atom::num(y as i64), rep)
                );
            }
        }
    });
    close_caller_metrics(&mapped, &port)
}

/// THE CLOSED FORM of a value vakint hands back (lane-sites4's finding, INBOX
/// 185/190): vakint's own metric is never left contracted with a caller
/// tensor. A factor `g(x, port)` of vakint's tensor reduction whose other
/// index `x` is the slot `mink(D, x)` of exactly one caller tensor in the same
/// product (the open Dirac structure's `gamma(.., mink(D, x))`) becomes that
/// tensor with the port's slot: `g(x, p)·T(.., mink(D, x))` -> `T(.., slot_p)`,
/// an index rename (exact). Anything else stays as it is, and
/// [`check_caller_value`] refuses it where the value is returned.
fn close_caller_metrics(value: &Atom, port: &dyn Fn(AtomView<'_>) -> Option<Atom>) -> Atom {
    fn close(view: AtomView<'_>, port: &dyn Fn(AtomView<'_>) -> Option<Atom>) -> Atom {
        match view {
            AtomView::Add(sum) => {
                let terms = sum.iter().map(|t| close(t, port)).collect::<Vec<_>>();
                Atom::add_many(terms.iter())
            }
            AtomView::Mul(product) => {
                let mut factors = product.iter().map(|f| close(f, port)).collect::<Vec<_>>();
                'renames: loop {
                    for g in 0..factors.len() {
                        let AtomView::Fun(f) = factors[g].as_view() else { continue };
                        if f.get_symbol() != S.g || f.get_nargs() != 2 {
                            continue;
                        }
                        let args = f.iter().map(|a| a.to_owned()).collect::<Vec<_>>();
                        let (index, slot) = match (port(args[0].as_view()), port(args[1].as_view())) {
                            (None, Some(slot)) => (args[0].clone(), slot),
                            (Some(slot), None) => (args[1].clone(), slot),
                            _ => continue,
                        };
                        // the partner: exactly one Lorentz slot `mink(D, index)` among the other factors
                        let mut partners = Vec::new();
                        for (j, factor) in factors.iter().enumerate() {
                            if j == g {
                                continue;
                            }
                            // a partner inside a power is a contraction already: no rename
                            if matches!(factor.as_view(), AtomView::Pow(_)) {
                                continue;
                            }
                            factor.as_view().visitor(&mut |part| {
                                if let AtomView::Fun(s) = part
                                    && s.get_symbol().get_name() == names::MINK
                                    && s.get_nargs() == 2
                                    && s.iter().nth(1) == Some(index.as_view())
                                {
                                    partners.push((j, part.to_owned()));
                                    return false;
                                }
                                true
                            });
                        }
                        let [(j, partner)] = partners.as_slice() else { continue };
                        let same_rep = match (partner.as_view(), slot.as_view()) {
                            (AtomView::Fun(a), AtomView::Fun(b)) => {
                                a.get_symbol() == b.get_symbol() && a.iter().next() == b.iter().next()
                            }
                            _ => false,
                        };
                        if !same_rep {
                            continue;
                        }
                        let j = *j;
                        factors[j] = factors[j].replace(partner.clone()).with(slot.clone());
                        factors.remove(g);
                        continue 'renames;
                    }
                    break;
                }
                Atom::mul_many(factors.iter())
            }
            other => other.to_owned(),
        }
    }
    close(value.as_view(), port)
}

/// [`to_caller_notation`] and the check that nothing is left for the caller
/// to contract ([`check_caller_value`]): the form in which vakint returns a
/// closure record's value and the structures of its linear form.
pub fn to_caller_notation_checked(value: &FactorizedNumerator, vakint_value: &Atom) -> Result<Atom> {
    let caller = to_caller_notation(value, vakint_value);
    check_caller_value(&caller).map_err(|detail| FactorizedError::Evaluation {
        detail: format!("{}: the value vakint returns is not closed: {detail}", value.label),
    })?;
    Ok(caller)
}

/// What a value vakint returns may not hold (the caller's finish restores
/// notation only, lane-sites4's finding): a metric of vakint's tensor
/// reduction (contracted with a caller tensor, or without a port), a vakint
/// vector whose index is no port, a loop momentum, an indexed tensor inside a
/// power (an inverse, or a square: a contraction), or a Lorentz or spinor slot
/// repeated inside one term. `Err` names the first.
pub fn check_caller_value(value: &Atom) -> std::result::Result<(), String> {
    let mut problem = None;
    value.as_view().visitor(&mut |part| {
        if problem.is_some() {
            return false;
        }
        match part {
            AtomView::Fun(f) if f.get_symbol() == S.g => problem = Some(format!("a vakint metric left: {part}")),
            AtomView::Fun(f) if f.get_symbol() == S.k => problem = Some(format!("a loop momentum: {part}")),
            AtomView::Fun(f) if f.get_symbol() == S.p && f.get_nargs() == 2 => {
                problem = Some(format!("a vakint vector with an index the caller does not own: {part}"))
            }
            AtomView::Pow(p) => {
                let (base, _) = p.get_base_exp();
                let mut indexed = false;
                base.visitor(&mut |inner| {
                    if let AtomView::Fun(f) = inner {
                        let symbol = f.get_symbol();
                        let name = symbol.get_name();
                        indexed |= ((name == names::MINK || name == names::BIS) && f.get_nargs() == 2)
                            || (f.get_symbol() == S.p && f.get_nargs() == 2);
                    }
                    !indexed
                });
                if indexed {
                    problem = Some(format!("an indexed tensor inside a power (a contraction or an inverse): {part}"));
                }
            }
            _ => {}
        }
        problem.is_none()
    });
    if let Some(problem) = problem {
        return Err(problem);
    }
    let terms = match value.as_view() {
        AtomView::Add(sum) => sum.iter().collect::<Vec<_>>(),
        other => vec![other],
    };
    for term in terms {
        let mut seen = std::collections::BTreeMap::<String, usize>::new();
        term.visitor(&mut |part| {
            if let AtomView::Fun(f) = part {
                let symbol = f.get_symbol();
                let name = symbol.get_name();
                if (name == names::MINK || name == names::BIS) && f.get_nargs() == 2 {
                    *seen.entry(part.to_canonical_string()).or_default() += 1;
                    return false;
                }
            }
            true
        });
        if let Some((slot, _)) = seen.iter().find(|(_, n)| **n > 1) {
            return Err(format!("the slot {slot} repeated in one term (a contraction left to the caller)"));
        }
    }
    Ok(())
}

/// Evaluate a single-scale VACUUM value (module documentation) times
/// `prefactor` with vakint's existing vacuum evaluation (a family, or the
/// massive closure when one line is massive); open ports stay open.
pub fn evaluate_factorized_vacuum(
    vakint: &Vakint,
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    prefactor: &Atom,
) -> Result<VacuumValue> {
    evaluate_factorized_vacuum_streamed(vakint, settings, value, prefactor, Streaming::Auto)
}

/// [`evaluate_factorized_vacuum`] with the contraction streamed as `streaming`
/// says ([`Streaming`]; the default entry uses `Auto`). The value does not
/// depend on the choice: every piece count gives the same contracted sum.
pub fn evaluate_factorized_vacuum_streamed(
    vakint: &Vakint,
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    prefactor: &Atom,
    streaming: Streaming,
) -> Result<VacuumValue> {
    let options = VacuumOptions {
        streaming,
        ..VacuumOptions::default()
    };
    evaluate_factorized_vacuum_with(vakint, settings, value, prefactor, &options)
}

/// [`evaluate_factorized_vacuum`] with `options` ([`VacuumOptions`]): the
/// caller's Idenso algebra, the spectator policy and the streaming. With
/// [`VacuumOptions::default`] it is [`evaluate_factorized_vacuum`].
///
/// The returned value (`VacuumValue::value`) is in the caller's notation.
/// Under [`SpectatorPolicy::Opaque`] its open words can hold summed dummy
/// indices `mink(D, vakint::vacuum_index(n))` that the final Idenso pass could
/// not contract: they are part of the value and the caller must treat them as
/// dummies (rename them before combining two values or inserting one next to
/// an object with the same labels). Colour kept in the numerator is slow (see
/// [`SpectatorPolicy::Opaque`]).
pub fn evaluate_factorized_vacuum_with(
    vakint: &Vakint,
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    prefactor: &Atom,
    options: &VacuumOptions,
) -> Result<VacuumValue> {
    // a marked value: the separately supplied prefactor gets the checks of
    // the record's prefactor fields, the settings' epsilon the caller-symbol
    // rule (no-ops for an unmarked value: the base behaviour; the closure
    // kind keeps its earlier refusal of this entry, `Reserved`)
    if !matches!(value.kind, super::FactorizedKind::Closure(_)) {
        if super::is_marked(value) {
            // the settings' rule before any computing rule
            super::check_master_modes(settings)?;
        }
        super::check_marked_entry(
            value,
            prefactor,
            vk_symbol!(&settings.epsilon_symbol),
            Some(settings.number_of_terms_in_epsilon_expansion),
        )?;
        super::check_entry_names(value, prefactor, settings)?;
        super::check_data_atoms_catalogue(value, vakint)?;
    }
    // the new record kinds do not depend on the caller's tensor reduction or
    // notation (evaluate::is_new_kind); values accepted before keep them
    let pinned;
    let settings = if super::evaluate::is_new_kind(value) {
        pinned = super::evaluate::pinned_settings(settings);
        &pinned
    } else {
        settings
    };
    // Lane unknown-masters: strict refusal once, on this call's summed value.
    if let Some(_boundary) = crate::public_result_boundary() {
        let inner = crate::unknown_master_coefficients_carried(settings);
        let result = evaluate_factorized_vacuum_with(vakint, &inner, value, prefactor, options)?;
        vakint
            .refuse_unknown_master_coefficients(settings, &result.vakint_value)
            .map_err(|error| FactorizedError::Evaluation {
                detail: error.to_string(),
            })?;
        return Ok(result);
    }
    // the resource guard (H2): refuse, naming the predicted size, rather than
    // run into the caller's process memory budget
    let mut network = value.factor_product();
    if let Some(projector) = &value.projector {
        network *= &projector.tensor;
    }
    let predicted_monomials = distributed_lorentz_monomials(network.as_view());
    if let Some(limit) = settings.rustred_resources.max_process_rss_bytes {
        let bound = contract_first_bound_bytes(predicted_monomials);
        if bound > limit as f64 {
            return Err(error(format!(
                "the uncontracted network distributes to D = {predicted_monomials:.3e} Lorentz monomials; its contraction is bounded by {bound:.3e} bytes, above the budget of {limit} bytes"
            )));
        }
    }
    let streaming = match options.streaming {
        Streaming::Auto => match stream_pieces_for(predicted_monomials) {
            1 => Streaming::Off,
            n => Streaming::Pieces(n),
        },
        other => other,
    };
    let resolved = VacuumOptions {
        streaming,
        ..options.clone()
    };
    let (input, contract_seconds, pieces, shield) =
        vacuum_input_with(settings, value, prefactor, &resolved)?;
    let backend = vacuum_backend(&vacuum_lines(value), value.loops())?;
    if options.spectators == SpectatorPolicy::Opaque
        && matches!(backend, VacuumBackend::Closure(_))
        && (!shield.is_empty() || spectators::has_open_words(&input))
    {
        return Err(error(
            "spectators with one massive line among massless ones (the massive closure back end): not supported",
        ));
    }
    let started = Instant::now();
    let vakint_value = match &backend {
        VacuumBackend::Family => vakint
            .evaluate(settings, input.as_view())
            .map_err(|e| error(e.to_string()))?,
        VacuumBackend::Closure(cut) => evaluate_closure(vakint, settings, &input, cut)?,
        VacuumBackend::Scaleless => Atom::Zero,
    };
    let evaluate_seconds = started.elapsed().as_secs_f64();
    let vakint_value = shield.restore(&vakint_value);
    let mut caller = to_caller_notation(value, &vakint_value);
    if options.spectators == SpectatorPolicy::Opaque && spectators::has_open_words(&caller) {
        let algebra = options
            .algebra
            .clone()
            .unwrap_or_else(|| super::oracle::default_algebra(false));
        caller = spectators::finish_open_words(
            value,
            &caller,
            vk_symbol!(&settings.epsilon_symbol),
            &algebra,
        )?;
    }
    // (the vacuum caller notation keeps p(j) of an external vector without a
    // leg, and its scalar products, in vakint notation: allowed here)
    super::backstop::check_result(value, prefactor, settings, &caller, true)?;
    // the value in vakint's notation is returned too (`vakint_value`): the
    // same check, in vakint's notation
    super::backstop::check_result(value, prefactor, settings, &vakint_value, true)?;
    Ok(VacuumValue {
        value: caller,
        vakint_value,
        input,
        backend,
        predicted_monomials,
        pieces,
        contract_seconds,
        evaluate_seconds,
    })
}

// The base's vacuum rules and mappings, verbatim, for values without new
// features.

/// The base's `validate_vacuum`, verbatim (the rules of a value without new
/// features: [`FactorizedNumerator::has_new_features`]).
fn validate_vacuum_v1(value: &FactorizedNumerator, policy: SpectatorPolicy) -> Result<()> {
    if value.kind != FactorizedKind::Direct {
        return Err(FactorizedError::Reserved {
            feature: "the closure kind in the vacuum mode".into(),
        });
    }
    if !value.insertions.is_empty() {
        return Err(FactorizedError::Reserved {
            feature: "insertions".into(),
        });
    }
    let loops = value.loops();
    if loops == 0 {
        return Err(error("a vacuum value has at least one loop"));
    }
    let mut mass = None::<&Atom>;
    for edge in &value.edges {
        if edge.momentum.len() != loops + value.externals() {
            return Err(error(format!(
                "edge {}: momentum of the wrong length",
                edge.id
            )));
        }
        if edge.is_external() {
            continue;
        }
        if edge.momentum[loops..].iter().any(|c| *c != 0) {
            return Err(error(format!(
                "edge {} carries an external momentum (not a vacuum integral)",
                edge.id
            )));
        }
        if !edge.mass_squared.is_zero() {
            match mass {
                None => mass = Some(&edge.mass_squared),
                Some(m) if *m == edge.mass_squared => {}
                Some(m) => {
                    return Err(error(format!(
                        "two mass scales ({m} and {}): single-scale vacua only",
                        edge.mass_squared
                    )));
                }
            }
        }
    }
    if mass.is_none() {
        return Err(error(
            "no massive line: a massless vacuum integral is scaleless",
        ));
    }
    for port in &value.ports {
        if policy == SpectatorPolicy::Refuse
            && !matches!(port.as_view(), AtomView::Fun(f) if f.get_symbol().get_name() == names::MINK && f.get_nargs() == 2)
        {
            return Err(error(format!(
                "port {port}: only Lorentz ports mink(D, index) are in the vacuum scope"
            )));
        }
    }
    Ok(())
}

/// The base's `map_to_vakint_vacuum`, verbatim (the rules of a value without new
/// features: [`FactorizedNumerator::has_new_features`]).
fn map_to_vakint_vacuum_v1(
    value: &FactorizedNumerator,
    contracted: &Atom,
    policy: SpectatorPolicy,
) -> Result<Atom> {
    let port_index = |slot: AtomView<'_>| {
        value
            .ports
            .iter()
            .position(|port| port.as_view() == slot)
            .map(|i| PORT + i as i64)
    };
    let failure = std::cell::Cell::new(None::<String>);
    let mapped = contracted.replace_map(|part, _, out| {
        let AtomView::Fun(function) = part else {
            return;
        };
        let symbol = function.get_symbol();
        let name = symbol.get_name();
        // a scalar product of two edge momenta
        if (name == names::METRIC || name == "spenso::dot") && function.get_nargs() == 2 {
            let args = function.iter().collect::<Vec<_>>();
            if let (Some((a, ra)), Some((b, rb))) =
                (momentum_parts(args[0]), momentum_parts(args[1]))
                && is_compact_in(ra, value.dimension)
                && is_compact_in(rb, value.dimension)
            {
                match (momentum(value, a, None), momentum(value, b, None)) {
                    (Some(x), Some(y)) => **out = S.dot.call((&x, &y)),
                    _ => failure.set(Some(format!("a dot of unknown edges {a}, {b}"))),
                }
                return;
            }
            // a metric between two open ports
            if name == names::METRIC
                && let (Some(i), Some(j)) = (port_index(args[0]), port_index(args[1]))
            {
                **out = S.g.call((Atom::num(i), Atom::num(j)));
                return;
            }
            return;
        }
        // an edge momentum carrying an open port
        if let Some((edge, slot)) = momentum_parts(part)
            && let Some(index) = port_index(slot)
        {
            match momentum(value, edge, Some(index)) {
                Some(vector) => **out = vector,
                None => failure.set(Some(format!("unknown edge {edge}"))),
            }
        }
    });
    if let Some(detail) = failure.take() {
        return Err(error(detail));
    }
    let mut leftover = None;
    mapped.as_view().visitor(&mut |part| {
        if let AtomView::Fun(function) = part {
            let symbol = function.get_symbol();
            let name = symbol.get_name();
            let refused: &[&str] = match policy {
                SpectatorPolicy::Refuse => &[
                    names::MOMENTUM,
                    "spenso::dot",
                    names::MINK,
                    names::BIS,
                    names::METRIC,
                    names::GAMMA,
                ],
                // spectators ride along (objects of other spaces are shielded
                // later); a hidden loop momentum is refused after the mapping
                SpectatorPolicy::Opaque => &[],
            };
            if refused.contains(&name) {
                leftover = Some(part.to_owned());
            }
        }
        leftover.is_none()
    });
    if let Some(part) = leftover {
        return Err(error(format!(
            "outside the vacuum scope (metrics and momenta with open indices) after idenso: {part}"
        )));
    }
    Ok(mapped)
}

/// The base's `to_caller_notation`, verbatim (the rules of a value without new
/// features: [`FactorizedNumerator::has_new_features`]).
fn to_caller_notation_v1(value: &FactorizedNumerator, vakint_value: &Atom) -> Atom {
    let q = symbolica::symbol!(names::MOMENTUM);
    // the value's own representation (see `to_caller_notation`)
    let rep = Some(function!(
        symbolica::symbol!(names::MINK),
        Atom::var(value.dimension)
    ));
    // a raw index, or a representation slot `mink(D', raw index)`
    let port = |index: AtomView<'_>| {
        let raw = match index {
            AtomView::Fun(f) if f.get_nargs() == 2 => {
                f.iter().nth(1).and_then(|i| i64::try_from(i).ok())
            }
            _ => i64::try_from(index).ok(),
        };
        raw.and_then(|i| usize::try_from(i - PORT).ok())
            .and_then(|i| value.ports.get(i).cloned())
    };
    let constant = value.constant_vectors();
    let leg = |j: AtomView<'_>| {
        let j = i64::try_from(j)
            .ok()
            .and_then(|j| usize::try_from(j - 1).ok())?;
        match value.external_edges.get(j) {
            Some(leg) => *leg,
            None => constant.get(j - value.externals()).copied(),
        }
    };
    // index-notation pairs (see `to_caller_notation`)
    let paired =
        spectators::close_external_pairs(vakint_value, &|index| port(index).is_some(), &|j| {
            Some(function!(q, Atom::num(leg(j)? as i64), rep.clone()?))
        });
    paired.replace_map(|part, _, out| {
        let AtomView::Fun(function) = part else {
            return;
        };
        let args = function.iter().collect::<Vec<_>>();
        if function.get_symbol() == S.g && args.len() == 2 {
            if let (Some(a), Some(b)) = (port(args[0]), port(args[1])) {
                **out = function!(ETS.metric, a, b);
            }
        } else if function.get_symbol() == S.p && args.len() == 2 {
            if let (Some(x), Some(slot)) = (leg(args[0]), port(args[1])) {
                **out = function!(q, Atom::num(x as i64), slot);
            }
        } else if function.get_symbol() == S.dot && args.len() == 2 {
            let vector = |v: AtomView<'_>| match v {
                AtomView::Fun(f) if f.get_symbol() == S.p && f.get_nargs() == 1 => {
                    leg(f.iter().next().unwrap())
                }
                _ => None,
            };
            if let (Some(x), Some(y), Some(rep)) = (vector(args[0]), vector(args[1]), rep.as_ref())
            {
                **out = function!(
                    SPENSO_TAG.dot,
                    function!(q, Atom::num(x as i64), rep),
                    function!(q, Atom::num(y as i64), rep)
                );
            }
        }
    })
}

mod expanded;
mod spectators;

pub use expanded::evaluate_factorized_vacuum_expanded;

#[cfg(test)]
mod tests;

#[cfg(test)]
mod options_tests;

#[cfg(test)]
mod bmhv_tests;

/// lane-sites4's finding (INBOX 185/190): the closed form of a returned value.
#[cfg(test)]
mod closed_value_tests {
    use symbolica::atom::{Atom, AtomCore, AtomView};
    use symbolica::{function, symbol};

    use super::{check_caller_value, close_caller_metrics, names};
    use crate::symbols::S;

    fn slot(rep: &str, dim: &Atom, index: Atom) -> Atom {
        function!(symbol!(rep), dim, index)
    }

    /// `g(x, port)·gamma(.., mink(D, x))` (the open Dirac structure beside
    /// vakint's metric, as GammaLoop's recursive tests produced it) is
    /// `gamma(.., port slot)`; a metric without a partner, with two
    /// partners or of another representation stays and is refused by the check.
    #[test]
    fn vakint_metrics_are_renamed_into_the_callers_slots() {
        crate::Vakint::initialize_vakint_symbols();
        let dim = Atom::var(symbol!(names::DIMENSION));
        let x = function!(symbol!("gammalooprs::dummy"), 1000000);
        let port_slot = slot(names::MINK, &dim, function!(symbol!(names::HEDGE), 0, 1));
        let raw_port = Atom::num(1_000_000_001i64);
        let port = |index: AtomView<'_>| (index == raw_port.as_view()).then(|| port_slot.clone());
        let gamma = |lorentz: Atom| {
            function!(
                symbol!(names::GAMMA),
                slot(names::BIS, &Atom::num(4), Atom::num(2)),
                slot(names::BIS, &Atom::num(4), Atom::num(5)),
                lorentz
            )
        };
        let metric = function!(S.g, &x, &raw_port);
        let value = Atom::num(3) * &metric * gamma(slot(names::MINK, &dim, x.clone())) * Atom::var(symbol!("cr_test_c"))
            + Atom::var(symbol!("cr_test_d")) * gamma(port_slot.clone());
        let closed = close_caller_metrics(&value, &port);
        let expected = (Atom::num(3) * Atom::var(symbol!("cr_test_c")) + Atom::var(symbol!("cr_test_d"))) * gamma(port_slot.clone());
        assert!((closed.clone() - expected).expand().is_zero(), "{closed}");
        assert!(check_caller_value(&closed).is_ok());
        // no partner: the metric stays and the check refuses it
        let lone = &metric * Atom::var(symbol!("cr_test_c"));
        let kept = close_caller_metrics(&lone, &port);
        assert!(kept.contains_symbol(S.g));
        assert!(check_caller_value(&kept).unwrap_err().contains("vakint metric"));
        // two partners (the index already contracted between caller tensors): untouched, refused
        let other = function!(
            symbol!(names::GAMMA),
            slot(names::BIS, &Atom::num(4), Atom::num(6)),
            slot(names::BIS, &Atom::num(4), Atom::num(7)),
            slot(names::MINK, &dim, x.clone())
        );
        let two = &metric * gamma(slot(names::MINK, &dim, x.clone())) * other;
        assert!(check_caller_value(&close_caller_metrics(&two, &port)).is_err());
    }

    /// The check: what a returned value may not hold (the two refusals of the
    /// former GammaLoop contraction move here), and closed forms it accepts.
    #[test]
    fn a_returned_value_with_something_to_contract_is_refused() {
        crate::Vakint::initialize_vakint_symbols();
        let dim = Atom::var(symbol!(names::DIMENSION));
        let q = |e: i64, index: Atom| function!(symbol!(names::MOMENTUM), e, slot(names::MINK, &dim, index));
        let qd = |e: i64| function!(symbol!(names::MOMENTUM), e, function!(symbol!(names::MINK), &dim));
        let dot = |a: i64, b: i64| function!(symbol!(names::DOT), qd(a), qd(b));
        for (value, why) in [
            (q(0, Atom::num(77)).pow(Atom::num(-1)), "inside a power"),
            (q(0, Atom::num(77)).pow(Atom::num(2)), "inside a power"),
            (function!(S.dot, function!(S.k, 1), function!(S.p, 0)).pow(Atom::num(-1)), "loop momentum"),
            (q(0, Atom::num(5)) * q(1, Atom::num(5)), "repeated"),
            (function!(S.p, 1, 7) * q(1, Atom::num(7)), "index the caller does not own"),
        ] {
            let error = check_caller_value(&value).unwrap_err();
            assert!(error.contains(why), "{value}: {error}");
        }
        for value in [
            dot(0, 0).pow(Atom::num(-1)) * q(0, Atom::num(3)),
            (dot(0, 0) + dot(0, 1)).pow(Atom::num(-2)),
            q(0, Atom::num(3)) * q(1, Atom::num(4)) + dot(0, 1) * function!(symbol!(names::METRIC), slot(names::MINK, &dim, Atom::num(3)), slot(names::MINK, &dim, Atom::num(4))),
        ] {
            assert!(check_caller_value(&value).is_ok(), "{value}");
        }
    }
}
