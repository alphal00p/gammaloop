//! THE admission of declared exact constants in engine keys. ONE rule (`feynkit_renorm::constants::KEY_ADMISSIONS`)
//! read in ONE place by every engine path: graph keys, coloured elements (both mass states), the exact reduction's
//! grouping, the display keys, and the re-checks of records read back (erasure, compare-records).
//!
//! A constant is admitted only through a typed context ([`AdmissionContext`]): the scheme of the key form, the
//! VALIDATED loop count of the graph or element ([`ValidatedLoops`], never a key, a text, a store header or an
//! order) and its ghost number (`ghost_of`). Without a context (`None`) nothing is admitted. An admitted constant
//! is admitted LINEARLY only, on the key as written ([`raises_master_constant`]).

use std::collections::{BTreeMap, BTreeSet};

use linnet::half_edge::subgraph::SuBitGraph;
use serde_json::Value;
use symbolica::atom::{Atom, AtomCore, AtomView};

pub use feynkit_renorm::constants::{Ghost, Scheme};

use crate::{
    graph::Graph,
    model::Model,
    uv::{UltravioletGraph, evaluation::LaurentKeys, lorentz::LorentzCtx},
};

/// The rule's name, for records and refusals.
pub const RULE: &str = "gammalooprs::uv::admission/1";

/// The master constants found per read key `"r,k"`: the distinct atoms, in Symbolica's canonical text with the
/// namespace stripped, sorted. Evidence only (the record field `master_constants_found`): nothing decides on it.
pub type MasterConstantsFound = BTreeMap<String, Vec<String>>;

/// A loop count by which C1 may admit: typed from the graph (never from a key, a text, a store header or an order).
///
/// ```
/// use gammalooprs::{graph::Graph, uv::admission::ValidatedLoops};
///
/// fn loops(graph: &Graph) -> Option<u32> {
///     ValidatedLoops::of_graph(graph).ok().map(ValidatedLoops::get)
/// }
/// # let _ = loops;
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ValidatedLoops(u32);

impl ValidatedLoops {
    /// The graph's full filter's cycle number, checked against its loop momentum basis (P's `record_loops`).
    ///
    /// # Errors
    ///
    /// [`LoopCountsDiffer`] when the two counts differ.
    pub fn of_graph(graph: &Graph) -> Result<Self, LoopCountsDiffer> {
        let cycles = graph.n_loops(&graph.full_filter());
        let basis = graph.loop_momentum_basis.loop_edges.len();
        match u32::try_from(cycles) {
            Ok(typed) if cycles == basis => Ok(Self(typed)),
            Ok(typed) => Err(LoopCountsDiffer { typed, basis }),
            Err(_) => Err(LoopCountsDiffer {
                typed: u32::MAX,
                basis,
            }),
        }
    }

    /// An element's support (`graph.n_loops(filter)`, as `evaluation.rs` computes `ElementRecord::loops`). A cycle
    /// number beyond `u32` is read as `u32::MAX`, which no row of the table admits.
    pub fn of_support(graph: &Graph, filter: &SuBitGraph) -> Self {
        Self(u32::try_from(graph.n_loops(filter)).unwrap_or(u32::MAX))
    }

    /// The count as a number.
    pub fn get(self) -> u32 {
        self.0
    }

    /// A count stated by a test (the engine's own tests only).
    #[cfg(test)]
    pub(crate) fn stated(loops: u32) -> Self {
        Self(loops)
    }
}

/// The two loop counts of a graph differ: its typed count ([`ValidatedLoops::of_graph`], by which C1 admits a
/// constant) and the loop edges of its loop momentum basis (the record's `loops` field). The run stops.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
#[error(
    "the graph's typed loop count {typed} (the full filter's cycle number) differs from its loop momentum basis \
     ({basis} loop edges), the record's loops (refused)"
)]
pub struct LoopCountsDiffer {
    /// The full filter's cycle number.
    pub typed: u32,
    /// The loop edges of the loop momentum basis.
    pub basis: usize,
}

/// The ghost number of a support: one iff a vertex of the support has an insertion role (`breaking`) of the scheme.
/// THE one predicate of the element records, of the graph's direct readout and of C1's context.
pub(crate) fn ghost_of(graph: &Graph, filter: &SuBitGraph, model: &Model, lorentz: &LorentzCtx) -> Ghost {
    if graph
        .support_roles(filter, model)
        .is_disjoint(&lorentz.insertion_roles())
    {
        Ghost::Zero
    } else {
        Ghost::One
    }
}

/// Why a record read back gives no admission context (the erasure or the comparison refuses by name).
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum ReplayAdmissionError {
    /// The record's `key_form` is none of the engine's forms.
    #[error("the record's key form {0} gives no admission scheme (refused)")]
    KeyForm(String),
    /// The record's or element's ghost number cannot be read.
    #[error("the ghost number cannot be read: {0} (refused)")]
    Ghost(String),
    /// The record's or element's loop count cannot be read.
    #[error("the loop count cannot be read: {0} (refused)")]
    Loops(String),
    /// An element with more loops than its record.
    #[error("an element of {element} loops in a record of {record} loops (refused)")]
    ElementLoops {
        /// The element's `loops`.
        element: u32,
        /// The record's `loops`.
        record: u32,
    },
}

/// What C1 admits by. `None` everywhere a context is not known: nothing is admitted.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AdmissionContext {
    scheme: Scheme,
    loops: ValidatedLoops,
    ghost: Ghost,
}

impl AdmissionContext {
    /// The context of a graph or element evaluated under `lorentz`: direct iff the settings choose the direct method.
    pub(crate) fn new(lorentz: &LorentzCtx, loops: ValidatedLoops, ghost: Ghost) -> Self {
        Self {
            scheme: if lorentz.is_direct() {
                Scheme::Direct
            } else {
                Scheme::Tagged
            },
            loops,
            ghost,
        }
    }

    /// A context stated by a test (the engine's own tests only).
    #[cfg(test)]
    pub(crate) fn stated(scheme: Scheme, loops: u32, ghost: Ghost) -> Self {
        Self {
            scheme,
            loops: ValidatedLoops::stated(loops),
            ghost,
        }
    }

    /// The scheme.
    pub fn scheme(&self) -> Scheme {
        self.scheme
    }

    /// The validated loop count.
    pub fn loops(&self) -> u32 {
        self.loops.get()
    }

    /// The ghost number.
    pub fn ghost(&self) -> Ghost {
        self.ghost
    }

    /// A record read back: its validated fields, never the graph. The scheme from `key_form`; the loops from `loops`
    /// (validated at write time: a record whose counts differ is never written); the ghost number, for a direct
    /// record, from its certificate `constant` (`not_requested` is ghost zero; `complete`, `zero_convergent_root` and
    /// `incomplete` ghost one), cross-checked against its class's ghost number read on its legs; for a tagged record,
    /// that class ghost number (`class_ghost_number`), 0 or 1 required.
    ///
    /// # Errors
    ///
    /// [`ReplayAdmissionError`].
    pub fn replay_record(record: &Value, model: &Model) -> Result<Self, ReplayAdmissionError> {
        use feynkit_renorm::direct::{COMPLETE, CONSTANT_FIELD, INCOMPLETE, NOT_REQUESTED, ZERO_CONVERGENT_ROOT};
        let scheme = scheme_of(record)?;
        let loops = record_loops(record)?;
        let ghost = match scheme {
            Scheme::Direct => {
                let certified = match record[CONSTANT_FIELD].as_str() {
                    Some(NOT_REQUESTED) => Ghost::Zero,
                    Some(COMPLETE | ZERO_CONVERGENT_ROOT | INCOMPLETE) => Ghost::One,
                    _ => {
                        return Err(ReplayAdmissionError::Ghost(format!(
                            "direct certificate {}",
                            record[CONSTANT_FIELD]
                        )));
                    }
                };
                // the certificate cross-checked against the class's ghost number
                let n = class_ghost_number(record, model)?;
                if i64::from(certified.number()) != n {
                    return Err(ReplayAdmissionError::Ghost(format!(
                        "direct certificate {} (ghost {}) against the legs' ghost number {n}",
                        record[CONSTANT_FIELD],
                        certified.number()
                    )));
                }
                certified
            }
            Scheme::Tagged => {
                let n = class_ghost_number(record, model)?;
                u64::try_from(n)
                    .ok()
                    .and_then(Ghost::of_number)
                    .ok_or_else(|| ReplayAdmissionError::Ghost(format!("ghost number {n}")))?
            }
        };
        Ok(Self {
            scheme,
            loops: ValidatedLoops(loops),
            ghost,
        })
    }

    /// An element of a record read back: its `loops` and `ghost_number` (both written by the engine), the scheme
    /// the record's. `element.loops <= record.loops` is required, and the loops are read before the ghost number. A
    /// coloured element (prescription `ColouredPolePart`) or a checked one (`checks` written) must state both.
    /// `Ok(None)` only for an element verified non-coloured (neither) that states no `ghost_number` (C1 does not
    /// read it).
    ///
    /// # Errors
    ///
    /// [`ReplayAdmissionError`].
    pub fn replay_element(record: &Value, element: &Value) -> Result<Option<Self>, ReplayAdmissionError> {
        let coloured = element["prescription"] == "ColouredPolePart" || element.get("checks").is_some();
        if !coloured && element["ghost_number"].is_null() {
            return Ok(None);
        }
        let scheme = scheme_of(record)?;
        let record_loops = record_loops(record)?;
        let loops = element["loops"]
            .as_u64()
            .and_then(|l| u32::try_from(l).ok())
            .ok_or_else(|| ReplayAdmissionError::Loops(format!("element loops {}", element["loops"])))?;
        if loops > record_loops {
            return Err(ReplayAdmissionError::ElementLoops {
                element: loops,
                record: record_loops,
            });
        }
        let ghost = element["ghost_number"]
            .as_u64()
            .and_then(Ghost::of_number)
            .ok_or_else(|| ReplayAdmissionError::Ghost(format!("element ghost_number {}", element["ghost_number"])))?;
        Ok(Some(Self {
            scheme,
            loops: ValidatedLoops(loops),
            ghost,
        }))
    }
}

/// The scheme of a record's `key_form`.
fn scheme_of(record: &Value) -> Result<Scheme, ReplayAdmissionError> {
    record["key_form"]
        .as_str()
        .and_then(Scheme::of_key_form)
        .ok_or_else(|| ReplayAdmissionError::KeyForm(record["key_form"].to_string()))
}

/// A record's `loops`.
fn record_loops(record: &Value) -> Result<u32, ReplayAdmissionError> {
    record["loops"]
        .as_u64()
        .and_then(|l| u32::try_from(l).ok())
        .ok_or_else(|| ReplayAdmissionError::Loops(format!("record loops {}", record["loops"])))
}

/// The ghost number of a record's class, read on its `legs` in `model` (the model the engine loaded). A leg's CLASS
/// particle is the incoming one: the leg's particle when its `flow` is `sink` (the momentum enters the graph,
/// renormalize.rs `legs`), its antiparticle when `source` (`feynkit_renorm::group_graphs::Scheme::process`: a class
/// particle of negative PDG code is the OUTGOING leg of its antiparticle). The class's ghost number is the sum of the
/// written `ghost_number`s of these particles; the writer (`feynkit_renorm::writer`, the particle record) writes each
/// particle's `ghost_number` as its field's `FieldInfo::ghost_number`, so this is
/// `feynkit_renorm::matching::ghost_number` of the class's fields (antighosts `agh_*` at -1, sources at
/// `-1 - ghost`, a conjugate's own entry) and `feynkit_renorm::group_graphs::Scheme::ghost_number` of its particles.
/// A leg without a particle or a flow is refused.
fn class_ghost_number(record: &Value, model: &Model) -> Result<i64, ReplayAdmissionError> {
    let legs = record["legs"]
        .as_array()
        .ok_or_else(|| ReplayAdmissionError::Ghost(format!("legs {}", record["legs"])))?;
    let mut n: i64 = 0;
    for leg in legs {
        let name = leg["particle"]
            .as_str()
            .ok_or_else(|| ReplayAdmissionError::Ghost(format!("leg {leg}: no particle")))?;
        let particle = model
            .particle(name)
            .map_err(|e| ReplayAdmissionError::Ghost(format!("leg particle {name}: {e}")))?;
        let incoming = match leg["flow"].as_str() {
            Some("sink") => particle,
            Some("source") => model
                .antiparticle(particle)
                .map_err(|e| ReplayAdmissionError::Ghost(format!("the antiparticle of {name}: {e}")))?,
            _ => return Err(ReplayAdmissionError::Ghost(format!("leg {leg}: no flow"))),
        };
        n = n
            .checked_add(incoming.ghost_number)
            .ok_or_else(|| ReplayAdmissionError::Ghost("the legs' ghost numbers overflow".to_owned()))?;
    }
    Ok(n)
}

/// Whether `view` is a master constant (C1; identity, never a name prefix): `EulerGamma` and `RustRedConstant` (by
/// name), Symbolica's built-in Euler constant `euler_gamma` (by identity: Vakint converts its `EulerGamma` to it),
/// Vakint's internal `vakint::zeta`, and the FUNCTION heads of Vakint's exact constants
/// ([`crate::uv::records::vakint_constant_heads`], Symbolica's `zeta` among them, at every argument). A symbol whose
/// name merely starts with `zeta` is not a constant, and a model parameter named `euler_gamma` is not Symbolica's.
pub fn is_master_constant(view: AtomView<'_>) -> bool {
    let symbol = match view {
        AtomView::Fun(f) => f.get_symbol(),
        AtomView::Var(v) => v.get_symbol(),
        _ => return false,
    };
    let name = symbol.get_stripped_name();
    name == "EulerGamma"
        || name == "RustRedConstant"
        || symbol == symbolica::transcendental::euler_gamma()
        || symbol.get_name() == "vakint::zeta"
        || crate::uv::records::is_vakint_constant_head(symbol)
}

/// Whether `view`, a factor in the key `key` read under `ctx`, is an ADMITTED constant (one atom):
/// `of_key_function(view)` is a declared constant, `ctx` is known, and the KEY rule admits it at
/// `(ctx.scheme, ctx.ghost, ctx.loops, key.0, key.1)`.
pub fn admitted_atom(view: AtomView<'_>, ctx: Option<AdmissionContext>, key: (u32, u32)) -> bool {
    let Some(ctx) = ctx else {
        return false;
    };
    match feynkit_renorm::constants::of_key_function(view) {
        Ok(Some(d)) => feynkit_renorm::constants::admitted_in_key(ctx.scheme, ctx.ghost, ctx.loops.get(), key.0, key.1)
            .contains(d),
        _ => false,
    }
}

/// THE per-key C1 predicate for master constants: any master constant not admitted at `(ctx, key)`, or an admitted
/// one of degree above one as written (`admitted_degree`).
pub fn raises_master_constant(value: &Atom, ctx: Option<AdmissionContext>, key: (u32, u32)) -> bool {
    let admitted = |view: AtomView<'_>| admitted_atom(view, ctx, key);
    let mut raised = false;
    value.visitor(&mut |view| {
        if raised {
            return false;
        }
        if is_master_constant(view) && !admitted(view) {
            raised = true;
        }
        true
    });
    raised || admitted_degree(value.as_view(), &admitted).is_none_or(|degree| degree > 1)
}

/// The degree of `view`, as written, in the constants `admitted` admits; `None` where one of them stands where a
/// polynomial of degree one cannot hold it: inside a function's argument, in a power's base (a square, a root, a
/// denominator: a negative power) or in an exponent. A sum has the largest degree of its terms, a product the sum of
/// its factors' degrees, so `zeta(3) * (h + zeta(3))` has degree 2 unexpanded, and `(g + h) * zeta(3)` degree 1. The
/// decision reads the atom as written: expansion never RAISES the degree. LIMIT: a key whose expanded value is linear
/// may be flagged (`zeta3*(h+zeta3) - zeta3^2`); that leads to a refusal, never to an admission.
fn admitted_degree(view: AtomView<'_>, admitted: &impl Fn(AtomView<'_>) -> bool) -> Option<u32> {
    if admitted(view) {
        return Some(1);
    }
    let holds = |part: AtomView<'_>| {
        let mut found = false;
        part.visitor(&mut |inner| {
            found = found || admitted(inner);
            !found
        });
        found
    };
    match view {
        AtomView::Add(sum) => sum
            .iter()
            .try_fold(0, |degree, term| Some(degree.max(admitted_degree(term, admitted)?))),
        AtomView::Mul(product) => product
            .iter()
            .try_fold(0, |degree, factor| Some(degree + admitted_degree(factor, admitted)?)),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            (!holds(base) && !holds(exponent)).then_some(0)
        }
        AtomView::Fun(_) => (!holds(view)).then_some(0),
        _ => Some(0),
    }
}

/// The evidence (P's `master_constants_found_in`, moved): per read key `"r,k"` holding one, the distinct master
/// constants ([`is_master_constant`], admitted or not) in Symbolica's canonical text with the namespace stripped,
/// sorted; `read` selects the keys (C1's own read set).
///
/// ```
/// use gammalooprs::uv::admission::master_constants_found_in;
///
/// let zeta = symbolica::transcendental::zeta();
/// let keys = std::collections::BTreeMap::from([((0, 0), zeta.call(3)), ((0, 2), zeta.call(3))]);
/// let found = master_constants_found_in(&keys, |r, k| k >= 1 || (r, k) == (0, 0));
/// assert_eq!(found["0,0"], vec!["zeta(3)".to_owned()]);
/// assert_eq!(found.len(), 2);
/// ```
pub fn master_constants_found_in(keys: &LaurentKeys, read: impl Fn(u32, u32) -> bool) -> MasterConstantsFound {
    use crate::graph::parse::string_utils::ToOrderedSimple;
    let mut found = BTreeMap::new();
    for ((r, k), value) in keys {
        if !read(*r, *k) {
            continue;
        }
        let mut atoms = BTreeSet::new();
        value.visitor(&mut |view| {
            if is_master_constant(view) {
                atoms.insert(view.to_ordered_simple());
            }
            true
        });
        if !atoms.is_empty() {
            found.insert(format!("{r},{k}"), atoms.into_iter().collect());
        }
    }
    found
}

/// C1's read set: the pole keys `k >= 1`, and with `constant` (the direct method) the key `(0, 0)`.
pub fn reads_key(constant: bool) -> impl Fn(u32, u32) -> bool {
    move |r, k| k >= 1 || (constant && (r, k) == (0, 0))
}

#[cfg(test)]
mod tests {
    //! The per-key C1 rule. `v = c * zeta(3) * X`, `X` a local monomial. The KEY rule depends on the scheme,
    //! not on the direct option, so "A/C" is the scheme `Direct` (the grouping under A and C is tested in
    //! `exact_zero_tests`).
    use std::collections::BTreeMap;

    use symbolica::{
        atom::{Atom, AtomCore},
        function, symbol,
    };

    use super::{AdmissionContext, Ghost, Scheme, master_constants_found_in, raises_master_constant, reads_key};
    use crate::uv::{evaluation::LaurentKeys, exact_zero::MassState, records::ForestChecks};

    fn zeta3() -> Atom {
        symbolica::transcendental::zeta().call(3)
    }

    /// A local monomial `X`.
    fn x() -> Atom {
        Atom::var(symbol!("uv_admission::g")) * Atom::var(symbol!("uv_admission::p")).pow(Atom::num(2))
    }

    /// `v = c * zeta(3) * X`.
    fn v() -> Atom {
        Atom::num((3, 7)) * zeta3() * x()
    }

    fn ctx(scheme: Scheme, loops: u32, ghost: Ghost) -> Option<AdmissionContext> {
        Some(AdmissionContext::stated(scheme, loops, ghost))
    }

    /// Whether `value` at `key` under `ctx` raises `master_constant` (C1's per-key rule, `of_value`).
    fn flagged(value: &Atom, ctx: Option<AdmissionContext>, key: (u32, u32)) -> bool {
        let flag = ForestChecks::of_value(value, ctx, key).master_constant;
        assert_eq!(flag, raises_master_constant(value, ctx, key), "one predicate");
        flag
    }

    /// Without a context (a record read without its graph) nothing is admitted, at any key.
    #[test]
    fn e1_no_context_admits_nothing() {
        for key in [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 3)] {
            assert!(flagged(&v(), None, key), "{key:?}");
        }
        assert!(ForestChecks::of_keys(&LaurentKeys::from([((0, 1), v())])).master_constant);
    }

    /// Tagged, ghost 0, three loops: `(0, 1)` only.
    #[test]
    fn e2_tagged_ghost_zero() {
        let c = ctx(Scheme::Tagged, 3, Ghost::Zero);
        assert!(!flagged(&v(), c, (0, 1)));
        for key in [(0, 2), (0, 3), (1, 1)] {
            assert!(flagged(&v(), c, key), "{key:?}");
        }
    }

    /// Tagged, ghost 1, three loops: `(1, 1)` only.
    #[test]
    fn e3_tagged_ghost_one() {
        let c = ctx(Scheme::Tagged, 3, Ghost::One);
        assert!(!flagged(&v(), c, (1, 1)));
        for key in [(1, 2), (1, 3), (0, 1)] {
            assert!(flagged(&v(), c, key), "{key:?}");
        }
    }

    /// Direct, ghost 0, three loops: `(0, 1)` only.
    #[test]
    fn e4_direct_ghost_zero() {
        let c = ctx(Scheme::Direct, 3, Ghost::Zero);
        assert!(!flagged(&v(), c, (0, 1)));
        for key in [(0, 2), (0, 0)] {
            assert!(flagged(&v(), c, key), "{key:?}");
        }
    }

    /// Direct, ghost 1, three loops: the projected constant `(0, 0)` only; the simple pole `(0, 1)` is FLAGGED
    /// (its image is the tagged `(1, 2)`, not admitted).
    #[test]
    fn e5_direct_ghost_one() {
        let c = ctx(Scheme::Direct, 3, Ghost::One);
        assert!(!flagged(&v(), c, (0, 0)));
        for key in [(0, 1), (0, 2), (0, 3)] {
            assert!(flagged(&v(), c, key), "{key:?}");
        }
        // the record-level reader: `(0, 0)` is read only with the constant
        let keys = LaurentKeys::from([((0, 0), v())]);
        assert!(!ForestChecks::of_keys_in(&keys, true, c).master_constant);
        assert!(ForestChecks::of_keys_in(&keys, true, None).master_constant);
    }

    /// Direct, ghost 1, two and four loops: nothing admitted at `(0, 0)`.
    #[test]
    fn e6_other_loop_counts() {
        for loops in [1, 2, 4] {
            assert!(flagged(&v(), ctx(Scheme::Direct, loops, Ghost::One), (0, 0)), "L = {loops}");
        }
    }

    /// At the admitted coordinate, an admitted constant is admitted LINEARLY only, on the key as written (P's
    /// degree cases).
    #[test]
    fn e7_linear_only() {
        let c = ctx(Scheme::Direct, 3, Ghost::One);
        let (g, h) = (Atom::var(symbol!("uv_admission::g")), Atom::var(symbol!("uv_admission::h")));
        let z = zeta3();
        let exp = |a: Atom| function!(symbolica::atom::Symbol::EXP, a);
        let refused = [
            ("zeta(3)^2", z.pow(Atom::num(2))),
            ("zeta(3)*(h+zeta(3))", &z * (&h + &z)),
            ("1/(h+zeta(3))", (&h + &z).pow(Atom::num(-1))),
            ("exp(zeta(3))", exp(z.clone())),
            ("x^zeta(3)", Atom::var(symbol!("uv_admission::x")).pow(z.clone())),
            ("(1+zeta(3))^(1/2)", (Atom::num(1) + &z).pow(Atom::num((1, 2)))),
        ];
        for (name, value) in refused {
            assert!(flagged(&(&value * x()), c, (0, 0)), "{name}");
        }
        assert!(!flagged(&((&g + &h) * &z), c, (0, 0)), "(g+h)*zeta(3)");
    }

    /// At the admitted coordinate, the other constants and the other flags stay.
    #[test]
    fn e8_forbidden_factors_stay_flagged() {
        let c = ctx(Scheme::Direct, 3, Ghost::One);
        let key = (0, 0);
        let constants = [
            ("EulerGamma", Atom::var(vakint::symbols::S.euler_gamma)),
            ("vakint::zeta(3)", symbol!("vakint::zeta").call(3)),
            ("Vakint's Zeta(3)", vakint::symbols::S.zeta.call(3)),
            ("zeta(5)", symbolica::transcendental::zeta().call(5)),
            (
                "polylog(2,1/2)",
                symbolica::transcendental::polylog().call((Atom::num(2), Atom::num((1, 2)))),
            ),
            ("RustRedConstant", Atom::var(symbol!("uv_admission::RustRedConstant"))),
        ];
        for (name, constant) in constants {
            let checks = ForestChecks::of_value(&(&constant * x()), c, key);
            assert!(checks.master_constant, "{name}");
            // beside an admitted zeta(3) too
            assert!(ForestChecks::of_value(&(&constant * v()), c, key).master_constant, "{name} * zeta(3)");
        }
        let float = Atom::num(1.5) * zeta3() * x();
        let checks = ForestChecks::of_value(&float, c, key);
        assert!(checks.float && !checks.master_constant, "{checks:?}");
        let log = function!(
            symbolica::atom::Symbol::LOG,
            Atom::var(crate::utils::GS.m_uv_vacuum).pow(Atom::num(-2))
        );
        let with_log = &log * v();
        let identified = MassState::Identified.checks(&LaurentKeys::from([(key, with_log.clone())]), true, c);
        assert!(identified.logarithm && identified.auxiliary_mass && !identified.master_constant, "{identified:?}");
        let before = MassState::BeforeIdentification.checks(&LaurentKeys::from([(key, with_log)]), true, c);
        assert!(before.logarithm && !before.auxiliary_mass && !before.master_constant, "{before:?}");
    }

    /// Both spellings of the Euler constant (Vakint's `EulerGamma` and Symbolica's built-in `euler_gamma`, which
    /// Vakint converts to) are master constants alone, beside an admitted zeta(3) and in a mixed term: flagged by C1
    /// in both mass states and listed in the evidence. A model parameter named `euler_gamma` stays legal. In an
    /// earlier version the built-in symbol was not recognised. The evidence lists each constant as its own printed
    /// text (`to_ordered_simple`): `EulerGamma` for Vakint's, `γ` for the built-in (the test looked for the substring
    /// "uler" in both).
    #[test]
    fn both_euler_gamma_spellings_are_master_constants() {
        use crate::graph::parse::string_utils::ToOrderedSimple;
        let c = ctx(Scheme::Direct, 3, Ghost::One);
        let key = (0, 0);
        let spellings = [
            ("Vakint's EulerGamma", Atom::var(vakint::symbols::S.euler_gamma)),
            ("Symbolica's euler_gamma", Atom::var(symbolica::transcendental::euler_gamma())),
        ];
        for (name, g) in spellings {
            let values = [("alone", &g * x()), ("times zeta(3)", &g * v()), ("a mixed term", &g * x() + v())];
            for (term, value) in values {
                assert!(flagged(&value, c, key), "{name}, {term}: C1");
                for state in [MassState::Identified, MassState::BeforeIdentification] {
                    let checks = state.checks(&LaurentKeys::from([(key, value.clone())]), true, c);
                    assert!(checks.master_constant, "{name}, {term}, {}: {checks:?}", state.as_str());
                }
                let found = master_constants_found_in(&LaurentKeys::from([(key, value.clone())]), reads_key(true));
                let printed = g.to_ordered_simple();
                assert!(
                    found.get("0,0").is_some_and(|l| l.iter().any(|a| *a == printed)),
                    "{name}, {term}: evidence {found:?}, the constant printed {printed:?}"
                );
            }
        }
        let param = Atom::var(symbol!("UFO::euler_gamma"));
        assert!(!flagged(&(&param * x()), c, key), "a model parameter named euler_gamma");
    }

    /// The evidence lists admitted AND non-admitted atoms of the read keys; nothing read, nothing listed.
    #[test]
    fn e10_evidence_lists_every_master_constant() {
        let z5 = symbolica::transcendental::zeta().call(5);
        let keys = LaurentKeys::from([
            ((0, 0), v()),
            ((0, 1), &z5 * x()),
            ((0, 2), x()),
            ((1, 0), v()),
        ]);
        let found = master_constants_found_in(&keys, reads_key(true));
        assert_eq!(
            found,
            BTreeMap::from([
                ("0,0".to_owned(), vec!["zeta(3)".to_owned()]),
                ("0,1".to_owned(), vec!["zeta(5)".to_owned()]),
            ])
        );
        assert!(master_constants_found_in(&LaurentKeys::from([((0, 1), x())]), reads_key(true)).is_empty());
        assert!(!master_constants_found_in(&keys, reads_key(false)).contains_key("0,0"));
    }

}
