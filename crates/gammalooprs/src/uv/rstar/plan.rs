//! Scoped graph preparation for the UV-counterterm form of the R* operation.
//!
//! All supports and boundary half-edges refer to the original typed graph. In
//! particular, contracting a region never renumbers an insertion's tensor slots.

use std::{
    collections::{BTreeMap, BTreeSet},
    sync::{Arc, LazyLock},
    time::Instant,
};

use color_eyre::Result;
use eyre::{WrapErr, ensure, eyre};
use linnet::half_edge::{
    HedgeGraph, PowersetIterator,
    involution::{EdgeIndex, HedgePair},
    subgraph::{Inclusion, ModifySubSet, SuBitGraph, SubSetLike, SubSetOps},
};
use symbolica::atom::{Atom, AtomCore};
use vakint::Vakint;

use crate::{
    debug_tags,
    graph::{FeynmanGraph, Graph},
    model::Model,
    utils::GS,
    uv::{
        ApproximationType, RenormalizationPrescriptionSettings, Spinney, UVgenerationSettings,
        UltravioletGraph,
        approx::CutStructure,
        counterterm_cache::{CountertermCache, CountertermRequest},
        hedge_poset::{Forests, Wood},
        literal_zero_if_vanishing,
    },
};

/// How the proper UV children `Delta(S)` of an R* plan are computed.
///
/// `Massive` is the established route: the massive R operation (Bogoliubov
/// preparation, Taylor expansion to massive vacuum integrals). `Rstar` applies
/// the complete-graph R* procedure of this module to the child itself: the
/// child's support is the root of its own plan (automatic marked edge, IR
/// corrections, outer Taylor expansion in all of its boundary momenta up to its
/// local degree, single-mass closures onto massless p-integrals) and its own
/// children follow the same route recursively. Children with fewer than
/// `min_loops` loops keep the massive route. The returned polynomial has the
/// massive route's contract: open boundary slots, every boundary momentum, no
/// projector and no graph prefactor.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum UvChildrenRoute {
    Massive,
    Rstar { min_loops: usize },
}

impl std::fmt::Display for UvChildrenRoute {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Massive => write!(f, "massive"),
            Self::Rstar { min_loops } => write!(f, "rstar:{min_loops}"),
        }
    }
}

impl UvChildrenRoute {
    /// The process-wide route selected by `GAMMALOOP_UV_CHILDREN`.
    pub fn from_environment() -> Self {
        *UV_CHILDREN_ROUTE
    }

    /// The route when `GAMMALOOP_UV_CHILDREN` is unset: `rstar` (every
    /// child), the production route since r5 (results/five-loop-r5).
    pub const DEFAULT: Self = Self::Rstar { min_loops: 1 };

    /// An explicit `GAMMALOOP_UV_CHILDREN`: `massive` (also empty; the route
    /// before the production default), `rstar` (every child) or `rstar:N`
    /// (children with at least N loops; smaller ones stay massive).
    pub fn parse(value: &str) -> Result<Self> {
        let value = value.trim();
        if value.is_empty() || value == "massive" {
            return Ok(Self::Massive);
        }
        let (name, threshold) = match value.split_once(':') {
            Some((name, threshold)) => (name.trim(), Some(threshold.trim())),
            None => (value, None),
        };
        ensure!(
            name == "rstar",
            "GAMMALOOP_UV_CHILDREN must be `massive`, `rstar` or `rstar:N`, not `{value}`"
        );
        let min_loops = match threshold {
            None => 1,
            Some(threshold) => threshold.parse::<usize>().wrap_err_with(|| {
                format!("GAMMALOOP_UV_CHILDREN loop threshold `{threshold}` is not an integer")
            })?,
        };
        Ok(Self::Rstar {
            min_loops: min_loops.max(1),
        })
    }

    fn uses_rstar(&self, loops: usize) -> bool {
        matches!(self, Self::Rstar { min_loops } if loops >= *min_loops)
    }
}

/// `GAMMALOOP_UV_CHILDREN`, read once. Unset is [`UvChildrenRoute::DEFAULT`]
/// (`rstar`); `massive` restores the massive route. An invalid value fails
/// closed.
static UV_CHILDREN_ROUTE: LazyLock<UvChildrenRoute> =
    LazyLock::new(|| match explicit_value("GAMMALOOP_UV_CHILDREN") {
        None => UvChildrenRoute::DEFAULT,
        Some(value) => UvChildrenRoute::parse(&value).unwrap_or_else(|error| panic!("{error:#}")),
    });

/// The value of `name`, `None` when it is unset. A value that is not unicode
/// fails closed.
fn explicit_value(name: &str) -> Option<String> {
    match std::env::var(name) {
        Ok(value) => Some(value),
        Err(std::env::VarError::NotPresent) => None,
        Err(std::env::VarError::NotUnicode(value)) => panic!("{name}={value:?} is not unicode"),
    }
}

/// `GAMMALOOP_MASSIVE_ROUTES`: whether an R* evaluation may use the
/// all-massive method (the massive R operation: mUV on every line, Taylor
/// expanded to massive vacuum tadpoles).
///
/// - `Allow` (unset or `allow`): today's routes, bit for bit.
/// - `POnly` (`p-only`): a proper UV child that contains the marked line and
///   has a degree of at least two, asked with the reference mass, is computed
///   by R* on its massless support (route `rstar_mark`, the R* key that the
///   zero-mass consumers use). Its only reference-mass consumer is the overall
///   (0-loop remainder) term of the IR correction whose hard part is the child,
///   where the compensated root Taylor multiplies each `(M^2)^a` part, `a >= 1`,
///   by `(1-1)^a = 0`; the physical preparation sets `M = 0` itself
///   (mark-child-route DESIGN.md §3). Every other selection of the all-massive
///   method is a hard error that names the graph, the child and the rule.
/// - `Check`: today's values are used; each such child is also computed by
///   R* and compared with its massive value at `M = 0` (`MARK_CHILD_CHECK`),
///   an error when they differ; the other selections log
///   `MASSIVE_GUARD would_refuse`.
///
/// Any other value fails closed.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum MassiveRoutes {
    #[default]
    Allow,
    POnly,
    Check,
}

impl MassiveRoutes {
    /// The process-wide value of `GAMMALOOP_MASSIVE_ROUTES`.
    pub fn from_environment() -> Self {
        *MASSIVE_ROUTES
    }

    pub fn parse(value: &str) -> Result<Self> {
        match value.trim() {
            "" | "allow" => Ok(Self::Allow),
            "p-only" => Ok(Self::POnly),
            "check" => Ok(Self::Check),
            other => Err(eyre!(
                "GAMMALOOP_MASSIVE_ROUTES must be `allow`, `p-only` or `check`, not `{other}`"
            )),
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Allow => "allow",
            Self::POnly => "p-only",
            Self::Check => "check",
        }
    }

    /// A selection of the all-massive method by `rule` (at `at`, a source
    /// location): `Ok` under `allow`; under `check` one `MASSIVE_GUARD
    /// would_refuse` line; under `p-only` a `MASSIVE_GUARD refused` line and an
    /// error with the same text.
    pub fn guard(self, rule: &str, at: &str, context: impl FnOnce() -> String) -> Result<()> {
        match self {
            Self::Allow => Ok(()),
            Self::Check => {
                eprintln!("MASSIVE_GUARD would_refuse rule={rule} at={at} {}", context());
                Ok(())
            }
            Self::POnly => {
                let text = format!("rule={rule} at={at} {}", context());
                eprintln!("MASSIVE_GUARD refused {text}");
                Err(eyre!(
                    "MASSIVE_GUARD refused (GAMMALOOP_MASSIVE_ROUTES=p-only): an all-massive computation was selected: {text}"
                ))
            }
        }
    }

    /// A catch-all guard on an entry of the massive R operation itself: an
    /// error under `p-only` only (under `check` the designed massive routes
    /// still pass here, and are reported at their selection).
    pub fn catch_all(self, rule: &str, at: &str, context: impl FnOnce() -> String) -> Result<()> {
        match self {
            Self::POnly => self.guard(rule, at, context),
            _ => Ok(()),
        }
    }
}

/// `GAMMALOOP_MASSIVE_ROUTES`, read once; an invalid value fails closed.
static MASSIVE_ROUTES: LazyLock<MassiveRoutes> =
    LazyLock::new(|| match explicit_value("GAMMALOOP_MASSIVE_ROUTES") {
        None => MassiveRoutes::Allow,
        Some(value) => MassiveRoutes::parse(&value).unwrap_or_else(|error| panic!("{error:#}")),
    });

/// The process-wide guard ([`MassiveRoutes::guard`]) for callers outside a
/// plan (e.g. the beta's `--method massive`).
pub fn massive_routes_guard(rule: &str, at: &str, context: impl FnOnce() -> String) -> Result<()> {
    MassiveRoutes::from_environment().guard(rule, at, context)
}

/// `GAMMALOOP_MASSIVE_ROUTES` parses (call at start-up for an early error).
pub fn validate_massive_routes() -> Result<MassiveRoutes> {
    match explicit_value("GAMMALOOP_MASSIVE_ROUTES") {
        None => Ok(MassiveRoutes::Allow),
        Some(value) => MassiveRoutes::parse(&value),
    }
}

/// How an R*-route proper UV child with a closed tensor structure is
/// contracted. `Off` (explicit `off`) contracts the open child tensor; unset
/// `GAMMALOOP_UV_CHILD_CLOSURE` is [`UvChildClosure::DEFAULT`], the isotropic
/// and Dirac closures. (The derived `Default` stays `Off`, the closure-free value.)
/// `Isotropic { min_loops }` computes a logarithmically divergent child with
/// four open Lorentz slots and at least `min_loops` loops through its three
/// scalar metric channels ([`RStarPlan::isotropic_counterterm`]).
/// `Dirac { isotropic, dirac }` adds the Dirac closure
/// ([`RStarPlan::dirac_counterterm`]): a child with one open Dirac line whose
/// counterterm has a unique Dirac structure (a degree-0 vertex `c gamma^mu`,
/// a degree-1 self-energy `c slash(p)`) is computed as a closed trace, and the
/// isotropic closure as well when `isotropic` is set. Which closure a child
/// takes is a classification of the child ([`ChildRoute`], counted per use
/// as `route:uv_child:<route>:<kind>`), never a decline. Exact either way; both
/// together (`isotropic,dirac`) are the production setting (the Dirac closure
/// since r5m-nf1, with the isotropic one since r6, whose closed children take
/// the remainder boundary), so they are the default.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum UvChildClosure {
    #[default]
    Off,
    Isotropic {
        min_loops: usize,
    },
    Dirac {
        isotropic: Option<usize>,
        dirac: DiracClosure,
    },
}

/// The Dirac child closure of [`UvChildClosure::Dirac`]: children of at least
/// `min_loops` loops; `check` also computes the open tensor of every closed
/// child and requires it to equal the closed one (`DIRAC_CLOSURE_CHECK`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct DiracClosure {
    pub min_loops: usize,
    pub check: bool,
}

impl std::fmt::Display for DiracClosure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let name = if self.check { "dirac-check" } else { "dirac" };
        write!(f, "{name}:{}", self.min_loops)
    }
}

impl std::fmt::Display for UvChildClosure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Off => write!(f, "off"),
            Self::Isotropic { min_loops } => write!(f, "isotropic:{min_loops}"),
            Self::Dirac {
                isotropic: Some(min_loops),
                dirac,
            } => write!(f, "isotropic:{min_loops},{dirac}"),
            Self::Dirac {
                isotropic: None,
                dirac,
            } => write!(f, "{dirac}"),
        }
    }
}

impl UvChildClosure {
    /// The closure when `GAMMALOOP_UV_CHILD_CLOSURE` is unset:
    /// `isotropic,dirac` (every child of at least one loop), production since
    /// r6 (the Dirac closure alone since r5m-nf1; `dirac` keeps that setting).
    pub const DEFAULT: Self = Self::Dirac {
        isotropic: Some(1),
        dirac: DiracClosure {
            min_loops: 1,
            check: false,
        },
    };

    /// An explicit `GAMMALOOP_UV_CHILD_CLOSURE`: empty or `off`; otherwise a comma
    /// list of `isotropic`, `dirac` or `dirac-check` (each at most once, and
    /// not both Dirac modes), each optionally `:N` for children of at least
    /// N loops. Anything else is an error.
    pub fn parse(value: &str) -> Result<Self> {
        let value = value.trim();
        if value.is_empty() || value == "off" {
            return Ok(Self::Off);
        }
        let syntax = "GAMMALOOP_UV_CHILD_CLOSURE must be `off` or a comma list of \
                      `isotropic[:N]`, `dirac[:N]` or `dirac-check[:N]`";
        let mut isotropic = None;
        let mut dirac = None;
        for item in value.split(',') {
            let item = item.trim();
            let (name, threshold) = match item.split_once(':') {
                Some((name, threshold)) => (name.trim(), Some(threshold.trim())),
                None => (item, None),
            };
            let min_loops = match threshold {
                None => 1,
                Some(threshold) => threshold.parse::<usize>().wrap_err_with(|| {
                    format!(
                        "GAMMALOOP_UV_CHILD_CLOSURE loop threshold `{threshold}` is not an integer"
                    )
                })?,
            }
            .max(1);
            match name {
                "isotropic" => {
                    ensure!(
                        isotropic.is_none(),
                        "{syntax}, not `{value}` (isotropic twice)"
                    );
                    isotropic = Some(min_loops);
                }
                "dirac" | "dirac-check" => {
                    ensure!(
                        dirac.is_none(),
                        "{syntax}, not `{value}` (two Dirac closures)"
                    );
                    dirac = Some(DiracClosure {
                        min_loops,
                        check: name == "dirac-check",
                    });
                }
                _ => return Err(eyre!("{syntax}, not `{value}`")),
            }
        }
        Ok(match (isotropic, dirac) {
            (isotropic, Some(dirac)) => Self::Dirac { isotropic, dirac },
            (Some(min_loops), None) => Self::Isotropic { min_loops },
            (None, None) => unreachable!("a nonempty list names a closure"),
        })
    }

    pub fn from_environment() -> Self {
        *UV_CHILD_CLOSURE
    }

    /// Whether the isotropic closure applies to a child of `loops` loops.
    fn applies(&self, loops: usize) -> bool {
        match self {
            Self::Isotropic { min_loops }
            | Self::Dirac {
                isotropic: Some(min_loops),
                ..
            } => loops >= *min_loops,
            _ => false,
        }
    }

    /// The Dirac closure for a child of `loops` loops, when it applies.
    fn dirac(&self, loops: usize) -> Option<DiracClosure> {
        match self {
            Self::Dirac { dirac, .. } if loops >= dirac.min_loops => Some(*dirac),
            _ => None,
        }
    }
}

/// `GAMMALOOP_UV_CHILD_CLOSURE`, read once. Unset is
/// [`UvChildClosure::DEFAULT`]; `off` restores the open child tensor.
static UV_CHILD_CLOSURE: LazyLock<UvChildClosure> =
    LazyLock::new(|| match explicit_value("GAMMALOOP_UV_CHILD_CLOSURE") {
        None => UvChildClosure::DEFAULT,
        Some(value) => UvChildClosure::parse(&value).unwrap_or_else(|error| panic!("{error:#}")),
    });

/// Children computed through [`RStarPlan::isotropic_counterterm`], for tests.
#[cfg(test)]
pub(crate) static ISOTROPIC_CHILDREN: std::sync::atomic::AtomicUsize =
    std::sync::atomic::AtomicUsize::new(0);

/// Children computed through [`RStarPlan::dirac_counterterm`], for tests.
#[cfg(test)]
pub(crate) static DIRAC_CHILDREN: std::sync::atomic::AtomicUsize =
    std::sync::atomic::AtomicUsize::new(0);

/// `dirac-check` outcomes, for tests: checked, identical, equal.
#[cfg(test)]
pub(crate) static DIRAC_CHECKS: [std::sync::atomic::AtomicUsize; 3] = [
    std::sync::atomic::AtomicUsize::new(0),
    std::sync::atomic::AtomicUsize::new(0),
    std::sync::atomic::AtomicUsize::new(0),
];

#[cfg(test)]
thread_local! {
    static CHANGE_DIRAC_CLOSURE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// [`DIRAC_CHILDREN`] and [`DIRAC_CHECKS`] of this thread only (closed,
    /// checked, identical, equal): a test that counts its own children reads
    /// these, so tests running in parallel threads (`cargo test`) do not
    /// add to its counts. The process-wide atomics stay for the multi-thread
    /// sweep.
    pub(crate) static DIRAC_LOCAL: std::cell::Cell<[usize; 4]> =
        const { std::cell::Cell::new([0; 4]) };
}

/// Tests: run `f` with the closed Δ of every Dirac-closed child on this
/// thread changed (by a seventh) before its `DIRAC_CLOSURE_CHECK`, a failed
/// comparison in `dirac-check`.
#[cfg(test)]
pub(crate) fn with_dirac_closure_change<T>(change: bool, f: impl FnOnce() -> T) -> T {
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            CHANGE_DIRAC_CLOSURE.set(self.0);
        }
    }
    let _restore = Restore(CHANGE_DIRAC_CLOSURE.replace(change));
    f()
}

#[cfg(test)]
thread_local! {
    static CHILD_TAYLOR_ORDER: std::cell::RefCell<Option<(Vec<usize>, i32)>> =
        const { std::cell::RefCell::new(None) };
}

/// Tests: run `f` with the Taylor order of the proper UV child whose edge
/// ids are `edges` forced to `order` on this thread (pick 8 at a positive
/// degree: no physical child with a paired crown edge has one). The child's
/// own plan carries it, so today's contracted path and the record path both
/// expand to it and check mode compares them there. Use a fresh Δ cache:
/// the child key does not name the order.
#[cfg(test)]
pub(crate) fn with_child_taylor_order<T>(edges: &[usize], order: i32, f: impl FnOnce() -> T) -> T {
    struct Restore(Option<(Vec<usize>, i32)>);
    impl Drop for Restore {
        fn drop(&mut self) {
            CHILD_TAYLOR_ORDER.with(|slot| *slot.borrow_mut() = self.0.take());
        }
    }
    let _restore =
        Restore(CHILD_TAYLOR_ORDER.with(|slot| slot.replace(Some((edges.to_vec(), order)))));
    f()
}

#[cfg(test)]
fn forced_child_taylor_order(graph: &Graph, support: &SuBitGraph) -> Option<i32> {
    CHILD_TAYLOR_ORDER.with(|slot| {
        slot.borrow()
            .as_ref()
            .filter(|(edges, _)| uv_child_edge_ids(graph, support) == *edges)
            .map(|(_, order)| *order)
    })
}

#[cfg(test)]
fn child_taylor_override(mut plan: RStarPlan, graph: &Graph, support: &SuBitGraph) -> RStarPlan {
    if let Some(order) = forced_child_taylor_order(graph, support) {
        plan.taylor_order = order;
    }
    plan
}

/// The Taylor order a child's key names (`GAMMALOOP_UV_CHILD_TRUNCATE`): its
/// `local_dod` (tests: or the forced order of [`with_child_taylor_order`]).
#[cfg(not(test))]
fn child_key_taylor_order(graph: &Graph, support: &SuBitGraph) -> i32 {
    graph.local_dod(support)
}

#[cfg(test)]
fn child_key_taylor_order(graph: &Graph, support: &SuBitGraph) -> i32 {
    forced_child_taylor_order(graph, support).unwrap_or_else(|| graph.local_dod(support))
}

/// What an R* child is (beta results/skeleton-mode, orchestrator B.4): the
/// fields of its legs (the particles of its crown edges, antiparticles named
/// by their particle, sorted), its open slots in the numerator over its
/// support (Minkowski, bispinor, any other representation) and its Taylor
/// degree. Printed `<legs>:m<M>s<S>[o<O>]:w<degree>`, e.g. `QQ:m2s0:w2` (a
/// gluon self-energy), `Qcc:m1s0:w1`, `qq:m0s2:w1` (a quark self-energy),
/// `QQ+o:m3s0:w1` (a gluon self-energy carrying the zero-momentum operator
/// leg), `QQ+n2+d:m2s0:w0` (two gluon legs and two strand half-edges),
/// `qq+h:m0s2:w1` (a one-bubble quark hole), `q+n2+h:m0s2:w1` (the first
/// bubble of a longer quark-hole chain); see [`child_legs`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct ChildKind {
    pub legs: String,
    pub minkowski: usize,
    pub bispinor: usize,
    pub other: usize,
    pub degree: i32,
}

impl std::fmt::Display for ChildKind {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}:m{}s{}", self.legs, self.minkowski, self.bispinor)?;
        if self.other != 0 {
            write!(f, "o{}", self.other)?;
        }
        write!(f, ":w{}", self.degree)
    }
}

/// The route of an R* child, fixed by what the child is (orchestrator B.4:
/// a classification, never a decline): the isotropic closure for a
/// degree-0 child with four open Minkowski slots (three scalar metric
/// channels, [`RStarPlan::isotropic_counterterm`]); the Dirac closure for a
/// child with one open Dirac line of unique structure (a degree-0 vertex
/// `c gamma^mu`, a degree-1 self-energy `c slash(p)`,
/// [`RStarPlan::dirac_counterterm`]); the open tensor for every other child
/// until a closure exists for its kind. Each use of a child is counted as
/// `route:uv_child:<route>:<kind>` ([`ChildKind`]); the R* root of a
/// decorated IR quotient as `route:uv_child_quotient:<route>:<kind>`.
#[derive(Clone, Debug)]
pub(crate) enum ChildRoute {
    /// The R* root of a decorated IR quotient closed by the projector of the
    /// evaluation that owns the IR correction (lane quotient3): the
    /// quotient's legs are that root's legs, so its closure (a physics choice
    /// made by R*, attached, never contracted in GammaLoop) is the projector
    /// of every record of the quotient's root, and vakint returns the
    /// projected scalar ([`RStarPlan::quotient_root_closed_counterterm`]).
    RootClosed(QuotientRootClosure),
    Isotropic([Atom; 3]),
    Dirac(DiracClosure, super::expression::DiracBoundary),
    /// The open tensor, reduced by vakint. The kinds that take it in the
    /// ladder (beta skeleton mode B.4; counts per level in the stream's
    /// runs/children/B4-report.md) and the closure that would be exact:
    /// - `QQ:m2s0:w2` (G/H gluon two-point, 2 structures in p): the
    ///   Transverse and Longitudinal closures in the child momentum;
    /// - `QQQ:m3s0:w1` (6 structures in two momenta): none planned;
    /// - `Qcc:m1s0:w1`, `cc+o:m1s0:w1` (ghost-gluon, `c p_cbar^mu` with the
    ///   forced antighost momentum): `p_cbar` stripped, the rest closed by
    ///   `g/d`; or `p_cbar.X / p_cbar^2`;
    /// - `QQ+o:m3s0:w1` (three gluons with the zero-momentum operator leg, 3
    ///   structures in one momentum): a 3-channel projector in `p`;
    /// - `QQ+n2+d:m2s0:w0` (`QQss`, `g^{mu nu}`): the metric `g/d`, momentum
    ///   free;
    /// - `QQ+h:m2s0:w2`, `cc+h:m0s0:w2`, `Q+n2+h`, `c+n2+h` (hole-tensor
    ///   bubbles, `e_j(p_near)` times a scalar constant): `e_j` factored out;
    /// - `Q+n2`, `c+n2`, `q+n2:m0s0:w0` (scalar bubble chains): closure 1;
    /// - `cc:m0s0:w2` (G/H ghost two-point, `c p_cbar.p`): a scalar in `p`;
    /// - dressed children (`+d` without `+n`, a hole and its whole chain
    ///   inside, e.g. `QQ+d:m3s0:w1`, `Qcc+d:m1s0:w1`): the closure of the
    ///   same kind without the hole (the hole tensor is contracted inside).
    Open,
}

impl ChildRoute {
    pub(crate) fn as_str(&self) -> &'static str {
        match self {
            Self::Isotropic(_) => "isotropic",
            Self::Dirac(_, boundary) => match boundary.kind {
                super::expression::DiracKind::Vertex => "dirac_vertex",
                super::expression::DiracKind::SelfEnergy => "dirac_self_energy",
            },
            Self::Open => "open",
            Self::RootClosed(_) => "root_closed",
        }
    }
}

/// The closure a decorated quotient's R* root is closed with
/// ([`ChildRoute::RootClosed`]): the closure atom of the evaluation that owns
/// the IR correction (momenta included: a closure carrying `p` acts after the
/// quotient's own Taylor step inside vakint) and the powers of the root
/// momentum it carries, which raise the Taylor order of the outer step of the
/// quotient's own nested IR corrections (as for the root that owns it).
#[derive(Clone, Debug)]
pub(crate) struct QuotientRootClosure {
    pub closure: Atom,
    /// The d-DEPENDENT part `c(d)` of the owner's root normalisation (a
    /// momentum-free scalar). The owner's rule (finding 11b, 2026-11-27): the
    /// projector acts inside K WITH its d-dependent normalisation,
    /// `K R̄[c(d) P̂ · q]`; so the quotient's R* root carries `c(d)` on its
    /// own records and nothing d-dependent multiplies its K from outside (it
    /// was `c(d) · K R̄[P̂ · q]`). The ε-free rest of the owner's factor
    /// (momenta, i, the weight) and its routing σ commute with K and stay a
    /// multiplication of the quotient's value ([`split_by_dimension`]).
    pub normalization: Atom,
    pub degree: i32,
    /// The owner's root legs (edge ids; a decorated graph keeps them): the
    /// quotient's crown must be exactly these legs, else the closure does not
    /// act on its open slots (an error, never a reroute).
    pub legs: std::collections::BTreeSet<usize>,
}

impl QuotientRootClosure {
    /// The Δ-cache key suffix: the closure as written (the graph's hedge ids
    /// and the legs' roles included, so two closures share a key only when
    /// they are the same object on the same legs) and its degree.
    fn key_suffix(&self) -> String {
        format!(
            "#quotient-root-closure={}@{}#norm={}",
            self.closure.to_canonical_string(),
            self.degree,
            self.normalization.to_canonical_string()
        )
    }
}

/// `factor = inside · outside` with `inside` the product of the factors of
/// `factor` that depend on the dimension (ε, or `GS.dim` outside an index
/// representation such as `mink(dim)`) and `outside` the ε-free rest
/// (finding 11b: only the d-dependent part must act inside a K; an ε-free
/// factor commutes with K). Products and integer powers of products are split
/// factor by factor. `None` when a factor mixes both (e.g. `(d−1) q²` inside
/// one sum) or the d-dependent part carries a momentum.
pub(crate) fn split_by_dimension(factor: &Atom) -> Option<(Atom, Atom)> {
    use crate::utils::GS;
    use symbolica::atom::{AtomCore, AtomView};
    fn depends(view: AtomView) -> bool {
        let mut found = view.contains_symbol(GS.dim_epsilon);
        view.visitor(&mut |part| {
            match part {
                AtomView::Fun(f) => {
                    let symbol = f.get_symbol();
                    let name = symbol.get_name();
                    // an index representation's dimension is notation, not a factor
                    !(name.ends_with("::mink") || name.ends_with("::bis") || name.ends_with("::euc"))
                }
                AtomView::Var(v) => {
                    if v.get_symbol() == GS.dim {
                        found = true;
                    }
                    true
                }
                _ => true,
            }
        });
        found
    }
    fn split(view: AtomView) -> Option<(Atom, Atom)> {
        match view {
            AtomView::Mul(product) => {
                let (mut inside, mut outside) = (Atom::num(1), Atom::num(1));
                for part in product.iter() {
                    let (i, o) = split(part)?;
                    inside = inside * i;
                    outside = outside * o;
                }
                Some((inside, outside))
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                if matches!(exponent, AtomView::Num(_)) && !depends(exponent) {
                    let (i, o) = split(base)?;
                    Some((i.pow(exponent.to_owned()), o.pow(exponent.to_owned())))
                } else if depends(view) {
                    (!view.contains_symbol(GS.emr_mom)).then(|| (view.to_owned(), Atom::num(1)))
                } else {
                    Some((Atom::num(1), view.to_owned()))
                }
            }
            _ if depends(view) => (!view.contains_symbol(GS.emr_mom)).then(|| (view.to_owned(), Atom::num(1))),
            _ => Some((Atom::num(1), view.to_owned())),
        }
    }
    let (inside, outside) = split(factor.as_view())?;
    // the split is exact
    ((&inside * &outside - factor).expand().is_zero()).then_some((inside, outside))
}

/// A child's [`ChildKind`] and [`ChildRoute`].
#[derive(Clone, Debug)]
pub(crate) struct ChildClass {
    pub kind: ChildKind,
    pub route: ChildRoute,
    /// The seconds of the classification of this use (`classify_s=` on the
    /// `UV_CHILD` line: the classification runs on every use, Δ-cache hits
    /// included).
    pub seconds: f64,
}

/// The necklace strands of `graph` (beta skeleton mode, dressed skeletons):
/// the edges of a scalar bubble chain (feynkit-graph
/// `replace_region_with_chain`), i.e. the internal non-dummy edges with
/// both ends at `scalar_insertion_*` chain vertices, numerator 1, and a
/// parallel twin of the same kind (every chain link is two such edges). The
/// hole's boundary edges have one end at a chain vertex only, and a
/// physical propagator between two holes of one line, which joins two chain
/// vertices, has no twin: neither is a strand.
pub(super) fn necklace_strands(graph: &Graph) -> BTreeSet<EdgeIndex> {
    let chain = |node: linnet::half_edge::NodeIndex| {
        graph[node].name.value.starts_with("scalar_insertion")
    };
    let mut links = BTreeMap::<(usize, usize), Vec<EdgeIndex>>::new();
    for (pair, edge, data) in graph.iter_edges() {
        let HedgePair::Paired { source, sink } = pair else {
            continue;
        };
        let (a, b) = (graph.node_id(source), graph.node_id(sink));
        if data.data.is_dummy || !chain(a) || !chain(b) || data.data.num.value != Atom::num(1) {
            continue;
        }
        let (a, b) = (usize::from(a), usize::from(b));
        links.entry((a.min(b), a.max(b))).or_default().push(edge);
    }
    links
        .into_values()
        .filter(|edges| edges.len() >= 2)
        .flatten()
        .collect()
}

/// The legs of the child `support` ([`ChildKind::legs`]): the particle names
/// of its crown edges that are not necklace strands (antiparticles by their
/// particle's name, `?` for an edge without a particle), sorted and
/// concatenated, then up to two markers:
/// - `+n<k>`: `k` crown half-edges are on necklace strands
///   ([`necklace_strands`]: unit numerator, no slot; a strand with both ends
///   on the support but outside it counts twice), e.g. `QQ+n2+d` (the
///   survey's `QQss`: two gluon legs, the loop through the hole and one
///   strand of a bubble, the other strand of that bubble on the crown with
///   both ends on the support) or `q+n2+h` (the
///   first bubble of a quark hole's chain of two or more bubbles: the near
///   boundary edge and the two strands of the next bubble);
/// - `+h`: a hole-tensor bubble: the support holds a hole's coefficient
///   vertex (`scalar_insertion_0`, carrying `e_j(p_near)` with the slots of
///   both boundary half-edges) whose near boundary edge is a crown edge (the
///   far slot has no crown edge when the chain's far end is outside the
///   child), e.g. `qq+h` (a one-bubble quark hole); `+o` is not given;
/// - else `+d`: a dressed child: the support holds a hole's coefficient
///   vertex and its near boundary edge, hence (1PI) its far boundary edge and
///   every chain vertex; every chain strand too unless `+n` marks one on the
///   crown (`QQss`). E.g. `QQ+d:m2s0:w2` (a dressed gluon self-energy, which
///   needs `p`, unlike the hole-tensor bubble `QQ+h:m2s0:w2`);
/// - and `+o`: the numerator has one Minkowski slot more than the child has
///   vector legs (the zero-momentum operator leg of a vertex function, owned
///   by its vertex, with no crown edge), e.g. `QQ+o` (the survey's `QQZ`),
///   `QQ+d+o` (a dressed one).
///
/// A label only (the census and the log): no route reads it.
fn child_legs(graph: &Graph, support: &SuBitGraph, model: &Model, minkowski: usize) -> String {
    use crate::model::ParticleIdGammaLoopExt;
    let strands = necklace_strands(graph);
    let crown = graph.dummy_less_full_crown(support);
    let mut names = Vec::new();
    let mut chain = 0_usize;
    let mut vectors = 0_usize;
    for hedge in crown.included_iter() {
        let edge = graph[&hedge];
        if strands.contains(&edge) {
            chain += 1;
            continue;
        }
        names.push(match graph[edge].particle() {
            Some(particle) => {
                let resolved = particle.resolve(model);
                vectors += usize::from(resolved.is_vector());
                if resolved.is_antiparticle() {
                    resolved.antiparticle.resolve(model).name.clone()
                } else {
                    resolved.name.clone()
                }
            }
            None => "?".to_owned(),
        });
    }
    // The holes' coefficient vertices on the support. A hole-tensor bubble
    // (`+h`) has the near boundary edge of one on its crown (`e_j(p_near)` in
    // a crown momentum); a dressed child (`+d`) holds the hole (the near
    // boundary edge on the support). A 1PI child holding a coefficient vertex
    // is one or the other: a boundary edge of a hole is a bridge of every
    // subgraph that does not also hold the far boundary edge and every chain
    // vertex (the chain joins the rest of the graph through its two boundary
    // edges only).
    let coefficient = |hedge: linnet::half_edge::involution::Hedge| {
        let edge = graph[&hedge];
        graph[graph.node_id(hedge)].name.value == "scalar_insertion_0"
            && !strands.contains(&edge)
            && !graph[edge].is_dummy
    };
    let bubble = crown.included_iter().any(coefficient);
    let dressed = !bubble && support.included_iter().any(coefficient);
    names.sort();
    let mut legs = names.concat();
    if chain != 0 {
        legs.push_str(&format!("+n{chain}"));
    }
    if bubble {
        legs.push_str("+h");
    } else {
        if dressed {
            legs.push_str("+d");
        }
        if minkowski == vectors + 1 {
            legs.push_str("+o");
        }
    }
    legs
}

/// `GAMMALOOP_UV_CHILDREN_LOG` (default on; `0`, `off` or `false` turn it
/// off): one stderr line per proper UV child request of an R*-route plan
/// (route, loops, seconds, the child's edge ids). The progress notebook and
/// the timing split read these lines.
pub(super) fn uv_children_log() -> bool {
    static LOG: LazyLock<bool> = LazyLock::new(|| log_switch("GAMMALOOP_UV_CHILDREN_LOG"));
    *LOG
}

/// A log switch that is on unless `name` is `0`, `off` or `false`.
pub(super) fn log_switch(name: &str) -> bool {
    !matches!(
        std::env::var(name).as_deref().map(str::trim),
        Ok("0" | "off" | "false")
    )
}

/// The internal (paired) edge ids of `support`, sorted. Edge ids are the
/// graph's `EdgeIndex`, which a DOT-parsed graph orders by the DOT edges'
/// explicit `id`; a child's own R* run and the decorated UV quotient keep them.
pub(super) fn uv_child_edge_ids(graph: &Graph, support: &SuBitGraph) -> Vec<usize> {
    let mut ids = graph
        .underlying
        .iter_edges_of(support)
        .filter(|(pair, _, _)| matches!(pair, HedgePair::Paired { .. }))
        .map(|(_, id, _)| usize::from(id))
        .collect::<Vec<_>>();
    ids.sort_unstable();
    ids.dedup();
    ids
}

pub(super) fn join_edge_ids(ids: &[usize]) -> String {
    ids.iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",")
}

/// The log-only provenance fields of a `UV_CHILD` line besides its edges:
/// - `nested=1 parent_edges=… top_graph=…` when the plan's root is not every
///   non-dummy internal edge of `graph` (a child's own R* run, or the
///   remainder of a decorated UV quotient, whose consumed edges are dummies);
///   the ids stay in `graph`'s, i.e. the top-level diagram's, numbering;
/// - `quotient=1` when `graph` has dummy internal edges (a decorated quotient:
///   its contracted UV subgraph is a vertex, its other edges keep their ids);
/// - `surrogate=1` for a `_scalar_insertion` surrogate, whose edge ids are the
///   surrogate diagram's own (its bubble chain has no image in the original).
fn uv_child_context(graph: &Graph, root: &SuBitGraph) -> String {
    let mut all = Vec::new();
    let mut dummy = false;
    for (pair, id, data) in graph.underlying.iter_edges() {
        if matches!(pair, HedgePair::Paired { .. }) {
            if data.data.is_dummy {
                dummy = true;
            } else {
                all.push(usize::from(id));
            }
        }
    }
    all.sort_unstable();
    let root_edges = uv_child_edge_ids(graph, root);
    let mut fields = String::new();
    if root_edges != all {
        fields.push_str(&format!(
            " nested=1 parent_edges={} top_graph={}",
            join_edge_ids(&root_edges),
            graph.name
        ));
    }
    if dummy {
        fields.push_str(" quotient=1");
    }
    if graph.name.ends_with("_scalar_insertion") {
        fields.push_str(" surrogate=1");
    }
    fields
}

/// Which values of the reference mass a consumer of the proper UV children
/// needs. `Zero`: only the massless limit (the physical remainders of
/// `counterterm_from_pole_part` and `prepare_physical_uv_terms`). `Reference`:
/// the complete polynomial in the marked line's reference mass, as the
/// compensated root Taylor operation requires.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ChildMass {
    Reference,
    Zero,
}

/// A local polynomial replaces this support, with its original open indices.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct InsertionSlot {
    pub support: SuBitGraph,
    pub boundary: SuBitGraph,
}

/// An explicit, possibly decorated, counterterm argument or remaining graph.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct GraphRegion {
    /// Original support before the listed contractions.
    pub support: SuBitGraph,
    /// Propagators whose loop integrations have not been consumed.
    pub remaining: SuBitGraph,
    pub insertions: Vec<InsertionSlot>,
    pub boundary: SuBitGraph,
    pub loops: usize,
}

impl GraphRegion {
    fn new(graph: &Graph, support: &SuBitGraph, contractions: &[SuBitGraph]) -> Self {
        let mut remaining = support.clone();
        let insertions = contractions
            .iter()
            .map(|contracted| {
                remaining.subtract_with(contracted);
                InsertionSlot {
                    support: contracted.clone(),
                    boundary: graph.dummy_less_full_crown(contracted),
                }
            })
            .collect();
        let quotient = Self::quotient_topology(graph, contractions);
        Self {
            support: support.clone(),
            loops: quotient.cyclotomatic_number(&remaining),
            remaining,
            insertions,
            boundary: graph.dummy_less_full_crown(support),
        }
    }

    fn quotient_topology(graph: &Graph, contractions: &[SuBitGraph]) -> HedgeGraph<(), (), ()> {
        let mut quotient = graph.underlying.just_structure();
        for contracted in contractions {
            let nodes = quotient
                .iter_nodes_of(contracted)
                .map(|(node, _, _)| node)
                .collect::<Vec<_>>();
            if !nodes.is_empty() {
                // Identify, rather than delete, so original half-edge labels survive.
                quotient.identify_nodes(&nodes, ());
            }
        }
        quotient
    }

    fn is_one_particle_irreducible(&self, graph: &Graph) -> bool {
        // A disconnected ancestor must not appear connected merely because its
        // contracted hard component has become an isolated, invisible vertex.
        if self.loops == 0 || !graph.is_connected(&self.support) {
            return false;
        }
        let quotient = self.contracted_topology(graph);
        quotient.is_connected(&self.remaining) && quotient.bridges_of(&self.remaining).is_empty()
    }

    pub(crate) fn contracted_topology(&self, graph: &Graph) -> HedgeGraph<(), (), ()> {
        let contractions = self
            .insertions
            .iter()
            .map(|slot| slot.support.clone())
            .collect::<Vec<_>>();
        Self::quotient_topology(graph, &contractions)
    }

    pub fn contains_edge(&self, graph: &Graph, edge: EdgeIndex) -> bool {
        self.remaining.includes(&graph[&edge].1)
    }

    /// A swallowed mass kills an unintegrated vacuum loop, not a local term.
    pub(crate) fn is_scaleless(&self, graph: &Graph, marked_edge: EdgeIndex) -> bool {
        self.loops > 0 && !self.contains_edge(graph, marked_edge)
    }

    fn largest_cut_component(&self, graph: &Graph, marked_edge: EdgeIndex) -> usize {
        if self.loops == 0 {
            return 0;
        }
        let mut cut = self.remaining.clone();
        cut.sub(graph[&marked_edge].1);
        let quotient = self.contracted_topology(graph);
        let cyclic = quotient.non_bridges_of(&cut);
        quotient
            .connected_components(&cyclic)
            .iter()
            .map(|component| quotient.cyclotomatic_number(component))
            .max()
            .unwrap_or(0)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum CountertermScope {
    /// Child coefficients belong inside this prepared amplitude's own -K.
    PreparedAmplitude,
    /// Evaluate each inserted monomial; its coefficient stays outside this -K.
    InsertionMonomial,
}

/// One UV counterterm call, including its own integration and pole projection.
///
/// The subtraction sign -K belongs to the call, independently of an IR forest's
/// combinatorial sign. No projector from an enclosing graph is included here.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct CountertermCall {
    pub argument: GraphRegion,
    /// Upper bound from the original typed graph. Insertions can lower it.
    pub taylor_order: i32,
    pub scope: CountertermScope,
}

impl CountertermCall {
    fn original(graph: &Graph, support: &SuBitGraph, taylor_order: i32) -> Self {
        Self {
            argument: GraphRegion::new(graph, support, &[]),
            taylor_order,
            scope: CountertermScope::PreparedAmplitude,
        }
    }

    fn quotient(graph: &Graph, support: &SuBitGraph, contracted: &SuBitGraph) -> Self {
        Self {
            argument: GraphRegion::new(graph, support, std::slice::from_ref(contracted)),
            taylor_order: graph.local_dod(support),
            scope: CountertermScope::InsertionMonomial,
        }
    }
}

/// One spinney contribution: independent child calls inserted into a remainder.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct UvPreparationTerm {
    pub remainder: GraphRegion,
    pub counterterms: Vec<CountertermCall>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct IrForestTerm {
    /// -(-1)^|F|; each step also carries its own UV counterterm sign.
    pub sign: i8,
    /// Smaller ancestors act first. The last call contracts the whole quotient.
    /// Coefficients of the current insertion remain outside each next call.
    pub steps: Vec<CountertermCall>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct IrCorrection {
    pub hard: SuBitGraph,
    /// Total momentum degree, including forced external derivative factors.
    pub taylor_order: i32,
    /// Full R_U preparation, including the hard component's overall counterterm.
    /// Remaining hard loops stay unintegrated until the root Taylor operation.
    pub preparation: Vec<UvPreparationTerm>,
    pub forest: Vec<IrForestTerm>,
}

/// Structural work before algebraic zeros, tensor moments and backend reduction.
/// These counts predict preparation size, not elapsed integration time.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct RStarCost {
    /// Largest edge-dependent reduction: a cut loop component or an IR UV map.
    /// Proper UV child loop counts do not distinguish the marked lines.
    pub max_reduction_loops: usize,
    pub ordinary_terms: usize,
    pub ir_terms: usize,
    /// UV operations across surviving IR summands, before cache reuse.
    pub quotient_calls: usize,
    /// Degree-weighted hard preparations; tensor ranks can increase actual work.
    pub hard_taylor_work: usize,
    /// Cutting outside triangles preserves potential propagator reductions.
    /// This does not certify that a backend triangle rule can be applied.
    pub cuts_triangle: bool,
}

impl RStarCost {
    pub fn terms(&self) -> usize {
        self.ordinary_terms + self.ir_terms
    }

    fn selection_key(&self) -> (usize, usize, usize, usize, bool) {
        (
            self.max_reduction_loops,
            self.terms(),
            self.quotient_calls,
            self.hard_taylor_work,
            self.cuts_triangle,
        )
    }

    fn estimate(
        graph: &Graph,
        support: &SuBitGraph,
        marked_edge: EdgeIndex,
        ordinary: &[UvPreparationTerm],
        corrections: &[IrCorrection],
    ) -> Self {
        let mut cost = Self {
            max_reduction_loops: ordinary
                .iter()
                .filter(|term| !term.remainder.is_scaleless(graph, marked_edge))
                .map(|term| term.remainder.largest_cut_component(graph, marked_edge))
                .max()
                .unwrap_or(0),
            ordinary_terms: ordinary
                .iter()
                .filter(|term| !term.remainder.is_scaleless(graph, marked_edge))
                .count(),
            cuts_triangle: Self::cuts_triangle(graph, support, marked_edge),
            ..Self::default()
        };
        for correction in corrections
            .iter()
            .filter(|correction| correction.hard.includes(&graph[&marked_edge].1))
        {
            let preparations = correction
                .preparation
                .iter()
                .filter(|term| !term.remainder.is_scaleless(graph, marked_edge))
                .collect::<Vec<_>>();
            let surviving = preparations.len();
            if surviving > 0 {
                for term in preparations {
                    cost.max_reduction_loops = cost
                        .max_reduction_loops
                        .max(term.remainder.largest_cut_component(graph, marked_edge));
                }
                for call in correction.forest.iter().flat_map(|term| &term.steps) {
                    cost.max_reduction_loops = cost.max_reduction_loops.max(call.argument.loops);
                }
            }
            cost.ir_terms += surviving * correction.forest.len();
            cost.quotient_calls += surviving
                * correction
                    .forest
                    .iter()
                    .map(|term| term.steps.len())
                    .sum::<usize>();
            cost.hard_taylor_work += surviving * (correction.taylor_order.max(0) as usize + 1);
        }
        cost
    }

    fn cuts_triangle(graph: &Graph, support: &SuBitGraph, edge: EdgeIndex) -> bool {
        let HedgePair::Paired { source, sink } = graph[&edge].1 else {
            return false;
        };
        let source = graph.node_id(source);
        let sink = graph.node_id(sink);
        if source == sink {
            return false;
        }
        let neighbors = |node| {
            graph
                .iter_edges_of(support)
                .filter_map(|(pair, _, _)| {
                    let HedgePair::Paired { source: a, sink: b } = pair else {
                        return None;
                    };
                    let a = graph.node_id(a);
                    let b = graph.node_id(b);
                    let other = if a == node {
                        b
                    } else if b == node {
                        a
                    } else {
                        return None;
                    };
                    (other != source && other != sink).then_some(other)
                })
                .collect::<BTreeSet<_>>()
        };
        !neighbors(source).is_disjoint(&neighbors(sink))
    }
}

/// The smallest `max_reduction_loops` (of the cheapest marked edge) at which
/// [`RStarDotPolicy::Automatic`] uses the dot-scored cut, and the smallest
/// loop count of the bare root's cut core at which it routes the root
/// dot-first: five, i.e. six-loop roots. Every root of at most five loops
/// keeps the legacy choice and route bit for bit.
pub const DOT_POLICY_MIN_LOOPS: usize = 5;

/// The R*-term budget `k` of the dot-scored cut when
/// `GAMMALOOP_RSTAR_DOT_BUDGET` is unset. The six-loop QED regression
/// needs seven extra terms to eliminate a group of four dotted lines.
pub const DEFAULT_DOT_BUDGET: usize = 7;

/// How the R* marked edge (the massive closing line, the "cut") and the
/// root's boundary-momentum route are chosen.
/// K R* does not depend on either choice; only the representation of the
/// root's p-integral (its presentation and dotted lines) and the work change.
///
/// The dot-scored choice: among the internal lines with the smallest
/// `max_reduction_loops` and at most `min terms + k` R* terms (`k` =
/// [`rstar_dot_budget`]), the one with the smallest
/// `(`[`RootDotKey`]`, selection key, edge)`; the root is routed dot-first
/// (the interior line count of the root path ranks before the numerator
/// estimate), so that the key describes the route the evaluation takes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum RStarDotPolicy {
    /// Unset or `auto` (the default): the dot-scored choice for a top-level
    /// root whose cheapest marked edge has `max_reduction_loops >=`
    /// [`DOT_POLICY_MIN_LOOPS`] (six-loop roots), with the dot-first route
    /// of a bare root whose cut core keeps at least that many loops; the
    /// legacy choice and route otherwise, bit for bit.
    Automatic,
    /// `off`: the legacy choice and route at every loop count.
    Legacy,
    /// `on`: the dot-scored choice and the dot-first route for every
    /// top-level root, whatever its loop count (validation: the value is
    /// unchanged, only the representation).
    DotScored,
}

impl RStarDotPolicy {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Automatic => "auto",
            Self::Legacy => "off",
            Self::DotScored => "on",
        }
    }
}

pub(super) fn parse_dot_policy(
    value: std::result::Result<&str, &std::env::VarError>,
) -> std::result::Result<RStarDotPolicy, String> {
    match value {
        Err(std::env::VarError::NotPresent) | Ok("auto") => Ok(RStarDotPolicy::Automatic),
        Ok("off") => Ok(RStarDotPolicy::Legacy),
        Ok("on") => Ok(RStarDotPolicy::DotScored),
        Ok(other) => Err(format!(
            "GAMMALOOP_RSTAR_DOT_POLICY={other}: expected `auto` (the default), `off` or `on`"
        )),
        Err(std::env::VarError::NotUnicode(_)) => {
            Err("GAMMALOOP_RSTAR_DOT_POLICY is not unicode".to_owned())
        }
    }
}

pub(super) fn parse_dot_budget(
    value: std::result::Result<&str, &std::env::VarError>,
) -> std::result::Result<usize, String> {
    match value {
        Err(std::env::VarError::NotPresent) => Ok(DEFAULT_DOT_BUDGET),
        Ok(text) => text.trim().parse::<usize>().map_err(|_| {
            format!("GAMMALOOP_RSTAR_DOT_BUDGET={text}: expected a non-negative integer (default {DEFAULT_DOT_BUDGET})")
        }),
        Err(std::env::VarError::NotUnicode(_)) => {
            Err("GAMMALOOP_RSTAR_DOT_BUDGET is not unicode".to_owned())
        }
    }
}

static DOT_POLICY: LazyLock<std::result::Result<RStarDotPolicy, String>> =
    LazyLock::new(|| parse_dot_policy(std::env::var("GAMMALOOP_RSTAR_DOT_POLICY").as_deref()));
static DOT_BUDGET: LazyLock<std::result::Result<usize, String>> =
    LazyLock::new(|| parse_dot_budget(std::env::var("GAMMALOOP_RSTAR_DOT_BUDGET").as_deref()));

#[cfg(test)]
thread_local! {
    static TEST_DOT_POLICY: std::cell::Cell<Option<(RStarDotPolicy, usize)>> =
        const { std::cell::Cell::new(None) };
}

/// The process-wide `GAMMALOOP_RSTAR_DOT_POLICY` ([`RStarDotPolicy`]; unset
/// is `auto`, no variable is needed); in tests, the policy of
/// [`with_rstar_dot_policy`] when one is set on this thread. An invalid
/// value is an error.
pub fn rstar_dot_policy() -> Result<RStarDotPolicy> {
    #[cfg(test)]
    if let Some((policy, _)) = TEST_DOT_POLICY.with(|slot| slot.get()) {
        return Ok(policy);
    }
    DOT_POLICY.clone().map_err(|error| eyre!(error))
}

/// The R*-term budget `k` of the dot-scored cut: `GAMMALOOP_RSTAR_DOT_BUDGET`,
/// [`DEFAULT_DOT_BUDGET`] when unset; in tests, the budget of
/// [`with_rstar_dot_policy`] when one is set on this thread.
pub fn rstar_dot_budget() -> Result<usize> {
    #[cfg(test)]
    if let Some((_, budget)) = TEST_DOT_POLICY.with(|slot| slot.get()) {
        return Ok(budget);
    }
    DOT_BUDGET.clone().map_err(|error| eyre!(error))
}

/// Tests: run `f` with the dot policy and budget set on this thread (for the
/// marked-edge choice and for the evaluation's root route), never through
/// the environment.
#[cfg(test)]
pub(crate) fn with_rstar_dot_policy<T>(
    policy: RStarDotPolicy,
    budget: usize,
    f: impl FnOnce() -> T,
) -> T {
    struct Restore(Option<(RStarDotPolicy, usize)>);
    impl Drop for Restore {
        fn drop(&mut self) {
            let previous = self.0;
            TEST_DOT_POLICY.with(|slot| slot.set(previous));
        }
    }
    let _restore = Restore(TEST_DOT_POLICY.with(|slot| slot.replace(Some((policy, budget)))));
    f()
}

/// The full (top-level) support of `graph`: every non-dummy propagator.
pub(super) fn full_support(graph: &Graph) -> SuBitGraph {
    graph
        .no_dummy()
        .subtract(&graph.external_filter::<SuBitGraph>())
}

/// Whether the bare root of `support` (no contraction) with the marked edge
/// `marked` is routed dot-first under `policy`: never under `Legacy`; for a
/// top-level root under `DotScored`; under `Automatic` for a top-level root
/// whose cut core (the root without `marked`) keeps a cyclic component of
/// at least [`DOT_POLICY_MIN_LOOPS`] loops. A plan whose cheapest marked edge
/// has `max_reduction_loops <= 4` has a cut core of at most four loops, so
/// its root keeps the legacy route.
pub(super) fn dot_first_root(
    graph: &Graph,
    support: &SuBitGraph,
    marked: EdgeIndex,
    policy: RStarDotPolicy,
) -> bool {
    match policy {
        RStarDotPolicy::Legacy => false,
        RStarDotPolicy::DotScored => *support == full_support(graph),
        RStarDotPolicy::Automatic => {
            *support == full_support(graph)
                && GraphRegion::new(graph, support, &[]).largest_cut_component(graph, marked)
                    >= DOT_POLICY_MIN_LOOPS
        }
    }
}

/// The dot structure of the bare root's p-integral for one marked edge.
/// `C` counts the external-vertex chains left in the cut core (each a line
/// of power two). `I` counts the interior lines of the root path (neither a chain nor the
/// marked line). At root Taylor order two at most two path lines per key gain
/// a dot, so: dotted lines per key `mdk = C + min(2, I)`, the largest dot
/// group `lgl = mdk`, distinct dotted sets `nds = 2^C (1 + I + I(I-1)/2)` and
/// the largest dot degree per key `dots = C + min(2, C + I)`.
///
/// Order by `(dots, lgl, mdk, nds)` to minimize the dot degree first,
/// then the size of the largest dot group. Since `lgl = 4` implies
/// `C = 2` and hence `dots = 4`, this order eliminates a four-line
/// group whenever ordering by `(lgl, mdk, nds, dots)` would do so.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct RootDotKey {
    pub dots: u64,
    pub lgl: u64,
    pub mdk: u64,
    pub nds: u64,
    /// `C` and `I` (they follow from the four above; kept for diagnostics).
    pub chains: u64,
    pub interior: u64,
}

impl RootDotKey {
    pub fn new(chains: usize, interior: usize) -> Self {
        let (c, i) = (chains as u64, interior as u64);
        let mdk = c + i.min(2);
        let pairs = i.saturating_mul(i.saturating_sub(1)) / 2;
        let sets = 1u64.saturating_add(i).saturating_add(pairs);
        let nds = if c >= 64 {
            u64::MAX
        } else {
            sets.saturating_mul(1u64 << c)
        };
        Self {
            dots: c + (c + i).min(2),
            lgl: mdk,
            mdk,
            nds,
            chains: c,
            interior: i,
        }
    }
}

/// One candidate of the dot-scored cut (diagnostics and tests).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DotCandidate {
    pub edge: EdgeIndex,
    pub cost: RStarCost,
    pub key: RootDotKey,
    /// Whether the evaluation routes this edge's bare root dot-first
    /// ([`dot_first_root`]); when it does not (`Automatic`, a cut core of
    /// at most four loops), `key` is the structural score of the dot-first
    /// route all the same.
    pub dot_route: bool,
}

/// `GAMMALOOP_IR_SOFT_PAIR`, parsed: unset, `on` or `1` is on; `off` or `0`
/// is off; any other value is an error (INT audit finding 5: the variable
/// gates both the soft-pair zero and the soft-line rule, so a typo must not
/// silently mean off).
fn parse_ir_soft_pair(
    value: std::result::Result<&str, &std::env::VarError>,
) -> std::result::Result<bool, String> {
    match value {
        Err(std::env::VarError::NotPresent) | Ok("on" | "1") => Ok(true),
        Ok("off" | "0") => Ok(false),
        Ok(other) => Err(format!(
            "GAMMALOOP_IR_SOFT_PAIR={other}: expected `on` (the default; also `1`) or `off` (also `0`)"
        )),
        Err(std::env::VarError::NotUnicode(_)) => {
            Err("GAMMALOOP_IR_SOFT_PAIR is not unicode".to_owned())
        }
    }
}

static IR_SOFT_PAIR: LazyLock<std::result::Result<bool, String>> =
    LazyLock::new(|| parse_ir_soft_pair(std::env::var("GAMMALOOP_IR_SOFT_PAIR").as_deref()));

/// On by default for dressed roots. Set GAMMALOOP_IR_SOFT_PAIR=off to retain
/// the original hard evaluation even when the primitive open soft Δ is zero.
/// It also gates the soft-line rule ([`IrSoftLine`]). A value other than
/// `on`, `1`, `off` or `0` is refused at start-up
/// ([`validate_ir_soft_pair`], part of `validate_top_level_switches`); an
/// entry point that skips that check reads it as off, as before.
pub fn soft_pair_pruning_enabled() -> bool {
    matches!(*IR_SOFT_PAIR, Ok(true))
}

/// `GAMMALOOP_IR_SOFT_PAIR` parses (call at start-up for an early error).
pub fn validate_ir_soft_pair() -> Result<()> {
    IR_SOFT_PAIR
        .clone()
        .map(|_| ())
        .map_err(|error| eyre!(error))
}

/// `GAMMALOOP_IR_SOFT_LINE`: the soft-line rule ([`RStarPlan::ir_soft_line`]).
/// Unset or `on`: a top-level plan marks the corrections the rule matches,
/// and an evaluation in which every gate of the soft-pair skip holds drops
/// them (a structural zero decided by what the term is, not a route choice).
/// `check` (validation only): they are marked, kept and evaluated, and each
/// must give a literally zero forest expression at the outer-integration
/// test, else the evaluation fails. `off`: nothing is marked, and every
/// evaluation is the one without the rule (same-binary A/B, emergency
/// switch). Any other value is an error.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IrSoftLine {
    Off,
    On,
    Check,
}

impl IrSoftLine {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Off => "off",
            Self::On => "on",
            Self::Check => "check",
        }
    }
}

#[cfg(test)]
thread_local! {
    static TEST_IR_SOFT_LINE: std::cell::Cell<Option<IrSoftLine>> =
        const { std::cell::Cell::new(None) };
}

/// The process-wide `GAMMALOOP_IR_SOFT_LINE` ([`IrSoftLine`]); in tests, the
/// mode of [`with_ir_soft_line`] when one is set on this thread.
pub fn ir_soft_line() -> Result<IrSoftLine> {
    #[cfg(test)]
    if let Some(mode) = TEST_IR_SOFT_LINE.with(|slot| slot.get()) {
        return Ok(mode);
    }
    static MODE: LazyLock<std::result::Result<IrSoftLine, String>> = LazyLock::new(|| {
        match std::env::var("GAMMALOOP_IR_SOFT_LINE").as_deref() {
            Err(std::env::VarError::NotPresent) | Ok("on") => Ok(IrSoftLine::On),
            Ok("check") => Ok(IrSoftLine::Check),
            Ok("off") => Ok(IrSoftLine::Off),
            Ok(other) => Err(format!(
                "GAMMALOOP_IR_SOFT_LINE={other}: expected `on` (the default), `check` or `off`"
            )),
            Err(std::env::VarError::NotUnicode(_)) => {
                Err("GAMMALOOP_IR_SOFT_LINE is not unicode".to_owned())
            }
        }
    });
    MODE.clone().map_err(|error| eyre!(error))
}

/// Tests: run `f` with the soft-line mode set on this thread (for the plan's
/// marking and for the evaluation), never through the environment.
#[cfg(test)]
pub(crate) fn with_ir_soft_line<T>(mode: IrSoftLine, f: impl FnOnce() -> T) -> T {
    struct Restore(Option<IrSoftLine>);
    impl Drop for Restore {
        fn drop(&mut self) {
            let previous = self.0;
            TEST_IR_SOFT_LINE.with(|slot| slot.set(previous));
        }
    }
    let _restore = Restore(TEST_IR_SOFT_LINE.with(|slot| slot.replace(Some(mode))));
    f()
}

/// Topology of -K I_rem T_compensated [R'_U + sum_gamma C^U B_gamma] G.
///
/// This catalogue is independent of Feynman-rule evaluation. Hard coefficients
/// remain outside every quotient call, while the root -K encloses the complete
/// assembled expression. The ordinary and hard preparations deliberately retain
/// contractions that swallow the marked line: only an actual remaining scaleless
/// loop integral may be discarded, never an already local mixed contribution.
#[derive(Clone)]
pub struct RStarPlan {
    pub support: SuBitGraph,
    pub marked_edge: EdgeIndex,
    /// Total degree of the local polynomial, including external vertex momenta.
    /// This excludes external projectors, as does the graph numerator.
    pub taylor_order: i32,
    pub ordinary_uv: Vec<UvPreparationTerm>,
    pub ir: Vec<IrCorrection>,
    /// The soft-line rule (notes/11 §6a; [`Self::mark_soft_lines`]): the
    /// indices in `ir` of a top-level root's corrections that are structural
    /// zeros, marked after the marked-edge choice and `ir.retain`: a single
    /// forest step G/H whose quotient is one massless, non-dummy, power-1
    /// line with both ends on H, at Taylor order >= 0 and with regular hard
    /// attachments. Empty for a child or quotient plan and with
    /// `GAMMALOOP_IR_SOFT_LINE=off`. `ir` and `counterterms` keep the marked
    /// corrections and their hard parts' UV children (the physical entry
    /// points need children of scaleless terms). Each evaluation decides
    /// under the gates of the soft-pair skip whether it drops them (and, on
    /// the counterterm route only, prunes the children only they need),
    /// checks them, or evaluates them as any other correction.
    pub ir_soft_line: BTreeSet<usize>,
    /// Undecorated UV children, ordered from fewer loops to more loops.
    /// Decorated quotient dependencies have their explicit order in `forest`.
    pub counterterms: Vec<CountertermCall>,
    catalogue: Vec<Spinney>,
    pub(super) counterterm_cache: Option<Arc<CountertermCache>>,
    /// Route of the proper UV children, `GAMMALOOP_UV_CHILDREN` by default.
    pub(super) uv_children: UvChildrenRoute,
    pub(super) uv_child_closure: UvChildClosure,
    /// `GAMMALOOP_MASSIVE_ROUTES` by default.
    pub(super) massive_routes: MassiveRoutes,
    /// `Some(crown)` when the root is a proper support of the graph (a UV
    /// child evaluated by R*): its boundary carriers are the full crown of
    /// `support` rather than the graph's external edges.
    pub(super) root_boundary: Option<SuBitGraph>,
    /// The dot-scored marked-edge choice ([`RStarDotPolicy`]), `None` when
    /// the legacy choice was kept or the mark was explicit.
    pub(crate) dot_choice: Option<DotChoice>,
}

/// The dot-scored marked-edge choice of a top-level root ([`RStarDotPolicy`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DotChoice {
    pub edge: EdgeIndex,
    /// The legacy choice (smallest `(selection key, edge)`).
    pub legacy: EdgeIndex,
    pub budget: usize,
    /// The candidates within the budget, in edge order.
    pub candidates: Vec<DotCandidate>,
}

impl DotChoice {
    /// The dot-scored choice among `candidates` (cost, edge) of the root of
    /// `support`, or `None` when the policy keeps the legacy one: always
    /// under `Legacy` and for a proper support; under `Automatic` when the
    /// smallest `max_reduction_loops` is below [`DOT_POLICY_MIN_LOOPS`].
    /// `avoid`: the tagged lines the root route keeps the boundary flow off
    /// (the same set the evaluation's route uses).
    fn select(
        graph: &Graph,
        support: &SuBitGraph,
        candidates: &[(RStarCost, EdgeIndex)],
        avoid: &BTreeSet<EdgeIndex>,
        legacy: EdgeIndex,
    ) -> Result<Option<Self>> {
        let policy = rstar_dot_policy()?;
        if policy == RStarDotPolicy::Legacy || *support != full_support(graph) {
            return Ok(None);
        }
        let Some(min_loops) = candidates
            .iter()
            .map(|(cost, _)| cost.max_reduction_loops)
            .min()
        else {
            return Ok(None);
        };
        if policy == RStarDotPolicy::Automatic && min_loops < DOT_POLICY_MIN_LOOPS {
            return Ok(None);
        }
        let budget = rstar_dot_budget()?;
        let cheapest = candidates
            .iter()
            .filter(|(cost, _)| cost.max_reduction_loops == min_loops)
            .map(|(cost, _)| cost.terms())
            .min()
            .unwrap_or(0);
        let externals = graph.dummy_less_full_crown(support);
        let lines = super::routing::RootLines::new(graph, support, &externals);
        let candidates = candidates
            .iter()
            .filter(|(cost, _)| {
                cost.max_reduction_loops == min_loops
                    && cost.terms() <= cheapest.saturating_add(budget)
            })
            .map(|&(cost, edge)| {
                let (interior, _) = super::routing::root_dot_interior(
                    graph, support, &externals, &lines, edge, avoid,
                );
                DotCandidate {
                    edge,
                    cost,
                    key: RootDotKey::new(lines.chains_without(edge), interior),
                    dot_route: dot_first_root(graph, support, edge, policy),
                }
            })
            .collect::<Vec<_>>();
        let Some(best) = candidates
            .iter()
            .min_by_key(|candidate| {
                (
                    candidate.key,
                    candidate.cost.selection_key(),
                    candidate.edge,
                )
            })
            .copied()
        else {
            return Ok(None);
        };
        debug_tags!(#uv, #integrated, #rstar;
            stage = "massive_edge_dot_choice",
            policy = policy.as_str(),
            marked_edge = usize::from(best.edge),
            legacy_edge = usize::from(legacy),
            budget = budget,
            extra_terms = best.cost.terms() - cheapest,
            dots = best.key.dots,
            largest_group_lines = best.key.lgl,
            dotted_sets = best.key.nds,
            chains = best.key.chains,
            interior = best.key.interior,
            dot_route = best.dot_route,
            candidates = candidates.len(),
            "Chose the R* marked edge by the root's dot structure"
        );
        Ok(Some(Self {
            edge: best.edge,
            legacy,
            budget,
            candidates,
        }))
    }
}

impl RStarPlan {
    /// Reuse completed proper UV and decorated quotient counterterms across
    /// evaluations. Root projectors remain outside this shared cache.
    pub fn with_counterterm_cache(mut self, cache: Arc<CountertermCache>) -> Self {
        self.counterterm_cache = Some(cache);
        self
    }

    /// Select how this plan's proper UV children are computed (the default is
    /// the process-wide `GAMMALOOP_UV_CHILDREN`).
    /// Contract eligible R*-route children through their scalar channels.
    pub fn with_uv_child_closure(mut self, closure: UvChildClosure) -> Self {
        self.uv_child_closure = closure;
        self
    }

    pub fn with_uv_children(mut self, route: UvChildrenRoute) -> Self {
        self.uv_children = route;
        self
    }

    pub fn uv_children(&self) -> UvChildrenRoute {
        self.uv_children
    }

    /// Select whether this plan may use the all-massive method (the default
    /// is the process-wide `GAMMALOOP_MASSIVE_ROUTES`).
    pub fn with_massive_routes(mut self, routes: MassiveRoutes) -> Self {
        self.massive_routes = routes;
        self
    }

    /// Whether a mark-containing child of degree >= 2 asked with the
    /// reference mass goes through R* (`p-only`). The one exception, kept
    /// massive (an error under `p-only`, never a silent massive route): a
    /// top-level root under `GAMMALOOP_RSTAR_TOP_MASS_TERMS=drop|drop-odd` with
    /// a degree of at least three, where the `(M^2)^a` part of the 0-loop IR
    /// term is not compensated (DESIGN.md §3 step 4).
    fn mark_child_drop_exception(&self) -> Result<bool> {
        Ok(self.root_boundary.is_none()
            && self.taylor_order >= 3
            && !matches!(super::top_mass::top_mass_terms()?, super::TopMassTerms::Keep))
    }

    /// An R* plan whose root is the proper support `support` of `graph`, with
    /// the automatic marked edge. The boundary of the root is the full crown
    /// of `support`; all edge and half-edge labels are those of `graph`.
    /// [`Self::counterterm`] of this plan is the local MS counterterm of the
    /// subgraph, with the contract of the massive R operation's `Delta(S)`.
    pub fn for_support(
        graph: &Graph,
        model: &Model,
        support: &SuBitGraph,
        settings: &UVgenerationSettings,
    ) -> Result<Self> {
        Self::for_support_with_edge(graph, model, support, None, settings)
    }

    /// [`Self::for_support`] with an explicit marked edge (automatic if `None`).
    pub fn for_support_with_edge(
        graph: &Graph,
        model: &Model,
        support: &SuBitGraph,
        marked_edge: Option<EdgeIndex>,
        settings: &UVgenerationSettings,
    ) -> Result<Self> {
        let mut plan =
            Self::build_for_support(graph, model, support.clone(), marked_edge, settings)?;
        plan.root_boundary = Some(graph.dummy_less_full_crown(support));
        Ok(plan)
    }

    pub fn new(
        graph: &Graph,
        model: &Model,
        marked_edge: EdgeIndex,
        settings: &UVgenerationSettings,
    ) -> Result<Self> {
        Self::build(graph, model, Some(marked_edge), settings)
    }

    /// Prefer smaller loop reductions, then fewer surviving graph terms,
    /// quotient calls and hard Taylor work, then a cut outside every triangle. Remaining ties
    /// use the original edge index. Classification is shared
    /// across candidates, and each hard component's forest is generated once.
    /// This graph-only heuristic does not predict numerator zeros or Forcer's
    /// reduction difficulty; an explicit mark remains available through `new`.
    pub fn with_automatic_edge(
        graph: &Graph,
        model: &Model,
        settings: &UVgenerationSettings,
    ) -> Result<Self> {
        Self::build(graph, model, None, settings)
    }

    pub fn estimated_cost(&self, graph: &Graph) -> RStarCost {
        if graph.compute_dod(&self.support) < 0 {
            return RStarCost::default();
        }
        RStarCost::estimate(
            graph,
            &self.support,
            self.marked_edge,
            &self.ordinary_uv,
            &self.ir,
        )
    }

    fn build(
        graph: &Graph,
        model: &Model,
        marked_edge: Option<EdgeIndex>,
        settings: &UVgenerationSettings,
    ) -> Result<Self> {
        let support = graph
            .no_dummy()
            .subtract(&graph.external_filter::<SuBitGraph>());
        let mut plan = Self::build_for_support(graph, model, support, marked_edge, settings)?;
        plan.mark_soft_lines(graph, model)?;
        Ok(plan)
    }

    /// The soft-line rule (notes/11 §6a), for a top-level root only (a plan
    /// for a proper support, a UV child or a decorated quotient, marks
    /// nothing). It runs after `build_for_support`, so after the marked edge
    /// was chosen with every correction counted and after `ir.retain`: the
    /// mark, `ir` and `counterterms` are exactly those without the rule. It
    /// only marks ([`Self::ir_soft_line`]) each correction matched by
    /// [`super::evaluate::soft_line_zero`]. The gates of the soft-pair skip
    /// (dressed scope, `GAMMALOOP_IR_SOFT_PAIR`, R* quotient, no IR dry run,
    /// no check mode of another route) are decided by each evaluation
    /// (`SoftLine::of`), so outside them the rule is a strict no-op.
    fn mark_soft_lines(&mut self, graph: &Graph, model: &Model) -> Result<()> {
        if self.ir.is_empty()
            || self.root_boundary.is_some()
            || ir_soft_line()? == IrSoftLine::Off
        {
            return Ok(());
        }
        self.ir_soft_line = self
            .ir
            .iter()
            .enumerate()
            .filter(|(_, correction)| {
                super::evaluate::soft_line_zero(graph, model, correction).is_some()
            })
            .map(|(index, _)| index)
            .collect();
        Ok(())
    }

    fn build_for_support(
        graph: &Graph,
        model: &Model,
        support: SuBitGraph,
        marked_edge: Option<EdgeIndex>,
        settings: &UVgenerationSettings,
    ) -> Result<Self> {
        crate::uv::lorentz::ensure_conventional(settings, "RStarPlan::build_for_support")?;
        ensure!(
            marked_edge.is_none_or(|marked| graph
                .iter_edges_of(&support)
                .any(|(pair, edge, _)| { pair.is_paired() && edge == marked })),
            "the R* marked edge must be an internal, non-dummy propagator"
        );
        ensure!(
            graph.is_connected(&support)
                && graph.n_loops(&support) > 0
                && graph.bridges_of(&support).is_empty(),
            "an R* counterterm task requires a connected 1PI graph with loops"
        );
        let overall_divergent = graph.compute_dod(&support) >= 0;
        // R* scales the complete boundary numerator. Forced external momenta
        // count toward this Taylor degree even though they do not contribute
        // to loop UV power counting (for example the antighost derivative).
        let taylor_order = graph.local_dod(&support);

        // R* computes the MS UV map. Reuse the established spinney classification
        // and routing, without importing MUV finite terms or user exclusions.
        let ms_settings = UVgenerationSettings {
            subtract_uv: true,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                log_divergent: ApproximationType::PolePart,
                massive_power_divergent: ApproximationType::PolePart,
                massless_power_divergent: ApproximationType::PolePart,
                overrides: Vec::new(),
            },
            ..settings.clone()
        };
        let mut catalogue =
            graph.classified_spinneys(&support, model, &ms_settings, &graph.loop_momentum_basis);
        catalogue.sort_by(|left, right| {
            left.filter()
                .n_included()
                .cmp(&right.filter().n_included())
                .then_with(|| left.filter().cmp(right.filter()))
        });
        ensure!(
            !overall_divergent || catalogue.iter().any(|spinney| spinney.filter() == &support),
            "the R* graph has no UV spinney with a compatible loop momentum basis"
        );

        let ordinary_uv = Self::preparation(graph, &support, &catalogue, false);
        // An overall convergent graph can still have subdivergence poles.
        // Its local UV map vanishes, so only the physical UV preparation is
        // needed for reconstructing its bare pole part.
        let mut ir = if overall_divergent {
            Self::ir_corrections(graph, &support, marked_edge, &catalogue)?
        } else {
            Vec::new()
        };
        // lane-onegraph: a tagged skeleton vertex's lines carry a line weight
        // (ep marker) that vakint lowers in an ε-shifted family; the closing
        // (massive) line must not carry one. Prefer untagged lines; only a
        // graph whose every line is tagged keeps the full candidate set.
        let tagged = super::routing::analytic_line_edges(graph, &support);
        let untagged_exists = graph
            .iter_edges_of(&support)
            .any(|(pair, edge, _)| pair.is_paired() && !tagged.contains(&edge));
        let mut dot_choice = None;
        let marked_edge = if let Some(marked_edge) = marked_edge {
            marked_edge
        } else {
            let candidates = graph
                .iter_edges_of(&support)
                .filter(|(pair, _, _)| pair.is_paired())
                .filter(|(_, edge, _)| !untagged_exists || !tagged.contains(edge))
                .map(|(_, edge, _)| {
                    let cost = if overall_divergent {
                        RStarCost::estimate(graph, &support, edge, &ordinary_uv, &ir)
                    } else {
                        RStarCost::default()
                    };
                    debug_tags!(#uv, #integrated, #rstar;
                        stage = "massive_edge_candidate",
                        marked_edge = usize::from(edge),
                        max_reduction_loops = cost.max_reduction_loops,
                        ordinary_terms = cost.ordinary_terms,
                        ir_terms = cost.ir_terms,
                        quotient_calls = cost.quotient_calls,
                        hard_taylor_work = cost.hard_taylor_work,
                        cuts_triangle = cost.cuts_triangle,
                        "Estimated R* work for an internal massive line"
                    );
                    (cost, edge)
                })
                .collect::<Vec<_>>();
            let legacy = candidates
                .iter()
                .map(|(cost, edge)| (cost.selection_key(), *edge))
                .min()
                .ok_or_else(|| eyre!("the R* graph has no internal propagator"))?
                .1;
            match DotChoice::select(graph, &support, &candidates, &tagged, legacy)? {
                Some(choice) => {
                    let edge = choice.edge;
                    dot_choice = Some(choice);
                    edge
                }
                None => legacy,
            }
        };
        ir.retain(|correction| correction.hard.includes(&graph[&marked_edge].1));
        let mut counterterms = ordinary_uv
            .iter()
            .chain(ir.iter().flat_map(|correction| &correction.preparation))
            .flat_map(|term| term.counterterms.iter().cloned())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        counterterms.sort_by(|left, right| {
            left.argument
                .loops
                .cmp(&right.argument.loops)
                .then_with(|| left.cmp(right))
        });
        Ok(Self {
            support,
            marked_edge,
            taylor_order,
            ordinary_uv,
            ir,
            ir_soft_line: BTreeSet::new(),
            counterterms,
            catalogue,
            counterterm_cache: None,
            uv_children: UvChildrenRoute::from_environment(),
            uv_child_closure: UvChildClosure::from_environment(),
            massive_routes: MassiveRoutes::from_environment(),
            root_boundary: None,
            dot_choice,
        })
    }

    /// Reuse the existing UV forest for evaluations of the original UV map.
    /// Its all-mass Taylor kernel is not the R* root's single-line kernel.
    pub fn uv_forest(&self, graph: &Graph, settings: &UVgenerationSettings) -> Forests {
        Wood::from_spinneys(
            self.catalogue.clone(),
            graph,
            CutStructure::empty(graph),
            &settings.vakint,
        )
        .unfold()
    }

    /// Exact undecorated UV requests used by this plan's ordinary R children.
    /// The family mass and settings are identical to normal R* evaluation.
    /// Dynamic IR quotient insertions are not known at this stage.
    pub fn uv_child_requests<'a>(
        &self,
        graph: &Graph,
        model: &'a Model,
        settings: &UVgenerationSettings,
    ) -> Vec<CountertermRequest<'a>> {
        if self.counterterms.is_empty() {
            return Vec::new();
        }
        let reference_mass = Atom::var(*super::REFERENCE_MASS_SQUARED).sqrt();
        let (family, settings) = self.uv_family(graph, &reference_mass, settings);
        let requests = self.uv_family_requests(family, model, settings);
        if self.uv_children == UvChildrenRoute::Massive {
            return requests;
        }
        // R*-route children are computed on demand; only the children below
        // the loop threshold certainly use the massive route.
        self.counterterms
            .iter()
            .zip(requests)
            .filter(|(call, _)| !self.uv_children.uses_rstar(call.argument.loops))
            .map(|(_, request)| request)
            .collect()
    }

    fn uv_family(
        &self,
        graph: &Graph,
        reference_mass: &Atom,
        settings: &UVgenerationSettings,
    ) -> (Graph, UVgenerationSettings) {
        let mut family = graph.clone();
        family.underlying[self.marked_edge].particle = family[self.marked_edge]
            .particle
            .clone()
            .override_mass(Some(reference_mass.clone()));
        let settings = UVgenerationSettings {
            generate_integrated: true,
            // Diagnostic wrappers are not part of an inserted polynomial.
            add_marker: false,
            ..settings.clone()
        };
        (family, settings)
    }

    fn uv_family_requests<'a>(
        &self,
        family: Graph,
        model: &'a Model,
        settings: UVgenerationSettings,
    ) -> Vec<CountertermRequest<'a>> {
        // Match the MS catalogue fixed by `build`, independently of the
        // caller's ordinary-R prescription. Shared by lazy and eager requests.
        let settings = Arc::new(UVgenerationSettings {
            subtract_uv: true,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                log_divergent: ApproximationType::PolePart,
                massive_power_divergent: ApproximationType::PolePart,
                massless_power_divergent: ApproximationType::PolePart,
                overrides: Vec::new(),
            },
            ..settings
        });
        let family = Arc::new(family);
        self.counterterms
            .iter()
            .map(|call| {
                CountertermRequest::new(
                    Arc::clone(&family),
                    call.argument.support.clone(),
                    model,
                    Arc::clone(&settings),
                )
            })
            .collect()
    }

    /// Evaluate only proper UV children with the existing massive R operation.
    /// `reference_mass` is a mass, rather than a mass squared. The returned
    /// polynomials retain its powers and their original open tensor slots.
    /// The N-loop root is excluded before forest construction, so this never
    /// computes the massive vacuum integral that the R* rearrangement replaces.
    ///
    /// Under [`UvChildrenRoute::Rstar`] eligible children are instead computed
    /// by R* on their own support (see [`Self::evaluate_uv_children_for`]).
    pub fn evaluate_uv_children(
        &self,
        graph: &Graph,
        model: &Model,
        reference_mass: &Atom,
        vakint: &Vakint,
        settings: &UVgenerationSettings,
    ) -> Result<BTreeMap<SuBitGraph, Atom>> {
        self.evaluate_uv_children_for(
            graph,
            model,
            reference_mass,
            vakint,
            settings,
            ChildMass::Reference,
        )
    }

    /// [`Self::evaluate_uv_children`] for a consumer that needs the children
    /// only at the given reference mass. The massive route ignores
    /// `child_mass` and is unchanged.
    ///
    /// The R* route computes a child `S` by R* on the massless `graph`
    /// restricted to `S` when `S` has at least the route's loop threshold and
    /// is a connected 1PI support. The reference mass of the family sits in a
    /// denominator only, so `Delta(S)` depends on it through even powers,
    /// which require `S` to contain the marked line and to have a degree of at
    /// least two. Only such children, when the consumer needs the reference
    /// mass, keep the massive route (as do children below the threshold).
    pub(crate) fn evaluate_uv_children_for(
        &self,
        graph: &Graph,
        model: &Model,
        reference_mass: &Atom,
        vakint: &Vakint,
        settings: &UVgenerationSettings,
        child_mass: ChildMass,
    ) -> Result<BTreeMap<SuBitGraph, Atom>> {
        crate::uv::lorentz::ensure_conventional(settings, "RStarPlan::evaluate_uv_children")?;
        // S3-11f of the skeleton-mode sweep: `GAMMALOOP_UV_CHILDREN=massive`
        // or `rstar:N` computes some children by the massive R operation; a
        // hard error inside the strict scope (one route: R* for every child).
        if self.uv_children != UvChildrenRoute::DEFAULT {
            super::strict::fallback("uv_children_route", || {
                format!(
                    "graph {}: GAMMALOOP_UV_CHILDREN={} (one route: rstar)",
                    graph.name, self.uv_children
                )
            })?;
        }
        if self.uv_children == UvChildrenRoute::Massive {
            return self.evaluate_massive_uv_children(
                graph,
                model,
                reference_mass,
                vakint,
                settings,
            );
        }
        let cache = self
            .counterterm_cache
            .clone()
            .unwrap_or_else(|| Arc::new(CountertermCache::default()));
        let marked = graph[&self.marked_edge].1;
        let (family, family_settings) = self.uv_family(graph, reference_mass, settings);
        let requests = self.uv_family_requests(family, model, family_settings);
        let mut children = BTreeMap::new();
        // GAMMALOOP_MASSIVE_ROUTES (allow: the routes below are today's,
        // bit for bit; p-only / check: see `MassiveRoutes`).
        let routes = self.massive_routes;
        let (mut changed, mut guard_hits, mut checked, mut equal) = (0usize, 0usize, 0usize, 0usize);
        for (call, request) in self.counterterms.iter().zip(requests) {
            let support = &call.argument.support;
            let started = Instant::now();
            let counted = vakint::timing::Snapshot::now();
            let context = || {
                format!(
                    "graph={} child_edges={} loops={} degree={} parent_loops={} child_mass={child_mass:?}",
                    graph.name,
                    join_edge_ids(&uv_child_edge_ids(graph, support)),
                    call.argument.loops,
                    call.taylor_order,
                    graph.n_loops(&self.support),
                )
            };
            let mut guard = |rule: &str, at: &str, why: &str| -> Result<()> {
                guard_hits += usize::from(routes == MassiveRoutes::Check);
                routes.guard(rule, at, || format!("{} why={why}", context()))
            };
            let mark_child = child_mass == ChildMass::Reference
                && support.includes(&marked)
                && call.taylor_order >= 2;
            let mut check_mark_child = false;
            let route = if !self.uv_children.uses_rstar(call.argument.loops) {
                guard(
                    "massive",
                    concat!(file!(), ":", line!()),
                    &format!("below the GAMMALOOP_UV_CHILDREN={} loop threshold", self.uv_children),
                )?;
                "massive"
            } else if mark_child {
                if routes != MassiveRoutes::Allow && !Self::admits_support_root(graph, support) {
                    guard(
                        "massive_structure",
                        concat!(file!(), ":", line!()),
                        "a mark-containing child that is not a connected 1PI support with loops",
                    )?;
                    "massive_reference_mass"
                } else if routes != MassiveRoutes::Allow && self.mark_child_drop_exception()? {
                    guard(
                        "massive_reference_mass",
                        concat!(file!(), ":", line!()),
                        "top-level root of degree >= 3 under GAMMALOOP_RSTAR_TOP_MASS_TERMS=drop|drop-odd",
                    )?;
                    "massive_reference_mass"
                } else if routes == MassiveRoutes::POnly {
                    changed += 1;
                    "rstar_mark"
                } else {
                    check_mark_child = routes == MassiveRoutes::Check;
                    "massive_reference_mass"
                }
            } else if !Self::admits_support_root(graph, support) {
                guard(
                    "massive_structure",
                    concat!(file!(), ":", line!()),
                    "the child is not a connected 1PI support with loops",
                )?;
                "massive_structure"
            } else {
                "rstar"
            };
            let mut class = None;
            let polynomial = if route == "rstar" || route == "rstar_mark" {
                let (delta, classified) = Self::rstar_child_counterterm_classified(
                    &cache,
                    graph,
                    support,
                    model,
                    vakint,
                    settings,
                    self.uv_children,
                    self.uv_child_closure,
                )?;
                class = Some(classified);
                delta
            } else {
                request
                    .evaluate(&cache, vakint)?
                    .replace(GS.m_uv_expansion)
                    .with(GS.m_uv_vacuum)
            };
            if check_mark_child {
                // GAMMALOOP_MASSIVE_ROUTES=check: the value p-only would use
                // (R* on the massless support) against today's at M = 0.
                let check_started = Instant::now();
                // Not a use of the child: its route is not counted (B.4).
                let (rstar, _) = Self::rstar_child_counterterm_census(
                    &cache,
                    graph,
                    support,
                    model,
                    vakint,
                    settings,
                    self.uv_children,
                    self.uv_child_closure,
                    None,
                    false,
                    false,
                )?;
                let at_zero = polynomial
                    .replace(*super::REFERENCE_MASS_SQUARED)
                    .with(Atom::Zero)
                    .expand();
                let (identical, same) =
                    Self::dirac_closure_agrees(graph, support, model, &rstar, &at_zero)?;
                checked += 1;
                equal += usize::from(same);
                let verdict = if identical {
                    "identical"
                } else if same {
                    "equal"
                } else {
                    "different"
                };
                eprintln!(
                    "MARK_CHILD_CHECK {} verdict={verdict} massive_has_mass={} rstar_s={:.3}",
                    context(),
                    polynomial.contains_symbol(*super::REFERENCE_MASS_SQUARED),
                    check_started.elapsed().as_secs_f64()
                );
                ensure!(
                    same,
                    "MARK_CHILD_CHECK: the R* value of the mark-containing child differs from its massive value at zero reference mass: {}\nrstar: {rstar}\nmassive at M=0: {at_zero}",
                    context()
                );
            }
            tracing::info!(
                uv = true,
                rstar = true,
                timing = true,
                stage = "rstar_uv_child",
                graph = %graph.name,
                route,
                loops = call.argument.loops,
                degree = call.taylor_order,
                seconds = started.elapsed().as_secs_f64(),
                "Proper UV child of an R*-route plan"
            );
            if uv_children_log() {
                let seconds = started.elapsed().as_secs_f64();
                let reduction = counted.elapsed().fields();
                // B.4: the child's closure route and kind (rstar routes only).
                let closure = class.as_ref().map_or_else(String::new, |class| {
                    format!(
                        " closure={} child={} classify_s={:.4}",
                        class.route.as_str(),
                        class.kind,
                        class.seconds
                    )
                });
                eprintln!(
                    "UV_CHILD graph={} route={route} loops={} degree={} parent_loops={} seconds={:.3}{reduction} edges={}{}{closure}",
                    graph.name,
                    call.argument.loops,
                    call.taylor_order,
                    graph.n_loops(&self.support),
                    seconds,
                    join_edge_ids(&uv_child_edge_ids(graph, support)),
                    uv_child_context(graph, &self.support)
                );
            }
            children.insert(support.clone(), polynomial);
        }
        if routes != MassiveRoutes::Allow {
            eprintln!(
                "MASSIVE_ROUTES graph={} mode={} parent_loops={} child_mass={child_mass:?} children={} changed={changed} guard_hits={guard_hits} checked={checked} equal={equal}",
                graph.name,
                routes.as_str(),
                graph.n_loops(&self.support),
                self.counterterms.len(),
            );
        }
        Ok(children)
    }

    /// The structural requirements of an R* root on a proper support.
    pub(super) fn admits_support_root(graph: &Graph, support: &SuBitGraph) -> bool {
        graph.is_connected(support)
            && graph.n_loops(support) > 0
            && graph.bridges_of(support).is_empty()
    }

    /// The Δ-cache settings key of an R* child: the serialised settings, the
    /// route, the child closure when on, and the root-truncation suffix when
    /// `GAMMALOOP_UV_CHILD_TRUNCATE` is on (absent otherwise, so the key is
    /// byte-identical to the key without the switch).
    pub(super) fn rstar_child_key(
        settings: String,
        route: UvChildrenRoute,
        closure: UvChildClosure,
        truncation: Option<String>,
    ) -> String {
        let mut key = match closure {
            UvChildClosure::Off => format!("{settings}#uv-children={route}"),
            closure => format!("{settings}#uv-children={route}#child-closure={closure}"),
        };
        if let Some(suffix) = truncation {
            key.push_str(&suffix);
        }
        // GAMMALOOP_UNCONTRACTED_NUMERATOR (on or check only):
        // `#uncontracted=<enabled kinds>`.
        if let Some(suffix) = super::uncontracted::cache_key_suffix() {
            key.push_str(&suffix);
        }
        key
    }

    /// `Delta(S)` of the support `S` of the massless `graph`, computed by the
    /// complete-graph R* procedure applied to `S` and memoised in `cache`
    /// under a key distinct from the massive route's raw entries. The result
    /// is identified (it carries no auxiliary UV mass) and is free of every
    /// reference mass.
    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) fn rstar_child_counterterm(
        cache: &Arc<CountertermCache>,
        graph: &Graph,
        support: &SuBitGraph,
        model: &Model,
        vakint: &Vakint,
        settings: &UVgenerationSettings,
        route: UvChildrenRoute,
        closure: UvChildClosure,
    ) -> Result<Atom> {
        Self::rstar_child_counterterm_classified(
            cache, graph, support, model, vakint, settings, route, closure,
        )
        .map(|(delta, _)| delta)
    }

    /// What the child `support` is and its route under `closure`
    /// ([`ChildClass`]) at the Taylor degree `degree`. The route is fixed by
    /// the child's shape ([`ChildKind`]: open slots and degree) and the
    /// configured closure:
    /// - the isotropic closure for a degree-0 child with exactly four open
    ///   Minkowski slots and no other slot, when the isotropic closure applies
    ///   to its loops ([`super::expression::RStarIntegrand::isotropic_boundary`]);
    /// - the Dirac closure for a child with two bispinor slots and no other
    ///   slot that is a degree-0 vertex (one Minkowski slot) or a degree-1
    ///   self-energy (none), when the Dirac closure applies to its loops
    ///   ([`super::expression::RStarIntegrand::dirac_boundary`]);
    /// - the open tensor for every other shape (the to-do list of
    ///   [`ChildRoute::Open`]).
    ///
    /// A child of a closable shape that the closure's own predicate refuses
    /// (a parity-odd symbol, an implicit slot, mixed representations, no
    /// consistent Dirac row and column, a spinor outside the gamma matrices)
    /// is not a classification: it is the `strict::fallback`
    /// `uv_child_closure_refused` (DESIGN §15.2, a hard error in the strict
    /// scope; outside it counted, and the child takes the open tensor). A
    /// pure function of the child's numerator and degree, decided on every
    /// use (hits of the Δ cache included).
    pub(crate) fn classify_child(
        graph: &Graph,
        support: &SuBitGraph,
        model: &Model,
        degree: i32,
        closure: UvChildClosure,
    ) -> Result<ChildClass> {
        let [minkowski, bispinor, other] =
            super::expression::RStarIntegrand::open_slot_counts(graph, support)?;
        let kind = ChildKind {
            legs: child_legs(graph, support, model, minkowski),
            minkowski,
            bispinor,
            other,
            degree,
        };
        let loops = graph.n_loops(support);
        let class = |route| ChildClass {
            kind: kind.clone(),
            route,
            seconds: 0.0,
        };
        let refused = |closure: &str, reason: String| {
            super::strict::fallback("uv_child_closure_refused", || {
                format!(
                    "graph {} child {} of kind {kind} ({loops} loops): the {closure} closure refuses its numerator ({reason})",
                    graph.name,
                    join_edge_ids(&uv_child_edge_ids(graph, support)),
                )
            })
        };
        // A logarithmically divergent child with four open Lorentz slots is a
        // constant isotropic tensor: its three scalar channels in its own root
        // scope instead of the open tensor.
        if degree == 0 && minkowski == 4 && bispinor == 0 && other == 0 && closure.applies(loops)
        {
            match super::expression::RStarIntegrand::isotropic_boundary_with(graph, support)? {
                Ok(pairings) => return Ok(class(ChildRoute::Isotropic(pairings))),
                Err(reason) => {
                    refused("isotropic", reason)?;
                    return Ok(class(ChildRoute::Open));
                }
            }
        }
        // One open Dirac line with a unique Dirac structure (degree-0 vertex,
        // degree-1 self-energy): a closed trace.
        if bispinor == 2
            && other == 0
            && matches!((minkowski, degree), (1, 0) | (0, 1))
            && let Some(mode) = closure.dirac(loops)
        {
            match super::expression::RStarIntegrand::dirac_boundary_with(
                graph,
                support,
                degree,
                *super::expression::DIRAC_CLOSURE_INDEX,
                false,
            )? {
                Ok(boundary) => return Ok(class(ChildRoute::Dirac(mode, boundary))),
                Err(reason) => {
                    refused("Dirac", reason)?;
                    return Ok(class(ChildRoute::Open));
                }
            }
        }
        Ok(class(ChildRoute::Open))
    }

    /// [`Self::rstar_child_counterterm`] with the child's [`ChildClass`]. The
    /// route is a classification, counted on every use (hits of the Δ cache
    /// included) as `route:uv_child:<route>:<kind>` (the R* root of a decorated
    /// IR quotient: `route:uv_child_quotient:<route>:<kind>`).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn rstar_child_counterterm_classified(
        cache: &Arc<CountertermCache>,
        graph: &Graph,
        support: &SuBitGraph,
        model: &Model,
        vakint: &Vakint,
        settings: &UVgenerationSettings,
        route: UvChildrenRoute,
        closure: UvChildClosure,
    ) -> Result<(Atom, ChildClass)> {
        Self::rstar_child_counterterm_census(
            cache, graph, support, model, vakint, settings, route, closure, None, true, false,
        )
    }

    /// [`Self::rstar_child_counterterm_classified`] for the R* root of a
    /// decorated IR quotient whose owner has no closure (`quotient_rstar`):
    /// the same value, counted as `route:uv_child_quotient:<route>:<kind>`.
    /// That this use is a quotient's is an argument of the call, not a mark
    /// left on the thread for the next child (lane-r12gl thread-local audit).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn rstar_quotient_counterterm_open(
        cache: &Arc<CountertermCache>,
        graph: &Graph,
        support: &SuBitGraph,
        model: &Model,
        vakint: &Vakint,
        settings: &UVgenerationSettings,
        route: UvChildrenRoute,
        closure: UvChildClosure,
    ) -> Result<(Atom, ChildClass)> {
        Self::rstar_child_counterterm_census(
            cache, graph, support, model, vakint, settings, route, closure, None, true, true,
        )
    }

    /// [`Self::rstar_child_counterterm_classified`] for the R* root of a
    /// decorated IR quotient closed by `root` ([`ChildRoute::RootClosed`]):
    /// its records carry the closure as their projector, so the Δ returned is
    /// the closed scalar `closure · Δ` as vakint returns it (nothing is
    /// contracted here). The quotient's UV children keep their own
    /// classification under `closure`.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn rstar_quotient_counterterm_root_closed(
        cache: &Arc<CountertermCache>,
        graph: &Graph,
        support: &SuBitGraph,
        model: &Model,
        vakint: &Vakint,
        settings: &UVgenerationSettings,
        route: UvChildrenRoute,
        closure: UvChildClosure,
        root: &QuotientRootClosure,
    ) -> Result<(Atom, ChildClass)> {
        Self::rstar_child_counterterm_census(
            cache, graph, support, model, vakint, settings, route, closure, Some(root), true, true,
        )
    }

    /// [`Self::rstar_child_counterterm_classified`]; `census` false for a
    /// computation that is not a use of the child (the
    /// `GAMMALOOP_MASSIVE_ROUTES=check` comparison): its route is not
    /// counted. `quotient`: the R* root of a decorated IR quotient (counted
    /// as `uv_child_quotient:`).
    #[allow(clippy::too_many_arguments)]
    fn rstar_child_counterterm_census(
        cache: &Arc<CountertermCache>,
        graph: &Graph,
        support: &SuBitGraph,
        model: &Model,
        vakint: &Vakint,
        settings: &UVgenerationSettings,
        route: UvChildrenRoute,
        closure: UvChildClosure,
        root: Option<&QuotientRootClosure>,
        census: bool,
        quotient: bool,
    ) -> Result<(Atom, ChildClass)> {
        crate::uv::lorentz::ensure_conventional(settings, "RStarPlan::rstar_child_counterterm")?;
        let degree = child_key_taylor_order(graph, support);
        let classified = Instant::now();
        // a root-closed quotient: its kind is classified (census) and its
        // route is the closure (no child closure is tried, none can refuse)
        let mut class = match root {
            None => Self::classify_child(graph, support, model, degree, closure)?,
            Some(root) => ChildClass {
                route: ChildRoute::RootClosed(root.clone()),
                ..Self::classify_child(graph, support, model, degree, UvChildClosure::Off)?
            },
        };
        class.seconds = classified.elapsed().as_secs_f64();
        if census {
            super::strict::route(&format!(
                "{}:{}:{}",
                if quotient {
                    "uv_child_quotient"
                } else {
                    "uv_child"
                },
                class.route.as_str(),
                class.kind
            ));
            // lane nocontract (owner's question on the two-point kinds): where
            // the child's crown legs are: `ext<e>of<n>` = e of its n crown
            // edges are external legs of the evaluated graph (a label only)
            let crown = graph.dummy_less_full_crown(support);
            let (mut external, mut legs) = (0_usize, 0_usize);
            for (pair, _, _) in graph.iter_edges_of(&crown) {
                legs += 1;
                external += usize::from(matches!(
                    pair,
                    linnet::half_edge::involution::HedgePair::Unpaired { .. }
                ));
            }
            super::strict::route(&format!(
                "{}_legs:{}:ext{external}of{legs}",
                if quotient { "uv_child_quotient" } else { "uv_child" },
                class.kind
            ));
        }
        // GAMMALOOP_UV_CHILD_TRUNCATE (when on): the child's Taylor order, in
        // the key as `#uv-child-truncate={mode}@{d}`.
        let mut truncation_degree = None;
        let truncation = super::expression::uv_child_truncation_key(|| {
            *truncation_degree.insert(child_key_taylor_order(graph, support))
        });
        let mut key =
            Self::rstar_child_key(serde_json::to_string(settings)?, route, closure, truncation);
        if let Some(root) = root {
            key.push_str(&root.key_suffix());
        }
        // GAMMALOOP_IR_DIRAC_CLOSURE (when on): the child's IR hard parts are
        // closed, in the key as `#ir-dirac-closure={mode}`.
        let key = super::ir_dirac::child_key(key, super::ir_dirac::ir_dirac_mode()?);
        // GAMMALOOP_UNCONTRACTED_NUMERATOR on / check: the fill is a frame of the
        // diagram ledger and a hit counts the fill's records (U7a delta); off:
        // `cache.counterterm_with`
        let fill_class = &class;
        let delta = super::uncontracted_ledger::through_cache(cache, graph, support, model, key, || {
            let started = Instant::now();
            let plan = Self::for_support(graph, model, support, settings)?
                .with_uv_children(route)
                .with_uv_child_closure(closure)
                .with_counterterm_cache(Arc::clone(cache));
            #[cfg(test)]
            let plan = child_taylor_override(plan, graph, support);
            debug_assert!(
                truncation_degree.is_none_or(|degree| degree == plan.taylor_order),
                "the truncation degree of the child key differs from the plan's Taylor order"
            );
            ensure!(
                plan.taylor_order == degree,
                "the classified degree {degree} of the UV child {} differs from its plan's Taylor order {}",
                support.string_label(),
                plan.taylor_order
            );
            let class = fill_class;
            let delta = super::expression::in_uv_child_scope(plan.taylor_order, || match &class
                .route
            {
                ChildRoute::Isotropic(pairings) => {
                    #[cfg(test)]
                    ISOTROPIC_CHILDREN.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    if uv_children_log() {
                        eprintln!(
                            "UV_CHILD_CLOSURE graph={} loops={} closure=isotropic edges={} child={}",
                            graph.name,
                            graph.n_loops(support),
                            join_edge_ids(&uv_child_edge_ids(graph, support)),
                            class.kind
                        );
                    }
                    plan.isotropic_counterterm(graph, model, vakint, settings, pairings)
                }
                ChildRoute::Dirac(mode, boundary) => Self::dirac_child_counterterm(
                    &plan, graph, support, model, vakint, settings, *mode, boundary, &class.kind,
                ),
                ChildRoute::RootClosed(root) => {
                    plan.quotient_root_closed_counterterm(graph, model, vakint, settings, root)
                }
                ChildRoute::Open => {
                    if uv_children_log() {
                        eprintln!(
                            "UV_CHILD_CLOSURE graph={} loops={} closure=open edges={} child={}",
                            graph.name,
                            graph.n_loops(support),
                            join_edge_ids(&uv_child_edge_ids(graph, support)),
                            class.kind
                        );
                    }
                    plan.counterterm(graph, model, vakint, settings)
                }
            })
            .wrap_err_with(|| {
                format!(
                    "while computing the {}-loop UV child {} with R*",
                    graph.n_loops(support),
                    support.string_label()
                )
            })?;
            tracing::info!(
                uv = true,
                rstar = true,
                timing = true,
                stage = "rstar_uv_child_computed",
                graph = %graph.name,
                loops = graph.n_loops(support),
                marked_edge = usize::from(plan.marked_edge),
                taylor_order = plan.taylor_order,
                children = plan.counterterms.len(),
                seconds = started.elapsed().as_secs_f64(),
                "Computed a proper UV child with R*"
            );
            Ok(literal_zero_if_vanishing(delta))
        })?;
        Ok((delta, class))
    }

    /// `Delta` of a child through [`Self::dirac_counterterm`]; under
    /// `dirac-check` also the open tensor, which must equal it
    /// (`DIRAC_CLOSURE_CHECK`, an error otherwise). The closed `Delta` is
    /// returned either way. Called in the child's root scope.
    #[allow(clippy::too_many_arguments)]
    fn dirac_child_counterterm(
        plan: &Self,
        graph: &Graph,
        support: &SuBitGraph,
        model: &Model,
        vakint: &Vakint,
        settings: &UVgenerationSettings,
        mode: DiracClosure,
        boundary: &super::expression::DiracBoundary,
        child: &ChildKind,
    ) -> Result<Atom> {
        #[cfg(test)]
        {
            DIRAC_CHILDREN.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            DIRAC_LOCAL.with(|local| {
                let mut counts = local.get();
                counts[0] += 1;
                local.set(counts);
            });
        }
        let loops = graph.n_loops(support);
        let kind = match boundary.kind {
            super::expression::DiracKind::Vertex => "vertex",
            super::expression::DiracKind::SelfEnergy => "self_energy",
        };
        if uv_children_log() {
            eprintln!(
                "UV_CHILD_CLOSURE graph={} loops={loops} closure=dirac kind={kind} edges={} child={child}",
                graph.name,
                join_edge_ids(&uv_child_edge_ids(graph, support)),
            );
        }
        let started = Instant::now();
        let closed = plan.dirac_counterterm(graph, model, vakint, settings, boundary)?;
        #[cfg(test)]
        let closed = if CHANGE_DIRAC_CLOSURE.get() {
            (&closed * &(Atom::num(8) / Atom::num(7))).expand()
        } else {
            closed
        };
        if !mode.check {
            return Ok(closed);
        }
        let closed_seconds = started.elapsed().as_secs_f64();
        let started = Instant::now();
        let open = plan.counterterm(graph, model, vakint, settings)?;
        let open_seconds = started.elapsed().as_secs_f64();
        // A closed self-energy is `c slash(p)` in one crown momentum `p`
        // (momentum conservation through the child, B.4): the open tensor is
        // compared in the same crown momentum.
        let open = match super::evaluate::child_crown_routing(plan, graph)? {
            Some((_, routing, _))
                if boundary.kind == super::expression::DiracKind::SelfEnergy
                    && super::evaluate::self_energy_closes(plan)? =>
            {
                open.replace_multiple(&routing)
            }
            _ => open,
        };
        let (identical, equal) = Self::dirac_closure_agrees(graph, support, model, &closed, &open)?;
        #[cfg(test)]
        {
            use std::sync::atomic::Ordering;
            DIRAC_CHECKS[0].fetch_add(1, Ordering::Relaxed);
            DIRAC_CHECKS[1].fetch_add(usize::from(identical), Ordering::Relaxed);
            DIRAC_CHECKS[2].fetch_add(usize::from(equal), Ordering::Relaxed);
            DIRAC_LOCAL.with(|local| {
                let mut counts = local.get();
                counts[1] += 1;
                counts[2] += usize::from(identical);
                counts[3] += usize::from(equal);
                local.set(counts);
            });
        }
        eprintln!(
            "DIRAC_CLOSURE_CHECK graph={} support={} loops={loops} degree={} kind={kind} identical={identical} equal={equal} zero={} closed_seconds={closed_seconds:.3} open_seconds={open_seconds:.3}",
            graph.name,
            support.string_label(),
            plan.taylor_order,
            open.expand().is_zero(),
        );
        if !equal {
            // A failed comparison, which no fallback declines.
            return Err(super::ir_dirac::diagnostic_failure(eyre!(
                "DIRAC_CLOSURE_CHECK: the Dirac closure of the {loops}-loop {kind} child {} differs from the open tensor\nclosed: {closed}\nopen: {open}",
                support.string_label()
            )));
        }
        Ok(closed)
    }

    /// Whether the closed and open `Delta` of one child agree: `identical`
    /// as cached `Delta` (the cache's canonical form), `equal` after gamma and
    /// colour simplification of their difference in canonical labels.
    fn dirac_closure_agrees(
        graph: &Graph,
        support: &SuBitGraph,
        model: &Model,
        closed: &Atom,
        open: &Atom,
    ) -> Result<(bool, bool)> {
        use idenso::{
            CookMode, CookSettings,
            color::ColorSimplifySettings,
            dirac::GammaSimplifySettings,
            tensor::{AlgebraSettings, SymbolicTensor},
        };
        let identity =
            crate::uv::counterterm_identity::CountertermIdentity::new(graph, support, model)?;
        let identical = (identity.canonicalize_delta(closed)?
            - identity.canonicalize_delta(open)?)
        .expand()
        .is_zero();
        if identical {
            return Ok((true, true));
        }
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let difference = (identity.canonicalize_integrand(closed)?
            - identity.canonicalize_integrand(open)?)
        .expand();
        if difference.is_zero() {
            return Ok((false, true));
        }
        let tensor = SymbolicTensor::infer_indexed(cooking.try_cook(difference.as_view())?)?
            .undo_trace()?
            .undo_chain()?
            .simplify_algebra(&AlgebraSettings {
                gamma: Some(GammaSimplifySettings::default()),
                color: Some(ColorSimplifySettings::default()),
                ..Default::default()
            })?
            .to_dots()?;
        let reduced = cooking.uncook(tensor.expression().as_view()).expand();
        if reduced.is_zero() {
            return Ok((false, true));
        }
        let canonical = SymbolicTensor::infer(cooking.try_cook(reduced.as_view())?)?.canonize()?;
        let canonical = cooking.uncook(canonical.expression().as_view()).expand();
        Ok((false, canonical.together().is_zero()))
    }

    fn evaluate_massive_uv_children(
        &self,
        graph: &Graph,
        model: &Model,
        reference_mass: &Atom,
        vakint: &Vakint,
        settings: &UVgenerationSettings,
    ) -> Result<BTreeMap<SuBitGraph, Atom>> {
        if !self.counterterms.is_empty() {
            self.massive_routes.guard("massive_plan", concat!(file!(), ":", line!()), || {
                format!(
                    "graph={} children={} parent_loops={} why=GAMMALOOP_UV_CHILDREN=massive (whole-plan massive children)",
                    graph.name,
                    self.counterterms.len(),
                    graph.n_loops(&self.support)
                )
            })?;
        }
        let (family, settings) = self.uv_family(graph, reference_mass, settings);
        if let Some(cache) = &self.counterterm_cache {
            return self
                .counterterms
                .iter()
                .zip(self.uv_family_requests(family, model, settings))
                .map(|(call, request)| {
                    let polynomial = request
                        .evaluate(cache, vakint)?
                        .replace(GS.m_uv_expansion)
                        .with(GS.m_uv_vacuum);
                    Ok((call.argument.support.clone(), polynomial))
                })
                .collect();
        }
        let mut forest = Wood::from_spinneys(
            self.catalogue
                .iter()
                .filter(|spinney| spinney.filter() != &self.support)
                .cloned(),
            &family,
            CutStructure::empty(&family),
            &settings.vakint,
        )
        .unfold();
        forest.integrate(&family, model, vakint, &settings)?;
        self.counterterms
            .iter()
            .map(|call| {
                let support = &call.argument.support;
                let polynomial = forest
                    .counterterm_for_support(support)?
                    .replace(GS.m_uv_expansion)
                    .with(GS.m_uv_vacuum);
                Ok((support.clone(), polynomial))
            })
            .collect()
    }

    fn preparation(
        graph: &Graph,
        support: &SuBitGraph,
        catalogue: &[Spinney],
        include_overall: bool,
    ) -> Vec<UvPreparationTerm> {
        catalogue
            .iter()
            .filter(|spinney| {
                support.includes(spinney.filter())
                    && (include_overall || spinney.filter() != support)
            })
            .map(|spinney| {
                let mut components = graph.connected_components(spinney.filter());
                components.sort();
                UvPreparationTerm {
                    remainder: GraphRegion::new(graph, support, &components),
                    counterterms: components
                        .iter()
                        .map(|component| {
                            CountertermCall::original(
                                graph,
                                component,
                                graph.compute_dod(component),
                            )
                        })
                        .collect(),
                }
            })
            .collect()
    }

    /// The IR kernel is a sum over strict connected ancestor chains, separate
    /// from ordinary UV spinneys. Candidates are tested on the quotient, not
    /// restricted to the UV catalogue of the original graph.
    fn ir_corrections(
        graph: &Graph,
        support: &SuBitGraph,
        marked_edge: Option<EdgeIndex>,
        catalogue: &[Spinney],
    ) -> Result<Vec<IrCorrection>> {
        let mut corrections = Vec::new();
        for hard in catalogue.iter().filter(|spinney| {
            spinney.n_components() == 1
                && spinney.filter() != support
                && marked_edge.is_none_or(|edge| spinney.filter().includes(&graph[&edge].1))
                && graph.bridges_of(spinney.filter()).is_empty()
        }) {
            let mut forest = Vec::new();
            Self::ancestor_chains(graph, support, hard.filter(), &mut Vec::new(), &mut forest)?;
            corrections.push(IrCorrection {
                hard: hard.filter().clone(),
                taylor_order: graph.local_dod(hard.filter()),
                preparation: Self::preparation(graph, hard.filter(), catalogue, true),
                forest,
            });
        }
        Ok(corrections)
    }

    fn ancestor_chains(
        graph: &Graph,
        full: &SuBitGraph,
        contracted: &SuBitGraph,
        prefix: &mut Vec<CountertermCall>,
        terms: &mut Vec<IrForestTerm>,
    ) -> Result<()> {
        let overall = CountertermCall::quotient(graph, full, contracted);
        if overall.argument.is_one_particle_irreducible(graph) {
            let mut steps = prefix.clone();
            steps.push(overall);
            terms.push(IrForestTerm {
                sign: if prefix.len().is_multiple_of(2) {
                    -1
                } else {
                    1
                },
                steps,
            });
        }

        let available = graph
            .iter_edges_of(&full.subtract(contracted))
            .filter_map(|(pair, _, _)| pair.is_paired().then_some(pair))
            .collect::<Vec<_>>();
        ensure!(
            available.len() < usize::BITS as usize,
            "the R* ancestor powerset has too many edges to enumerate"
        );
        let edge_count = u8::try_from(available.len())
            .map_err(|_| eyre!("the R* ancestor edge count exceeds the powerset limit"))?;
        for subset in PowersetIterator::<usize>::new(edge_count).skip(1) {
            let mut ancestor = contracted.clone();
            for edge in subset.included_iter() {
                ancestor.add(available[edge]);
            }
            // Contracting G here would leave a repeated overall c-operation.
            // An insertion has total degree at most local_dod(contracted),
            // including inherited masses and forced external momenta. Thus
            // the decorated quotient's degree is at most local_dod(ancestor).
            // A negative bound makes this UV map, and its entire branch, zero.
            // Use the full local degree, not original loop power counting:
            // forced external momenta also belong to the inserted polynomial.
            if &ancestor == full || graph.local_dod(&ancestor) < 0 {
                continue;
            }
            let call = CountertermCall::quotient(graph, &ancestor, contracted);
            if !call.argument.is_one_particle_irreducible(graph) {
                continue;
            }
            prefix.push(call);
            Self::ancestor_chains(graph, full, &ancestor, prefix, terms)?;
            prefix.pop();
        }
        Ok(())
    }
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;
    use crate::{
        finalized_runtime_dot, graph::parse::IntoFinalizedRuntimeGraph,
        initialisation::test_initialise, utils::load_generic_model,
    };

    fn edges(graph: &Graph, selected: &[usize]) -> SuBitGraph {
        let mut support = graph.empty_subgraph::<SuBitGraph>();
        for edge in selected {
            support.add(graph[&EdgeIndex::from(*edge)].1);
        }
        support
    }

    /// INT audit finding 5: `GAMMALOOP_IR_SOFT_PAIR` gates the soft-pair zero
    /// and the soft-line rule, so only unset, `on`, `1`, `off` and `0` parse;
    /// a typo is an error (refused at start-up), never a silent off.
    #[test]
    fn ir_soft_pair_refuses_unknown_values() {
        use std::env::VarError;
        assert_eq!(parse_ir_soft_pair(Err(&VarError::NotPresent)), Ok(true));
        for on in ["on", "1"] {
            assert_eq!(parse_ir_soft_pair(Ok(on)), Ok(true), "{on}");
        }
        for off in ["off", "0"] {
            assert_eq!(parse_ir_soft_pair(Ok(off)), Ok(false), "{off}");
        }
        for typo in ["ON", "Off", "true", "yes", "", " on", "of"] {
            let error = parse_ir_soft_pair(Ok(typo)).unwrap_err();
            assert!(
                error.starts_with(&format!("GAMMALOOP_IR_SOFT_PAIR={typo}:")),
                "{typo:?}: {error}"
            );
        }
        let unicode = VarError::NotUnicode(std::ffi::OsString::from("x"));
        assert!(parse_ir_soft_pair(Err(&unicode)).is_err());
    }

    pub(in crate::uv::rstar) fn logarithmic_graph() -> Result<Graph> {
        let mut graph: Graph = finalized_runtime_dot!(
            digraph G {
                graph [projector=1];
                node [num=1];
                edge [particle="scalar_1" num=1];
                A -> B [id=0 source="{ufo_order:0}" sink="{ufo_order:0}"];
                A -> B [id=1 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
                A -> C [id=2 source="{ufo_order:2}" sink="{ufo_order:0}"];
                C -> B [id=3 lmb_id=1 source="{ufo_order:1}" sink="{ufo_order:2}"];
            }, "scalars"
        )?;
        let edges = graph
            .iter_edges()
            .map(|(_, edge, _)| edge)
            .collect::<Vec<_>>();
        for edge in edges {
            graph.underlying[edge].particle =
                graph[edge].particle.clone().override_mass(Some(Atom::Zero));
        }
        Ok(graph)
    }

    #[test]
    fn hard_preparation_keeps_local_mixed_term_and_original_boundary() -> Result<()> {
        test_initialise()?;
        let graph = logarithmic_graph()?;
        let model = load_generic_model("scalars");
        let plan = RStarPlan::new(&graph, &model, EdgeIndex::from(0), &Default::default())?;
        assert_eq!(plan.taylor_order, 0);
        assert_eq!(plan.ordinary_uv.len(), 2);
        assert_eq!(plan.ir.len(), 1);
        let correction = &plan.ir[0];
        assert_eq!(correction.hard, edges(&graph, &[0, 1]));
        assert_eq!(correction.taylor_order, 0);
        assert_eq!(correction.preparation.len(), 2);
        let local = correction
            .preparation
            .iter()
            .find(|term| term.remainder.loops == 0)
            .expect("full R_U includes the local hard counterterm");
        assert!(local.remainder.remaining.is_empty());
        assert_eq!(local.counterterms.len(), 1);
        assert_eq!(local.remainder.insertions[0].support, correction.hard);
        assert_eq!(
            local.remainder.insertions[0].boundary,
            graph.dummy_less_full_crown(&correction.hard)
        );
        assert_eq!(correction.forest.len(), 1);
        assert_eq!(correction.forest[0].sign, -1);
        let steps = &correction.forest[0].steps;
        assert_eq!(steps.len(), 1);
        assert_eq!(steps[0].scope, CountertermScope::InsertionMonomial);
        assert_eq!(steps[0].argument.remaining, edges(&graph, &[2, 3]));
        assert_eq!(steps[0].argument.loops, 1);
        // Before contraction these propagators form a path, not a 1PI graph.
        assert!(!graph.bridges_of(&steps[0].argument.remaining).is_empty());
        assert!(steps[0].argument.is_one_particle_irreducible(&graph));
        assert!(
            !plan.ordinary_uv[1]
                .remainder
                .contains_edge(&graph, plan.marked_edge)
        );

        let alternate = RStarPlan::new(&graph, &model, EdgeIndex::from(2), &Default::default())?;
        assert!(alternate.ir.is_empty());
        assert!(
            alternate.ordinary_uv[1]
                .remainder
                .contains_edge(&graph, alternate.marked_edge)
        );
        assert_eq!(plan.counterterms.len(), 1);
        assert_eq!(plan.counterterms[0].argument.loops, 1);
        assert!(plan.uv_forest(&graph, &Default::default()).graph.n_nodes() > 1);
        Ok(())
    }

    #[test]
    fn automatic_edge_avoids_ir_forests_and_counts_local_mixed_terms() -> Result<()> {
        test_initialise()?;
        let graph = logarithmic_graph()?;
        let model = load_generic_model("scalars");
        let settings = UVgenerationSettings::default();
        let automatic = RStarPlan::with_automatic_edge(&graph, &model, &settings)?;
        assert_eq!(automatic.marked_edge, EdgeIndex::from(2));
        assert!(automatic.ir.is_empty());
        assert_eq!(automatic.estimated_cost(&graph).terms(), 2);
        for (_, edge, _) in graph.iter_edges_of(&automatic.support) {
            let explicit = RStarPlan::new(&graph, &model, edge, &settings)?;
            let cost = explicit.estimated_cost(&graph);
            assert!(automatic.estimated_cost(&graph).selection_key() <= cost.selection_key());
            if edge == EdgeIndex::from(0) {
                // One ordinary term is scaleless, but BOTH hard-preparation
                // terms survive: the bubble and its local counterterm.
                assert_eq!(cost.ordinary_terms, 1);
                assert_eq!(cost.ir_terms, 2);
                assert_eq!(cost.quotient_calls, 2);
            }
            if edge == automatic.marked_edge {
                assert_eq!(explicit.ordinary_uv, automatic.ordinary_uv);
                assert_eq!(explicit.ir, automatic.ir);
                assert_eq!(explicit.counterterms, automatic.counterterms);
            }
        }
        Ok(())
    }

    #[test]
    fn automatic_edge_ranks_unavoidable_ir_corrections_deterministically() -> Result<()> {
        test_initialise()?;
        let graph = finalized_runtime_dot!(
            digraph G {
                graph [projector=1];
                node [num=1];
                edge [particle="scalar_1" num=1];
                A -> B [id=0 source="{ufo_order:0}" sink="{ufo_order:0}"];
                A -> B [id=1 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
                A -> B [id=2 lmb_id=1 source="{ufo_order:2}" sink="{ufo_order:2}"];
            }, "scalars"
        )?;
        let model = load_generic_model("scalars");
        let settings = UVgenerationSettings::default();
        let automatic = RStarPlan::with_automatic_edge(&graph, &model, &settings)?;
        assert_eq!(automatic.marked_edge, EdgeIndex::from(0));
        assert!(!automatic.ir.is_empty());
        for (_, edge, _) in graph.iter_edges_of(&automatic.support) {
            let explicit = RStarPlan::new(&graph, &model, edge, &settings)?;
            assert_eq!(
                explicit.estimated_cost(&graph),
                automatic.estimated_cost(&graph)
            );
        }
        Ok(())
    }

    #[test]
    fn triangle_tie_break_ignores_orientation_parallel_edges_and_self_loops() -> Result<()> {
        test_initialise()?;
        let graph = finalized_runtime_dot!(
            digraph G {
                graph [projector=1]; node [num=1];
                edge [particle="scalar_1" num=1];
                A -> B [id=0 source="{ufo_order:0}" sink="{ufo_order:0}"];
                B -> A [id=1 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
                A -> C [id=2 source="{ufo_order:2}" sink="{ufo_order:0}"];
                C -> B [id=3 lmb_id=1 source="{ufo_order:1}" sink="{ufo_order:2}"];
                A -> A [id=4 lmb_id=2 source="{ufo_order:3}" sink="{ufo_order:4}"];
            }, "scalars"
        )?;
        let full = edges(&graph, &[0, 1, 2, 3, 4]);
        for edge in [0, 1, 2, 3].map(EdgeIndex::from) {
            assert!(RStarCost::cuts_triangle(&graph, &full, edge));
        }
        assert!(!RStarCost::cuts_triangle(&graph, &full, EdgeIndex::from(4)));
        let bubble = edges(&graph, &[0, 1, 4]);
        assert!(!RStarCost::cuts_triangle(
            &graph,
            &bubble,
            EdgeIndex::from(0)
        ));
        Ok(())
    }

    #[test]
    fn restricted_ancestors_are_coefficientwise_and_smallest_first() -> Result<()> {
        test_initialise()?;
        // Four parallel edges produce two strict, incomparable one-edge
        // ancestors of the hard bubble. Each remainder becomes a self-loop.
        let graph = finalized_runtime_dot!(
            digraph G {
                graph [projector=1];
                node [num=1];
                edge [particle="scalar_1" num=1];
                A -> B [id=0 source="{ufo_order:0}" sink="{ufo_order:0}"];
                A -> B [id=1 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
                A -> B [id=2 lmb_id=1 source="{ufo_order:2}" sink="{ufo_order:2}"];
                A -> B [id=3 lmb_id=2 source="{ufo_order:3}" sink="{ufo_order:3}"];
            }, "scalars"
        )?;
        let full = edges(&graph, &[0, 1, 2, 3]);
        let hard = edges(&graph, &[0, 1]);
        let mut terms = Vec::new();
        RStarPlan::ancestor_chains(&graph, &full, &hard, &mut Vec::new(), &mut terms)?;
        assert_eq!(terms.len(), 3);
        assert_eq!(terms[0].sign, -1);
        assert_eq!(terms[0].steps.len(), 1);
        for term in &terms[1..] {
            assert_eq!(term.sign, 1);
            assert_eq!(term.steps.len(), 2);
            let first = &term.steps[0];
            let second = &term.steps[1];
            assert_eq!(first.argument.insertions[0].support, hard);
            assert_eq!(first.argument.remaining.n_included(), 2);
            assert_eq!(
                second.argument.insertions[0].support,
                first.argument.support
            );
            assert_eq!(second.argument.support, full);
            assert_eq!(second.argument.remaining.n_included(), 2);
            assert!(term.steps.iter().all(|call| {
                call.scope == CountertermScope::InsertionMonomial && call.argument.loops > 0
            }));
        }
        Ok(())
    }

    #[test]
    fn ir_forests_skip_negative_degree_ancestors_before_expansion() -> Result<()> {
        test_initialise()?;
        let graph = finalized_runtime_dot!(
            digraph G {
                graph [projector=1]; node [num=1];
                edge [particle="scalar_1" num=1];
                A -> B [id=0 source="{ufo_order:0}" sink="{ufo_order:0}"];
                A -> B [id=1 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
                A -> C [id=2 source="{ufo_order:2}" sink="{ufo_order:0}"];
                C -> D [id=3 source="{ufo_order:1}" sink="{ufo_order:0}"];
                D -> B [id=4 lmb_id=1 source="{ufo_order:1}" sink="{ufo_order:2}"];
                C -> B [id=5 lmb_id=2 source="{ufo_order:2}" sink="{ufo_order:3}"];
            }, "scalars"
        )?;
        let hard = edges(&graph, &[0, 1]);
        let convergent = edges(&graph, &[0, 1, 2, 3, 4]);
        let divergent = edges(&graph, &[0, 1, 2, 5]);
        let full = edges(&graph, &[0, 1, 2, 3, 4, 5]);
        assert_eq!(graph.local_dod(&convergent), -2);
        assert_eq!(graph.local_dod(&divergent), 0);
        assert!(
            GraphRegion::new(&graph, &convergent, std::slice::from_ref(&hard))
                .is_one_particle_irreducible(&graph)
        );
        let mut terms = Vec::new();
        RStarPlan::ancestor_chains(&graph, &full, &hard, &mut Vec::new(), &mut terms)?;
        let calls = terms
            .iter()
            .flat_map(|term| &term.steps)
            .collect::<Vec<_>>();
        assert!(calls.iter().all(|call| call.argument.support != convergent));
        assert!(calls.iter().any(|call| call.argument.support == divergent));
        assert!(calls.iter().all(|call| call.taylor_order >= 0));
        Ok(())
    }

    #[test]
    fn uv_spinneys_reject_a_convergent_component_despite_nonnegative_total_degree() -> Result<()> {
        test_initialise()?;
        // A quark bubble with nested gluon chords. The vertex-disjoint
        // one-loop qqBB box and quark self-energy have degrees -1 and +1.
        // Linear quark numerators retain precisely this power counting.
        let graph = finalized_runtime_dot!(
            digraph G {
                graph [projector=1];
                node [num=1];
                edge [particle="g" num=1 dod=-2];
                ext [style=invis];
                ext -> v1 [id=0 sink="{ufo_order:2}"];
                v0 -> ext [id=1 source="{ufo_order:2}"];
                v1 -> v0 [id=2 particle="d" num="Q(2,spenso::cind(1))" dod=-1 lmb_id=0 source="{ufo_order:0}" sink="{ufo_order:1}"];
                v0 -> v5 [id=3 particle="d" num="Q(3,spenso::cind(1))" dod=-1 source="{ufo_order:0}" sink="{ufo_order:1}"];
                v4 -> v1 [id=4 particle="d" num="Q(4,spenso::cind(1))" dod=-1 source="{ufo_order:0}" sink="{ufo_order:1}"];
                v2 -> v3 [id=5 particle="d" num="Q(5,spenso::cind(1))" dod=-1 lmb_id=1 source="{ufo_order:0}" sink="{ufo_order:1}"];
                v2 -> v3 [id=6 source="{ufo_order:2}" sink="{ufo_order:2}"];
                v5 -> v2 [id=7 particle="d" num="Q(7,spenso::cind(1))" dod=-1 source="{ufo_order:0}" sink="{ufo_order:1}"];
                v3 -> v4 [id=8 particle="d" num="Q(8,spenso::cind(1))" dod=-1 lmb_id=2 source="{ufo_order:0}" sink="{ufo_order:1}"];
                v4 -> v5 [id=9 source="{ufo_order:2}" sink="{ufo_order:2}"];
            }, "sm"
        )?;
        let convergent = edges(&graph, &[2, 3, 4, 9]);
        let divergent = edges(&graph, &[5, 6]);
        let mixed = convergent.union(&divergent);
        let support = edges(&graph, &[2, 3, 4, 5, 6, 7, 8, 9]);
        assert_eq!(graph.compute_dod(&convergent), -1);
        assert_eq!(graph.compute_dod(&divergent), 1);
        assert_eq!(graph.compute_dod(&mixed), 0);
        assert_eq!(graph.connected_components(&mixed).len(), 2);
        let candidate = graph
            .spinneys(&support)
            .into_iter()
            .find(|spinney| spinney.filter == mixed)
            .expect("the summed degree admits the mixed cycle union before classification");
        assert!(Spinney::new(candidate, &graph, &graph.loop_momentum_basis).is_none());

        let model = load_generic_model("sm");
        let plan = RStarPlan::new(&graph, &model, EdgeIndex::from(7), &Default::default())?;
        assert!(
            plan.catalogue
                .iter()
                .all(|spinney| spinney.filter() != &mixed)
        );
        assert!(
            plan.counterterms
                .iter()
                .all(|call| { call.taylor_order >= 0 && call.argument.support != convergent })
        );
        assert!(
            plan.counterterms
                .iter()
                .any(|call| call.argument.support == divergent)
        );
        assert!(
            plan.counterterms
                .iter()
                .any(|call| { call.argument.support == edges(&graph, &[5, 6, 7, 8, 9]) })
        );
        Ok(())
    }

    #[test]
    fn disjoint_uv_children_keep_independent_projections() -> Result<()> {
        test_initialise()?;
        let graph = finalized_runtime_dot!(
            digraph G {
                graph [projector=1];
                node [num=1];
                edge [particle="scalar_1" num=1];
                A -> B [id=0 source="{ufo_order:0}" sink="{ufo_order:0}"];
                A -> B [id=1 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
                C -> D [id=2 source="{ufo_order:0}" sink="{ufo_order:0}"];
                C -> D [id=3 lmb_id=1 source="{ufo_order:1}" sink="{ufo_order:1}"];
                B -> C [id=4 source="{ufo_order:2}" sink="{ufo_order:2}"];
                D -> A [id=5 lmb_id=2 source="{ufo_order:2}" sink="{ufo_order:2}"];
            }, "scalars"
        )?;
        let model = load_generic_model("scalars");
        let plan = RStarPlan::new(&graph, &model, EdgeIndex::from(0), &Default::default())?;
        let disjoint = plan
            .ordinary_uv
            .iter()
            .find(|term| term.counterterms.len() == 2)
            .expect("the two vertex-disjoint bubbles form a spinney");
        assert_eq!(disjoint.remainder.insertions.len(), 2);
        assert_eq!(disjoint.remainder.loops, 1);
        assert!(disjoint.counterterms.iter().all(|call| {
            call.argument.insertions.is_empty()
                && call.scope == CountertermScope::PreparedAmplitude
                && call.argument.loops == 1
        }));
        let disconnected = edges(&graph, &[0, 1, 2, 3]);
        assert!(plan.ir.iter().flat_map(|term| &term.forest).all(|term| {
            term.steps
                .iter()
                .all(|call| call.argument.support != disconnected)
        }));
        assert!(
            plan.counterterms
                .windows(2)
                .all(|calls| { calls[0].argument.loops <= calls[1].argument.loops })
        );
        let automatic = RStarPlan::with_automatic_edge(&graph, &model, &Default::default())?;
        assert_eq!(automatic.marked_edge, EdgeIndex::from(4));
        // Cutting a joining line separates two one-loop p-integrals. Cutting
        // inside a bubble leaves a two-loop block and a two-loop IR UV map.
        assert_eq!(automatic.estimated_cost(&graph).max_reduction_loops, 1);
        assert_eq!(plan.estimated_cost(&graph).max_reduction_loops, 2);
        Ok(())
    }

    #[test]
    fn unfolded_example_keeps_original_uv_catalogue_for_both_marked_lines() -> Result<()> {
        test_initialise()?;
        // The five-edge topology in the unfolded formula. Linear vertex
        // numerators give its original cubic-theory bounds without imposing a
        // projector or performing any tensor contraction in the graph plan.
        let graph = finalized_runtime_dot!(
            digraph G {
                graph [projector=1];
                edge [particle="scalar_1" num=1];
                e [style=invis];
                A [num="Q(0,spenso::cind(1))" dod=1];
                B [num="Q(0,spenso::cind(2))" dod=1];
                C [num="Q(2,spenso::cind(3))+2*Q(3,spenso::cind(3))" dod=1];
                D [num="Q(2,spenso::cind(4))+3*Q(3,spenso::cind(4))" dod=1];
                A -> B [id=0 source="{ufo_order:0}" sink="{ufo_order:0}"];
                A -> C [id=1 source="{ufo_order:1}" sink="{ufo_order:0}"];
                C -> D [id=2 source="{ufo_order:1}" sink="{ufo_order:0}"];
                C -> D [id=3 lmb_id=0 source="{ufo_order:2}" sink="{ufo_order:1}"];
                D -> B [id=4 lmb_id=1 source="{ufo_order:2}" sink="{ufo_order:1}"];
                e -> A [id=5 sink="{ufo_order:2}"];
                B -> e [id=6 source="{ufo_order:2}"];
            }, "scalars"
        )?;
        let model = load_generic_model("scalars");
        let outside = RStarPlan::new(&graph, &model, EdgeIndex::from(1), &Default::default())?;
        let inside = RStarPlan::new(&graph, &model, EdgeIndex::from(2), &Default::default())?;
        assert_eq!(outside.taylor_order, 2);
        assert_eq!(outside.ordinary_uv, inside.ordinary_uv);
        assert_eq!(outside.ordinary_uv.len(), 4);
        let hard_supports = |plan: &RStarPlan| {
            plan.ir
                .iter()
                .map(|term| term.hard.clone())
                .collect::<BTreeSet<_>>()
        };
        assert_eq!(
            hard_supports(&outside),
            BTreeSet::from([edges(&graph, &[0, 1, 3, 4]), edges(&graph, &[0, 1, 2, 4])])
        );
        assert_eq!(
            hard_supports(&inside),
            BTreeSet::from([edges(&graph, &[2, 3]), edges(&graph, &[0, 1, 2, 4])])
        );
        let bubble = inside
            .ir
            .iter()
            .find(|term| term.hard == edges(&graph, &[2, 3]))
            .unwrap();
        assert_eq!(bubble.taylor_order, 2);
        assert_eq!(bubble.forest.len(), 1);
        assert_eq!(bubble.forest[0].steps.len(), 1);
        assert_eq!(bubble.preparation.len(), 2);
        Ok(())
    }

    #[test]
    fn uv_children_preserve_reference_mass_before_parent_taylor() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = finalized_runtime_dot!(
            digraph G {
                graph [projector=0];
                node [num=1];
                edge [particle="scalar_1" num=1];
                A -> A [id=0 lmb_id=0 source="{ufo_order:0}" sink="{ufo_order:1}"];
                A -> B [id=1 source="{ufo_order:2}" sink="{ufo_order:0}"];
                A -> B [id=2 lmb_id=1 source="{ufo_order:3}" sink="{ufo_order:1}"];
            }, "scalars"
        )?;
        for edge in [0, 1, 2].map(EdgeIndex::from) {
            graph.underlying[edge].particle =
                graph[edge].particle.clone().override_mass(Some(Atom::Zero));
        }
        let model = load_generic_model("scalars");
        let settings = UVgenerationSettings::default();
        let plan = RStarPlan::new(&graph, &model, EdgeIndex::from(0), &settings)?;
        let mass = symbolica::symbol!("rstar_plan_reference_mass"; Scalar);
        let children = plan.evaluate_uv_children(
            &graph,
            &model,
            &Atom::var(mass),
            crate::utils::vakint()?,
            &settings,
        )?;
        assert!(!children.contains_key(&plan.support));
        let tadpole = &children[&edges(&graph, &[0])];
        assert!(
            !tadpole.is_zero(),
            "the enclosing zero projector must not act"
        );
        assert!(tadpole.replace(mass).with(0).expand().is_zero());
        assert!(
            (tadpole - tadpole.replace(mass).with(1) * Atom::var(mass).pow(2))
                .expand()
                .is_zero(),
            "the complete UV polynomial retains its inherited mass squared"
        );
        Ok(())
    }
}

#[cfg(test)]
mod split_by_dimension_tests {
    use super::split_by_dimension;
    use crate::utils::GS;
    use spenso::structure::representation::{Minkowski, RepName};
    use spenso::network::tags::SPENSO_TAG;
    use symbolica::{
        atom::{Atom, AtomCore},
        function, symbol,
    };

    /// Finding 11b: the owner's root normalisations split into a
    /// momentum-free d-dependent factor (inside K) and an ε-free rest; the
    /// dimension of an index representation is not a factor.
    #[test]
    fn owner_normalisations_split_into_a_d_dependent_scalar_and_an_eps_free_rest() {
        let q = function!(GS.emr_mom, 0, Minkowski {}.new_rep(GS.dim).to_symbolic([]));
        let q2 = function!(SPENSO_TAG.dot, &q, &q);
        let t = Atom::var(symbol!("transverse"));
        let d = Atom::var(GS.dim);
        // c, ccQ: -i t / q² (no d): all outside
        let ghost = -(Atom::i() * &t) / &q2;
        assert_eq!(split_by_dimension(&ghost), Some((Atom::num(1), ghost.clone())));
        // Q transverse: t / ((d-1) i q⁴): 1/(d-1) inside
        let gluon = &t / (Atom::i() * &q2 * &q2 * (&d - Atom::num(1)));
        let (inside, outside) = split_by_dimension(&gluon).unwrap();
        assert!(!inside.contains_symbol(GS.emr_mom) && inside.contains_symbol(GS.dim));
        assert!((&inside * &outside - &gluon).expand().is_zero());
        assert!(!outside.contains_symbol(GS.dim_epsilon));
        // qqQ: t / (4 d i): 1/d inside
        let vertex = &t / (Atom::num(4) * &d * Atom::i());
        let (inside, _) = split_by_dimension(&vertex).unwrap();
        assert!(inside.contains_symbol(GS.dim));
        // a sum mixing both does not separate
        let mixed = Atom::num(1) / (&d * &q2 + Atom::num(1));
        assert_eq!(split_by_dimension(&mixed), None);
    }
}
