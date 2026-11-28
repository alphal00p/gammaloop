//! Explicit hard Taylor coefficients with the existing UV tensor conventions.

use std::{
    borrow::Cow,
    collections::BTreeSet,
    sync::{LazyLock, OnceLock},
    time::Instant,
};

use eyre::{Result, WrapErr, ensure, eyre};
use feynkit_tensor::TensorReducer;
use idenso::{
    CookMode, CookSettings,
    color::ColorSimplifySettings,
    dirac::GammaSimplifySettings,
    tensor::{AlgebraSettings, ContractSettings, SymbolicTensor},
};
use linnet::half_edge::{
    involution::{EdgeIndex, HedgePair},
    subgraph::{InternalSubGraph, SuBitGraph, SubSetOps},
};
use spenso::{
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
    structure::{
        partial::PartialStructureExt,
        representation::{Minkowski, RepName},
        slot::{IsAbstractSlot, SlotMatch, SlotMatcher},
    },
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    function,
    id::Replacement,
    symbol,
};
use vakint::{Vakint, VakintSettings, stage_timing::StageSpan, symbols::S};

use crate::{
    debug_tags,
    graph::{Autogen, Graph, LMBext, LoopMomentumBasis},
    model::Model,
    utils::{GS, W_},
    uv::{
        UVgenerationSettings, UltravioletGraph,
        approx::{
            counts,
            integrated::Integrated,
            streamed,
        },
        uv_graph::UVE,
    },
};

use super::{GraphRegion, TaylorExpansion, integrate_single_mass, project::project_hard_vacuum};

pub(super) type RootProjector<'a> = dyn Fn(&Atom) -> Result<Atom> + 'a;

/// The open shape of a UV child closed by [`RStarIntegrand::dirac_boundary`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DiracKind {
    /// Taylor degree 0, one open Dirac line and one open Lorentz slot `mu`:
    /// the counterterm is `c gamma^mu`.
    Vertex,
    /// Taylor degree 1, one open Dirac line and no Lorentz slot: the
    /// counterterm is `c_e slash(Q_e)`.
    SelfEnergy,
}

/// The Dirac closure of a UV child: `Delta = K[normalization * closure . X]
/// * structure`, where `closure` (momentum free) closes the open Dirac line
/// into a trace and `structure` reopens it.
#[derive(Clone, Debug)]
pub struct DiracBoundary {
    pub kind: DiracKind,
    /// `gamma(column, row, mu)`: multiplied into every root-scope remainder
    /// it closes `X_{row,column}^mu` into `Tr[gamma_mu X^mu]` (vertex) or
    /// `Tr[gamma_nu X]` with the free index `nu` (self-energy).
    pub closure: Atom,
    /// `gamma(row, column, mu)`, the reassembled open structure.
    pub structure: Atom,
    /// `1/(Tr[1] d)` (vertex) or `1/Tr[1]` (self-energy), with `Tr[1]` the
    /// dimension of the bispinor representation (idenso's trace of the unit).
    pub normalization: Atom,
    /// The row and column spinor slots of the open line.
    pub row: Atom,
    pub column: Atom,
    /// The Lorentz slot of the closure: the open slot `mu` (vertex) or the
    /// fresh `nu` (self-energy).
    pub index: Atom,
}

/// The fresh Minkowski index `nu` of the self-energy Dirac closure. It is
/// free only inside the child's own root scope and contracted in the
/// child's `Delta`; the cache wraps it as a private dummy.
pub(super) static DIRAC_CLOSURE_INDEX: LazyLock<Symbol> =
    LazyLock::new(|| symbol!("gammalooprs::uv_dirac_closure_nu"));

/// The fresh Minkowski index of the root's `p̸` closure
/// ([`RootClosure::DiracSlash`]): distinct from [`DIRAC_CLOSURE_INDEX`], so
/// that it never meets the dummy of an inserted child closure.
pub(super) static ROOT_CLOSURE_INDEX: LazyLock<Symbol> =
    LazyLock::new(|| symbol!("gammalooprs::uv_root_closure_rho"));

/// The closure that makes every root-scope remainder of a diagram root a
/// closed scalar (beta results/skeleton-mode, DESIGN §15): the smart
/// projector of the Green function, applied before the remainder algebra and
/// inside the root `K` only. The caller's closed-root normalisation
/// ([`super::ClosedRootNormalization`]) supplies the rest of the projector
/// after Taylor.
///
/// A closure that carries `p` (the physical external momentum, the edge
/// `ClosedRootNormalization::external`) is homogeneous of degree one in the
/// outer Taylor scaling, so the root Taylor degree is raised by
/// [`Self::degree`]: `T^{ω+1}(p̸ X) = p̸ T^ω(X)` term by term, and the
/// counterterm is the same polynomial projected.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RootClosure {
    /// `g_{μν}` on two open slots of one representation
    /// ([`RStarIntegrand::root_closure`]): background and gluon two-point.
    Metric,
    /// No open slot: the root numerator is already a scalar (closure `1`):
    /// ghost two-point.
    Scalar,
    /// `γ_μ` traced with the open spinor line and contracted with the one
    /// open Lorentz slot, `Tr[γ_μ X^μ]`: quark–gluon vertex at zero gluon
    /// momentum (degree 0).
    DiracVertex,
    /// `p̸` traced with the open spinor line, `Tr[p̸ X]`: quark two-point
    /// (degree raised by one).
    DiracSlash,
    /// `p_μ` on the one open Lorentz slot, `p_μ X^μ`: ghost–gluon vertex at
    /// zero gluon momentum (degree raised by one).
    Momentum,
    /// `p² g_{μν} − p_μ p_ν` on two open Minkowski slots: the gluon's
    /// transverse form factor (degree raised by two; the caller's
    /// normalisation is `1/((d − 1) i p⁴)`). One closure per evaluation: the
    /// channel markers live in the caller's normalisation, never in the
    /// closure (vakint's direct reader refuses two spectator classes in one
    /// channel and basis).
    Transverse,
    /// `p_μ p_ν` on two open Minkowski slots: the gluon's longitudinal form
    /// factor (degree raised by two; normalisation `1/(i p⁴)`).
    Longitudinal,
}

impl RootClosure {
    /// The powers of `p` the closure carries: added to the root Taylor degree.
    pub fn degree(self) -> i32 {
        match self {
            RootClosure::Metric | RootClosure::Scalar | RootClosure::DiracVertex => 0,
            RootClosure::DiracSlash | RootClosure::Momentum => 1,
            RootClosure::Transverse | RootClosure::Longitudinal => 2,
        }
    }

    /// The closure dump channel and the normalisation it expects after Taylor.
    pub(super) fn channel(self) -> (&'static str, &'static str) {
        match self {
            RootClosure::Metric => ("projection metric", "1/(i p^2 d_A (d-1))"),
            RootClosure::Scalar => ("projection scalar", "1/(i p^2)"),
            RootClosure::DiracVertex => ("projection gamma_mu trace", "1/(Tr[1] d i)"),
            RootClosure::DiracSlash => ("projection pslash trace", "1/(Tr[1] i p^2)"),
            RootClosure::Momentum => ("projection p_mu", "1/(i p^2)"),
            RootClosure::Transverse => ("projection transverse", "1/((d-1) i p^4)"),
            RootClosure::Longitudinal => ("projection longitudinal", "1/(i p^4)"),
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            RootClosure::Metric => "metric",
            RootClosure::Scalar => "scalar",
            RootClosure::DiracVertex => "dirac_vertex",
            RootClosure::DiracSlash => "dirac_slash",
            RootClosure::Momentum => "momentum",
            RootClosure::Transverse => "transverse",
            RootClosure::Longitudinal => "longitudinal",
        }
    }
}

/// The parity of the number of gamma matrices in every term of `view` (the
/// `Z_2` grading of the Clifford algebra, `gamma -> -gamma`): `Some(1)` odd,
/// `Some(0)` even, `None` when terms of both parities are summed or a Dirac
/// object other than `gamma(i, j, mu)` occurs (a chain, trace, `gamma0`,
/// `sigma`, ...). Products add parities, a sum needs one parity.
///
/// Every R* operation (Taylor, tensor reduction, integration, `K`, the
/// insertion of a UV child of a subgraph) commutes with the grading, so an
/// R* hard part has the parity of its graph numerator. A closed loop of odd
/// parity is a vanishing trace, so an odd total means an odd open line or a
/// vanishing term.
pub(super) fn gamma_parity(view: AtomView<'_>) -> Option<u8> {
    let dirac = [
        idenso::dirac::AGS.gamma,
        idenso::dirac::AGS.gammaconj,
        idenso::dirac::AGS.gammaadj,
        idenso::dirac::AGS.gamma0,
        idenso::dirac::AGS.projp,
        idenso::dirac::AGS.projm,
        idenso::dirac::AGS.gamma5,
        idenso::dirac::AGS.charge_conjugation,
        idenso::dirac::AGS.sigma,
        SPENSO_TAG.chain,
        SPENSO_TAG.trace,
    ];
    let has_dirac = |view: AtomView<'_>| dirac.iter().any(|symbol| view.contains_symbol(*symbol));
    match view {
        AtomView::Num(_) => Some(0),
        AtomView::Var(_) => (!has_dirac(view)).then_some(0),
        AtomView::Fun(function) => {
            if function.get_symbol() == idenso::dirac::AGS.gamma {
                (function.get_nargs() == 3 && !function.iter().any(has_dirac)).then_some(1)
            } else {
                (!has_dirac(view)).then_some(0)
            }
        }
        AtomView::Mul(product) => product.iter().try_fold(0_u8, |parity, factor| {
            Some((parity + gamma_parity(factor)?) % 2)
        }),
        AtomView::Add(sum) => {
            let mut parities = sum.iter().map(gamma_parity);
            let first = parities.next()??;
            parities
                .all(|parity| parity == Some(first))
                .then_some(first)
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            if has_dirac(exponent) {
                return None;
            }
            match gamma_parity(base)? {
                0 => Some(0),
                _ => match exponent {
                    AtomView::Num(_) => i64::try_from(exponent).ok().map(|n| n.rem_euclid(2) as u8),
                    _ => None,
                },
            }
        }
    }
}

// The shared transport knows explicit edge momenta and these FeynKit basis
// coordinates. Other live momentum conventions must keep their own occurrence.
static UNSUPPORTED_PHYSICAL_MOMENTA: LazyLock<Vec<Symbol>> = LazyLock::new(|| {
    let supported = [
        GS.emr_mom,
        feynkit_graph::symbols::loop_momentum(),
        feynkit_graph::symbols::external_momentum(),
    ];
    [GS.loop_mom, GS.external_mom, S.k, S.p]
        .into_iter()
        .filter(|head| !supported.contains(head))
        .collect()
});

static MEMORY_RELEASE: std::sync::OnceLock<fn()> = std::sync::OnceLock::new();

/// Set by the host binary to return freed allocator memory to the kernel at
/// once; used before the hard Taylor fallback (`simplify_hard_taylor`).
pub fn set_memory_release(release: fn()) {
    let _ = MEMORY_RELEASE.set(release);
}

/// Exclusive wall-clock stages within one outer integral. Backend time may
/// contain its own finer timing events; those must not be added to this total.
pub(super) struct IntegrationTimings {
    started: Instant,
    last: Instant,
    routing: f64,
    taylor: f64,
    materialization: f64,
    tensor_projection: f64,
    algebra: f64,
    conversion: f64,
    backend: f64,
    finish: f64,
}

impl IntegrationTimings {
    pub(super) fn new() -> Self {
        let started = Instant::now();
        Self {
            started,
            last: started,
            routing: 0.0,
            taylor: 0.0,
            materialization: 0.0,
            tensor_projection: 0.0,
            algebra: 0.0,
            conversion: 0.0,
            backend: 0.0,
            finish: 0.0,
        }
    }

    fn lap(&mut self) -> f64 {
        let now = Instant::now();
        let elapsed = now.duration_since(self.last).as_secs_f64();
        self.last = now;
        elapsed
    }

    /// The timings of one outer integration on the remainder-boundary path
    /// (kind `single_mass`): taylor = den + collect, conversion = frames +
    /// cut + routing + contract + project + assemble + verify, backend =
    /// evaluate, finish = finish.
    pub(super) fn boundary(
        started: Instant,
        taylor: f64,
        conversion: f64,
        backend: f64,
        finish: f64,
    ) -> Self {
        Self {
            started,
            last: Instant::now(),
            routing: 0.0,
            taylor,
            materialization: 0.0,
            tensor_projection: 0.0,
            algebra: 0.0,
            conversion,
            backend,
            finish,
        }
    }

    pub(super) fn log(&self, graph: &Graph, integration_id: usize, loops: usize, kind: &str) {
        if super::routing::log_level() >= 1 {
            eprintln!(
                "RR_OUTER graph={} id={integration_id} loops={loops} kind={kind} total={:.3} routing={:.3} taylor={:.3} materialization={:.3} projection={:.3} algebra={:.3} conversion={:.3} backend={:.3} finish={:.3}",
                graph.name,
                self.started.elapsed().as_secs_f64(),
                self.routing,
                self.taylor,
                self.materialization,
                self.tensor_projection,
                self.algebra,
                self.conversion,
                self.backend,
                self.finish,
            );
        }
        tracing::info!(
            uv = true,
            rstar = true,
            timing = true,
            stage = "rstar_outer_integration_detail",
            graph = %graph.name,
            integration_id,
            loops,
            kind,
            total_seconds = self.started.elapsed().as_secs_f64(),
            routing_seconds = self.routing,
            taylor_seconds = self.taylor,
            materialization_seconds = self.materialization,
            tensor_projection_seconds = self.tensor_projection,
            algebra_seconds = self.algebra,
            conversion_seconds = self.conversion,
            backend_seconds = self.backend,
            finish_seconds = self.finish,
            "Outer integration stage timings"
        );
        if vakint::census::enabled() {
            vakint::census::record(
                "outer_integration",
                serde_json::json!({
                    "kind": kind,
                    "loops": loops,
                    "total_seconds": self.started.elapsed().as_secs_f64(),
                    "routing_seconds": self.routing,
                    "taylor_seconds": self.taylor,
                    "tensor_projection_seconds": self.tensor_projection,
                    "algebra_seconds": self.algebra,
                    "conversion_seconds": self.conversion,
                    "backend_seconds": self.backend,
                    "finish_seconds": self.finish,
                }),
            );
        }
    }
}

/// `GAMMALOOP_EDGE_CONTRACTION=<list>` (`hard`, `remainder`, `all`): contract
/// those R* expressions with edge momenta independent
/// ([`RStarIntegrand::simplify_edge_basis`]).
/// The edge-contraction checks skip inputs above
/// `GAMMALOOP_EDGE_CHECK_MAX_BYTES` (those the loop basis cannot finish).
fn edge_check_admits(expression: &Atom) -> bool {
    static MAX: LazyLock<usize> = LazyLock::new(|| {
        std::env::var("GAMMALOOP_EDGE_CHECK_MAX_BYTES")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(usize::MAX)
    });
    let admitted = expression.as_view().get_byte_size() <= *MAX;
    if !admitted {
        eprintln!(
            "STREAM_CHECK stage=edge_skipped bytes={}",
            expression.as_view().get_byte_size()
        );
    }
    admitted
}

/// `GAMMALOOP_EDGE_DEBUG_DUMP=<dir>`: write the input of a failing step.
fn edge_debug_dump(stage: &str, expression: &Atom) {
    if let Ok(dir) = std::env::var("GAMMALOOP_EDGE_DEBUG_DUMP") {
        let _ = std::fs::write(
            format!("{dir}/{stage}-{}.txt", std::process::id()),
            format!("{expression}"),
        );
    }
}

thread_local! {
    static DRESSED_SCOPE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    static SKELETON_SCOPE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Run `f` as the R* evaluation of a native skeleton necklace term (skeleton
/// mode, lane nocontract): an integer-power graph whose hole coefficient is
/// an ordinary vertex factor. Its records are the ordinary root, child and
/// IR hard kinds of `uncontracted`, not the `surrogate` kind of the dressed
/// scope it also runs in.
pub(crate) fn in_skeleton_scope<T>(f: impl FnOnce() -> T) -> T {
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            let previous = self.0;
            SKELETON_SCOPE.with(|scope| scope.set(previous));
        }
    }
    let _restore = Restore(SKELETON_SCOPE.with(|scope| scope.replace(true)));
    f()
}

/// Whether this thread is inside [`in_skeleton_scope`].
pub(super) fn skeleton_scope() -> bool {
    SKELETON_SCOPE.with(|scope| scope.get())
}

/// Run `f` as the R* evaluation of a dressed skeleton (an insertion surrogate):
/// `GAMMALOOP_EDGE_CONTRACTION=auto` keeps edge momenta in its ordinary
/// remainders too (measured: fewer terms there, more in insertion-free graphs).
pub(crate) fn in_dressed_scope<T>(f: impl FnOnce() -> T) -> T {
    // Restored on unwinding too (Astra U7a finding 3): beta catches a
    // panicking diagram and the worker thread goes on, so a scope left set
    // would make the next diagram's root and child records the inert
    // `surrogate` kind of `uncontracted` (and change its edge contraction).
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            let previous = self.0;
            DRESSED_SCOPE.with(|scope| scope.set(previous));
        }
    }
    let _restore = Restore(DRESSED_SCOPE.with(|scope| scope.replace(true)));
    f()
}

/// Whether this thread is inside the R* of a dressed skeleton (an insertion
/// surrogate, [`in_dressed_scope`]); the record kind of `uncontracted`.
pub(super) fn dressed_scope() -> bool {
    DRESSED_SCOPE.with(|scope| scope.get())
}

thread_local! {
    static UV_CHILD_SCOPE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Run `f` as the R* evaluation of a proper UV child (its own complete-graph
/// R*, nested children included) whose Taylor order is `taylor_order`. See
/// [`uv_child_edge_remainder`]. A nested child sets its own scope and the
/// enclosing one is restored afterwards.
pub(crate) fn in_uv_child_scope<T>(taylor_order: i32, f: impl FnOnce() -> T) -> T {
    // Restored on unwinding too: beta catches a panicking diagram and the worker
    // thread goes on, so a scope left set would treat later root remainders as
    // children.
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            let previous = self.0;
            UV_CHILD_SCOPE.with(|scope| scope.set(previous));
        }
    }
    let edge_basis = child_edge_basis(*UV_CHILD_EDGE_REMAINDER, taylor_order);
    let _restore = Restore(UV_CHILD_SCOPE.with(|scope| scope.replace(edge_basis)));
    f()
}

thread_local! {
    static IR_HARD_FIXED_MASS: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// `GAMMALOOP_IR_HARD=child`: run `f` as the integration of one IR hard part
/// `H(γ)` evaluated as its own support root (results/ir-hard-child): the
/// outer Taylor step keeps the reference mass fixed (renamed to the auxiliary
/// one, no compensation, every order kept) and the remainders are contracted
/// in the edge basis when `edge_basis` (the UV child scope). Both flags are
/// restored on unwinding too.
pub(super) fn in_ir_hard_scope<T>(edge_basis: bool, f: impl FnOnce() -> T) -> T {
    struct Restore(bool, bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            let (edge, fixed) = (self.0, self.1);
            UV_CHILD_SCOPE.with(|scope| scope.set(edge));
            IR_HARD_FIXED_MASS.with(|scope| scope.set(fixed));
        }
    }
    let _restore = Restore(
        UV_CHILD_SCOPE.with(|scope| scope.replace(edge_basis)),
        IR_HARD_FIXED_MASS.with(|scope| scope.replace(true)),
    );
    f()
}

pub(super) fn ir_hard_fixed_mass() -> bool {
    IR_HARD_FIXED_MASS.with(|scope| scope.get())
}

/// `GAMMALOOP_IR_HARD_CHILD_EDGE=all|1|0` (default `all`): whether the
/// remainders of `H(γ)` of hard Taylor order `omega` are contracted in the
/// edge basis (`all`: every order; `1`: order 0 only, as
/// `GAMMALOOP_UV_CHILD_EDGE_REMAINDER=1` does for UV children; `0`: never).
pub(super) fn ir_hard_child_edge_basis(omega: i32) -> bool {
    static MODE: LazyLock<ChildEdgeRemainder> = LazyLock::new(|| {
        match std::env::var("GAMMALOOP_IR_HARD_CHILD_EDGE")
            .as_deref()
            .map(str::trim)
        {
            Ok("0" | "off") => ChildEdgeRemainder::Off,
            Ok("1") => ChildEdgeRemainder::DegreeZero,
            _ => ChildEdgeRemainder::All,
        }
    });
    child_edge_basis(*MODE, omega)
}

/// `GAMMALOOP_IR_HARD_CHILD_TRUNCATE=graded|1|0` (default `graded`): the
/// root truncation of the remainders of `H(γ)` to grade at most `ω` in the
/// boundary momenta before the contraction (as `GAMMALOOP_UV_CHILD_TRUNCATE`
/// does for UV children; exact for the same reason: the fixed-mass outer
/// Taylor step keeps total degree `ω` in those momenta).
fn ir_hard_child_truncate() -> ChildTruncate {
    static MODE: LazyLock<ChildTruncate> = LazyLock::new(|| {
        match std::env::var("GAMMALOOP_IR_HARD_CHILD_TRUNCATE")
            .as_deref()
            .map(str::trim)
        {
            Ok("0" | "off") => ChildTruncate::Off,
            Ok("1") => ChildTruncate::DegreeZero,
            _ => ChildTruncate::Graded,
        }
    });
    *MODE
}

/// Whether a child of `taylor_order` contracts its ordinary remainders in the
/// edge basis under `mode`.
fn child_edge_basis(mode: ChildEdgeRemainder, taylor_order: i32) -> bool {
    match mode {
        ChildEdgeRemainder::Off => false,
        ChildEdgeRemainder::DegreeZero => taylor_order <= 0,
        ChildEdgeRemainder::All => true,
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ChildEdgeRemainder {
    Off,
    /// `1`: only logarithmically divergent (Taylor order 0) children. Their
    /// open-slot remainders collapse in the edge basis; children of degree >= 1
    /// need the boundary-momentum dependence in the outer Taylor step, where
    /// the edge-kept form is slower (FIX1-VALIDATION.md section 5).
    DegreeZero,
    /// `all`: every child, as before.
    All,
}

/// `GAMMALOOP_UV_CHILD_EDGE_REMAINDER`: unset is `1` (production since r5);
/// `all`; any other value (`0`, `off`, empty) is off.
static UV_CHILD_EDGE_REMAINDER: LazyLock<ChildEdgeRemainder> =
    LazyLock::new(|| {
        match std::env::var("GAMMALOOP_UV_CHILD_EDGE_REMAINDER")
            .as_deref()
            .map(str::trim)
        {
            Err(std::env::VarError::NotPresent) | Ok("1") => ChildEdgeRemainder::DegreeZero,
            Ok("all") => ChildEdgeRemainder::All,
            _ => ChildEdgeRemainder::Off,
        }
    });

#[cfg(test)]
#[test]
fn child_edge_basis_follows_the_mode_and_the_taylor_order() {
    use ChildEdgeRemainder::*;
    for order in [-1, 0, 1, 2] {
        assert!(!child_edge_basis(Off, order));
        assert!(child_edge_basis(All, order));
        assert_eq!(child_edge_basis(DegreeZero, order), order <= 0);
    }
}

#[cfg(test)]
#[test]
fn uv_child_scope_is_restored_when_the_child_panics() {
    // The mode is read once per process; check against whatever it is here.
    let expected = |order| child_edge_basis(*UV_CHILD_EDGE_REMAINDER, order);
    for enclosing in [false, true] {
        for order in [0, 1] {
            UV_CHILD_SCOPE.with(|scope| scope.set(enclosing));
            let seen = std::cell::Cell::new(None);
            let unwound = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                in_uv_child_scope(order, || {
                    seen.set(Some(UV_CHILD_SCOPE.with(|scope| scope.get())));
                    panic!("child integration failed");
                })
            }));
            assert!(unwound.is_err());
            assert_eq!(seen.get(), Some(expected(order)));
            // Restored to the enclosing value, which differs from the child's in
            // at least one of the four cases whatever the mode is.
            assert_eq!(UV_CHILD_SCOPE.with(|scope| scope.get()), enclosing);
            // Normal return: the child sees its own value, the enclosing one comes back.
            let inside = in_uv_child_scope(order, || UV_CHILD_SCOPE.with(|scope| scope.get()));
            assert_eq!(inside, expected(order));
            assert_eq!(UV_CHILD_SCOPE.with(|scope| scope.get()), enclosing);
            // A nested child of the other degree sets and restores its own value.
            let nested = in_uv_child_scope(order, || {
                let inner =
                    in_uv_child_scope(1 - order, || UV_CHILD_SCOPE.with(|scope| scope.get()));
                (inner, UV_CHILD_SCOPE.with(|scope| scope.get()))
            });
            assert_eq!(nested, (expected(1 - order), expected(order)));
        }
    }
    UV_CHILD_SCOPE.with(|scope| scope.set(false));
}

/// `GAMMALOOP_UV_CHILD_EDGE_REMAINDER=1|all` (unset: `1`): inside an R* child
/// of Taylor order 0 (`1`) or inside every R* child (`all`), the ordinary
/// remainders are contracted in the edge basis, exactly as
/// `GAMMALOOP_EDGE_CONTRACTION=remainder` does everywhere. A child keeps its
/// boundary slots open, and the edge-basis contraction of those open-index
/// remainders is much cheaper; the closed root keeps the loop basis, where
/// the edge basis is slower. Any other value (`0`, `off`): the loop basis.
fn uv_child_edge_remainder() -> bool {
    UV_CHILD_SCOPE.with(|scope| scope.get())
}

/// `GAMMALOOP_UV_CHILD_TRUNCATE=0|1|graded` (default `graded`): truncate the routed
/// ordinary remainder of a UV child evaluated as its own R* root (a support
/// root) to root-momentum grade at most its Taylor order `d`, before the
/// contraction ([`RStarIntegrand::with_root_truncation`]).
///
/// The outer Taylor operation scales every root momentum by `λ` and keeps
/// total degree `d`; everything else in the product is regular at `λ = 0`,
/// so a term with more than `d` root momenta never survives it, and the
/// contraction commutes with the grading (results/uv-degree-truncation).
///
/// - empty or `0`: off; nothing changes, the cache keys, the logs and the
///   pint6 closure records included (the path before the production default);
/// - `1`: only children of Taylor order 0, whose root momenta are zeroed;
/// - `graded` (also unset): every degree, a child of degree `d >= 1` as the graded parts
///   `Π_i f_i^(g_i)` (`Σ g_i <= d`) of its dependent factors, at most
///   `GAMMALOOP_UV_CHILD_TRUNCATE_MAX_PARTS` (default 32) of them.
///
/// Any other value (after trimming) is an error at the first use, naming the
/// variable. A mode that is on prints one `UV_TRUNCATE_MODE` line per process
/// at its first use.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum ChildTruncate {
    Off,
    DegreeZero,
    Graded,
}

impl ChildTruncate {
    /// The mode of a `GAMMALOOP_UV_CHILD_TRUNCATE` value (`None`: unset).
    fn parse(value: Option<&str>) -> std::result::Result<Self, String> {
        match value.map(str::trim) {
            Some("" | "0") => Ok(Self::Off),
            Some("1") => Ok(Self::DegreeZero),
            None | Some("graded") => Ok(Self::Graded),
            Some(other) => Err(format!(
                "GAMMALOOP_UV_CHILD_TRUNCATE={other:?} is not a mode: expected unset, \"\", \"0\", \"1\" or \"graded\""
            )),
        }
    }

    /// The process line of a mode that is on; `None` when off, so that the
    /// off-mode logs stay unchanged.
    fn mode_line(self, max_parts: usize) -> Option<String> {
        (self != Self::Off).then(|| {
            format!(
                "UV_TRUNCATE_MODE mode={} max_parts={max_parts}",
                self.name()
            )
        })
    }

    /// The spelling of the mode in the cache key and the log lines.
    fn name(self) -> &'static str {
        match self {
            Self::Off => "0",
            Self::DegreeZero => "1",
            Self::Graded => "graded",
        }
    }
}

static UV_CHILD_TRUNCATE: LazyLock<ChildTruncate> = LazyLock::new(|| {
    let value = std::env::var_os("GAMMALOOP_UV_CHILD_TRUNCATE");
    let mode = match value.as_deref().map(std::ffi::OsStr::to_str) {
        None => ChildTruncate::parse(None),
        Some(Some(value)) => ChildTruncate::parse(Some(value)),
        Some(None) => Err("GAMMALOOP_UV_CHILD_TRUNCATE is not valid unicode".to_string()),
    }
    .unwrap_or_else(|error| panic!("{error}"));
    if let Some(line) = mode.mode_line(uv_child_truncate_max_parts()) {
        eprintln!("{line}");
    }
    mode
});

fn uv_child_truncate_max_parts() -> usize {
    static PARTS: LazyLock<usize> = LazyLock::new(|| {
        std::env::var("GAMMALOOP_UV_CHILD_TRUNCATE_MAX_PARTS")
            .ok()
            .and_then(|value| value.trim().parse().ok())
            .unwrap_or(32)
    });
    *PARTS
}

/// The root-momentum degree to which a remainder is truncated under `mode`:
/// only a support root (a UV child evaluated as its own R* root) of a
/// nonnegative Taylor order the mode covers; `None` keeps today's path.
fn truncation_degree(mode: ChildTruncate, support_root: bool, taylor_order: i32) -> Option<usize> {
    if !support_root {
        return None;
    }
    let degree = usize::try_from(taylor_order).ok()?;
    match mode {
        ChildTruncate::Off => None,
        ChildTruncate::DegreeZero => (degree == 0).then_some(0),
        ChildTruncate::Graded => Some(degree),
    }
}

/// The Δ-cache key suffix of an R* child of Taylor order `taylor_order`
/// under `mode`: `None` when the mode is off (the key is then today's),
/// `#uv-child-truncate={mode}@{d}` otherwise, so that a truncated Δ never
/// serves an untruncated request or one of another degree.
fn truncation_key_suffix(mode: ChildTruncate, taylor_order: i32) -> Option<String> {
    (mode != ChildTruncate::Off)
        .then(|| format!("#uv-child-truncate={}@{taylor_order}", mode.name()))
}

/// [`truncation_key_suffix`] under the process mode; `taylor_order` is
/// called only when the mode is on.
pub(super) fn uv_child_truncation_key(taylor_order: impl FnOnce() -> i32) -> Option<String> {
    match *UV_CHILD_TRUNCATE {
        ChildTruncate::Off => None,
        mode => truncation_key_suffix(mode, taylor_order()),
    }
}

/// The `uv_child_truncate` key of the pint6 closure records written by one
/// outer integration under `mode` ([`super::pint6_dump::ClosureChannel`]):
/// `None` when the mode is off (the records are then today's), `{mode}@{d}`
/// for a remainder truncated to root grade `d`, `{mode}@-` for one that was
/// not truncated.
fn truncation_dump_label(mode: ChildTruncate, degree: Option<usize>) -> Option<String> {
    (mode != ChildTruncate::Off).then(|| match degree {
        Some(degree) => format!("{}@{degree}", mode.name()),
        None => format!("{}@-", mode.name()),
    })
}

/// [`truncation_dump_label`] under the process mode of an outer integration
/// whose remainder is not truncated (the remainder-boundary path).
pub(super) fn untruncated_dump_label() -> Option<String> {
    truncation_dump_label(*UV_CHILD_TRUNCATE, None)
}

/// The routed remainder of a support root truncated to root grade at most
/// [`Self::degree`] ([`RStarIntegrand::with_root_truncation`]).
struct RootTruncation {
    /// The root edges whose momenta were graded.
    roots: BTreeSet<usize>,
    degree: usize,
    /// The truncated routed product as products of graded factors times the
    /// untouched denominators; their sum is the truncated remainder. Empty:
    /// the truncated remainder vanishes.
    parts: Vec<Atom>,
}

/// The outcome of [`truncate_routed`]: the truncated parts, or why the
/// remainder keeps today's path.
#[derive(Debug)]
struct TruncatedRouted {
    parts: Vec<Atom>,
    /// Non-denominator factors that depend on a root momentum.
    dependent: usize,
}

/// Whether `view` contains the momentum of an edge in `roots`.
fn contains_root(view: AtomView<'_>, roots: &BTreeSet<usize>) -> bool {
    let mut found = false;
    view.visitor(&mut |part| {
        if found {
            return false;
        }
        if let AtomView::Fun(momentum) = part
            && momentum.get_symbol() == GS.emr_mom
            && momentum.get_nargs() > 0
            && usize::try_from(momentum.get(0)).is_ok_and(|edge| roots.contains(&edge))
        {
            found = true;
            return false;
        }
        true
    });
    found
}

/// Whether every root momentum of `view` reaches its top only through sums,
/// products, positive integer powers and `dot` (decline condition (iv)): the
/// grading of the outer Taylor scaling is then a polynomial grading.
pub(super) fn polynomial_in_roots(view: AtomView<'_>, roots: &BTreeSet<usize>) -> bool {
    if !contains_root(view, roots) {
        return true;
    }
    match view {
        AtomView::Num(_) | AtomView::Var(_) => true,
        AtomView::Add(sum) => sum.iter().all(|term| polynomial_in_roots(term, roots)),
        AtomView::Mul(product) => product
            .iter()
            .all(|factor| polynomial_in_roots(factor, roots)),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            i64::try_from(exponent).is_ok_and(|exponent| exponent > 0)
                && polynomial_in_roots(base, roots)
        }
        AtomView::Fun(function) => {
            let symbol = function.get_symbol();
            if symbol == GS.emr_mom {
                // The root momentum itself; its tail carries no momentum.
                function
                    .iter()
                    .skip(1)
                    .all(|arg| !contains_root(arg, roots))
            } else if symbol == SPENSO_TAG.dot {
                function.iter().all(|arg| polynomial_in_roots(arg, roots))
            } else {
                false
            }
        }
    }
}

/// Whether a top-level factor of a routed product is a denominator
/// (`den(..)` or a power of it).
fn is_denominator(factor: AtomView<'_>) -> bool {
    match factor {
        AtomView::Fun(function) => function.get_symbol() == GS.den,
        AtomView::Pow(power) => {
            matches!(power.get_base_exp().0, AtomView::Fun(base) if base.get_symbol() == GS.den)
        }
        _ => false,
    }
}

/// The routed product `N · Π den^-1` truncated to root grade at most
/// `degree`: the grade of a term is its number of root momenta, read with
/// the outer Taylor's own scaling ([`RStarIntegrand::scale_edges_view`] by a
/// scalar `t`, then [`TaylorExpansion::orders`]), so slotted vectors, `dot`
/// arguments and every tail are graded exactly as `outer_taylor` scales them.
/// The denominators are kept untouched. `Ok(Err(reason))` declines (decline
/// conditions (iii)-(v) and the part cap); `Err` only for a failed expansion.
fn truncate_routed(
    routed: &Atom,
    root_edges: &[EdgeIndex],
    loop_edges: &BTreeSet<usize>,
    degree: usize,
    max_parts: usize,
) -> Result<std::result::Result<TruncatedRouted, &'static str>> {
    let roots = root_edges
        .iter()
        .map(|edge| usize::from(*edge))
        .collect::<BTreeSet<_>>();
    let AtomView::Mul(product) = routed.as_view() else {
        return Ok(Err("not_product"));
    };
    let mut denominators = Vec::new();
    let mut factors = Vec::new();
    for factor in product.iter() {
        if is_denominator(factor) {
            denominators.push(factor);
        } else if factor.contains_symbol(GS.den) {
            return Ok(Err("nonsplit"));
        } else {
            factors.push(factor);
        }
    }
    // Labels: loop edges and roots only, so that outer_taylor's re-routing
    // adds no root dependence after the grading (condition (iii)).
    let mut foreign = false;
    for factor in &factors {
        factor.visitor(&mut |part| {
            if let AtomView::Fun(momentum) = part
                && momentum.get_symbol() == GS.emr_mom
            {
                let known = momentum.get_nargs() > 0
                    && usize::try_from(momentum.get(0))
                        .is_ok_and(|edge| roots.contains(&edge) || loop_edges.contains(&edge));
                foreign |= !known;
                return false;
            }
            true
        });
    }
    if foreign {
        return Ok(Err("labels"));
    }
    if let Some(factor) = factors
        .iter()
        .find(|factor| !polynomial_in_roots(**factor, &roots))
    {
        // Name the function that carries a root momentum (diagnostics).
        let mut culprit = None;
        factor.visitor(&mut |view| {
            if culprit.is_some() {
                return false;
            }
            if let AtomView::Fun(function) = view
                && function.get_symbol() != GS.emr_mom
                && function.get_symbol() != SPENSO_TAG.dot
                && contains_root(view, &roots)
            {
                let text = view.to_string().chars().take(200).collect::<String>();
                culprit = Some(format!("{} {text}", function.get_symbol().get_name()));
                return false;
            }
            true
        });
        eprintln!(
            "UV_TRUNCATE_NONPOLY function={}",
            culprit.unwrap_or_else(|| "none".into())
        );
        return Ok(Err("non_polynomial"));
    }
    let parameter = symbol!("rstar_root_grade"; Scalar);
    let taylor = TaylorExpansion::new(parameter, degree);
    let mut independent = Vec::new();
    let mut dependent = Vec::new();
    for factor in factors {
        let scaled = RStarIntegrand::scale_edges_view(factor, root_edges, parameter);
        if !scaled.contains_symbol(parameter) {
            independent.push(factor);
            continue;
        }
        let orders = taylor.orders(&scaled)?;
        if orders.iter().any(|order| order.contains_symbol(parameter)) {
            return Ok(Err("grading"));
        }
        dependent.push(orders);
    }
    if dependent.is_empty() {
        return Ok(Err("no_root"));
    }
    // Every grade assignment g of the dependent factors with Σ g_i <= degree
    // and no vanishing graded factor.
    let mut assignments = Vec::new();
    let mut grades = vec![0usize; dependent.len()];
    'assignments: loop {
        if grades
            .iter()
            .zip(&dependent)
            .all(|(g, orders)| !orders[*g].is_zero())
        {
            if assignments.len() == max_parts.max(1) && degree > 0 {
                return Ok(Err("parts"));
            }
            assignments.push(grades.clone());
        }
        // Next assignment with Σ g <= degree (odometer, first index fastest).
        let mut k = 0;
        loop {
            if k == grades.len() {
                break 'assignments;
            }
            grades[k] += 1;
            if grades.iter().sum::<usize>() <= degree {
                break;
            }
            grades[k] = 0;
            k += 1;
        }
    }
    let parts = assignments
        .iter()
        .map(|grades| {
            Atom::mul_many(
                independent
                    .iter()
                    .copied()
                    .chain(
                        grades
                            .iter()
                            .zip(&dependent)
                            .map(|(g, orders)| orders[*g].as_view()),
                    )
                    .chain(denominators.iter().copied()),
            )
        })
        .filter(|part| !part.is_zero())
        .collect();
    Ok(Ok(TruncatedRouted {
        parts,
        dependent: dependent.len(),
    }))
}

/// `GAMMALOOP_UV_STREAM=off|on|auto` (default `auto`): how the edge-basis
/// remainder of a degree-0 UV child (`GAMMALOOP_UV_CHILD_EDGE_REMAINDER=1`) is
/// integrated.
///
/// - `off` (or any other value): contract the whole remainder, substitute the edge combinations
///   back, integrate the result (the path before the production default);
/// - `on`: stream it ([`RStarIntegrand::stream_contracted`]): split the input
///   product into pieces, then contract, substitute and integrate one piece at
///   a time and add up only the integrated results;
/// - `auto`: stream only when the input product distributes into at least
///   `GAMMALOOP_UV_STREAM_MIN_COMBOS` (default 729 = 3^6) term combinations
///   (the product of the term counts of its sums); otherwise the whole path.
///
/// `GAMMALOOP_UV_STREAM_PIECES` (default 81) is the target number of pieces.
/// Contracted pieces are added up into batches of at least
/// `GAMMALOOP_UV_STREAM_BATCH_BYTES` (default 256 MiB) of emitted expression,
/// and each batch is integrated as one: a remainder that emits less than one
/// batch is integrated once, as on the whole path; a large one in bounded
/// batches. (A first-piece extrapolation is not robust: a first piece can
/// contract to zero while the remainder emits hundreds of MB.)
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum UvStream {
    Off,
    On,
    Auto,
}

/// The decline reasons of a Dirac closure ([`RStarIntegrand::dirac_boundary_with`])
/// that are a case distinction of the term, not a failure: no open Dirac
/// line (`no_spinor`), or Lorentz slots and Taylor degree that are neither a
/// Dirac vertex (one slot, degree 0) nor a self-energy (no slot, degree 1)
/// (`shape:minkK_omegaW`). The open hard part is the route for that kind of
/// IR correction. Every other reason (parity-odd symbols, implicit or
/// foreign slots, other spinor counts, spinors outside gamma matrices, no
/// row/column, gamma parity) is a fallback. (The UV child Dirac closure's
/// declines are the child-closure stream's, B.4.)
pub(super) fn dirac_decline_is_kind(reason: &str) -> bool {
    reason == "no_spinor" || reason.starts_with("shape:")
}

/// S3-8 of the skeleton-mode sweep: an R* tensor simplification whose idenso
/// reduction status is not `Complete` (deferred or capped work) returns the
/// exact but not fully reduced expression, which the caller used as it was
/// (only a warning when a repeated Lorentz index remained). Counted as
/// `fallback:tensor_reduction_incomplete:<site>`; a hard error inside the
/// strict scope.
pub(super) fn require_complete_reduction(
    status: idenso::tensor::ReductionStatus,
    site: &str,
) -> Result<()> {
    if status != idenso::tensor::ReductionStatus::Complete {
        super::strict::fallback(&format!("tensor_reduction_incomplete:{site}"), || {
            format!("idenso reduction status {status:?}")
        })?;
    }
    Ok(())
}

pub(super) fn uv_stream() -> UvStream {
    // Skeleton mode: no size-dependent choice of the integration route.
    if super::strict::strict() {
        return UvStream::Off;
    }
    static MODE: LazyLock<UvStream> = LazyLock::new(|| {
        match std::env::var("GAMMALOOP_UV_STREAM")
            .as_deref()
            .map(str::trim)
        {
            Ok("on") | Ok("1") => UvStream::On,
            Err(std::env::VarError::NotPresent) | Ok("auto") => UvStream::Auto,
            _ => UvStream::Off,
        }
    });
    *MODE
}

fn uv_stream_pieces() -> usize {
    static PIECES: LazyLock<usize> = LazyLock::new(|| {
        std::env::var("GAMMALOOP_UV_STREAM_PIECES")
            .ok()
            .and_then(|value| value.parse().ok())
            .filter(|&pieces: &usize| pieces >= 2)
            .unwrap_or(81)
    });
    *PIECES
}

fn uv_stream_batch_bytes() -> usize {
    static BYTES: LazyLock<usize> = LazyLock::new(|| {
        std::env::var("GAMMALOOP_UV_STREAM_BATCH_BYTES")
            .ok()
            .and_then(|value| value.parse().ok())
            .unwrap_or(256 << 20)
    });
    *BYTES
}

fn uv_stream_min_combos() -> usize {
    static COMBOS: LazyLock<usize> = LazyLock::new(|| {
        std::env::var("GAMMALOOP_UV_STREAM_MIN_COMBOS")
            .ok()
            .and_then(|value| value.parse().ok())
            .unwrap_or(729)
    });
    *COMBOS
}

/// Whether hard components keep edge momenta.
fn keeps_hard() -> bool {
    edge_contraction("keep") || edge_contraction("keep_hard") || edge_contraction("auto")
}

/// Whether ordinary remainders keep edge momenta.
fn keeps_remainder() -> bool {
    edge_contraction("keep")
        || edge_contraction("keep_remainder")
        || (edge_contraction("auto") && DRESSED_SCOPE.with(|scope| scope.get()))
}

/// `GAMMALOOP_EDGE_PROJECT_LOG` (default on; `0`, `off` or `false` turn it off):
/// one stderr line before and after each hard projection (the timing split
/// reads them).
fn edge_project_log() -> bool {
    static LOG: LazyLock<bool> =
        LazyLock::new(|| super::plan::log_switch("GAMMALOOP_EDGE_PROJECT_LOG"));
    *LOG
}

/// Largest projected hard term (bytes) rewritten in the loop basis by `back`
/// (`GAMMALOOP_EDGE_BACK_MAX_BYTES`, default 64 MB).
fn edge_back_max_bytes() -> usize {
    static MAX: LazyLock<usize> = LazyLock::new(|| {
        std::env::var("GAMMALOOP_EDGE_BACK_MAX_BYTES")
            .ok()
            .and_then(|value| value.parse().ok())
            .unwrap_or(64_000_000)
    });
    *MAX
}

/// Largest contracted hard Taylor term (bytes) that `pre` rewrites in the loop
/// basis before the projection (`GAMMALOOP_EDGE_PRE_MAX_BYTES`, default 16 MB).
fn edge_pre_max_bytes() -> usize {
    static MAX: LazyLock<usize> = LazyLock::new(|| {
        std::env::var("GAMMALOOP_EDGE_PRE_MAX_BYTES")
            .ok()
            .and_then(|value| value.parse().ok())
            .unwrap_or(16_000_000)
    });
    *MAX
}

/// RSS growth (bytes) allowed to a loop-basis hard Taylor contraction under
/// `fallback` (`GAMMALOOP_EDGE_FALLBACK_GIB`, default 8).
fn edge_fallback_bytes() -> u64 {
    static BYTES: LazyLock<u64> = LazyLock::new(|| {
        let gib: f64 = std::env::var("GAMMALOOP_EDGE_FALLBACK_GIB")
            .ok()
            .and_then(|value| value.parse().ok())
            .unwrap_or(8.0);
        (gib * (1u64 << 30) as f64) as u64
    });
    *BYTES
}

/// Resident set size of this process (Linux `/proc/self/statm`).
/// The allocator release hook of [`set_memory_release`] and the process RSS
/// (for the `GAMMALOOP_IR_HARD=child` budget guard).
pub(super) fn memory_release() -> Option<fn()> {
    MEMORY_RELEASE.get().copied()
}

pub(super) fn process_rss_now() -> Option<u64> {
    process_rss_bytes()
}

fn process_rss_bytes() -> Option<u64> {
    let statm = std::fs::read_to_string("/proc/self/statm").ok()?;
    let pages: u64 = statm.split_whitespace().nth(1)?.parse().ok()?;
    Some(pages * 4096)
}

/// First id of a kept edge-momentum combination `Q(EDGE_OFFSET + n, ...)`.
const EDGE_OFFSET: i64 = 1_000_000;

/// With `flatten` (`IDENSO_EDGE_OUTPUT=flatten`, read by the callers): the
/// expanded form of `view` when it is a nested linear combination of momenta
/// (numeric multiples and sums of vectors `vector` accepts, not all of them at
/// the top level). Routing leaves
/// vertex momenta such as `Q(2,μ) - (Q(2,μ) + Q(3,μ) - Q(6,μ))`; renamed as
/// they are, only the inner sum becomes one vector and the contraction
/// distributes the outer one (nf0 32's hottest UV-child remainder: 4.03 GB
/// instead of 9.0 MB). Expanded, the whole combination becomes one vector.
/// Without `flatten`, `None`.
fn flat_combination(
    view: AtomView<'_>,
    flatten: bool,
    vector: &dyn Fn(AtomView<'_>) -> bool,
) -> Option<Atom> {
    fn linear(view: AtomView<'_>, vector: &dyn Fn(AtomView<'_>) -> bool) -> bool {
        match view {
            AtomView::Add(sum) => sum.iter().all(|term| linear(term, vector)),
            // Exactly one non-numeric factor, checked before descending into it.
            AtomView::Mul(product) => {
                let mut factors = product.iter().filter(|f| !matches!(f, AtomView::Num(_)));
                match (factors.next(), factors.next()) {
                    (Some(factor), None) => linear(factor, vector),
                    _ => false,
                }
            }
            other => vector(other),
        }
    }
    if !flatten {
        return None;
    }
    let AtomView::Add(sum) = view else {
        return None;
    };
    (sum.iter().any(|term| !vector(term)) && linear(view, vector)).then(|| view.expand())
}

/// First id of a renamed momentum combination `Q(EDGE_BASIS_OFFSET + n, ...)`
/// of [`RStarIntegrand::simplify_edge_basis`].
const EDGE_BASIS_OFFSET: i64 = 2_000_000;

/// The rename of [`RStarIntegrand::simplify_edge_basis`]: every linear
/// combination of momenta in one index slot, `Σ c_e Q(e, slot)` with numeric
/// `c_e`, becomes one vector `Q(EDGE_BASIS_OFFSET + n, slot)`, `n` its
/// position in `combinations`. With `flatten`, a nested combination is
/// expanded first ([`flat_combination`]).
fn rename_edge_basis(
    expression: &Atom,
    flatten: bool,
    combinations: &mut std::collections::BTreeMap<Vec<(i64, Atom)>, i64>,
) -> Atom {
    let head = GS.emr_mom;
    let term_of = |term: AtomView<'_>| -> Option<(i64, Atom, Vec<Atom>)> {
        let (coefficient, vector) = match term {
            AtomView::Mul(product) => {
                let factors = product.iter().collect::<Vec<_>>();
                match factors.as_slice() {
                    [n @ AtomView::Num(_), v] | [v, n @ AtomView::Num(_)] => (n.to_owned(), *v),
                    _ => return None,
                }
            }
            other => (Atom::num(1), other),
        };
        let AtomView::Fun(function) = vector else {
            return None;
        };
        if function.get_symbol() != head || function.get_nargs() < 1 {
            return None;
        }
        let edge = i64::try_from(function.get(0)).ok()?;
        if edge >= EDGE_BASIS_OFFSET {
            return None;
        }
        Some((
            edge,
            coefficient,
            function.iter().skip(1).map(|a| a.to_owned()).collect(),
        ))
    };
    expression.replace_map(|view, _, out| {
        let flat = flat_combination(view, flatten, &|leaf| term_of(leaf).is_some());
        let AtomView::Add(sum) = flat.as_ref().map_or(view, Atom::as_view) else {
            if let Some(flat) = flat {
                **out = flat;
            }
            return;
        };
        let mut tail = None;
        let mut terms = Vec::new();
        for term in sum.iter() {
            let Some((edge, coefficient, this_tail)) = term_of(term) else {
                return;
            };
            match &tail {
                None => tail = Some(this_tail),
                Some(t) if *t == this_tail => {}
                _ => return,
            }
            terms.push((edge, coefficient));
        }
        terms.sort_by(|a, b| a.0.cmp(&b.0));
        let next = EDGE_BASIS_OFFSET + combinations.len() as i64;
        let id = *combinations.entry(terms).or_insert(next);
        **out = symbolica::atom::FunctionBuilder::new(head)
            .add_arg(Atom::num(id))
            .add_args(&tail.unwrap_or_default())
            .finish();
    })
}

/// The rename of [`RStarIntegrand::contract_keeping_edges`]: the part of a
/// linear combination of momenta in one index slot that lies on `loop_edges`
/// (at least two of them) becomes one vector `Q(EDGE_OFFSET + n, slot)`, `n`
/// its position in `combinations`; other momenta stay explicit and
/// denominators are left as they are. With `flatten`, a nested combination is
/// expanded first ([`flat_combination`]).
fn rename_kept_edges(
    expression: &Atom,
    loop_edges: &BTreeSet<i64>,
    flatten: bool,
    combinations: &mut std::collections::BTreeMap<Vec<(i64, Atom)>, i64>,
) -> Atom {
    let head = GS.emr_mom;
    let term_of = |term: AtomView<'_>| -> Option<(i64, Atom, Vec<Atom>)> {
        let (coefficient, vector) = match term {
            AtomView::Mul(product) => {
                let factors = product.iter().collect::<Vec<_>>();
                match factors.as_slice() {
                    [n @ AtomView::Num(_), v] | [v, n @ AtomView::Num(_)] => (n.to_owned(), *v),
                    _ => return None,
                }
            }
            other => (Atom::num(1), other),
        };
        let AtomView::Fun(function) = vector else {
            return None;
        };
        if function.get_symbol() != head || function.get_nargs() < 1 {
            return None;
        }
        let edge = i64::try_from(function.get(0)).ok()?;
        Some((
            edge,
            coefficient,
            function.iter().skip(1).map(|a| a.to_owned()).collect(),
        ))
    };
    expression.replace_map(|view, _, out| {
        // Denominators keep their loop-basis momenta: their topology and
        // Taylor arguments are read from them.
        if matches!(view, AtomView::Fun(f) if f.get_symbol() == GS.den) {
            **out = view.to_owned();
            return;
        }
        let flat = flat_combination(view, flatten, &|leaf| term_of(leaf).is_some());
        let AtomView::Add(sum) = flat.as_ref().map_or(view, Atom::as_view) else {
            if let Some(flat) = flat {
                **out = flat;
            }
            return;
        };
        let mut tail = None;
        let mut kept = Vec::new();
        let mut others = Vec::new();
        for term in sum.iter() {
            let Some((edge, coefficient, this_tail)) = term_of(term) else {
                return;
            };
            match &tail {
                None => tail = Some(this_tail),
                Some(t) if *t == this_tail => {}
                _ => return,
            }
            if loop_edges.contains(&edge) {
                kept.push((edge, coefficient));
            } else {
                others.push(term);
            }
        }
        if kept.len() < 2 || tail.as_ref().is_none_or(|t| t.is_empty()) {
            return;
        }
        kept.sort_by(|a, b| a.0.cmp(&b.0));
        let next = EDGE_OFFSET + combinations.len() as i64;
        let id = *combinations.entry(kept).or_insert(next);
        let vector = symbolica::atom::FunctionBuilder::new(head)
            .add_arg(Atom::num(id))
            .add_args(&tail.unwrap_or_default())
            .finish();
        **out = if others.is_empty() {
            vector
        } else {
            Atom::add_many(
                others
                    .iter()
                    .copied()
                    .chain(std::iter::once(vector.as_view())),
            )
        };
    })
}

/// `GAMMALOOP_EDGE_CONTRACTION`: comma-separated modes. Unset means
/// `fallback,back`: hard components are contracted in the loop basis as
/// before and only a contraction that exhausts its memory budget is redone
/// and projected with edge momenta kept (a projected result of at most
/// `GAMMALOOP_EDGE_BACK_MAX_BYTES` rewritten in the loop basis); `off` (or any
/// value naming no mode) restores the loop-basis contraction everywhere.
/// `keep_hard` keeps edge momenta in every hard component.
fn edge_contraction(name: &str) -> bool {
    static LIST: LazyLock<Vec<String>> = LazyLock::new(|| {
        std::env::var("GAMMALOOP_EDGE_CONTRACTION")
            .map(|value| value.split(',').map(|v| v.trim().to_owned()).collect())
            .unwrap_or_else(|_| vec!["fallback".to_owned(), "back".to_owned()])
    });
    LIST.iter().any(|entry| entry == name || entry == "all")
}

/// `GAMMALOOP_HARD_TAYLOR_CHECK=1` also runs the contracted hard Taylor path on
/// every hard component and reports `HARD_TAYLOR_CHECK ... equal=...` on stderr.
fn hard_taylor_check() -> bool {
    static CHECK: LazyLock<bool> =
        LazyLock::new(|| std::env::var_os("GAMMALOOP_HARD_TAYLOR_CHECK").is_some());
    *CHECK
}

/// An opt-in skip of a whole-expression tensor simplification whose input is a
/// closed scalar ([`closed_dot_scalar`]); see [`closed_skip_mode`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ClosedSkipMode {
    /// Unset (or any value but `1`/`check`): the pass always runs, unchanged.
    Off,
    /// `1`: a closed scalar input is used as it is; anything else is simplified.
    Skip,
    /// `check`: the pass runs; a closed input is compared with its result
    /// and the outcome reported on stderr (`CLOSED_SKIP ... identical= equal=`).
    Check,
}

/// The [`ClosedSkipMode`] of the environment variable `name` (`1`, `check`).
pub fn closed_skip_mode(name: &str) -> ClosedSkipMode {
    match std::env::var(name).as_deref() {
        Ok("1") => ClosedSkipMode::Skip,
        Ok("check") => ClosedSkipMode::Check,
        _ => ClosedSkipMode::Off,
    }
}

/// `GAMMALOOP_CLOSED_SKIP_SUMMAND_SIMPLIFY` (`1` or `check`): the skip of the
/// whole-expression [`RStarIntegrand::simplify_summands`] pass after the outer
/// Taylor step of a root-projected integral whose remainder idenso certified a
/// closed scalar when it contracted it (the root-closed path: root metric
/// contracted in the root scope, remainder already contracted to dots). The
/// certificate is a cached producer fact
/// ([`SymbolicTensor::is_certified_closed_scalar`], read before the uncook in
/// [`RStarIntegrand::simplify_view_certified`]); the Taylor step introduces no
/// index (`den` is differentiated in its scalar fourth argument), so it
/// carries over to the Taylor polynomial. `check` runs the pass anyway and
/// compares, also against the syntactic [`closed_dot_scalar`] test. Default off.
fn closed_summand_skip() -> ClosedSkipMode {
    static MODE: LazyLock<ClosedSkipMode> =
        LazyLock::new(|| closed_skip_mode("GAMMALOOP_CLOSED_SKIP_SUMMAND_SIMPLIFY"));
    *MODE
}

/// Whether `expression` is a closed scalar in dot notation, with nothing left
/// for the tensor algebra (no open port, no dummy pair, no gamma, metric,
/// colour, Levi-Civita, trace or chain): every representation occurs as the
/// index-free payload of a rank-one tensor inside a `dot` (`Q(e, mink(d))`),
/// and every other function (`den`, an index-free `Q(e)`, ...) has closed
/// arguments. A conservative syntactic test of one pass over the expression;
/// any other form, including scalar-wrapper markers, counts as not closed.
pub fn closed_dot_scalar(expression: AtomView<'_>) -> bool {
    fn marker(symbol: Symbol) -> bool {
        symbol == SPENSO_TAG.chain
            || symbol == SPENSO_TAG.trace
            || symbol == SPENSO_TAG.pure_scalar
            || symbol == SPENSO_TAG.scalar
            || symbol == SPENSO_TAG.dot
    }
    fn representation(symbol: Symbol) -> bool {
        symbol.has_tag(&SPENSO_TAG.representation)
    }
    // An operand of a dot: a rank-one tensor (or a linear combination of
    // them) whose only representation is an index-free payload.
    fn operand(view: AtomView<'_>) -> bool {
        match view {
            AtomView::Num(_) => true,
            AtomView::Var(variable) => !representation(variable.get_symbol()),
            AtomView::Add(sum) => sum.iter().all(operand),
            AtomView::Mul(product) => product.iter().all(operand),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                operand(base) && operand(exponent)
            }
            AtomView::Fun(function) => {
                let symbol = function.get_symbol();
                if representation(symbol) {
                    function.get_nargs() <= 1 && function.iter().all(closed)
                } else {
                    !marker(symbol) && function.iter().all(operand)
                }
            }
        }
    }
    fn closed(view: AtomView<'_>) -> bool {
        match view {
            AtomView::Num(_) => true,
            AtomView::Var(variable) => !representation(variable.get_symbol()),
            AtomView::Add(sum) => sum.iter().all(closed),
            AtomView::Mul(product) => product.iter().all(closed),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                closed(base) && closed(exponent)
            }
            AtomView::Fun(function) => {
                let symbol = function.get_symbol();
                if symbol == SPENSO_TAG.dot {
                    function.get_nargs() == 2 && function.iter().all(operand)
                } else {
                    !representation(symbol) && !marker(symbol) && function.iter().all(closed)
                }
            }
        }
    }
    closed(expression)
}

/// The pieces `(den monomial, den-free coefficient)` of a routed sum of
/// products ([`RStarIntegrand::split_routed_groups`]): sums are concatenated,
/// products distributed over their den-carrying factors only, den-free
/// factors kept whole in the coefficient. A denominator with a positive
/// power, inside a function or under a non-integer power is a `den_split:`
/// decline.
fn den_pieces(view: AtomView<'_>) -> std::result::Result<Vec<(Atom, Atom)>, String> {
    if !view.contains_symbol(GS.den) {
        return Ok(vec![(Atom::num(1), view.to_owned())]);
    }
    let product = |left: Vec<(Atom, Atom)>, right: Vec<(Atom, Atom)>| {
        let mut pieces = Vec::with_capacity(left.len() * right.len());
        for (lm, lc) in &left {
            for (rm, rc) in &right {
                pieces.push((lm * rm, lc * rc));
            }
        }
        pieces
    };
    match view {
        AtomView::Add(sum) => {
            let mut pieces = Vec::new();
            for term in sum.iter() {
                pieces.extend(den_pieces(term)?);
            }
            Ok(pieces)
        }
        AtomView::Mul(factors) => {
            let mut free = Vec::new();
            let mut pieces = vec![(Atom::num(1), Atom::num(1))];
            for factor in factors.iter() {
                if factor.contains_symbol(GS.den) {
                    pieces = product(pieces, den_pieces(factor)?);
                } else {
                    free.push(factor);
                }
            }
            let free = Atom::mul_many(free.iter().copied());
            Ok(pieces
                .into_iter()
                .map(|(monomial, coefficient)| (monomial, coefficient * &free))
                .collect())
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            let integer = i64::try_from(exponent).ok();
            if let AtomView::Fun(function) = base
                && function.get_symbol() == GS.den
            {
                if integer.is_some_and(|n| n <= -1)
                    && !function.iter().any(|argument| argument.contains_symbol(GS.den))
                {
                    return Ok(vec![(view.to_owned(), Atom::num(1))]);
                }
                return Err("den_split: a denominator power other than <= -1".into());
            }
            match integer {
                Some(n) if (1..=8).contains(&n) => {
                    let base = den_pieces(base)?;
                    let mut pieces = base.clone();
                    for _ in 1..n {
                        pieces = product(pieces, base.clone());
                    }
                    Ok(pieces)
                }
                _ => Err("den_split: a denominator under a power".into()),
            }
        }
        AtomView::Fun(function) if function.get_symbol() == GS.den => {
            Err("den_split: a denominator inside the numerator".into())
        }
        _ => Err("den_split: a denominator inside a function".into()),
    }
}

/// The original tensor slots and loop carriers survive all graph contractions.
/// Only propagator endpoints are identified in the converter's graph.
pub(super) struct RStarIntegrand {
    pub region: GraphRegion,
    /// The routed product of the remaining numerator, insertions and
    /// denominators, before any index contraction. A hard component is only
    /// ever Taylor projected, and its truncation keeps a tiny fraction of the
    /// contracted terms: it is contracted after the Taylor step.
    routed: Atom,
    /// [`Self::routed`] contracted to dots, built on first use, and whether
    /// idenso certified that contraction a closed scalar (a cached producer
    /// fact, see [`Self::simplify_view_certified`]; only the loop-basis
    /// contraction reports it, the edge-keeping contractions report `false`).
    contracted: OnceLock<(Atom, bool)>,
    /// Edge momenta kept as independent vectors (`GAMMALOOP_EDGE_CONTRACTION=keep`):
    /// each distinct loop-momentum combination `Σ c_e Q(e)` -> its id.
    combinations: std::sync::Mutex<std::collections::BTreeMap<Vec<(i64, Atom)>, i64>>,
    graph: Graph,
    basis: LoopMomentumBasis,
    soft_edges: Vec<EdgeIndex>,
    /// `GAMMALOOP_UV_CHILD_TRUNCATE`: the routed product truncated to root
    /// grade at most the outer Taylor degree, contracted instead of
    /// [`Self::routed`] ([`Self::with_root_truncation`]). Only an ordinary
    /// remainder of a support root, integrated through the outer Taylor
    /// operation, is ever tagged.
    truncation: Option<RootTruncation>,
    /// An IR outer integrand supplied on this component's region (lane irb,
    /// [`Self::supplied`]): [`Self::routed`] is a routed sum of products with
    /// several denominator monomials, split by [`Self::split_routed_groups`].
    supplied: bool,
}

impl RStarIntegrand {
    /// The integrand without a closure (tests; the library builds through
    /// [`Self::new_with_closure`]).
    #[cfg(test)]
    pub fn new(
        graph: &Graph,
        model: &Model,
        region: &GraphRegion,
        insertions: &[Atom],
        marked: EdgeIndex,
        reference_mass_squared: Atom,
    ) -> Result<Self> {
        Self::new_with_closure(
            graph,
            model,
            region,
            insertions,
            marked,
            reference_mass_squared,
            None,
        )
    }

    /// The metric that closes the two open external Lorentz slots of the
    /// graph numerator over `support`, spelled as in every R* remainder (the
    /// d-dimensional continuation of the vertex slots).
    ///
    /// It is momentum-free, so it commutes with routing, the outer Taylor
    /// operation and the reference mass. Applied in a root-scope remainder,
    /// together with its insertions, it contracts the root indices before the
    /// remainder algebra and inside the root `K` only, exactly where the
    /// metric root projector contracted them; child and quotient
    /// counterterms keep their open indices.
    pub fn root_closure(graph: &Graph, support: &SuBitGraph) -> Result<Atom> {
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let numerator = graph
            .numerator(support, &graph.empty_subgraph())
            .to_d_dim(GS.dim)
            .get_single_atom()?;
        let tensor = SymbolicTensor::infer(cooking.try_cook(numerator.as_view())?)?;
        let slots = tensor
            .structure()
            .logical_slots()
            .into_iter()
            .map(|slot| match slot.aind {
                spenso::structure::partial::PartialIndex::Explicit(index) => {
                    Ok(slot
                        .rep()
                        .slot::<spenso::structure::abstract_index::AbstractIndex, _>(index))
                }
                _ => Err(eyre!(
                    "the root closure needs explicitly named external slots"
                )),
            })
            .collect::<Result<Vec<_>>>()?;
        ensure!(
            slots.len() == 2 && slots[0].rep() == slots[1].rep(),
            "the root closure needs exactly two open external slots of one representation, found {}",
            slots.len()
        );
        Ok(cooking.uncook(ETS.metric(slots[0].to_atom(), slots[1].to_atom()).as_view()))
    }

    /// [`Self::root_closure`] as a test for [`super::RStarPlan::closes_root`]:
    /// `Ok(false)` when the numerator over `support` does not have exactly two
    /// explicitly named open slots of one representation; an error only when
    /// the numerator cannot be read as a tensor.
    pub(super) fn has_metric_root_closure(graph: &Graph, support: &SuBitGraph) -> Result<bool> {
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let numerator = graph
            .numerator(support, &graph.empty_subgraph())
            .to_d_dim(GS.dim)
            .get_single_atom()?;
        let tensor = SymbolicTensor::infer(cooking.try_cook(numerator.as_view())?)?;
        let mut slots = Vec::new();
        for slot in tensor.structure().logical_slots() {
            let spenso::structure::partial::PartialIndex::Explicit(index) = slot.aind else {
                return Ok(false);
            };
            slots.push(
                slot.rep()
                    .slot::<spenso::structure::abstract_index::AbstractIndex, _>(index),
            );
        }
        Ok(slots.len() == 2 && slots[0].rep() == slots[1].rep())
    }

    /// The root closure of `kind` ([`RootClosure`]) of the graph numerator
    /// over `support`, `external` the edge of the physical momentum `p` of
    /// the caller's normalisation. Every shape the kind does not fit is a
    /// hard error (skeleton mode has no alternative route).
    pub fn root_closure_of(
        graph: &Graph,
        support: &SuBitGraph,
        kind: RootClosure,
        external: EdgeIndex,
    ) -> Result<Atom> {
        let momentum = |index: &Atom| GS.emr_mom.call((usize::from(external), index));
        match kind {
            RootClosure::Metric => Self::root_closure(graph, support),
            RootClosure::Scalar
            | RootClosure::Momentum
            | RootClosure::Transverse
            | RootClosure::Longitudinal => {
                let cooking = CookSettings::indices()
                    .with_mode(CookMode::ReversibleEncoding)
                    .with_representation_payloads(true, true);
                let numerator = graph
                    .numerator(support, &graph.empty_subgraph())
                    .to_d_dim(GS.dim)
                    .get_single_atom()?;
                let tensor = SymbolicTensor::infer(cooking.try_cook(numerator.as_view())?)?;
                let minkowski: spenso::structure::representation::LibraryRep =
                    Minkowski {}.into();
                let slots = tensor
                    .structure()
                    .logical_slots()
                    .into_iter()
                    .map(|slot| match slot.aind {
                        spenso::structure::partial::PartialIndex::Explicit(index) => Ok(slot
                            .rep()
                            .slot::<spenso::structure::abstract_index::AbstractIndex, _>(index)),
                        _ => Err(eyre!("the root closure needs explicitly named external slots")),
                    })
                    .collect::<Result<Vec<_>>>()?;
                if matches!(kind, RootClosure::Transverse | RootClosure::Longitudinal) {
                    ensure!(
                        slots.len() == 2 && slots.iter().all(|slot| slot.rep().rep == minkowski),
                        "the {} root closure needs exactly two open Minkowski slots, found {} slots",
                        kind.as_str(),
                        slots.len()
                    );
                    let a = cooking.uncook(slots[0].to_atom().as_view());
                    let b = cooking.uncook(slots[1].to_atom().as_view());
                    let pair = momentum(&a) * momentum(&b);
                    if kind == RootClosure::Longitudinal {
                        return Ok(pair);
                    }
                    let metric = cooking.uncook(
                        ETS.metric(slots[0].to_atom(), slots[1].to_atom()).as_view(),
                    );
                    let rho = Minkowski {}.new_rep(GS.dim).to_symbolic([Atom::from(
                        crate::numerator::aind::Aind::Symbol(*ROOT_CLOSURE_INDEX),
                    )]);
                    return Ok(momentum(&rho) * momentum(&rho) * metric - pair);
                }
                if kind == RootClosure::Scalar {
                    ensure!(
                        slots.is_empty(),
                        "the scalar root closure needs a numerator without open slots, found {}",
                        slots.len()
                    );
                    return Ok(Atom::one());
                }
                ensure!(
                    slots.len() == 1 && slots[0].rep().rep == minkowski,
                    "the p_mu root closure needs exactly one open Minkowski slot, found {} slots",
                    slots.len()
                );
                Ok(momentum(&cooking.uncook(slots[0].to_atom().as_view())))
            }
            RootClosure::DiracVertex | RootClosure::DiracSlash => {
                let (order, index) = if kind == RootClosure::DiracVertex {
                    (0, *DIRAC_CLOSURE_INDEX)
                } else {
                    (1, *ROOT_CLOSURE_INDEX)
                };
                let boundary = Self::dirac_boundary_with(graph, support, order, index, false)?
                    .map_err(|reason| {
                        eyre!("the {} root closure does not fit the root numerator: {reason}", kind.as_str())
                    })?;
                Ok(if kind == RootClosure::DiracVertex {
                    // Tr[γ_μ X^μ]: γ(column, row, μ) on the open Lorentz slot.
                    boundary.closure
                } else {
                    // Tr[p̸ X]: γ(column, row, ρ) Q(p, ρ) with the fresh ρ.
                    &boundary.closure * momentum(&boundary.index)
                })
            }
        }
    }

    /// The open slots of the numerator over `support` by representation:
    /// `[Minkowski, bispinor, other]` (implicit slots count as other). The
    /// shape part of a UV child's kind ([`super::plan::ChildKind`]).
    pub(super) fn open_slot_counts(graph: &Graph, support: &SuBitGraph) -> Result<[usize; 3]> {
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let numerator = graph
            .numerator(support, &graph.empty_subgraph())
            .to_d_dim(GS.dim)
            .get_single_atom()?;
        let tensor = SymbolicTensor::infer(cooking.try_cook(numerator.as_view())?)?;
        let bispinor: spenso::structure::representation::LibraryRep =
            idenso::representations::Bispinor {}.into();
        let minkowski: spenso::structure::representation::LibraryRep = Minkowski {}.into();
        let mut counts = [0_usize; 3];
        for slot in tensor.structure().logical_slots() {
            let spenso::structure::partial::PartialIndex::Explicit(index) = slot.aind else {
                counts[2] += 1;
                continue;
            };
            let slot = slot
                .rep()
                .slot::<spenso::structure::abstract_index::AbstractIndex, _>(index);
            if slot.rep().rep == minkowski {
                counts[0] += 1;
            } else if slot.rep().rep == bispinor {
                counts[1] += 1;
            } else {
                counts[2] += 1;
            }
        }
        Ok(counts)
    }

    /// The three metric pairings `g12 g34`, `g13 g24`, `g14 g23` of the four
    /// open slots of the numerator over `support`, when they are exactly four
    /// Minkowski slots of one representation; `None` otherwise. They span the
    /// momentum-independent rank-four tensors in `d` dimensions, the tensor
    /// structure of a logarithmically divergent four-point counterterm.
    #[cfg_attr(not(test), allow(dead_code))]
    pub fn isotropic_boundary(graph: &Graph, support: &SuBitGraph) -> Result<Option<[Atom; 3]>> {
        Ok(Self::isotropic_boundary_with(graph, support)?.ok())
    }

    /// [`Self::isotropic_boundary`] with the decline reason (`parity_odd`,
    /// `implicit_slot`, `slots:<n>` or `slot_rep`): the reason a child of
    /// the isotropic shape is refused by the closure is a
    /// `strict::fallback` (beta skeleton mode B.4,
    /// [`super::plan::RStarPlan::classify_child`]).
    pub(super) fn isotropic_boundary_with(
        graph: &Graph,
        support: &SuBitGraph,
    ) -> Result<std::result::Result<[Atom; 3], String>> {
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let numerator = graph
            .numerator(support, &graph.empty_subgraph())
            .to_d_dim(GS.dim)
            .get_single_atom()?;
        // The metric pairings span only the parity-even rank-four tensors; a
        // gamma5 or Levi-Civita symbol could leave an epsilon part they miss.
        let parity_odd = [
            idenso::dirac::AGS.gamma5,
            idenso::dirac::AGS.projp,
            idenso::dirac::AGS.projm,
            *idenso::epsilon::EPSILON_SYMBOL,
        ];
        if parity_odd
            .iter()
            .any(|symbol| numerator.contains_symbol(*symbol))
        {
            return Ok(Err("parity_odd".into()));
        }
        let tensor = SymbolicTensor::infer(cooking.try_cook(numerator.as_view())?)?;
        let mut slots = Vec::new();
        for slot in tensor.structure().logical_slots() {
            let spenso::structure::partial::PartialIndex::Explicit(index) = slot.aind else {
                return Ok(Err("implicit_slot".into()));
            };
            slots.push(
                slot.rep()
                    .slot::<spenso::structure::abstract_index::AbstractIndex, _>(index),
            );
        }
        let minkowski: spenso::structure::representation::LibraryRep = Minkowski {}.into();
        if slots.len() != 4 {
            return Ok(Err(format!("slots:{}", slots.len())));
        }
        if slots
            .iter()
            .any(|slot| slot.rep() != slots[0].rep() || slot.rep().rep != minkowski)
        {
            return Ok(Err("slot_rep".into()));
        }
        let metric = |a: usize, b: usize| ETS.metric(slots[a].to_atom(), slots[b].to_atom());
        Ok(Ok([
            metric(0, 1) * metric(2, 3),
            metric(0, 2) * metric(1, 3),
            metric(0, 3) * metric(1, 2),
        ]
        .map(|pairing| cooking.uncook(pairing.as_view()))))
    }

    /// The Dirac closure of a UV child with one open Dirac line, when its
    /// counterterm has a unique, complete Dirac structure; `None` otherwise.
    ///
    /// The numerator over `support` must be parity even (no `gamma5`, chiral
    /// projector or Levi-Civita symbol) and its open slots exactly two
    /// bispinor slots of one representation, the row `r` and column `c` of
    /// the open line, plus
    /// * at Taylor degree 0, one Minkowski slot `mu` (a quark-gluon vertex):
    ///   a constant matrix with one Lorentz index is `c gamma^mu` in `d`
    ///   dimensions, so `Delta = Tr[gamma_mu Delta^mu] / (Tr[1] d) gamma^mu`;
    /// * at Taylor degree 1, no Minkowski slot (a self-energy): linear in the
    ///   boundary momenta `Q_e`, `Delta = sum_e Q_e^rho A_{e,rho}` with
    ///   constant matrices `A_{e,rho} = c_e gamma_rho`, so
    ///   `Delta = Tr[gamma_nu Delta] / Tr[1] gamma^nu` with a fresh index `nu`
    ///   (a closed trace with one open Lorentz index, `slash(p)` reassembled).
    ///
    /// The row and column are read off the gamma matrices of the numerator:
    /// each open spinor slot must occur only in gamma matrices, the one only
    /// as their row and the other only as their column. `Tr[1]` is the
    /// dimension of the bispinor representation, as idenso traces it.
    #[cfg_attr(not(test), allow(dead_code))]
    pub fn dirac_boundary(
        graph: &Graph,
        support: &SuBitGraph,
        taylor_order: i32,
    ) -> Result<Option<DiracBoundary>> {
        if !matches!(taylor_order, 0 | 1) {
            return Ok(None);
        }
        Ok(
            Self::dirac_boundary_with(graph, support, taylor_order, *DIRAC_CLOSURE_INDEX, false)?
                .ok(),
        )
    }

    /// [`Self::dirac_boundary`] with the decline reason, the fresh index
    /// `nu` of the self-energy closure, and (`odd_line`) the self-energy
    /// shape taken only when the numerator over `support` is odd in the gamma
    /// matrices in every term (see [`gamma_parity`]): the degree-0 piece
    /// `Tr[X] / Tr[1]` of an even line is a unit matrix the `gamma^nu` basis
    /// misses. (A degree-0 vertex needs no such guard: an even matrix with
    /// one Lorentz index and no vector vanishes.)
    pub(super) fn dirac_boundary_with(
        graph: &Graph,
        support: &SuBitGraph,
        taylor_order: i32,
        fresh_index: Symbol,
        odd_line: bool,
    ) -> Result<std::result::Result<DiracBoundary, String>> {
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let numerator = graph
            .numerator(support, &graph.empty_subgraph())
            .to_d_dim(GS.dim)
            .get_single_atom()?;
        let parity_odd = [
            idenso::dirac::AGS.gamma5,
            idenso::dirac::AGS.projp,
            idenso::dirac::AGS.projm,
            *idenso::epsilon::EPSILON_SYMBOL,
        ];
        if parity_odd
            .iter()
            .any(|symbol| numerator.contains_symbol(*symbol))
        {
            return Ok(Err("parity_odd".into()));
        }
        let tensor = SymbolicTensor::infer(cooking.try_cook(numerator.as_view())?)?;
        let bispinor: spenso::structure::representation::LibraryRep =
            idenso::representations::Bispinor {}.into();
        let minkowski: spenso::structure::representation::LibraryRep = Minkowski {}.into();
        let mut spinors = Vec::new();
        let mut lorentz = Vec::new();
        for slot in tensor.structure().logical_slots() {
            let spenso::structure::partial::PartialIndex::Explicit(index) = slot.aind else {
                return Ok(Err("implicit_slot".into()));
            };
            let slot = slot
                .rep()
                .slot::<spenso::structure::abstract_index::AbstractIndex, _>(index);
            if slot.rep().rep == bispinor {
                spinors.push(slot);
            } else if slot.rep().rep == minkowski {
                lorentz.push(slot);
            } else {
                return Ok(Err(format!("slot_rep:{}", slot.rep().rep)));
            }
        }
        if spinors.is_empty() {
            return Ok(Err("no_spinor".into()));
        }
        if spinors.len() != 2 || spinors[0].rep() != spinors[1].rep() {
            return Ok(Err(format!("spinor_slots:{}", spinors.len())));
        }
        let kind = match (lorentz.len(), taylor_order) {
            (1, 0) => DiracKind::Vertex,
            (0, 1) => DiracKind::SelfEnergy,
            (slots, order) => return Ok(Err(format!("shape:mink{slots}_omega{order}"))),
        };
        let spinor_atoms = spinors
            .iter()
            .map(|slot| cooking.uncook(slot.to_atom().as_view()))
            .collect::<Vec<_>>();
        // Occurrences of each open spinor slot: as a gamma row, as a gamma
        // column, anywhere.
        let mut rows = [0_usize; 2];
        let mut columns = [0_usize; 2];
        let mut total = [0_usize; 2];
        numerator.visitor(&mut |part| {
            for (k, atom) in spinor_atoms.iter().enumerate() {
                if part == atom.as_view() {
                    total[k] += 1;
                }
            }
            if let AtomView::Fun(fun) = part
                && fun.get_symbol() == idenso::dirac::AGS.gamma
                && fun.get_nargs() == 3
            {
                for (k, atom) in spinor_atoms.iter().enumerate() {
                    if fun.get(0) == atom.as_view() {
                        rows[k] += 1;
                    }
                    if fun.get(1) == atom.as_view() {
                        columns[k] += 1;
                    }
                }
            }
            true
        });
        let only_gamma = (0..2).all(|k| total[k] == rows[k] + columns[k]);
        let (row, column) = if !only_gamma {
            return Ok(Err("spinor_outside_gamma".into()));
        } else if rows[0] > 0 && columns[0] == 0 && columns[1] > 0 && rows[1] == 0 {
            (0, 1)
        } else if rows[1] > 0 && columns[1] == 0 && columns[0] > 0 && rows[0] == 0 {
            (1, 0)
        } else {
            return Ok(Err("row_column".into()));
        };
        if odd_line && kind == DiracKind::SelfEnergy {
            match gamma_parity(numerator.as_view()) {
                Some(1) => {}
                Some(_) => return Ok(Err("gamma_parity:even".into())),
                None => return Ok(Err("gamma_parity:mixed".into())),
            }
        }
        let trace_of_one = cooking.uncook(spinors[0].rep().dim.to_symbolic().as_view());
        let (index, normalization) = match kind {
            DiracKind::Vertex => (
                cooking.uncook(lorentz[0].to_atom().as_view()),
                Atom::one() / (&trace_of_one * &Atom::var(GS.dim)),
            ),
            DiracKind::SelfEnergy => (
                Minkowski {}.new_rep(GS.dim).to_symbolic([Atom::from(
                    crate::numerator::aind::Aind::Symbol(fresh_index),
                )]),
                Atom::one() / trace_of_one,
            ),
        };
        let gamma = |i: usize, j: usize| {
            function!(
                idenso::dirac::AGS.gamma,
                &spinor_atoms[i],
                &spinor_atoms[j],
                &index
            )
        };
        Ok(Ok(DiracBoundary {
            kind,
            closure: gamma(column, row),
            structure: gamma(row, column),
            normalization,
            row: spinor_atoms[row].clone(),
            column: spinor_atoms[column].clone(),
            index,
        }))
    }

    /// As [`Self::new`], with an optional root closure multiplied into the
    /// remainder together with its insertions (see [`Self::root_closure`]).
    pub fn new_with_closure(
        graph: &Graph,
        model: &Model,
        region: &GraphRegion,
        insertions: &[Atom],
        marked: EdgeIndex,
        reference_mass_squared: Atom,
        closure: Option<&Atom>,
    ) -> Result<Self> {
        let _stage = StageSpan::new("gamma.remainder.construct");
        ensure!(
            insertions.len() == region.insertions.len(),
            "each R* contraction requires an insertion polynomial"
        );
        let mut contracted: SuBitGraph = graph.empty_subgraph();
        for slot in &region.insertions {
            contracted.union_with(&slot.support);
        }
        ensure!(
            region.support.subtract(&contracted) == region.remaining,
            "R* remainder does not match its contracted supports"
        );
        let numerator_stage = StageSpan::new("gamma.remainder.numerator");
        let mut expression = graph
            .numerator(&region.remaining, &contracted)
            .to_d_dim(GS.dim)
            .get_single_atom()?;
        drop(numerator_stage);
        let routing_stage = StageSpan::new("gamma.remainder.routing_and_denominators");
        for insertion in insertions {
            expression *= insertion;
        }
        if let Some(closure) = closure {
            expression *= closure;
        }
        // Diagnostics: the remainder before routing (edge momenta intact),
        // numerator times insertions; its routed form is `hard_routed`.
        streamed::dump("hard_source", expression.as_view());
        let contracted = InternalSubGraph::try_new(contracted, &graph.underlying)
            .ok_or_else(|| eyre!("an R* insertion contains an unpaired half-edge"))?;
        let basis = if region.loops == 0 {
            graph.empty_lmb()
        } else {
            super::routing::remainder_basis(
                graph,
                &region.support,
                &contracted,
                region.boundary.clone(),
                Some(marked),
                Some(expression.as_view()),
            )
            .wrap_err("could not route an R* prepared component")?
        };
        let soft_edges = graph
            .iter_edges_of(&region.boundary)
            .map(|(_, edge, _)| edge)
            .collect();
        let experiment_input =
            (super::edge_experiment::enabled() && region.loops != 0).then(|| expression.clone());
        if region.loops != 0 {
            // Boundary Q labels are the independent source variables of the
            // local polynomial. A subgraph basis supplies signatures only for
            // its internal edges; routing its boundary would erase them.
            expression = expression.replace_multiple(graph.normal_emr_replacement(
                &region.remaining,
                &basis,
                &[W_.x___],
                |_| true,
            ));
            // GAMMALOOP_LINEARIZE_MOMENTA: flatten the substituted sums.
            expression = super::linearize::linearize(expression);
        }
        let minkowski = Minkowski {}.new_rep(GS.dim).to_symbolic([]);
        for (pair, edge, data) in graph.iter_edges_of(&region.remaining) {
            if !pair.is_paired() {
                continue;
            }
            ensure!(
                data.data.mass_atom(model).is_zero(),
                "R* reference preparation currently requires massless physical propagators"
            );
            let hard = basis.loop_atom::<Atom>(edge, GS.emr_mom, &[], true);
            ensure!(
                !hard.is_zero(),
                "an R* remaining propagator has no hard loop momentum"
            );
            let momentum =
                basis.loop_atom(edge, GS.emr_mom, std::slice::from_ref(&minkowski), true)
                    + basis.ext_atom(edge, GS.emr_mom, std::slice::from_ref(&minkowski), true);
            let mass_squared = if edge == marked {
                reference_mass_squared.clone()
            } else {
                Atom::Zero
            };
            // `den` differentiates only its fourth argument. The third is
            // converter metadata and is the mass itself, squared by Vakint's
            // existing graph bridge after the Taylor operation.
            expression /= function!(
                GS.den,
                usize::from(edge),
                hard,
                mass_squared.sqrt(),
                function!(SPENSO_TAG.dot, &momentum, &momentum) - &mass_squared
            );
        }
        if region.loops != 0 && super::routing::log_level() >= 1 {
            super::routing::log_basis(
                graph,
                region,
                &contracted,
                &basis,
                marked,
                &reference_mass_squared,
                &expression,
            );
        }
        let mut converter_graph = graph.clone();
        for slot in &region.insertions {
            let nodes = converter_graph
                .iter_nodes_of(&slot.support)
                .map(|(node, _, _)| node)
                .collect::<Vec<_>>();
            let first = nodes
                .first()
                .ok_or_else(|| eyre!("an R* contracted support contains no vertices"))?;
            let vertex = converter_graph.underlying[*first].clone();
            converter_graph.underlying.identify_nodes(&nodes, vertex);
        }
        converter_graph.underlying.forget_identification_history();
        drop(routing_stage);
        if let Some(input) = experiment_input {
            let routing = graph
                .normal_emr_replacement(&region.remaining, &basis, &[W_.x___], |_| true)
                .into_iter()
                .collect::<Vec<_>>();
            super::edge_experiment::compare(
                graph,
                &converter_graph,
                &region.remaining,
                &input,
                &routing,
                region.loops,
                &|view| Self::simplify_view(view),
            );
        }
        Ok(Self {
            region: region.clone(),
            routed: expression,
            contracted: OnceLock::new(),
            combinations: Default::default(),
            graph: converter_graph,
            basis,
            soft_edges,
            truncation: None,
            supplied: false,
        })
    }

    /// This untruncated component with the momentum-free `factor` (an IR
    /// Dirac closure, [`super::ir_dirac`]) multiplied into its routed
    /// product, in the same loop basis, boundary and converter graph: its
    /// hard coefficients are written in the same loop momenta as this
    /// component's, which integrates them downstream.
    pub(super) fn times_momentum_free(&self, factor: &Atom) -> Result<Self> {
        self.ensure_untruncated("the IR Dirac closure")?;
        ensure!(
            self.combinations.lock().unwrap().is_empty(),
            "the IR Dirac closure precedes every contraction"
        );
        Ok(Self {
            region: self.region.clone(),
            routed: &self.routed * factor,
            contracted: OnceLock::new(),
            combinations: Default::default(),
            graph: self.graph.clone(),
            basis: self.basis.clone(),
            soft_edges: self.soft_edges.clone(),
            truncation: None,
            supplied: false,
        })
    }

    /// `GAMMALOOP_UV_CHILD_TRUNCATE` ([`ChildTruncate`]): tag this ordinary
    /// remainder of an evaluation with `root_edges` and outer Taylor order
    /// `taylor_order` with its routed product truncated to root grade at most
    /// that order ([`truncate_routed`]). `support_root`: the evaluation is a
    /// UV child evaluated as its own R* root. Unchanged when the mode is off,
    /// the evaluation is not a support root, or the remainder declines (one
    /// `UV_TRUNCATE` line with the reason when the mode is on).
    ///
    /// Must run before the first contraction. The tagged remainder may then
    /// only be integrated through [`Self::outer_taylor`] with these root edges
    /// (or more) and at most this degree; every other consumer errors.
    pub(super) fn with_root_truncation(
        self,
        support_root: bool,
        root_edges: &[EdgeIndex],
        taylor_order: i32,
    ) -> Result<Self> {
        self.with_root_truncation_in(
            *UV_CHILD_TRUNCATE,
            uv_child_truncate_max_parts(),
            support_root,
            root_edges,
            taylor_order,
        )
    }

    /// `GAMMALOOP_IR_HARD=child`: the root truncation of one remainder of an
    /// IR hard part `H(γ)` (its boundary momenta `root_edges`, hard Taylor
    /// order `omega`) under `GAMMALOOP_IR_HARD_CHILD_TRUNCATE`.
    pub(super) fn with_ir_hard_truncation(
        self,
        root_edges: &[EdgeIndex],
        omega: i32,
    ) -> Result<Self> {
        self.with_root_truncation_in(
            ir_hard_child_truncate(),
            uv_child_truncate_max_parts(),
            true,
            root_edges,
            omega,
        )
    }

    /// [`Self::with_root_truncation`] under an explicit mode and part cap.
    fn with_root_truncation_in(
        mut self,
        mode: ChildTruncate,
        max_parts: usize,
        support_root: bool,
        root_edges: &[EdgeIndex],
        taylor_order: i32,
    ) -> Result<Self> {
        if mode == ChildTruncate::Off || !support_root {
            return Ok(self);
        }
        ensure!(
            self.contracted.get().is_none() && self.truncation.is_none(),
            "the root truncation must precede the remainder's contraction"
        );
        let routed_bytes = self.routed.as_view().get_byte_size();
        let loops = self.region.loops;
        let log = |degree: &dyn std::fmt::Display,
                   dependent: usize,
                   parts: usize,
                   truncated_bytes: usize,
                   declined: &str| {
            eprintln!(
                "UV_TRUNCATE mode={} loops={loops} degree={degree} roots={} dependent={dependent} parts={parts} routed_bytes={routed_bytes} truncated_bytes={truncated_bytes} declined={declined}",
                mode.name(),
                root_edges.len(),
            );
        };
        // One route per term (owners' rule): every reason below is read off
        // the mode, the Taylor order or the form of the routed product BEFORE
        // any contraction, and the untruncated remainder is the route of that
        // class (counted `route:uv_truncate_untruncated:<reason>`, never a
        // fallback). Truncation itself is exact: the outer Taylor operation
        // keeps total root degree `d`, so a dropped term never survives it.
        // Only a failed series expansion and the graded part cap are
        // fallbacks (hard errors in the strict scope).
        let classify = |reason: &str| {
            super::strict::route(&format!("uv_truncate_untruncated:{reason}"));
        };
        let Some(degree) = truncation_degree(mode, support_root, taylor_order) else {
            log(&taylor_order, 0, 0, 0, "degree");
            classify("degree");
            return Ok(self);
        };
        let declined = if loops == 0 {
            Some("tree")
        } else if root_edges.is_empty() {
            Some("no_roots")
        } else if self.routed.is_zero() {
            Some("zero")
        } else {
            None
        };
        if let Some(reason) = declined {
            log(&degree, 0, 0, 0, reason);
            classify(reason);
            return Ok(self);
        }
        let loop_edges = self
            .basis
            .loop_edges
            .iter()
            .map(|edge| usize::from(*edge))
            .collect::<BTreeSet<_>>();
        let truncated = {
            let _stage = StageSpan::new("gamma.remainder.root_truncation");
            truncate_routed(&self.routed, root_edges, &loop_edges, degree, max_parts)
        };
        let truncated = match truncated {
            Ok(Ok(truncated)) => truncated,
            Ok(Err("parts")) => {
                // the graded part cap: a size threshold, not a kind of term
                log(&degree, 0, 0, 0, "parts");
                super::strict::fallback("uv_truncate_parts", || {
                    format!("more than {max_parts} graded parts at degree {degree}")
                })?;
                return Ok(self);
            }
            Ok(Err(reason)) => {
                log(&degree, 0, 0, 0, reason);
                classify(reason);
                return Ok(self);
            }
            Err(error) => {
                // A failed expansion of a polynomial factor: today's path
                // outside the strict scope, a hard error inside it.
                log(&degree, 0, 0, 0, "series");
                super::strict::fallback("uv_truncate_series", || format!("{error:?}"))?;
                tracing::warn!("UV_TRUNCATE declined a remainder: {error:?}");
                return Ok(self);
            }
        };
        let truncated_bytes = truncated
            .parts
            .iter()
            .map(|part| part.as_view().get_byte_size())
            .sum::<usize>();
        log(
            &degree,
            truncated.dependent,
            truncated.parts.len(),
            truncated_bytes,
            "-",
        );
        super::strict::route("uv_truncate_applied");
        self.truncation = Some(RootTruncation {
            roots: root_edges.iter().map(|edge| usize::from(*edge)).collect(),
            degree,
            parts: truncated.parts,
        });
        Ok(self)
    }

    /// The tagged remainder's outer Taylor step must scale at least its
    /// graded roots and keep at most its truncation degree (exactness
    /// condition (i)); any other use of a truncated contraction is an error.
    fn check_truncation(&self, root_edges: &[EdgeIndex], degree: usize) -> Result<()> {
        if let Some(truncation) = &self.truncation {
            let scaled = root_edges
                .iter()
                .map(|edge| usize::from(*edge))
                .collect::<BTreeSet<_>>();
            ensure!(
                truncation.roots.is_subset(&scaled) && degree <= truncation.degree,
                "root truncation used with another outer Taylor: truncated at degree {} in roots {:?}, integrated at degree {degree} in {:?}",
                truncation.degree,
                truncation.roots,
                scaled
            );
        }
        Ok(())
    }

    /// A consumer other than the outer Taylor integration (hard Taylor, IR
    /// moments, physical, boundary) of a root-truncated remainder: an error.
    fn ensure_untruncated(&self, consumer: &str) -> Result<()> {
        ensure!(
            self.truncation.is_none(),
            "a root-truncated remainder reached {consumer}, which needs the whole remainder"
        );
        Ok(())
    }

    /// What the contraction contracts: the truncated parts of a tagged
    /// remainder (none when it vanishes), the routed product otherwise.
    fn contraction_inputs(&self) -> &[Atom] {
        match &self.truncation {
            Some(truncation) => &truncation.parts,
            None => std::slice::from_ref(&self.routed),
        }
    }

    /// The routed product (numerator × insertions × closure / denominators).
    pub(super) fn routed_expression(&self) -> &Atom {
        &self.routed
    }

    /// Diagnostics (`GAMMALOOP_IR_HARD_DECLARE`): the loop edges of this
    /// component's R* basis and, per paired remaining edge, its routed
    /// momentum (loop part + boundary part) as written into its `den`.
    pub(super) fn route_table(&self) -> (Vec<usize>, Vec<(usize, String)>) {
        let loops = self
            .basis
            .loop_edges
            .iter()
            .map(|edge| usize::from(*edge))
            .collect();
        let routes = self
            .graph
            .iter_edges_of(&self.region.remaining)
            .filter(|(pair, _, _)| pair.is_paired())
            .map(|(_, edge, _)| {
                let momentum = self.basis.loop_atom::<Atom>(edge, GS.emr_mom, &[], true)
                    + self.basis.ext_atom::<Atom>(edge, GS.emr_mom, &[], true);
                (usize::from(edge), momentum.to_canonical_string())
            })
            .collect();
        (loops, routes)
    }

    /// The bytes of what the contraction contracts ([`Self::contraction_inputs`]).
    pub(super) fn routed_bytes(&self) -> usize {
        self.contraction_inputs()
            .iter()
            .map(|input| input.as_view().get_byte_size())
            .sum()
    }

    pub fn soft_edges(&self) -> &[EdgeIndex] {
        &self.soft_edges
    }

    /// The R* loop basis of this component (the routing of its momentum
    /// vectors in an uncontracted record, `uncontracted`).
    pub(super) fn basis(&self) -> &LoopMomentumBasis {
        &self.basis
    }

    /// Whether the routed remainder vanishes (nothing is integrated).
    pub(super) fn routed_is_zero(&self) -> bool {
        self.routed.is_zero()
    }

    /// The `uv_child_truncate` key of the pint6 closure records of this
    /// remainder's outer integration ([`truncation_dump_label`]).
    pub(super) fn truncation_dump_label(&self) -> Option<String> {
        truncation_dump_label(
            *UV_CHILD_TRUNCATE,
            self.truncation.as_ref().map(|truncation| truncation.degree),
        )
    }

    /// The routed numerator `N` (numerator × insertions × closure) and the
    /// denominator factors `den(e, ..)^-1`, split off the top-level factors
    /// of the routed product on demand (remainder boundary, DESIGN 1): the
    /// product is exactly that by construction. Exactly one denominator per
    /// paired remaining edge, none inside `N`; `Err(reason)` otherwise.
    pub(super) fn split_routed(&self) -> std::result::Result<(Atom, Vec<Atom>), String> {
        if self.truncation.is_some() {
            return Err("den_split: a root-truncated remainder".into());
        }
        let factors = match self.routed.as_view() {
            AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
            single => vec![single],
        };
        let paired = self
            .graph
            .iter_edges_of(&self.region.remaining)
            .filter(|(pair, _, _)| pair.is_paired())
            .map(|(_, edge, _)| usize::from(edge))
            .collect::<BTreeSet<_>>();
        let mut seen = BTreeSet::new();
        let mut denominators = Vec::new();
        let mut numerator = Vec::new();
        for factor in factors {
            if let AtomView::Pow(power) = factor
                && let (AtomView::Fun(base), exponent) = power.get_base_exp()
                && base.get_symbol() == GS.den
            {
                if i64::try_from(exponent).ok() != Some(-1) {
                    return Err("den_split: a denominator power other than -1".into());
                }
                let Ok(edge) = usize::try_from(base.get(0)) else {
                    return Err("den_split: a denominator without an edge id".into());
                };
                if !paired.contains(&edge) || !seen.insert(edge) {
                    return Err(format!("den_split: edge {edge}"));
                }
                denominators.push(factor.to_owned());
                continue;
            }
            if factor.contains_symbol(GS.den) {
                return Err("den_split: a denominator inside the numerator".into());
            }
            numerator.push(factor);
        }
        if seen != paired {
            return Err("den_split: not one denominator per paired edge".into());
        }
        Ok((Atom::mul_many(numerator.iter().copied()), denominators))
    }

    /// The hard component `self` carrying the supplied closed product
    /// `expression` (an IR outer integrand `closure · Σ_j c_j · Z̃_F(E_j)`,
    /// lane irb) as its routed product: the same region, basis, converter
    /// graph and soft edges; `expression` routed exactly as the outer Taylor
    /// step routes it ([`Self::outer_routed`]: the remaining paired edges,
    /// linearised, no unresolved carrier besides the basis and `root_edges`);
    /// untruncated, no combinations. Its denominators are split by
    /// [`Self::split_routed_groups`]; it is only ever built into a remainder
    /// boundary.
    pub(super) fn supplied(&self, expression: &Atom, root_edges: &[EdgeIndex]) -> Result<Self> {
        self.ensure_untruncated("the IR outer boundary")?;
        ensure!(
            self.combinations.lock().unwrap().is_empty(),
            "an IR outer integrand precedes every contraction"
        );
        let routed = self.outer_routed(expression, root_edges)?.into_owned();
        Ok(Self {
            region: self.region.clone(),
            routed,
            contracted: OnceLock::new(),
            combinations: Default::default(),
            graph: self.graph.clone(),
            basis: self.basis.clone(),
            soft_edges: self.soft_edges.clone(),
            truncation: None,
            supplied: true,
        })
    }

    /// The routed product split into denominator groups `[(N_μ, dens_μ)]`
    /// (remainder boundary). Ordinary (not [`Self::supplied`]): exactly
    /// [`Self::split_routed`], one group. Supplied: the routed sum collected
    /// by denominator monomial — `dens_μ` one `den(e, ..)^{-n_e}` (`n_e ≥ 1`)
    /// per paired remaining edge, `N_μ` den-free. Only factors that contain a
    /// denominator are distributed; den-free factors (the quotient
    /// counterterms, the closure) stay unexpanded. Groups in monomial order.
    /// `Err(reason)` (a `den_split:` decline) otherwise.
    pub(super) fn split_routed_groups(
        &self,
    ) -> std::result::Result<Vec<(Atom, Vec<Atom>)>, String> {
        if !self.supplied {
            return self.split_routed().map(|split| vec![split]);
        }
        if self.truncation.is_some() {
            return Err("den_split: a root-truncated remainder".into());
        }
        let paired = self
            .graph
            .iter_edges_of(&self.region.remaining)
            .filter(|(pair, _, _)| pair.is_paired())
            .map(|(_, edge, _)| usize::from(edge))
            .collect::<BTreeSet<_>>();
        let mut by_monomial = std::collections::BTreeMap::<Atom, Vec<Atom>>::new();
        for (monomial, coefficient) in den_pieces(self.routed.as_view())? {
            by_monomial.entry(monomial).or_default().push(coefficient);
        }
        let mut groups = Vec::with_capacity(by_monomial.len());
        for (monomial, coefficients) in by_monomial {
            let factors = match monomial.as_view() {
                AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
                single => vec![single],
            };
            let mut seen = BTreeSet::new();
            let mut denominators = Vec::with_capacity(factors.len());
            for factor in factors {
                let AtomView::Pow(power) = factor else {
                    return Err("den_split: a denominator power other than <= -1".into());
                };
                let (AtomView::Fun(base), exponent) = power.get_base_exp() else {
                    return Err("den_split: a denominator power other than <= -1".into());
                };
                if !i64::try_from(exponent).is_ok_and(|n| n <= -1) {
                    return Err("den_split: a denominator power other than <= -1".into());
                }
                let Ok(edge) = usize::try_from(base.get(0)) else {
                    return Err("den_split: a denominator without an edge id".into());
                };
                if !paired.contains(&edge) || !seen.insert(edge) {
                    return Err(format!("den_split: edge {edge}"));
                }
                denominators.push(factor.to_owned());
            }
            if seen != paired {
                return Err("den_split: not one denominator per paired edge".into());
            }
            let numerator = Atom::add_many(coefficients.iter());
            if numerator.is_zero() {
                continue;
            }
            groups.push((numerator, denominators));
        }
        Ok(groups)
    }

    /// `P = C(σ(N))`: the routed numerator `N` of [`Self::split_routed`] with
    /// the external identification `σ` applied, contracted to dots in the
    /// loop basis as [`Self::expression`] contracts the whole remainder, and
    /// idenso's closed-scalar certificate of this contraction (DESIGN
    /// Addendum A(1): read on the contraction's own result, never by a scan).
    pub(super) fn numerator_contracted(
        &self,
        numerator: Atom,
        external_routing: &[Replacement],
    ) -> Result<(Atom, bool)> {
        self.ensure_untruncated("the remainder boundary")?;
        let started = Instant::now();
        let routed = numerator.replace_multiple(external_routing);
        drop(numerator);
        let contracted = {
            let _algebra = StageSpan::new("gamma.remainder.algebra");
            Self::simplify_view_certified(routed.as_view())
                .wrap_err("while contracting the routed R* numerator")?
        };
        if super::routing::log_level() >= 1 {
            eprintln!(
                "RR_CONTRACT graph={} path=boundary loops={} seconds={:.3} routed_bytes={} contracted_bytes={}",
                self.graph.name,
                self.region.loops,
                started.elapsed().as_secs_f64(),
                routed.as_view().get_byte_size(),
                contracted.0.as_view().get_byte_size(),
            );
        }
        if vakint::census::enabled() {
            vakint::census::record(
                "remainder_contraction",
                serde_json::json!({
                    "loops": self.region.loops,
                    "seconds": started.elapsed().as_secs_f64(),
                    "routed_bytes": routed.as_view().get_byte_size(),
                    "contracted_bytes": contracted.0.as_view().get_byte_size(),
                    "certified_closed_scalar": contracted.1,
                    "boundary": true,
                }),
            );
        }
        Ok(contracted)
    }

    /// Whether an ordinary remainder is contracted in the loop basis, without
    /// kept edge momenta (remainder-boundary admission A7).
    pub(super) fn plain_remainder_contraction() -> bool {
        !keeps_remainder() && !edge_contraction("remainder")
    }

    /// No kept edge-momentum combination was introduced.
    pub(super) fn assert_no_combinations(&self) -> Result<()> {
        ensure!(
            self.combinations.lock().unwrap().is_empty(),
            "a remainder boundary contraction kept edge-momentum combinations"
        );
        Ok(())
    }

    /// The loop edges `b_j` of the R* basis, in `j` order.
    pub(super) fn loop_basis_edges(&self) -> Vec<EdgeIndex> {
        self.basis.loop_edges.iter().copied().collect()
    }

    /// The converter graph (insertion supports identified to one vertex).
    pub(super) fn converter_graph(&self) -> &Graph {
        &self.graph
    }

    /// The routed expression contracted to dots, as the outer and physical
    /// paths consume it. It is contracted once, on first use.
    pub fn expression(&self) -> Result<&Atom> {
        Ok(&self.contracted_certified()?.0)
    }

    /// [`Self::expression`] and whether idenso certified its contraction a
    /// closed scalar: read from the facts cached on the contracted tensor,
    /// never by a scan (see [`Self::simplify_view_certified`]). Only the
    /// loop-basis contraction reports a certificate; the edge-keeping
    /// contractions rewrite their result afterwards and report `false`.
    pub(super) fn contracted_certified(&self) -> Result<&(Atom, bool)> {
        let _site = idenso::strict::site_guard("remainder");
        if let Some(contracted) = self.contracted.get() {
            return Ok(contracted);
        }
        let started = Instant::now();
        let contract = |routed: &Atom| -> Result<(Atom, bool)> {
            let _algebra = StageSpan::new("gamma.remainder.algebra");
            Ok(if keeps_remainder() {
                (
                    self.contract_keeping_edges(routed)
                        .wrap_err("while preparing the routed R* tensor expression")?,
                    false,
                )
            } else if edge_contraction("remainder") || uv_child_edge_remainder() {
                (
                    Self::simplify_edge_basis(routed)
                        .wrap_err("while preparing the routed R* tensor expression")?,
                    false,
                )
            } else {
                Self::simplify_view_certified(routed.as_view())
                    .wrap_err("while preparing the routed R* tensor expression")?
            })
        };
        // A root-truncated remainder contracts its graded parts one by one
        // (each a product, as the routed form is) and adds them up; it is
        // certified when every part is. No part: the remainder vanishes.
        let contracted = match self.contraction_inputs() {
            [routed] => contract(routed)?,
            parts => {
                let mut sum = streamed::SumAccumulator::default();
                let mut certified = !parts.is_empty();
                for part in parts {
                    let (contracted, part_certified) = contract(part)?;
                    certified &= part_certified;
                    sum.push(contracted);
                }
                (sum.finish(), certified)
            }
        };
        if super::routing::log_level() >= 1 {
            eprintln!(
                "RR_CONTRACT graph={} path=whole loops={} seconds={:.3} routed_bytes={} contracted_bytes={}",
                self.graph.name,
                self.region.loops,
                started.elapsed().as_secs_f64(),
                self.routed.as_view().get_byte_size(),
                contracted.0.as_view().get_byte_size(),
            );
        }
        if vakint::census::enabled() {
            // The input bytes are those contracted: the truncated parts of a
            // tagged remainder (with the untruncated routed size and the part
            // count beside them), the routed product otherwise (unchanged).
            let mut record = serde_json::json!({
                "loops": self.region.loops,
                "seconds": started.elapsed().as_secs_f64(),
                "routed_bytes": self
                    .contraction_inputs()
                    .iter()
                    .map(|input| input.as_view().get_byte_size())
                    .sum::<usize>(),
                "contracted_bytes": contracted.0.as_view().get_byte_size(),
                "certified_closed_scalar": contracted.1,
            });
            if let Some(truncation) = &self.truncation {
                record["untruncated_bytes"] = self.routed.as_view().get_byte_size().into();
                record["parts"] = truncation.parts.len().into();
            }
            vakint::census::record("remainder_contraction", record);
        }
        Ok(self.contracted.get_or_init(|| contracted))
    }

    /// Whether `expression` is this remainder's own contracted expression (the
    /// same object, as the ordinary outer integration passes it) and idenso
    /// certified that contraction a closed scalar. Any other expression, e.g.
    /// an IR correction's quotient product, has no certificate.
    fn certified_contraction(&self, expression: &Atom) -> bool {
        self.contracted
            .get()
            .is_some_and(|(contracted, certified)| {
                *certified && std::ptr::eq(contracted, expression)
            })
    }

    /// Mutable access to the contracted expression, for tests decorating it.
    /// A decorated expression keeps no certificate.
    #[cfg(test)]
    pub fn expression_mut(&mut self) -> Result<&mut Atom> {
        self.expression()?;
        let (expression, certified) = self.contracted.get_mut().expect("contracted above");
        *certified = false;
        Ok(expression)
    }

    /// Express a two-point amplitude in its first boundary momentum, keeping
    /// the edge orientation convention used by the graph's external routing.
    pub fn physical_external_routing(
        graph: &Graph,
        boundary: &SuBitGraph,
    ) -> Result<(EdgeIndex, Vec<Replacement>)> {
        let externals = graph
            .iter_edges_of(boundary)
            .map(|(pair, edge, _)| match pair {
                HedgePair::Unpaired { flow, .. } => Ok((edge, flow)),
                _ => Err(eyre!(
                    "physical pole reconstruction needs true external edges"
                )),
            })
            .collect::<Result<Vec<_>>>()?;
        ensure!(
            externals.len() == 2,
            "physical pole reconstruction currently requires a two-point graph"
        );
        let (external, flow) = externals[0];
        let routing = externals
            .iter()
            .map(|(edge, other_flow)| {
                let sign = if *edge == external || *other_flow != flow {
                    1
                } else {
                    -1
                };
                Replacement::new(
                    function!(GS.emr_mom, usize::from(*edge), W_.x___).to_pattern(),
                    Atom::num(sign) * function!(GS.emr_mom, usize::from(external), W_.x___),
                )
            })
            .collect::<Vec<_>>();
        Ok((external, routing))
    }

    /// Integrate a prepared propagator graph at its original external momentum.
    ///
    /// The vacuum converter intentionally forgets external flows and merges
    /// equal-mass two-edge bonds. Here the explicit quotient routing supplies
    /// the complete propagator momenta directly, preserving the physical scale.
    /// Tensor reduction averages transverse to that external momentum. All
    /// insertion coefficients enter Vakint before its Laurent expansion, so a
    /// child pole automatically promotes the required scalar-integral depth.
    pub fn integrate_physical(
        &self,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        vakint_settings: &VakintSettings,
        unique_id: usize,
    ) -> Result<Atom> {
        super::sink::refuse_if_armed("integrate_physical")?;
        self.integrate_physical_numerator(
            self.physical_numerator()?,
            vakint,
            uv_settings,
            vakint_settings,
            unique_id,
        )
    }

    pub(super) fn physical_numerator(&self) -> Result<Atom> {
        self.ensure_untruncated("the physical integration")?;
        // The physical path transports its numerator through its own momentum
        // maps; it keeps the loop-basis contraction.
        let contracted;
        let expression = if !self.combinations.lock().unwrap().is_empty() || keeps_remainder() {
            contracted = Self::simplify(&self.routed)
                .wrap_err("while preparing the routed R* tensor expression")?;
            &contracted
        } else {
            self.expression()?
        };
        Ok(expression
            .replace(function!(GS.den, W_.x___))
            .with(Atom::one()))
    }

    /// Certify a closed numerator in one canonical denominator frame.
    ///
    /// Only the compact particle graph enters graph isomorphism. Its chosen
    /// map transports the complete numerator, which is compared as an exact
    /// Atom after typed dummy normalization. Remaining automorphisms can miss
    /// matches conservatively. Open or unsupported tensors form singletons;
    /// they never fall back to canonizing a large expression-incidence graph.
    pub(super) fn physical_identity(
        &self,
        model: &Model,
        numerator: &Atom,
    ) -> Result<Option<(crate::uv::counterterm_identity::CountertermKey, Atom)>> {
        if UNSUPPORTED_PHYSICAL_MOMENTA
            .iter()
            .any(|&momentum| numerator.contains_symbol(momentum))
        {
            return Ok(None);
        }
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let tensor = SymbolicTensor::infer(cooking.try_cook(numerator.as_view())?)?;
        if !tensor.structure().logical_slots().is_empty() {
            return Ok(None);
        }
        let mut shell = self.graph.clone();
        let edges = shell
            .iter_edges()
            .map(|(pair, edge, _)| (pair.is_paired(), edge))
            .collect::<Vec<_>>();
        for (internal, edge) in edges {
            let retained = self.region.contains_edge(&shell, edge);
            let data = &mut shell.underlying[edge];
            data.num = Autogen::explicit(Atom::one());
            data.dod = Autogen::explicit(0);
            if internal && !retained {
                data.is_dummy = true;
            }
        }
        let vertices = shell
            .underlying
            .iter_nodes()
            .map(|(vertex, _, _)| vertex)
            .collect::<Vec<_>>();
        for vertex in vertices {
            let data = &mut shell.underlying[vertex];
            data.num = Autogen::explicit(Atom::one());
            data.dod = Autogen::explicit(0);
            data.vertex_rule = None;
        }
        shell.global_prefactor.num = Atom::one();
        shell.global_prefactor.projector = Atom::one();
        shell.loop_momentum_basis = self.basis.clone();
        let identity =
            crate::uv::counterterm_identity::CountertermIdentity::for_fixed_boundary_skeleton(
                &shell,
                &self.region.remaining,
                model,
            )?;
        let mut canonical = identity.canonicalize_integrand(numerator)?.expand();
        let mut matcher = SlotMatcher::default();
        let mut indexed = false;
        canonical.visitor(&mut |part| {
            if matches!(matcher.classify(part), SlotMatch::Explicit(_)) {
                indexed = true;
                false
            } else {
                !indexed
            }
        });
        if indexed {
            let tensor = SymbolicTensor::infer(cooking.try_cook(canonical.as_view())?)?;
            // The shared typed canonicalizer retains sum scopes. Symbolica
            // canonizes each top-level summand separately and treats subtrees
            // without dummy indices as scalar leaves. Invalid tensor/interface
            // inputs remain errors rather than silently becoming singletons.
            let normalized = tensor.canonize()?;
            canonical = cooking.uncook(normalized.expression().as_view());
        }
        Ok(Some((identity.key, canonical)))
    }

    pub(super) fn integrate_physical_numerator(
        &self,
        mut numerator: Atom,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        vakint_settings: &VakintSettings,
        unique_id: usize,
    ) -> Result<Atom> {
        let _stage = StageSpan::new("gamma.physical_integral");
        let routing_stage = StageSpan::new("gamma.physical_integral.routing");
        let mut timing = IntegrationTimings::new();
        if self.region.loops == 0 {
            drop(routing_stage);
            timing.routing = timing.lap();
            let result = Self::finish_tensor(numerator, unique_id)?;
            timing.finish = timing.lap();
            timing.log(&self.graph, unique_id, 0, "physical");
            return Ok(result);
        }
        let (external, external_routing) =
            Self::physical_external_routing(&self.graph, &self.region.boundary)?;
        numerator = numerator.replace_multiple(&external_routing);
        let minkowski = Minkowski {}.new_rep(GS.dim).to_symbolic([]);
        let mut reducer = TensorReducer::new(Atom::var(GS.dim)).with_external_vector(function!(
            GS.emr_mom,
            usize::from(external),
            &minkowski
        ))?;
        for edge in &self.basis.loop_edges {
            reducer = reducer.with_integrated_vector(function!(
                GS.emr_mom,
                usize::from(*edge),
                &minkowski
            ))?;
        }
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        timing.routing = timing.lap();
        drop(routing_stage);
        let materialization_stage =
            StageSpan::new("gamma.physical_integral.tensor_materialization");
        // Compact slash momenta inside gamma chains still carry tensor rank.
        // Expose those vectors before projection, using the same materializer
        // as the vacuum bridge. Scalar products and their inverses stay compact.
        let explicit = Integrated::materialize_tensor(&numerator)?;
        let source = reducer.admit(cooking.try_cook(explicit.as_view())?)?;
        timing.materialization = timing.lap();
        drop(materialization_stage);
        let projection_stage = StageSpan::new("gamma.physical_integral.tensor_reduction");
        let reduced = reducer
            .reduce(&source)
            .wrap_err("could not reduce a physical propagator tensor")?
            .into_expression()?;
        timing.tensor_projection = timing.lap();
        drop(projection_stage);
        let algebra_stage = StageSpan::new("gamma.physical_integral.algebra");
        numerator = Self::finish_tensor(cooking.uncook(reduced.expression().as_view()), unique_id)?;
        // Tensor restoration can spell scalar products as g(p,k). Normalize
        // them before mapping to Vakint's dot notation; represented metrics
        // and inverse external invariants retain their tensor/scalar roles.
        let scalar_products =
            SymbolicTensor::infer_indexed(cooking.try_cook(numerator.as_view())?)?.to_dots()?;
        numerator = cooking.uncook(scalar_products.expression().as_view());
        timing.algebra = timing.lap();
        drop(algebra_stage);
        let conversion_stage = StageSpan::new("gamma.physical_integral.vakint_conversion");

        let mut routing = self
            .basis
            .loop_edges
            .iter()
            .enumerate()
            .map(|(index, edge)| {
                Replacement::new(
                    function!(GS.emr_mom, usize::from(*edge), W_.x___).to_pattern(),
                    function!(S.k, index + 1, W_.x___),
                )
            })
            .collect::<Vec<_>>();
        routing.push(Replacement::new(
            function!(GS.emr_mom, usize::from(external), W_.x___).to_pattern(),
            function!(S.p, usize::from(external), W_.x___),
        ));
        numerator = numerator
            .replace_multiple(&routing)
            .replace(function!(
                SPENSO_TAG.dot,
                function!(W_.a_, W_.a___, &minkowski),
                function!(W_.b_, W_.b___, &minkowski)
            ))
            .with(function!(
                S.dot,
                function!(W_.a_, W_.a___),
                function!(W_.b_, W_.b___)
            ))
            .replace(function!(
                ETS.metric,
                Minkowski {}.to_symbolic([W_.a__]),
                Minkowski {}.to_symbolic([W_.b__])
            ))
            .with(function!(
                S.metric,
                Minkowski {}.to_symbolic([W_.a__]),
                Minkowski {}.to_symbolic([W_.b__])
            ));
        let mut propagators = Atom::one();
        for (index, (pair, edge, _)) in self.graph.iter_edges_of(&self.region.remaining).enumerate()
        {
            let HedgePair::Paired { source, sink } = pair else {
                continue;
            };
            let momentum = (self.basis.loop_atom::<Atom>(edge, GS.emr_mom, &[], true)
                + self.basis.ext_atom::<Atom>(edge, GS.emr_mom, &[], true))
            .replace_multiple(&external_routing)
            .replace_multiple(&routing);
            propagators *= function!(
                S.prop,
                index + 1,
                function!(
                    S.edge,
                    usize::from(self.graph.node_id(source)),
                    usize::from(self.graph.node_id(sink))
                ),
                momentum,
                0,
                self.graph[edge].extra_data.vakint_edge_power.unwrap_or(1)
            );
        }
        numerator *=
            symbolica::parse!(&uv_settings.vakint.additional_normalization).pow(self.region.loops);
        // IRH-DEPTH round 8b (C1): the backend expands in ε; a scalar d is
        // 4 − 2ε first.
        let numerator = Integrated::regulated_for_expansion(&numerator, "physical_integral_input")?
            .into_owned();
        // lane-onegraph: a massless remainder through which no external
        // momentum flows has no scale: zero in dimensional regularisation
        // (the integer-power path gets the same zero from vakint's scaleless
        // rule; the line-weight marker path needs a p-integral's external
        // momentum to read the lines, so it is decided here).
        let has_scale = self
            .graph
            .iter_edges_of(&self.region.remaining)
            .filter(|(pair, _, _)| matches!(pair, HedgePair::Paired { .. }))
            .any(|(_, edge, _)| {
                !self.basis.ext_atom::<Atom>(edge, GS.emr_mom, &[], true).is_zero()
            });
        if !has_scale && numerator.contains_symbol(GS.dim_epsilon) && propagators.contains_symbol(S.prop) {
            let marked = {
                let mut found = false;
                numerator.visitor(&mut |part| {
                    found |= matches!(part, AtomView::Pow(p) if p.get_exp().contains_symbol(GS.dim_epsilon)
                        && !matches!(p.get_exp(), AtomView::Num(_)));
                    !found
                });
                found
            };
            if marked {
                timing.conversion = timing.lap();
                drop(conversion_stage);
                return Ok(Atom::Zero);
            }
        }
        let input = vakint::p_integral::with_analytic_line_powers(
            numerator,
            function!(S.topo, propagators),
            GS.dim_epsilon,
            GS.mu_r_sq,
        )?;
        debug_tags!(#uv, #integrated, #rstar, #trace;
            stage = "rstar_physical_remainder",
            log.input = input,
            "Integrating a UV preparation at its physical external momentum"
        );
        let mut settings = vakint_settings.clone();
        settings.use_dot_product_notation = true;
        timing.conversion = timing.lap();
        drop(conversion_stage);
        let backend_stage = StageSpan::new("gamma.physical_integral.backend");
        let integrated = idenso::strict::owned_by_vakint(|| vakint.evaluate_integral(&settings, input.as_view()))
            .wrap_err("while integrating a physical UV spinney remainder")?;
        timing.backend = timing.lap();
        drop(backend_stage);
        let result = Self::finish_tensor(integrated, unique_id)?;
        timing.finish = timing.lap();
        timing.log(&self.graph, unique_id, self.region.loops, "physical");
        Ok(result)
    }

    /// Put the bare hard term and its local counterterms in the same covariant
    /// basis before a quotient's pole projection. Hard scalar integrals remain
    /// unevaluated, including the dimension-dependent projector coefficients.
    pub fn project_hard(&self, expression: &Atom) -> Result<Atom> {
        self.ensure_untruncated("the hard projection")?;
        let ids = self.combination_ids();
        let started = Instant::now();
        let input_bytes = expression.as_view().get_byte_size();
        if edge_project_log() {
            eprintln!(
                "EDGE_PROJECT start loops={} kept={} input_bytes={input_bytes}",
                self.region.loops,
                ids.len()
            );
        }
        if ids.is_empty() {
            let projected = project_hard_vacuum(expression, &self.basis.loop_edges.raw)?;
            if edge_project_log() {
                eprintln!(
                    "EDGE_PROJECT done loops={} kept=0 input_bytes={input_bytes} output_bytes={} seconds={:.3}",
                    self.region.loops,
                    projected.as_view().get_byte_size(),
                    started.elapsed().as_secs_f64()
                );
            }
            return Ok(projected);
        }
        // Kept edge-momentum combinations are integrated vectors too.
        let hard = self
            .basis
            .loop_edges
            .raw
            .iter()
            .copied()
            .chain(ids.iter().copied().map(EdgeIndex::from))
            .collect::<Vec<_>>();
        let projected = project_hard_vacuum(expression, &hard)
            .wrap_err("while projecting with kept edge momenta")?;
        if streamed::check("edge_contraction") && edge_check_admits(expression) {
            let rules = self.combination_rules();
            let loop_input = expression.replace_multiple(&rules);
            let reference = project_hard_vacuum(&loop_input, &self.basis.loop_edges.raw)?;
            let substituted = projected.replace_multiple(&rules).expand();
            let equal = (&substituted - &reference.expand()).expand().is_zero();
            eprintln!(
                "STREAM_CHECK stage=edge_projection bytes={} equal={equal}",
                expression.as_view().get_byte_size()
            );
        }
        let output_bytes = projected.as_view().get_byte_size();
        // The projected hard term is a scalar polynomial: when it is small,
        // rewrite it in the loop basis so that its integration sees today's
        // input (fewer distinct scalar products); a large one stays in the edge
        // basis, where its expansion stays bounded.
        let back = edge_contraction("back") && output_bytes <= edge_back_max_bytes();
        if edge_project_log() {
            eprintln!(
                "EDGE_PROJECT done loops={} kept={} input_bytes={input_bytes} output_bytes={output_bytes} seconds={:.3} back={back}",
                self.region.loops,
                ids.len(),
                started.elapsed().as_secs_f64()
            );
        }
        if back {
            return Ok(projected
                .replace_multiple(&self.combination_rules())
                .expand());
        }
        Ok(projected)
    }

    /// [`Self::simplify`] with every linear combination of this component's
    /// loop-edge momenta in an index slot kept as one independent vector
    /// `Q(OFFSET + n, slot)` (registered in `self.combinations`); momenta of
    /// other edges (root, boundary, soft) stay explicit, so Taylor expansions
    /// and projections in them act as before. The combinations are substituted
    /// at the routing step of `to_vakint_integrand`.
    fn contract_keeping_edges(&self, expression: &Atom) -> Result<Atom> {
        let loop_edges = self
            .basis
            .loop_edges
            .iter()
            .map(|edge| usize::from(*edge) as i64)
            .collect::<BTreeSet<_>>();
        let mut combinations = self.combinations.lock().unwrap();
        let renamed = rename_kept_edges(
            expression,
            &loop_edges,
            idenso::edge_output::enabled("flatten"),
            &mut combinations,
        );
        drop(combinations);
        Self::simplify_view(renamed.as_view()).map_err(|error| {
            if let Ok(dir) = std::env::var("GAMMALOOP_EDGE_DEBUG_DUMP") {
                let _ = std::fs::write(
                    format!("{dir}/keep-failure-{}.txt", std::process::id()),
                    format!("input {expression}\nrenamed {renamed}\n"),
                );
            }
            error.wrap_err("while contracting with kept edge momenta")
        })
    }

    /// `Q(OFFSET + n, x___) -> Σ c_e Q(e, x___)` for every kept combination.
    pub(super) fn combination_rules(&self) -> Vec<Replacement> {
        self.combinations
            .lock()
            .unwrap()
            .iter()
            .map(|(terms, id)| {
                let pattern = function!(GS.emr_mom, Atom::num(*id), W_.x___);
                let image = Atom::add_many(
                    terms
                        .iter()
                        .map(|(edge, coefficient)| {
                            coefficient * function!(GS.emr_mom, Atom::num(*edge), W_.x___)
                        })
                        .collect::<Vec<_>>()
                        .iter(),
                );
                Replacement::new(pattern.to_pattern(), image.to_pattern())
            })
            .collect()
    }

    fn combination_ids(&self) -> Vec<usize> {
        self.combinations
            .lock()
            .unwrap()
            .values()
            .map(|id| *id as usize)
            .collect()
    }

    /// Hard Taylor expansion leaves the reference mass fixed. These momenta
    /// are external to this component, even when they are loops of its parent.
    ///
    /// The scaling and the truncation act on the routed product before any
    /// index is contracted, so only the kept Taylor terms are contracted
    /// (as `approx::local_4d` does for local counterterms). Contraction is
    /// linear and the parameter is a scalar, so this is the Taylor
    /// polynomial of the contracted expression, [`Self::taylor_contracted`].
    pub fn taylor(&self, degree: usize) -> Result<Atom> {
        self.ensure_untruncated("the hard Taylor expansion")?;
        let _stage = StageSpan::new("gamma.remainder.hard_taylor");
        let parameter = symbol!("rstar_hard_taylor"; Scalar);
        streamed::dump("hard_routed", self.routed.as_view());
        let scaled = Self::scale_edges(&self.routed, &self.soft_edges, parameter);
        let expanded = TaylorExpansion::new(parameter, degree).evaluate(&scaled)?;
        drop(scaled);
        let started = Instant::now();
        let truncated = {
            let _algebra = StageSpan::new("gamma.remainder.hard_taylor_algebra");
            streamed::report_size("hard_taylor", expanded.as_view());
            streamed::dump("hard_taylor", expanded.as_view());
            if keeps_hard() {
                let kept = self
                    .contract_keeping_edges(&expanded)
                    .wrap_err("while simplifying the R* hard Taylor polynomial")?;
                if streamed::check("edge_contraction") && edge_check_admits(&expanded) {
                    let reference = Self::simplify(&expanded)
                        .wrap_err("while simplifying the R* hard Taylor polynomial")?;
                    let substituted = kept.replace_multiple(&self.combination_rules()).expand();
                    let equal = (&substituted - &reference.expand()).expand().is_zero();
                    eprintln!(
                        "STREAM_CHECK stage=edge_keep bytes={} equal={equal}",
                        expanded.as_view().get_byte_size()
                    );
                }
                let kept_bytes = kept.as_view().get_byte_size();
                if edge_contraction("pre") && kept_bytes <= edge_pre_max_bytes() {
                    // Small contracted hard term: rewrite it in the loop basis
                    // and project it there (the loop-basis projection is the
                    // cheaper one for few distinct scalar products).
                    let rules = self.combination_rules();
                    self.combinations.lock().unwrap().clear();
                    if edge_project_log() {
                        eprintln!(
                            "EDGE_PRE loops={} kept_bytes={kept_bytes} back=true",
                            self.region.loops
                        );
                    }
                    kept.replace_multiple(&rules).expand()
                } else {
                    if edge_project_log() {
                        eprintln!(
                            "EDGE_PRE loops={} kept_bytes={kept_bytes} back=false",
                            self.region.loops
                        );
                    }
                    kept
                }
            } else if edge_contraction("hard") {
                let edge = Self::simplify_edge_basis(&expanded)
                    .wrap_err("while simplifying the R* hard Taylor polynomial")?;
                if streamed::check("edge_contraction") {
                    let reference = Self::simplify(&expanded)
                        .wrap_err("while simplifying the R* hard Taylor polynomial")?;
                    let identical = edge == reference;
                    let equal = identical || (&edge - &reference).expand().is_zero();
                    eprintln!(
                        "STREAM_CHECK stage=edge_contraction bytes={} identical={identical} equal={equal}",
                        expanded.as_view().get_byte_size()
                    );
                }
                edge
            } else if edge_contraction("fallback") {
                self.simplify_hard_taylor_or_keep(&expanded)
                    .wrap_err("while simplifying the R* hard Taylor polynomial")?
            } else {
                Self::simplify_hard_taylor(&expanded)
                    .wrap_err("while simplifying the R* hard Taylor polynomial")?
            }
        };
        if vakint::census::enabled() {
            vakint::census::record(
                "hard_taylor_contraction",
                serde_json::json!({
                    "loops": self.region.loops,
                    "seconds": started.elapsed().as_secs_f64(),
                    "taylor_bytes": expanded.as_view().get_byte_size(),
                    "contracted_bytes": truncated.as_view().get_byte_size(),
                }),
            );
        }
        if cfg!(test) || hard_taylor_check() {
            let reference = self.taylor_contracted(degree)?;
            let identical = truncated == reference;
            let equal = identical || (&truncated - &reference).expand().is_zero();
            if cfg!(test) {
                assert!(
                    equal,
                    "hard Taylor before contraction differs from the contracted path\nnew: {truncated}\nold: {reference}"
                );
            } else {
                eprintln!(
                    "HARD_TAYLOR_CHECK loops={} degree={degree} identical={identical} equal={equal}",
                    self.region.loops
                );
            }
        }
        Ok(truncated)
    }

    /// `GAMMALOOP_EDGE_CONTRACTION=fallback`: today's loop-basis contraction
    /// under a scoped memory budget (process RSS may grow by
    /// `GAMMALOOP_EDGE_FALLBACK_GIB`, default 8, over its value at the start).
    /// When that budget or the process budget is exhausted (the 27105
    /// signature: a frontier that grows without bound), this component is
    /// contracted with its edge-momentum combinations kept as independent
    /// vectors instead, and [`Self::project_hard`] projects it in that basis.
    /// Components that finish within the budget are unchanged.
    fn simplify_hard_taylor_or_keep(&self, expanded: &Atom) -> Result<Atom> {
        use symbolica::utils::resources::{ResourceBudget, ResourceLimits};
        let limit = process_rss_bytes().map(|rss| rss + edge_fallback_bytes());
        let budget = ResourceBudget::new(ResourceLimits {
            max_process_rss_bytes: limit,
            ..ResourceLimits::default()
        });
        let started = Instant::now();
        let attempt = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            budget.run(|| Self::simplify(expanded))
        }));
        let payload = match attempt {
            Ok(result) => return result,
            Err(payload) => payload,
        };
        let message = payload
            .downcast_ref::<String>()
            .cloned()
            .or_else(|| {
                payload
                    .downcast_ref::<&str>()
                    .map(|text| (*text).to_owned())
            })
            .unwrap_or_default();
        if !message.starts_with("resource budget exhausted") {
            std::panic::resume_unwind(payload);
        }
        drop(payload);
        super::strict::fallback("edge_contraction_budget", || {
            format!("loops {}: {message}", self.region.loops)
        })?;
        eprintln!(
            "EDGE_FALLBACK loops={} taylor_bytes={} after={:.1}s reason={message}",
            self.region.loops,
            expanded.as_view().get_byte_size(),
            started.elapsed().as_secs_f64()
        );
        if let Some(release) = MEMORY_RELEASE.get() {
            release();
            std::thread::sleep(std::time::Duration::from_millis(1500));
        }
        let started = Instant::now();
        let kept = self.contract_keeping_edges(expanded)?;
        eprintln!(
            "EDGE_FALLBACK done kept={} contracted_bytes={} seconds={:.1}",
            self.combination_ids().len(),
            kept.as_view().get_byte_size(),
            started.elapsed().as_secs_f64()
        );
        Ok(kept)
    }

    /// [`Self::simplify`] of a hard Taylor polynomial. The factorized
    /// contraction of a deeply nested product of many index-sharing sums
    /// (27105: a 41 KB polynomial) can grow without bound; under an active
    /// resource budget (`BETA_PROCESS_RSS_LIMIT_GIB`) it aborts, and the
    /// polynomial is then expanded and simplified in chunks of summands:
    /// the same value, not the same factored form, so this path runs only
    /// where the whole simplification cannot finish
    /// (`GAMMALOOP_ALGEBRA_LEGACY=hard_taylor_fallback` lets the abort fail
    /// the diagram instead).
    fn simplify_hard_taylor(expanded: &Atom) -> Result<Atom> {
        let attempt =
            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| Self::simplify(expanded)));
        match attempt {
            Ok(result) => result,
            Err(payload) => {
                let message = payload
                    .downcast_ref::<String>()
                    .cloned()
                    .or_else(|| {
                        payload
                            .downcast_ref::<&str>()
                            .map(|text| (*text).to_owned())
                    })
                    .unwrap_or_default();
                if !message.starts_with("resource budget exhausted")
                    || streamed::legacy("hard_taylor_fallback")
                {
                    std::panic::resume_unwind(payload);
                }
                // G10 of the skeleton-mode census: the chunked simplification
                // is an alternative route; a hard error inside the strict
                // scope (an error, not a panic, so the evaluation is recorded).
                super::strict::fallback("hard_taylor_budget", || {
                    format!("{} bytes: {message}", expanded.as_view().get_byte_size())
                })?;
                eprintln!(
                    "HARD_TAYLOR_FALLBACK bytes={} reason={message}",
                    expanded.as_view().get_byte_size()
                );
                // Return the aborted frontier's pages to the kernel before the
                // budget is checked again (the allocator keeps freed memory).
                if let Some(release) = MEMORY_RELEASE.get() {
                    release();
                    std::thread::sleep(std::time::Duration::from_millis(1500));
                }
                let started = std::time::Instant::now();
                let expanded = expanded.expand();
                let simplified = Self::simplify_summands(expanded.as_view())?;
                eprintln!(
                    "HARD_TAYLOR_FALLBACK done terms_bytes={} result_bytes={} seconds={:.1}",
                    expanded.as_view().get_byte_size(),
                    simplified.as_view().get_byte_size(),
                    started.elapsed().as_secs_f64()
                );
                Ok(simplified)
            }
        }
    }

    /// The previous hard Taylor path: contract the whole routed expression,
    /// then scale and truncate it. Kept as the reference for [`Self::taylor`].
    fn taylor_contracted(&self, degree: usize) -> Result<Atom> {
        let _site = idenso::strict::site_guard("taylor");
        self.ensure_untruncated("the hard Taylor expansion")?;
        let parameter = symbol!("rstar_hard_taylor"; Scalar);
        let scaled = Self::scale_edges(self.expression()?, &self.soft_edges, parameter);
        let expanded = TaylorExpansion::new(parameter, degree).evaluate(&scaled)?;
        Self::simplify(&expanded).wrap_err("while simplifying the R* hard Taylor polynomial")
    }

    #[allow(clippy::too_many_arguments)]
    pub fn integrate(
        &self,
        expression: &Atom,
        root_graph: &Graph,
        root_edges: &[EdgeIndex],
        degree: usize,
        reference_mass_squared: Symbol,
        auxiliary_mass_squared: &Atom,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        vakint_settings: &VakintSettings,
        unique_id: usize,
        root_projector: Option<&RootProjector<'_>>,
    ) -> Result<Atom> {
        self.check_truncation(root_edges, degree)?;
        if self.truncation.is_some() && expression.is_zero() {
            // A root-truncated remainder that vanishes at grade <= degree:
            // a zero-cost timing line, so that every integration id of an
            // outer integration still has its `single_mass` line.
            IntegrationTimings::new().log(root_graph, unique_id, self.region.loops, "single_mass");
            return Ok(Atom::Zero);
        }
        let mut timing = IntegrationTimings::new();
        // GAMMALOOP_TOP_MASS_SPLIT (instrumentation): the root polynomial by
        // origin, each kept piece integrated on its own.
        if let Some(mode) = super::top_mass::root_mode()
            && super::top_mass::split_enabled()
            && degree <= 3
        {
            // S3-11d of the skeleton-mode sweep: a second integration route
            // (piece by piece, equal by linearity); refused in the strict scope.
            super::strict::fallback("top_mass_split", || {
                format!(
                    "GAMMALOOP_TOP_MASS_SPLIT integrates a {}-loop root polynomial piece by piece",
                    self.region.loops
                )
            })?;
            return self.integrate_split(
                expression,
                root_graph,
                root_edges,
                degree,
                reference_mass_squared,
                auxiliary_mass_squared,
                vakint,
                uv_settings,
                vakint_settings,
                unique_id,
                root_projector,
                mode,
                timing,
            );
        }
        let polynomial = self.outer_taylor(
            expression,
            root_edges,
            degree,
            reference_mass_squared,
            auxiliary_mass_squared,
            &mut timing,
        )?;
        if polynomial.is_zero()
            && super::top_mass::root_mode()
                .is_some_and(|mode| mode != super::top_mass::TopMassTerms::Keep)
        {
            // Only the dropped orders were nonzero (GAMMALOOP_RSTAR_TOP_MASS_TERMS).
            return Ok(Atom::Zero);
        }
        self.integrate_outer(
            expression,
            polynomial,
            root_graph,
            vakint,
            uv_settings,
            vakint_settings,
            unique_id,
            root_projector,
            &mut timing,
        )
    }

    /// [`Self::integrate`] after the outer Taylor step: the summand
    /// simplification (or its closed skip), root projection, conversion and
    /// integration of `polynomial`.
    #[allow(clippy::too_many_arguments)]
    fn integrate_outer(
        &self,
        expression: &Atom,
        polynomial: Atom,
        root_graph: &Graph,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        vakint_settings: &VakintSettings,
        unique_id: usize,
        root_projector: Option<&RootProjector<'_>>,
        timing: &mut IntegrationTimings,
    ) -> Result<Atom> {
        // GAMMALOOP_CLOSED_SKIP_SUMMAND_SIMPLIFY (default off): on the closed
        // root path idenso contracted the remainder (with the root closure
        // metric) to a closed scalar before the Taylor step and certified it
        // so. The Taylor step only routes, scales and truncates it (dot is
        // linear, so routing keeps it in dot form; den is differentiated in
        // its scalar fourth argument): it introduces no index, and this pass
        // has nothing to contract. The skip is taken only for a root-projected
        // integral of the remainder's own certified contraction; an IR
        // correction (a quotient product, closed after its K) has no
        // certificate and is simplified as before. The certificate is a cached
        // fact, never a scan; `check` adds the syntactic closed_dot_scalar test
        // as a cross-check.
        let skip = closed_summand_skip();
        let certified = skip != ClosedSkipMode::Off
            && root_projector.is_some()
            && self.certified_contraction(expression);
        let closed = skip == ClosedSkipMode::Check
            && root_projector.is_some()
            && closed_dot_scalar(polynomial.as_view());
        if certified && skip == ClosedSkipMode::Skip {
            // S3-11e of the skeleton-mode sweep: the summand simplification
            // skipped on a certificate (a second route, equal when the
            // certificate holds); refused in the strict scope.
            super::strict::fallback("closed_skip_summand_simplify", || {
                format!(
                    "GAMMALOOP_CLOSED_SKIP_SUMMAND_SIMPLIFY=1 skips the simplification of a {}-loop outer Taylor polynomial",
                    self.region.loops
                )
            })?;
        }
        if skip != ClosedSkipMode::Off {
            eprintln!(
                "CLOSED_SKIP site=outer_taylor id={unique_id} loops={} bytes={} root_projected={} certified={certified} closed={} action={}",
                self.region.loops,
                polynomial.as_view().get_byte_size(),
                root_projector.is_some(),
                if skip == ClosedSkipMode::Check {
                    if closed { "true" } else { "false" }
                } else {
                    "unchecked"
                },
                if certified && skip == ClosedSkipMode::Skip {
                    "skipped"
                } else {
                    "simplified"
                },
            );
        }
        let expanded = if certified && skip == ClosedSkipMode::Skip {
            polynomial
        } else {
            let expanded = Self::simplify_summands(polynomial.as_view())
                .inspect_err(|_| edge_debug_dump("outer_simplify", &polynomial))
                .wrap_err("while simplifying the compensated R* outer Taylor polynomial")?;
            if certified || closed {
                let identical = expanded == polynomial;
                let equal = identical || (&expanded - &polynomial).expand().is_zero();
                eprintln!(
                    "CLOSED_SKIP site=outer_taylor id={unique_id} check certified={certified} closed={closed} identical={identical} equal={equal}"
                );
            } else if skip == ClosedSkipMode::Check && root_projector.is_some() {
                // Diagnostics (with GAMMALOOP_ALGEBRA_DUMP): a root-projected
                // polynomial that failed the closed-scalar test, before and
                // after this pass, and whether the pass changed it.
                streamed::dump("outer_taylor_open", polynomial.as_view());
                streamed::dump("outer_taylor_open_simplified", expanded.as_view());
                eprintln!(
                    "CLOSED_SKIP site=outer_taylor id={unique_id} open unchanged={} closed_after={}",
                    expanded == polynomial,
                    closed_dot_scalar(expanded.as_view())
                );
            }
            drop(polynomial);
            expanded
        };
        timing.algebra = timing.lap();
        self.integrate_polynomial(
            expanded,
            root_graph,
            vakint,
            uv_settings,
            vakint_settings,
            unique_id,
            root_projector,
            timing,
        )
    }

    /// `GAMMALOOP_TOP_MASS_SPLIT=1` at the top-level root: the outer Taylor
    /// polynomial of [`Self::outer_taylor`] split by origin
    /// ([`super::top_mass::Origin`]): `[λ^n]` of the edge scaling at fixed
    /// reference mass, and the `λ^{≥2}` mass compensation in `den` and outside
    /// it (child insertions). Degree at most three, so the two compensations
    /// never multiply each other. Every piece the mode keeps is simplified,
    /// converted and integrated on its own (one `TOP_MASS_PIECE` line each);
    /// the result is their sum, which equals [`Self::integrate`]'s by
    /// linearity.
    #[allow(clippy::too_many_arguments)]
    fn integrate_split(
        &self,
        expression: &Atom,
        root_graph: &Graph,
        root_edges: &[EdgeIndex],
        degree: usize,
        reference_mass_squared: Symbol,
        auxiliary_mass_squared: &Atom,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        vakint_settings: &VakintSettings,
        unique_id: usize,
        root_projector: Option<&RootProjector<'_>>,
        mode: super::top_mass::TopMassTerms,
        mut timing: IntegrationTimings,
    ) -> Result<Atom> {
        super::sink::refuse_if_armed("integrate_split")?;
        use super::top_mass::{Origin, compensate_where};
        let parameter = symbol!("rstar_outer_taylor"; Scalar);
        self.check_truncation(root_edges, degree)?;
        let scaled = self.outer_scaled(expression, root_edges, parameter, &mut timing)?;
        let started = Instant::now();
        let taylor = TaylorExpansion::new(parameter, degree);
        // The orders of the edge scaling, still in the reference mass.
        let momentum = taylor.orders(&scaled)?;
        drop(scaled);
        let momentum_seconds = started.elapsed().as_secs_f64();
        let fixed = |order: &Atom| {
            order
                .replace(reference_mass_squared)
                .with(auxiliary_mass_squared.clone())
        };
        let mut pieces = momentum
            .iter()
            .enumerate()
            .map(|(order, coefficient)| {
                (
                    Origin::Momentum(order),
                    coefficient.clone(),
                    momentum_seconds,
                )
            })
            .collect::<Vec<_>>();
        let compensated = (Atom::one() - Atom::var(parameter).pow(2)) * auxiliary_mass_squared;
        for (origin, in_den) in [
            (Origin::CompensationDen, true),
            (Origin::CompensationInsertion, false),
        ] {
            let started = Instant::now();
            let mut parts = Vec::new();
            for (order, coefficient) in momentum.iter().enumerate() {
                if degree < order + 2 || coefficient.is_zero() {
                    continue;
                }
                let (den, outside) = if in_den {
                    (&compensated, auxiliary_mass_squared)
                } else {
                    (auxiliary_mass_squared, &compensated)
                };
                let shifted = compensate_where(coefficient, reference_mass_squared, den, outside);
                let orders = TaylorExpansion::new(parameter, degree - order).orders(&shifted)?;
                parts.extend(orders.into_iter().skip(1));
            }
            pieces.push((
                origin,
                Atom::add_many(parts.iter()),
                started.elapsed().as_secs_f64(),
            ));
        }
        for (origin, coefficient, _) in pieces.iter_mut() {
            if matches!(origin, Origin::Momentum(_)) {
                *coefficient = fixed(coefficient);
            }
        }
        timing.taylor = timing.lap();
        let mut sum = Atom::Zero;
        for (origin, piece, taylor_seconds) in pieces {
            let kept = origin.kept(mode);
            let summands = vakint::census::summands(piece.as_view());
            let bytes = piece.as_view().get_byte_size();
            if !kept || piece.is_zero() {
                eprintln!(
                    "TOP_MASS_PIECE graph={} id={unique_id} loops={} degree={degree} mode={} piece={} kept={kept} zero={} taylor_s={taylor_seconds:.3} taylor_summands={summands} taylor_bytes={bytes}",
                    root_graph.name,
                    self.region.loops,
                    mode.as_str(),
                    origin.label(),
                    piece.is_zero(),
                );
                continue;
            }
            crate::uv::approx::counts::clear_last_counts();
            let mut piece_timing = IntegrationTimings::new();
            let value = self.integrate_outer(
                expression,
                piece,
                root_graph,
                vakint,
                uv_settings,
                vakint_settings,
                unique_id,
                root_projector,
                &mut piece_timing,
            )?;
            let counts = crate::uv::approx::counts::last_counts()
                .and_then(|line| serde_json::from_str::<serde_json::Value>(&line).ok());
            let field = |name: &str| {
                counts
                    .as_ref()
                    .and_then(|counts| counts.get(name))
                    .map_or("na".to_owned(), |value| value.to_string())
            };
            eprintln!(
                "TOP_MASS_PIECE graph={} id={unique_id} loops={} degree={degree} mode={} piece={} kept=true zero=false taylor_s={taylor_seconds:.3} taylor_summands={summands} taylor_bytes={bytes} simplify_s={:.3} projection_s={:.3} conversion_s={:.3} backend_s={:.3} finish_s={:.3} total_s={:.3} vakint_input_summands={} vakint_input_bytes={} vakint_monomials={} vakint_numerator_bytes={} vakint_topologies={} value_zero={}",
                root_graph.name,
                self.region.loops,
                mode.as_str(),
                origin.label(),
                piece_timing.algebra,
                piece_timing.tensor_projection,
                piece_timing.conversion,
                piece_timing.backend,
                piece_timing.finish,
                piece_timing.started.elapsed().as_secs_f64(),
                field("input_summands"),
                field("input_bytes"),
                field("output_summands"),
                field("output_bytes"),
                field("terms"),
                value.is_zero(),
            );
            sum += value;
        }
        timing.log(
            root_graph,
            unique_id,
            self.region.loops,
            "single_mass_split",
        );
        Ok(sum)
    }

    /// `GAMMALOOP_IR_OUTER=analytic`: the outer Taylor orders `[λ^0..λ^degree]`
    /// of a hard-loop-free factor `z` (a quotient counterterm times the root
    /// closure), routed and scaled exactly as [`Self::outer_taylor`] does, at
    /// fixed reference mass. A decline (`Err(reason)`) when `z` still carries
    /// a hard loop momentum, a denominator or the reference mass.
    pub(super) fn ir_outer_orders(
        &self,
        z: &Atom,
        root_edges: &[EdgeIndex],
        degree: usize,
        reference_mass_squared: Symbol,
    ) -> Result<std::result::Result<Vec<Atom>, String>> {
        if !self.combination_ids().is_empty() {
            return Ok(Err("kept_edges".into()));
        }
        if z.contains_symbol(GS.den) {
            return Ok(Err("den_in_quotient".into()));
        }
        if z.contains_symbol(reference_mass_squared) {
            return Ok(Err("reference_mass_in_quotient".into()));
        }
        let parameter = symbol!("rstar_outer_taylor"; Scalar);
        let mut timing = IntegrationTimings::new();
        let scaled = self.outer_scaled(z, root_edges, parameter, &mut timing)?;
        let loop_edges = self
            .basis
            .loop_edges
            .iter()
            .map(|edge| usize::from(*edge))
            .collect::<BTreeSet<_>>();
        let mut hard_loop = false;
        scaled.visitor(&mut |part| {
            if let AtomView::Fun(momentum) = part
                && momentum.get_symbol() == GS.emr_mom
                && let Ok(edge) = usize::try_from(momentum.get(0))
                && loop_edges.contains(&edge)
            {
                hard_loop = true;
            }
            !hard_loop
        });
        if hard_loop {
            return Ok(Err("hard_loop_in_quotient".into()));
        }
        Ok(Ok(TaylorExpansion::new(parameter, degree).orders(&scaled)?))
    }

    /// `GAMMALOOP_IR_OUTER=analytic`: the integral of one closed hard
    /// coefficient `c` over this component's loops at fixed auxiliary mass
    /// (the reference mass renamed, no compensation), with `terms` Laurent
    /// terms requested from the integration helper (raised there by `c`'s own
    /// pole order), finished as [`Self::integrate`] finishes. `regulate`: the
    /// dimension is replaced by `4-2ε` first (as the root projector path
    /// does). A decline when `c` is not a closed scalar or carries a root
    /// momentum.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn integrate_hard_coefficient(
        &self,
        c: &Atom,
        root_graph: &Graph,
        root_edges: &[EdgeIndex],
        reference_mass_squared: Symbol,
        auxiliary_mass_squared: &Atom,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        vakint_settings: &VakintSettings,
        unique_id: usize,
        regulate: bool,
    ) -> Result<std::result::Result<Atom, String>> {
        if !self.combination_ids().is_empty() {
            return Ok(Err("kept_edges".into()));
        }
        if !closed_dot_scalar(c.as_view()) {
            return Ok(Err("open_hard_coefficient".into()));
        }
        let parameter = symbol!("rstar_outer_taylor"; Scalar);
        let mut timing = IntegrationTimings::new();
        let scaled = self.outer_scaled(c, root_edges, parameter, &mut timing)?;
        if scaled.contains_symbol(parameter) {
            return Ok(Err("root_momentum_in_hard_coefficient".into()));
        }
        let fixed = scaled
            .replace(reference_mass_squared)
            .with(auxiliary_mass_squared.clone());
        drop(scaled);
        let expanded = Self::simplify_summands(fixed.as_view())
            .wrap_err("while simplifying an analytic IR hard coefficient")?;
        let expanded = if regulate {
            Integrated::dimensionally_regularized(&expanded)
        } else {
            expanded
        };
        timing.algebra = timing.lap();
        Ok(Ok(self.integrate_polynomial(
            expanded,
            root_graph,
            vakint,
            uv_settings,
            vakint_settings,
            unique_id,
            None,
            &mut timing,
        )?))
    }

    /// The outer Taylor polynomial of `expression` as [`Self::integrate`]
    /// takes it: routed in this component's basis, the root edges scaled by
    /// the Taylor parameter, the reference mass compensated, truncated at total
    /// degree `degree` and evaluated at one. Laps the routing and Taylor
    /// timings.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn outer_taylor(
        &self,
        expression: &Atom,
        root_edges: &[EdgeIndex],
        degree: usize,
        reference_mass_squared: Symbol,
        auxiliary_mass_squared: &Atom,
        timing: &mut IntegrationTimings,
    ) -> Result<Atom> {
        self.check_truncation(root_edges, degree)?;
        let parameter = symbol!("rstar_outer_taylor"; Scalar);
        let taylor = TaylorExpansion::new(parameter, degree);
        let scaled = self.outer_scaled(expression, root_edges, parameter, timing)?;
        // GAMMALOOP_IR_HARD=child: an IR hard part H(γ) is integrated at the
        // fixed reference mass (renamed to the auxiliary one, as at λ=0) with
        // every order kept; the root's compensation acts on it analytically.
        if ir_hard_fixed_mass() {
            let fixed = scaled
                .replace(reference_mass_squared)
                .with(auxiliary_mass_squared.clone());
            drop(scaled);
            streamed::guard_checkpoint("the outer-Taylor expansion")?;
            let polynomial = taylor.evaluate(&fixed)?;
            drop(fixed);
            timing.taylor = timing.lap();
            return Ok(polynomial);
        }
        // GAMMALOOP_RSTAR_TOP_MASS_TERMS=drop|drop-odd at the top-level root:
        // no compensation (the reference mass is renamed to the auxiliary one
        // as at λ=0) and the λ^0 (and odd) coefficients are discarded right
        // after the series.
        if let Some(mode) = super::top_mass::root_mode()
            && !mode.compensates()
        {
            let fixed = scaled
                .replace(reference_mass_squared)
                .with(auxiliary_mass_squared.clone());
            drop(scaled);
            streamed::guard_checkpoint("the outer-Taylor expansion")?;
            if self.region.loops != 0 && counts::enabled() {
                let mut shape = counts::taylor_shape(fixed.as_view(), parameter, degree);
                shape["mass_terms"] = serde_json::json!(mode.as_str());
                counts::set_taylor_shape(shape);
            }
            let orders = taylor.orders(&fixed)?;
            drop(fixed);
            let polynomial = Atom::add_many(
                orders
                    .iter()
                    .enumerate()
                    .filter(|(order, _)| mode.keeps_order(*order))
                    .map(|(_, coefficient)| coefficient),
            );
            timing.taylor = timing.lap();
            return Ok(polynomial);
        }
        streamed::guard_checkpoint("the outer-Taylor mass compensation")?;
        let compensated =
            taylor.compensate_mass(&scaled, reference_mass_squared, auxiliary_mass_squared);
        drop(scaled);
        streamed::guard_checkpoint("the outer-Taylor expansion")?;
        // Instrumentation (opt-in, no value depends on it): the P_i x D_j
        // shape of this product, reported by the next to_vakint call.
        if self.region.loops != 0 && super::routing::log_level() >= 2 {
            super::routing::log_taylor(
                &self.graph,
                &self.region,
                &self.basis,
                root_edges,
                degree,
                &counts::taylor_shape(compensated.as_view(), parameter, degree),
            );
        }
        if self.region.loops != 0 && counts::enabled() {
            counts::set_taylor_shape(counts::taylor_shape(
                compensated.as_view(),
                parameter,
                degree,
            ));
        }
        let polynomial = taylor.evaluate(&compensated)?;
        drop(compensated);
        timing.taylor = timing.lap();
        Ok(polynomial)
    }

    /// The first steps of [`Self::outer_taylor`]: `expression` routed in this
    /// component's basis and its root edges scaled by `parameter`. Laps the
    /// routing timing.
    fn outer_scaled(
        &self,
        expression: &Atom,
        root_edges: &[EdgeIndex],
        parameter: Symbol,
        timing: &mut IntegrationTimings,
    ) -> Result<Atom> {
        let routed = self.outer_routed(expression, root_edges)?;
        timing.routing = timing.lap();
        // Each intermediate is dropped as soon as its successor exists: on the
        // largest diagrams each of them is hundreds of megabytes.
        let scaled = streamed::map_term_local(
            "the outer-Taylor edge scaling",
            routed.as_view(),
            &|piece| Self::scale_edges_view(piece, root_edges, parameter),
        )?;
        Ok(scaled)
    }

    /// The routing step of [`Self::outer_scaled`]: `expression` routed in
    /// this component's basis (the remaining paired edges, linearised term by
    /// term), with the check that no unintegrated boundary loop carrier is
    /// left besides the basis loop edges and `root_edges`.
    fn outer_routed<'e>(&self, expression: &'e Atom, root_edges: &[EdgeIndex]) -> Result<Cow<'e, Atom>> {
        // The root's boundary carriers: the graph's external edges, or the full
        // crown of a proper support evaluated as its own R* root.
        // Quotient UV maps return original Q labels. Route newly introduced
        // component edges, preserving this component's independent hard loops.
        let routed = if self.region.loops == 0 {
            Cow::Borrowed(expression)
        } else {
            let routing = self.graph.normal_emr_replacement(
                &self.region.remaining,
                &self.basis,
                &[W_.x___],
                HedgePair::is_paired,
            );
            Cow::Owned(streamed::map_term_local(
                "the outer-Taylor routing",
                expression.as_view(),
                &|piece| super::linearize::linearize(piece.replace_multiple(&routing)),
            )?)
        };
        let allowed_edges = self
            .basis
            .loop_edges
            .iter()
            .chain(root_edges)
            .map(|edge| usize::from(*edge))
            .chain(self.combination_ids())
            .collect::<BTreeSet<_>>();
        let mut unresolved = BTreeSet::new();
        routed.visitor(&mut |part| {
            if let AtomView::Fun(momentum) = part
                && momentum.get_symbol() == GS.emr_mom
                && let Ok(edge) = usize::try_from(momentum.get(0))
                && !allowed_edges.contains(&edge)
            {
                unresolved.insert(edge);
            }
            true
        });
        ensure!(
            unresolved.is_empty(),
            "an R* quotient left unintegrated boundary loop carriers: {unresolved:?}"
        );
        Ok(routed)
    }

    /// The rest of [`Self::integrate`] after the outer Taylor step and its
    /// summand simplification: root projection, conversion and integration.
    #[allow(clippy::too_many_arguments)]
    fn integrate_polynomial(
        &self,
        expanded: Atom,
        root_graph: &Graph,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        vakint_settings: &VakintSettings,
        unique_id: usize,
        root_projector: Option<&RootProjector<'_>>,
        timing: &mut IntegrationTimings,
    ) -> Result<Atom> {
        // The root is the only boundary which may be projected here. Child
        // and quotient pole maps are already complete, and no later pole map
        // can multiply finite contraction terms by another insertion pole.
        // Project after Taylor expansion so physical external momenta in a
        // projector are spectators, rather than differentiated source labels.
        let expanded = if let Some(projector) = root_projector {
            let projected = projector(&expanded)
                .inspect_err(|_| edge_debug_dump("root_projector", &expanded))
                .wrap_err("while projecting the complete R* outer Taylor polynomial")?;
            if super::boundary::callback_check_active() {
                // Remainder-boundary check mode: the callback against c·σ.
                let regulated = Integrated::dimensionally_regularized(&projected);
                super::boundary::check_callback(&expanded, &regulated);
                drop(expanded);
                regulated
            } else {
                drop(expanded);
                Integrated::dimensionally_regularized(&projected)
            }
        } else {
            expanded
        };
        timing.tensor_projection = timing.lap();
        let integrated = if self.region.loops == 0 {
            expanded
        } else {
            // By value: to_vakint drops it once it has been materialized.
            let rules = self.combination_rules();
            if !rules.is_empty() {
                edge_debug_dump("to_vakint_input", &expanded);
            }
            let input = crate::uv::approx::integrated::to_vakint_integrand_kept(
                expanded,
                &self.graph.underlying,
                &self.region.remaining,
                &self.graph.empty_subgraph::<SuBitGraph>(),
                &uv_settings.vakint,
                false,
                &rules,
            )
            .wrap_err("while converting with kept edge momenta")?;
            timing.conversion = timing.lap();
            let integrated = integrate_single_mass(vakint, vakint_settings, &input)
                .inspect_err(|_| edge_debug_dump("single_mass_error", &Atom::num(1)))?;
            timing.backend = timing.lap();
            integrated
        };
        let result = Self::finish_tensor(integrated, unique_id)?;
        timing.finish = timing.lap();
        timing.log(root_graph, unique_id, self.region.loops, "single_mass");
        Ok(result)
    }

    /// Use exactly the ordinary R operation's tensor and dimension restoration.
    pub fn finish_tensor(expression: Atom, unique_id: usize) -> Result<Atom> {
        // lane nocontract: a value without repeated or dummy indices is only
        // REASSEMBLED here (notation, canonical form, d = 4 - 2 eps): counted
        // as `gl_reassembly`; anything else stays a GammaLoop-side contraction
        // (the record route's values take finish_record_value instead)
        if super::uncontracted::record_value_shape(&expression) != "dummy" {
            return idenso::strict::as_reassembly(|| Self::finish_tensor_inner(expression, unique_id));
        }
        Self::finish_tensor_inner(expression, unique_id)
    }

    /// THE FINISH OF A RECORD VALUE (lane-stages/cr2 on lane-sites4's
    /// finding, INBOX 185/190): vakint returns a record's value and the
    /// structures of its linear form CLOSED (its own metrics renamed into the
    /// caller's slots, external dots as dots; vakint's check_caller_value), so
    /// nothing is contracted here: only the notation is restored, and that
    /// nothing is left to fold is asserted. A value with a repeated or dummy
    /// index is refused (the record finish refuses it before, error:value_dummy).
    pub fn finish_record_value(expression: Atom, unique_id: usize) -> Result<Atom> {
        ensure!(
            super::uncontracted::record_value_shape(&expression) != "dummy",
            "finish_record_value: a record value with a repeated or dummy index ({} bytes); vakint returns values closed",
            expression.as_view().get_byte_size()
        );
        Self::restore_notation(expression, unique_id)
    }

    /// The notation of a value vakint returned, restored: compact external
    /// scalar products, vakint's dot notation opened, the numerator's momenta
    /// and indices restored, `d = 4 - 2 eps`; refused (fail closed) when the
    /// value holds anything to contract: a loop momentum, a repeated or dummy
    /// index or an indexed tensor inside a power after the
    /// restore (a metric of vakint's notation restored onto a caller tensor's
    /// index shows as such a repeated index).
    fn restore_notation(expression: Atom, unique_id: usize) -> Result<Atom> {
        let _stage = StageSpan::new("gamma.tensor_restoration");
        ensure!(
            !expression.contains_symbol(S.k),
            "finish_tensor: a value with a loop momentum left ({} bytes); vakint integrates every loop momentum",
            expression.as_view().get_byte_size()
        );
        let minkowski = Minkowski {}.new_rep(GS.dim).to_symbolic([]);
        let expression = expression
            .replace(function!(
                S.dot,
                function!(S.p, W_.i_),
                function!(S.p, W_.j_)
            ))
            .with(function!(
                SPENSO_TAG.dot,
                function!(S.p, W_.i_, &minkowski),
                function!(S.p, W_.j_, &minkowski)
            ));
        let indexed = Vakint::convert_from_dot_notation(expression.as_view());
        let restored = Integrated::restore_numerator(indexed, unique_id);
        ensure!(
            super::uncontracted::record_value_shape(&restored) != "dummy",
            "finish_tensor: the value holds something to contract after its notation is restored ({} bytes): a repeated or dummy index, or an indexed tensor inside a power; vakint returns values closed",
            restored.as_view().get_byte_size()
        );
        Ok(Integrated::dimensionally_regularized(&restored))
    }

    fn finish_tensor_inner(expression: Atom, unique_id: usize) -> Result<Atom> {
        let _site = idenso::strict::site_guard("finish_tensor");
        let _stage = StageSpan::new("gamma.tensor_restoration");
        // Restore compact external scalar products before opening Vakint's
        // remaining dot shorthand. Both physical quotients and normalized
        // root projectors can contain reciprocals of these invariants;
        // expanding them would create inverse indexed tensors. Mixed loop
        // products and already indexed arguments retain the strict converter.
        let minkowski = Minkowski {}.new_rep(GS.dim).to_symbolic([]);
        let expression = expression
            .replace(function!(
                S.dot,
                function!(S.p, W_.i_),
                function!(S.p, W_.j_)
            ))
            .with(function!(
                SPENSO_TAG.dot,
                function!(S.p, W_.i_, &minkowski),
                function!(S.p, W_.j_, &minkowski)
            ));
        let indexed = Vakint::convert_from_dot_notation(expression.as_view());
        let restored = Integrated::restore_numerator(indexed, unique_id);
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let reduced = SymbolicTensor::infer_indexed(cooking.try_cook(restored.as_view())?)?
            .contract(ContractSettings {
                rank_one: false,
                collect_chains: false,
                collect_traces: false,
                ..Default::default()
            })?
            .to_dots()?;
        let regulated =
            Integrated::dimensionally_regularized(&cooking.uncook(reduced.expression().as_view()));
        // Keep collected trace/chain powers for their domain algebra. Opening
        // a powered trace first would give every copy the same spinor dummies,
        // turning two independent closed traces into repeated gamma factors.
        let collected = SymbolicTensor::infer_indexed(cooking.try_cook(regulated.as_view())?)?
            .contract(ContractSettings::default())?
            .simplify_algebra(&AlgebraSettings {
                gamma: Some(GammaSimplifySettings::canonical()),
                epsilon: true,
                color: Some(ColorSimplifySettings::default()),
                ..Default::default()
            })?;
        // Clifford contraction can create new scalar dimensions. Expand
        // those before the caller takes poles or inserts this tensor in an
        // enclosing graph; open representation dimensions remain metadata.
        let reduced = cooking.uncook(collected.expression().as_view());
        Integrated::warn_repeated_lorentz_indices(
            &reduced,
            "R*",
            Some(collected.reduction_status()),
        );
        require_complete_reduction(collected.reduction_status(), "finish_tensor")?;
        Ok(Integrated::dimensionally_regularized(&reduced))
    }

    pub(super) fn scale_edges(expression: &Atom, edges: &[EdgeIndex], parameter: Symbol) -> Atom {
        Self::scale_edges_view(expression.as_view(), edges, parameter)
    }

    /// [`Self::scale_edges`] of a view (a term-local map, see
    /// [`streamed::map_term_local`]).
    pub(super) fn scale_edges_view(
        expression: AtomView<'_>,
        edges: &[EdgeIndex],
        parameter: Symbol,
    ) -> Atom {
        let replacements = edges
            .iter()
            .map(|edge| {
                let momentum = function!(GS.emr_mom, usize::from(*edge), W_.x___);
                Replacement::new(momentum.to_pattern(), Atom::var(parameter) * momentum)
            })
            .collect::<Vec<_>>();
        expression.replace_multiple(&replacements)
    }

    /// The edge-momentum combinations of `expression` (sums `Σ c_e Q(e, slot)`
    /// in an index slot) renamed to independent vectors, and the rules that
    /// substitute them back; `None` when there is no combination.
    fn edge_rename(expression: &Atom) -> Option<(Atom, Vec<Replacement>)> {
        let head = GS.emr_mom;
        let mut combinations = std::collections::BTreeMap::new();
        let renamed = rename_edge_basis(
            expression,
            idenso::edge_output::enabled("flatten"),
            &mut combinations,
        );
        if combinations.is_empty() {
            return None;
        }
        let rules = combinations
            .iter()
            .map(|(terms, id)| {
                let pattern = function!(head, Atom::num(*id), W_.x___);
                let image = Atom::add_many(
                    terms
                        .iter()
                        .map(|(edge, coefficient)| {
                            coefficient * function!(head, Atom::num(*edge), W_.x___)
                        })
                        .collect::<Vec<_>>()
                        .iter(),
                );
                Replacement::new(pattern.to_pattern(), image.to_pattern())
            })
            .collect::<Vec<_>>();
        Some((renamed, rules))
    }

    /// Substitute the edge combinations back ([`Self::edge_rename`]): a
    /// term-local replacement, applied in checkpointed pieces.
    fn edge_substitute(expression: AtomView<'_>, rules: &[Replacement]) -> Result<Atom> {
        streamed::map_term_local("the edge-combination substitution", expression, &|piece| {
            super::linearize::linearize(piece.replace_multiple(rules))
        })
    }

    /// [`Self::simplify`] with every momentum linear combination in an index
    /// slot (an edge momentum after routing, `Σ c_e Q(e, slot)`) replaced by
    /// one independent vector before the contraction, and substituted back
    /// afterwards, factor by factor and without expanding. Contraction is
    /// linear in each vector, so this is the same tensor expression; the
    /// contraction no longer distributes the sums of the loop-momentum basis
    /// (on 27105's hard Taylor input: 47 s and 2.7 GB instead of > 90 GiB).
    pub(super) fn simplify_edge_basis(expression: &Atom) -> Result<Atom> {
        let Some((renamed, rules)) = Self::edge_rename(expression) else {
            return Self::simplify_view(expression.as_view());
        };
        let simplified = Self::simplify_view(renamed.as_view())?;
        drop(renamed);
        Self::edge_substitute(simplified.as_view(), &rules)
    }

    /// `GAMMALOOP_UV_STREAM=on|auto` ([`uv_stream`]): this remainder's
    /// edge-basis contraction as a stream of batches of pieces, each piece
    /// contracted and substituted, each batch handed to `sink`.
    ///
    /// The routed remainder of a degree-0 UV child is a small product (a few
    /// KB) of Feynman-rule factors with several momentum sums, whose
    /// contraction distributes into GBs (nf0 32: 10 KB → 4 GB, 40 GB peak,
    /// then > 64 GB in the substitution). The sums with the most terms are split
    /// into their terms until there are at least `GAMMALOOP_UV_STREAM_PIECES`
    /// pieces (the cartesian product of the chosen terms times the other
    /// factors). Contraction, substitution and every later step of the
    /// integration are linear, and a normalized sum is canonical, so the sum of
    /// the integrated pieces is the integrated whole.
    ///
    /// Returns false, having emitted nothing, when the stream does not apply:
    /// switch off, not a degree-0 UV child in the edge basis, nothing to split,
    /// the first piece introduces a dummy index, or (`auto`) fewer than
    /// `GAMMALOOP_UV_STREAM_MIN_COMBOS` term combinations. A later piece that
    /// introduces a dummy index is an error (never observed).
    pub(super) fn stream_contracted(
        &self,
        sink: &mut dyn FnMut(Atom) -> Result<()>,
    ) -> Result<bool> {
        let _site = idenso::strict::site_guard("remainder_stream");
        let mode = uv_stream();
        if mode == UvStream::Off
            || !uv_child_edge_remainder()
            || keeps_remainder()
            || self.contracted.get().is_some()
        {
            return Ok(false);
        }
        match self.contraction_inputs() {
            [routed] => self.stream_input(routed, mode, sink),
            parts => self.stream_parts(parts, mode, sink),
        }
    }

    /// [`Self::stream_contracted`] of a root-truncated remainder in several
    /// graded parts (or none): each part is streamed on its own; a part the
    /// stream declines is contracted whole and emitted as one batch, unless
    /// no part streams, in which case nothing has been emitted and the whole
    /// path follows.
    fn stream_parts(
        &self,
        parts: &[Atom],
        mode: UvStream,
        sink: &mut dyn FnMut(Atom) -> Result<()>,
    ) -> Result<bool> {
        let mut declined = Vec::new();
        let mut streamed_any = false;
        for part in parts {
            if self.stream_input(part, mode, sink)? {
                streamed_any = true;
            } else {
                declined.push(part);
            }
        }
        if !streamed_any {
            return Ok(false);
        }
        for part in declined {
            let contracted = {
                let _algebra = StageSpan::new("gamma.remainder.algebra");
                Self::simplify_edge_basis(part)
                    .wrap_err("while preparing the routed R* tensor expression")?
            };
            sink(contracted)?;
        }
        Ok(true)
    }

    /// [`Self::stream_contracted`] of one routed product `routed` (the
    /// remainder's routed form or one truncated part): false, having emitted
    /// nothing, when the stream does not apply to it.
    fn stream_input(
        &self,
        routed: &Atom,
        mode: UvStream,
        sink: &mut dyn FnMut(Atom) -> Result<()>,
    ) -> Result<bool> {
        let _algebra = StageSpan::new("gamma.remainder.algebra");
        let renamed = Self::edge_rename(routed);
        let input = match &renamed {
            Some((renamed, _)) => renamed.as_view(),
            None => routed.as_view(),
        };
        let rules = renamed
            .as_ref()
            .map(|(_, rules)| rules.as_slice())
            .unwrap_or(&[]);
        let AtomView::Mul(product) = input else {
            return Ok(false);
        };
        let factors = product.iter().collect::<Vec<_>>();
        let mut sums = factors
            .iter()
            .enumerate()
            .filter_map(|(i, f)| match f {
                AtomView::Add(sum) if sum.get_nargs() > 1 => Some((i, sum.get_nargs())),
                _ => None,
            })
            .collect::<Vec<_>>();
        let combos = sums
            .iter()
            .fold(1usize, |product, (_, terms)| product.saturating_mul(*terms));
        if mode == UvStream::Auto && combos < uv_stream_min_combos() {
            return Ok(false);
        }
        sums.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
        let target = uv_stream_pieces();
        let mut chosen = Vec::new();
        let mut count = 1usize;
        for (index, terms) in sums {
            if count >= target {
                break;
            }
            chosen.push(index);
            count *= terms;
        }
        if chosen.is_empty() {
            return Ok(false);
        }
        let choices = chosen
            .iter()
            .map(|&i| match factors[i] {
                AtomView::Add(sum) => sum.iter().collect::<Vec<_>>(),
                _ => unreachable!("chosen factors are sums"),
            })
            .collect::<Vec<_>>();
        let rest = Atom::mul_many(
            factors
                .iter()
                .enumerate()
                .filter(|(i, _)| !chosen.contains(i))
                .map(|(_, f)| *f),
        );
        let started = Instant::now();
        let contract_piece = |digits: &[usize]| -> Result<Option<Atom>> {
            let mut piece = rest.clone();
            for (terms, &digit) in choices.iter().zip(digits) {
                piece *= terms[digit].to_owned();
            }
            let contracted = Self::simplify_view(piece.as_view())?;
            if streamed::introduces_dummies(piece.as_view(), contracted.as_view()) {
                return Ok(None);
            }
            drop(piece);
            Ok(Some(if rules.is_empty() {
                contracted
            } else {
                Self::edge_substitute(contracted.as_view(), rules)?
            }))
        };
        let batch_limit = uv_stream_batch_bytes();
        let mut batch = streamed::SumAccumulator::default();
        let (mut batch_bytes, mut emitted, mut pieces, mut batches) =
            (0usize, 0usize, 0usize, 0usize);
        let mut digits = vec![0usize; choices.len()];
        'pieces: loop {
            let Some(mapped) = contract_piece(&digits)? else {
                if pieces == 0 {
                    eprintln!("UV_STREAM declined=dummy loops={}", self.region.loops);
                    return Ok(false);
                }
                return Err(eyre!(
                    "a UV stream piece introduced a dummy index after {pieces} pieces"
                ));
            };
            let bytes = mapped.as_view().get_byte_size();
            emitted += bytes;
            batch_bytes += bytes;
            pieces += 1;
            batch.push(mapped);
            if batch_bytes >= batch_limit {
                sink(std::mem::take(&mut batch).finish())?;
                batch_bytes = 0;
                batches += 1;
            }
            let mut k = 0;
            loop {
                if k == digits.len() {
                    break 'pieces;
                }
                digits[k] += 1;
                if digits[k] < choices[k].len() {
                    break;
                }
                digits[k] = 0;
                k += 1;
            }
        }
        if batch_bytes > 0 || batches == 0 {
            sink(batch.finish())?;
            batches += 1;
        }
        eprintln!(
            "UV_STREAM pieces={pieces} batches={batches} combos={combos} in_bytes={} emitted_bytes={emitted} seconds={:.1} loops={}",
            input.get_byte_size(),
            started.elapsed().as_secs_f64(),
            self.region.loops
        );
        Ok(true)
    }

    pub(super) fn simplify(expression: &Atom) -> Result<Atom> {
        debug_tags!(#uv, #integrated, #rstar, #trace;
            stage = "rstar_tensor_input",
            log.expression = expression,
            "Preparing an explicit R* expression for native tensor algebra"
        );
        Self::simplify_view(expression.as_view())
    }

    /// [`Self::simplify`] summand by summand: the simplification acts on
    /// every summand alone, and a normalized sum is canonical. A large sum
    /// is simplified in chunks of summands and added up once, unless a chunk
    /// introduces a dummy index, which makes the whole sum be simplified.
    pub(super) fn simplify_summands(expression: AtomView<'_>) -> Result<Atom> {
        let limit = streamed::piece_limit();
        if expression.get_byte_size() < limit || !matches!(expression, AtomView::Add(_)) {
            return Self::simplify_view(expression);
        }
        let mut accumulated = streamed::SumAccumulator::default();
        let mut introduced = false;
        let outcome = streamed::for_each_summand_chunk(expression, limit, &mut |chunk| {
            let simplified = Self::simplify_view(chunk)?;
            if streamed::introduces_dummies(chunk, simplified.as_view()) {
                introduced = true;
                return Err(eyre!("a simplification introduced a dummy index"));
            }
            accumulated.push(simplified);
            Ok(())
        });
        let simplified = match outcome {
            Ok(()) => accumulated.finish(),
            Err(_) if introduced => return Self::simplify_view(expression),
            Err(error) => return Err(error),
        };
        if streamed::check_streamed(expression) {
            let whole = Self::simplify_view(expression)?;
            streamed::report_check("rstar_simplify", expression, &simplified, &whole);
        }
        Ok(simplified)
    }

    fn simplify_view(expression: AtomView<'_>) -> Result<Atom> {
        Ok(Self::simplify_view_certified(expression)?.0)
    }

    /// [`Self::simplify_view`], also returning whether idenso certified its
    /// result a closed scalar: no open slot, no contraction or identity
    /// candidate left. The flag is the producer fact cached on the tensor
    /// that `simplify_algebra(..).to_dots()` returns, read before the uncook
    /// (which leaves a plain Atom without facts); it is never computed by a
    /// scan, so an uncertified result reports `false`.
    pub(super) fn simplify_view_certified(expression: AtomView<'_>) -> Result<(Atom, bool)> {
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        // As in the ordinary R simplifier, retain open color tensors here.
        // Reduce color identities after the quotient has closed their indices.
        // Leave trace/chain powers intact for the same reason as finish_tensor:
        // their internal spinor sums must remain independent between copies.
        // The certificate accessors are on the indexed type (DESIGN Addendum
        // A(3)): no conversion is needed to read them.
        let simplified = SymbolicTensor::infer_indexed(cooking.try_cook(expression)?)?
            .simplify_algebra(&AlgebraSettings {
                gamma: Some(GammaSimplifySettings::canonical()),
                epsilon: true,
                // `IDENSO_EDGE_OUTPUT=dots`: the frontier emits the dot notation itself.
                contract: if idenso::edge_output::enabled("dots") {
                    idenso::tensor::AlgebraContraction::Dots
                } else {
                    Default::default()
                },
                ..Default::default()
            })?;
        require_complete_reduction(simplified.reduction_status(), "simplify_view")?;
        let simplified = simplified.to_dots()?;
        let certified = simplified.is_certified_closed_scalar();
        Ok((cooking.uncook(simplified.expression().as_view()), certified))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        finalized_runtime_dot, graph::parse::IntoFinalizedRuntimeGraph,
        initialisation::test_initialise, utils::load_generic_model, uv::rstar::RStarPlan,
    };
    use crate::uv::approx::integrated::to_vakint_integrand;
    use vakint::symbols::S;

    #[test]
    fn simplify_powered_dirac_trace_preserves_open_color_tensor() -> Result<()> {
        use crate::numerator::aind::Aind;
        use idenso::{
            IndexTooling,
            representations::{Bispinor, ColorAdjoint, ColorAntiFundamental, ColorFundamental},
        };
        use spenso::structure::slot::{DummyAind, ParseableAind};

        test_initialise()?;
        let mink = Minkowski {}.new_rep(GS.dim);
        let mu = mink.to_symbolic([Aind::new_dummy().to_atom()]);
        let nu = mink.to_symbolic([Aind::new_dummy().to_atom()]);
        let trace = spenso::trace!(
            Bispinor {}.new_rep(4).to_symbolic([]),
            idenso::gamma!(&mu),
            idenso::gamma!(&nu)
        );
        let spectator = idenso::color_t!(
            ColorAdjoint {}
                .new_rep(8)
                .to_symbolic([Aind::Hedge(70, 1).to_atom()]),
            ColorFundamental {}
                .new_rep(3)
                .to_symbolic([Aind::Hedge(71, 1).to_atom()]),
            ColorAntiFundamental {}
                .new_rep(3)
                .to_symbolic([Aind::Hedge(72, 1).to_atom()])
        );
        let source = trace.pow(2) * &spectator;
        let reduced = RStarIntegrand::simplify(&source)?;
        assert!(!reduced.has_repeated_lorentz_indices());
        // The early Taylor boundary retains symbolic D and the open color
        // generator; only its two independent Dirac traces are evaluated.
        let expected = Atom::num(16) * Atom::var(GS.dim) * spectator;
        super::super::tests::assert_same_counterterm(&reduced, &expected)?;
        Ok(())
    }

    #[test]
    fn finish_tensor_two_traces_contract_shared_lorentz_indices_before_poles() -> Result<()> {
        use crate::numerator::aind::Aind;
        use idenso::{IndexTooling, representations::Bispinor};
        use spenso::structure::slot::{DummyAind, ParseableAind};

        test_initialise()?;
        let epsilon = Atom::var(GS.dim_epsilon);
        let mink = Minkowski {}.new_rep(GS.dim);
        let spin = Bispinor {}.new_rep(4);
        let ports: [_; 4] =
            std::array::from_fn(|i| spin.to_symbolic([Aind::Hedge((i + 3) as u16, 1).to_atom()]));
        let mu = mink.to_symbolic([Aind::new_dummy().to_atom()]);
        let nu = mink.to_symbolic([Aind::new_dummy().to_atom()]);
        let gamma =
            |a: &Atom, b: &Atom, index: &Atom| function!(idenso::dirac::AGS.gamma, a, b, index);
        let source = gamma(&ports[0], &ports[1], &mu)
            * gamma(&ports[1], &ports[0], &nu)
            * gamma(&ports[2], &ports[3], &mu)
            * gamma(&ports[3], &ports[2], &nu)
            / epsilon.pow(2);
        let reduced = RStarIntegrand::finish_tensor(source, 9954)?;
        assert!(!reduced.has_repeated_lorentz_indices());
        let poles = reduced.series(GS.dim_epsilon, 0, -1)?.to_atom();
        let expected = Atom::num(64) / epsilon.pow(2) - Atom::num(32) / epsilon;
        super::super::tests::assert_same_counterterm(&poles, &expected)?;
        Ok(())
    }

    #[test]
    fn finish_tensor_reduces_clifford_words_before_caller_poles() -> Result<()> {
        use crate::numerator::aind::Aind;
        use idenso::representations::Bispinor;
        use spenso::structure::slot::{DummyAind, ParseableAind};

        test_initialise()?;
        let epsilon = Atom::var(GS.dim_epsilon);
        let mink = Minkowski {}.new_rep(GS.dim);
        let spin = Bispinor {}.new_rep(4);
        let a = spin.to_symbolic([Aind::Hedge(3, 1).to_atom()]);
        let b = spin.to_symbolic([Aind::Hedge(4, 1).to_atom()]);
        let mu = mink.to_symbolic([Aind::new_dummy().to_atom()]);
        let momentum = function!(GS.emr_mom, 7, mink.to_symbolic([]));
        let gamma = |argument: &Atom| {
            function!(
                idenso::dirac::AGS.gamma,
                SPENSO_TAG.chain_in,
                SPENSO_TAG.chain_out,
                argument
            )
        };
        let word = spenso::chain!(&a, &b, gamma(&mu), gamma(&momentum), gamma(&mu));
        let source = word / epsilon.pow(2);
        let actual = RStarIntegrand::finish_tensor(source, 9951)?
            .series(GS.dim_epsilon, 0, -1)?
            .to_atom();
        let expected = (Atom::num(-2) + Atom::num(2) * &epsilon)
            * function!(idenso::dirac::AGS.gamma, &a, &b, &momentum)
            / epsilon.pow(2);
        super::super::tests::assert_same_counterterm(&actual, &expected)?;
        Ok(())
    }

    #[test]
    fn finish_tensor_preserves_external_scalar_denominators() -> Result<()> {
        use crate::uv::rstar::tests::assert_same_counterterm;

        test_initialise()?;
        let minkowski = Minkowski {}.new_rep(GS.dim);
        let mu = minkowski.to_symbolic([Atom::var(symbol!("rstar_scalar_exit::mu"))]);
        let nu = minkowski.to_symbolic([Atom::var(symbol!("rstar_scalar_exit::nu"))]);
        let spectator = function!(ETS.metric, &mu, &nu);
        let source = |a, b| function!(S.dot, function!(S.p, a), function!(S.p, b));
        let restored = |a, b| {
            function!(
                SPENSO_TAG.dot,
                function!(GS.emr_mom, a, minkowski.to_symbolic([])),
                function!(GS.emr_mom, b, minkowski.to_symbolic([]))
            )
        };
        // Cover a diagonal denominator, a mixed external invariant and a
        // reciprocal polynomial, with a retained open tensor boundary.
        for (input, expected) in [
            (source(0, 0).pow(-1), restored(0, 0).pow(-1)),
            (source(0, 1).pow(-2), restored(0, 1).pow(-2)),
            (
                (source(0, 0) + source(0, 1)).pow(-2),
                (restored(0, 0) + restored(0, 1)).pow(-2),
            ),
        ] {
            let actual = RStarIntegrand::finish_tensor(input * &spectator, 9911)?;
            assert_same_counterterm(&actual, &(expected * &spectator))?;
        }
        // Scalar restoration must not conceal unsupported inverse tensors
        // or an inverse product carrying unintegrated loop momentum.
        for invalid in [
            function!(S.p, 0, 77).pow(-1),
            function!(S.dot, function!(S.k, 1), function!(S.p, 0)).pow(-1),
        ] {
            assert!(RStarIntegrand::finish_tensor(invalid, 9912).is_err());
        }
        Ok(())
    }

    /// The record route's finish (lane-stages/cr2, INBOX 185/190): a closed
    /// value has its notation restored as finish_tensor restores it (the
    /// external scalar denominators stay compact), and a value holding
    /// something to contract is refused, not folded.
    #[test]
    fn finish_record_value_restores_notation_and_refuses_what_it_would_fold() -> Result<()> {
        use crate::uv::rstar::tests::assert_same_counterterm;

        test_initialise()?;
        let minkowski = Minkowski {}.new_rep(GS.dim);
        let mu = minkowski.to_symbolic([Atom::var(symbol!("rstar_scalar_exit::mu"))]);
        let nu = minkowski.to_symbolic([Atom::var(symbol!("rstar_scalar_exit::nu"))]);
        let spectator = function!(ETS.metric, &mu, &nu);
        let source = |a, b| function!(S.dot, function!(S.p, a), function!(S.p, b));
        for input in [
            source(0, 0).pow(-1),
            source(0, 1).pow(-2),
            (source(0, 0) + source(0, 1)).pow(-2),
        ] {
            let expected = RStarIntegrand::finish_tensor(input.clone() * &spectator, 9921)?;
            let actual = RStarIntegrand::finish_record_value(input * &spectator, 9922)?;
            assert_same_counterterm(&actual, &expected)?;
        }
        let alpha = minkowski.to_symbolic([Atom::var(symbol!("rstar_scalar_exit::alpha"))]);
        for invalid in [
            function!(S.p, 0, 77).pow(-1),
            function!(S.dot, function!(S.k, 1), function!(S.p, 0)).pow(-1),
            // a metric of vakint's notation on a caller tensor's index: a fold
            function!(S.g, Atom::var(symbol!("rstar_scalar_exit::alpha")), Atom::var(symbol!("rstar_scalar_exit::mu")))
                * function!(ETS.metric, &alpha, &nu),
        ] {
            assert!(RStarIntegrand::finish_record_value(invalid, 9923).is_err());
        }
        Ok(())
    }

    #[test]
    fn quadratic_gluon_hard_preparation_has_no_uv_pole_at_fixed_mass() -> Result<()> {
        use crate::uv::rstar::tests::{gluon_self_energy, parallel_pair, settings};

        test_initialise()?;
        let model = load_generic_model("sm");
        let graph =
            gluon_self_energy(&model, 2, 4, "V_36", |graph| parallel_pair(graph).is_some())?;
        let bubble = parallel_pair(&graph).unwrap();
        let settings = settings();
        let vakint = Vakint::new()?;
        let marked = bubble[0];
        let plan = RStarPlan::new(&graph, &model, marked, &settings)?;
        let correction = plan
            .ir
            .iter()
            .find(|correction| correction.taylor_order == 2 && graph.n_loops(&correction.hard) == 1)
            .ok_or_else(|| eyre!("fixture has no quadratic one-loop hard component"))?;
        let bare = correction
            .preparation
            .iter()
            .find(|term| term.counterterms.is_empty())
            .ok_or_else(|| eyre!("hard preparation is missing its bare term"))?;
        let mass_squared = symbol!("rstar_fixed_hard_mass_squared"; Scalar);
        let children = plan.evaluate_uv_children(
            &graph,
            &model,
            &Atom::var(mass_squared).sqrt(),
            &vakint,
            &settings,
        )?;
        let hard = RStarIntegrand::new(
            &graph,
            &model,
            &bare.remainder,
            &[],
            marked,
            Atom::var(mass_squared),
        )?;
        let polynomial = hard.taylor(correction.taylor_order as usize)?;
        let input = to_vakint_integrand(
            &polynomial,
            &hard.graph.underlying,
            &hard.region.remaining,
            &hard.graph.empty_subgraph::<SuBitGraph>(),
            &settings.vakint,
            false,
        )?;
        let mut integration_settings = settings.vakint.true_settings();
        integration_settings.number_of_terms_in_epsilon_expansion = 4;
        let integrated = RStarIntegrand::finish_tensor(
            integrate_single_mass(&vakint, &integration_settings, &input)?,
            9851,
        )?;
        let counterterm = children
            .get(&correction.hard)
            .ok_or_else(|| eyre!("hard component has no completed massive UV counterterm"))?;
        let prepared = RStarIntegrand::finish_tensor(&integrated + counterterm, 9852)?;
        let poles = prepared.series(GS.dim_epsilon, 0, -1)?.to_atom();
        debug_tags!(#uv, #integrated, #rstar, #trace;
            stage = "rstar_fixed_mass_hard_preparation",
            log.bare = integrated,
            log.counterterm = counterterm,
            log.poles = poles,
            "Checking hard preparation before any quotient UV map or outer Taylor operation"
        );
        assert!(
            poles.together().is_zero(),
            "fixed-mass hard preparation retained UV poles: {poles}"
        );
        Ok(())
    }

    /// Hard Taylor before contraction against the contracted reference, on
    /// every hard preparation term of gluonic two- and three-loop graphs,
    /// bare and with completed counterterm insertions, at every order up to
    /// the one the plan uses.
    #[test]
    fn hard_taylor_before_contraction_matches_the_contracted_path() -> Result<()> {
        use crate::uv::rstar::tests::{gluon_self_energy, parallel_pair, settings};

        test_initialise()?;
        let model = load_generic_model("sm");
        let settings = settings();
        let vakint = Vakint::new()?;
        let mass_squared = symbol!("rstar_hard_check_mass_squared"; Scalar);
        let graphs = [
            gluon_self_energy(&model, 2, 4, "V_36", |graph| parallel_pair(graph).is_some())?,
            gluon_self_energy(&model, 3, 6, "V_36", |graph| parallel_pair(graph).is_some())?,
        ];
        let mut compared = 0;
        let mut with_insertions = 0;
        for graph in &graphs {
            let marked = parallel_pair(graph).unwrap()[0];
            let plan = RStarPlan::new(graph, &model, marked, &settings)?;
            let children = plan.evaluate_uv_children(
                graph,
                &model,
                &Atom::var(mass_squared).sqrt(),
                &vakint,
                &settings,
            )?;
            for correction in &plan.ir {
                for term in &correction.preparation {
                    if term.remainder.is_scaleless(graph, plan.marked_edge) {
                        continue;
                    }
                    let Some(insertions) = term
                        .counterterms
                        .iter()
                        .map(|child| children.get(&child.argument.support).cloned())
                        .collect::<Option<Vec<_>>>()
                    else {
                        continue;
                    };
                    let hard = RStarIntegrand::new(
                        graph,
                        &model,
                        &term.remainder,
                        &insertions,
                        plan.marked_edge,
                        Atom::var(mass_squared),
                    )?;
                    for degree in 0..=correction.taylor_order as usize {
                        let new = hard.taylor(degree)?;
                        let old = hard.taylor_contracted(degree)?;
                        assert!(
                            (&new - &old).expand().is_zero(),
                            "hard Taylor order {degree} differs:\nnew: {new}\nold: {old}"
                        );
                        compared += 1;
                    }
                    with_insertions += usize::from(!insertions.is_empty());
                }
            }
        }
        assert!(
            compared > 0 && with_insertions > 0,
            "{compared} {with_insertions}"
        );
        Ok(())
    }

    #[test]
    fn hard_taylor_preserves_the_single_mass_squared_in_the_existing_bridge() -> Result<()> {
        test_initialise()?;
        let model = load_generic_model("scalars");
        let mut graph: Graph = finalized_runtime_dot!(
            digraph bubble {
                graph [projector=1];
                node [num=1];
                edge [particle="scalar_1" num=1];
                e [style=invis];
                e -> A:0 [id=2 sink="{ufo_order:0}"];
                B:1 -> e [id=3 source="{ufo_order:0}"];
                A -> B [id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
                A -> B [id=1 lmb_id=0 source="{ufo_order:2}" sink="{ufo_order:2}"];
            }, &model
        )?;
        let edges = graph
            .iter_edges()
            .map(|(_, edge, _)| edge)
            .collect::<Vec<_>>();
        for edge in edges {
            graph.underlying[edge].particle =
                graph[edge].particle.clone().override_mass(Some(Atom::Zero));
        }
        let settings = UVgenerationSettings::default();
        let marked = EdgeIndex::from(0);
        let plan = RStarPlan::new(&graph, &model, marked, &settings)?;
        let mass_squared = symbol!("rstar_bridge_mass_squared");
        let input = RStarIntegrand::new(
            &graph,
            &model,
            &plan.ordinary_uv[0].remainder,
            &[],
            marked,
            Atom::var(mass_squared),
        )?;
        assert!(!input.soft_edges().is_empty());
        // A positive Taylor order differentiates shifted Lorentz products.
        // Its parameter must be scalar so it factors out of those products
        // before Symbolica computes the series.
        let quadratic = input.taylor(2)?;
        assert!(input.soft_edges().iter().any(|edge| {
            quadratic
                .replace(function!(GS.emr_mom, usize::from(*edge), W_.x___))
                .match_iter()
                .next()
                .is_some()
        }));
        let hard = input.taylor(0)?;
        for edge in input.soft_edges() {
            assert!(
                hard.replace(function!(GS.emr_mom, usize::from(*edge), W_.x___))
                    .match_iter()
                    .next()
                    .is_none()
            );
        }
        let converted = to_vakint_integrand(
            &hard,
            &input.graph.underlying,
            &input.region.remaining,
            &input.graph.empty_subgraph::<SuBitGraph>(),
            &settings.vakint,
            false,
        )?;
        assert_eq!(converted.0.len(), 1);
        let mut masses = BTreeSet::new();
        converted.0[0].integral.visitor(&mut |part| {
            if let AtomView::Fun(prop) = part
                && prop.get_symbol() == S.prop
            {
                masses.insert(prop.get(3).to_owned());
                return false;
            }
            true
        });
        assert_eq!(
            masses,
            BTreeSet::from([Atom::Zero, Atom::var(mass_squared)])
        );
        // Boundary sources are retained individually, including the edge that
        // is dependent in the internal momentum routing. They must never be
        // replaced by the zero signatures of an internal-subgraph basis.
        for edge in input.soft_edges() {
            let vector = function!(
                GS.emr_mom,
                usize::from(*edge),
                Minkowski {}.new_rep(GS.dim).to_symbolic([])
            );
            let factor = function!(SPENSO_TAG.dot, &vector, &vector);
            let mut decorated = graph.clone();
            decorated.underlying[marked].num = crate::graph::Autogen::explicit(factor.clone());
            let preserved = RStarIntegrand::new(
                &decorated,
                &model,
                &input.region,
                &[],
                marked,
                Atom::var(mass_squared),
            )?;
            assert!(
                (preserved.expression()? - input.expression()? * &factor)
                    .together()
                    .is_zero()
            );
        }
        Ok(())
    }

    #[test]
    fn tensor_finish_restores_dots_and_regulates_only_scalar_dimension() -> Result<()> {
        test_initialise()?;
        let raw = function!(S.dot, function!(S.p, 7), function!(S.p, 7)) * function!(S.g, 1, 1);
        let actual = RStarIntegrand::simplify(&RStarIntegrand::finish_tensor(raw, 543)?)?;
        let vector = function!(GS.emr_mom, 7, Minkowski {}.new_rep(GS.dim).to_symbolic([]));
        let expected = (Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon))
            * function!(SPENSO_TAG.dot, &vector, &vector);
        assert!(
            (actual - expected).expand().is_zero(),
            "Vakint spectators must retain the original native Lorentz representation"
        );
        Ok(())
    }

    #[test]
    fn physical_remainder_preserves_scale_and_promotes_insertion_poles() -> Result<()> {
        use crate::numerator::aind::Aind;
        use spenso::structure::slot::ParseableAind;

        test_initialise()?;
        let model = load_generic_model("scalars");
        let mut graph: Graph = finalized_runtime_dot!(
            digraph bubble {
                graph [projector=1];
                node [num=1];
                edge [particle="scalar_1" num=1];
                e [style=invis];
                e -> A:0 [id=2 sink="{ufo_order:0}"];
                B:1 -> e [id=3 source="{ufo_order:0}"];
                A -> B [id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
                A -> B [id=1 lmb_id=0 source="{ufo_order:2}" sink="{ufo_order:2}"];
            }, &model
        )?;
        let edges = graph
            .iter_edges()
            .map(|(_, edge, _)| edge)
            .collect::<Vec<_>>();
        for edge in edges {
            graph.underlying[edge].particle =
                graph[edge].particle.clone().override_mass(Some(Atom::Zero));
        }
        let settings = super::super::tests::settings();
        let marked = EdgeIndex::from(0);
        let plan = RStarPlan::new(&graph, &model, marked, &settings)?;
        let mut input = RStarIntegrand::new(
            &graph,
            &model,
            &plan.ordinary_uv[0].remainder,
            &[],
            marked,
            Atom::Zero,
        )?;
        let epsilon = Atom::var(GS.dim_epsilon);
        *input.expression_mut()? /= epsilon.pow(2);
        let mut integration = settings.vakint.true_settings();
        integration.integral_normalization_factor = vakint::LoopNormalizationFactor::GScheme;
        integration.number_of_terms_in_epsilon_expansion = 1;
        let vakint = Vakint::new()?;
        let actual = input.integrate_physical(&vakint, &settings, &integration, 5431)?;
        let actual = super::super::tests::canonical_tensor(&actual)?;
        let external = function!(
            GS.emr_mom,
            usize::from(input.soft_edges[0]),
            Minkowski {}.new_rep(GS.dim).to_symbolic([])
        );
        let logarithm = function!(
            Symbol::LOG,
            -function!(SPENSO_TAG.dot, &external, &external) / Atom::var(GS.mu_r_sq)
        );
        let expected = epsilon.pow(-3) - &logarithm / epsilon.pow(2)
            + logarithm.pow(2) / (Atom::num(2) * &epsilon);
        assert!(
            (&actual - &expected).expand().is_zero(),
            "physical remainders must retain scale logarithms and positive orders promoted by poles: actual={actual}, expected={expected}"
        );
        // A scalar loop-external product can be restored as a compact metric
        // by finish_tensor. It must reach Forcer as a dot, while an open
        // Lorentz metric and a reciprocal external invariant stay spectators.
        let left = Minkowski {}
            .new_rep(GS.dim)
            .to_symbolic([Aind::Hedge(87, 0).to_atom()]);
        let right = Minkowski {}
            .new_rep(GS.dim)
            .to_symbolic([Aind::Hedge(88, 0).to_atom()]);
        let metric = function!(ETS.metric, &left, &right);
        let loop_momentum = function!(
            GS.emr_mom,
            usize::from(input.basis.loop_edges.raw[0]),
            Minkowski {}.new_rep(GS.dim).to_symbolic([])
        );
        let original = input.expression()?.clone();
        *input.expression_mut()? *= function!(SPENSO_TAG.dot, &loop_momentum, &external)
            / function!(SPENSO_TAG.dot, &external, &external)
            * &metric;
        let actual_scalar = input.integrate_physical(&vakint, &settings, &integration, 5433)?;
        let actual_scalar = super::super::tests::canonical_tensor(&actual_scalar)?;
        let expected_scalar = &expected * metric / Atom::num(2);
        assert!(
            (&actual_scalar - &expected_scalar).expand().is_zero(),
            "physical scalar products and their tensor spectators must survive ingress: actual={actual_scalar}, expected={expected_scalar}"
        );
        *input.expression_mut()? = original;
        // A vacuum projector would wrongly discard this odd loop tensor.
        // With the physical external momentum, symmetry of the two lines
        // instead gives integral k^mu = p^mu/2 times the scalar bubble.
        let slot = Minkowski {}
            .new_rep(GS.dim)
            .to_symbolic([Aind::Hedge(86, 0).to_atom()]);
        let loop_vector = function!(
            GS.emr_mom,
            usize::from(input.basis.loop_edges.raw[0]),
            &slot
        );
        *input.expression_mut()? *= loop_vector;
        let actual_tensor = input.integrate_physical(&vakint, &settings, &integration, 5432)?;
        let actual_tensor = super::super::tests::canonical_tensor(&actual_tensor)?;
        let expected_tensor = expected
            * function!(GS.emr_mom, usize::from(input.soft_edges[0]), &slot)
            / Atom::num(2);
        assert!(
            (&actual_tensor - &expected_tensor).expand().is_zero(),
            "the physical tensor projector must retain the external direction: actual={actual_tensor}, expected={expected_tensor}"
        );
        Ok(())
    }
}

/// The edge-basis renames ([`rename_edge_basis`], [`rename_kept_edges`]) with
/// and without `flatten` (`IDENSO_EDGE_OUTPUT=flatten`).
#[cfg(test)]
mod edge_rename_tests {
    use std::collections::{BTreeMap, BTreeSet};

    use symbolica::{
        atom::{Atom, AtomCore, AtomView},
        function, symbol,
    };

    use super::{
        EDGE_BASIS_OFFSET, EDGE_OFFSET, flat_combination, rename_edge_basis, rename_kept_edges,
    };
    use crate::utils::GS;

    type Combinations = BTreeMap<Vec<(i64, Atom)>, i64>;

    /// `Q(edge, slot)`.
    fn q(edge: i64, slot: &str) -> Atom {
        function!(GS.emr_mom, Atom::num(edge), Atom::var(symbol!(slot)))
    }

    fn mu() -> &'static str {
        "edge_rename_test::mu"
    }

    fn nu() -> &'static str {
        "edge_rename_test::nu"
    }

    fn renamed(expression: &Atom, flatten: bool) -> (Atom, Combinations) {
        let mut combinations = Combinations::new();
        let renamed = rename_edge_basis(expression, flatten, &mut combinations);
        (renamed, combinations)
    }

    fn combination(terms: &[(i64, i64)], id: i64) -> Combinations {
        let key = terms
            .iter()
            .map(|(edge, c)| (*edge, Atom::num(*c)))
            .collect();
        BTreeMap::from([(key, id)])
    }

    /// `x - (y)` with `y` a sum stays nested (no automatic distribution).
    fn is_nested(expression: &Atom) -> bool {
        let AtomView::Add(sum) = expression.as_view() else {
            return false;
        };
        sum.iter().any(|term| matches!(term, AtomView::Mul(_)))
    }

    #[test]
    fn flatten_renames_a_nested_combination_as_one_vector() {
        // Q(2,μ) - (Q(2,μ) + Q(3,μ) - Q(6,μ)) = Q(6,μ) - Q(3,μ).
        let nested = q(2, mu()) - (q(2, mu()) + q(3, mu()) - q(6, mu()));
        assert!(is_nested(&nested), "{nested}");
        let (flat, flat_combinations) = renamed(&nested, true);
        assert_eq!(flat, q(EDGE_BASIS_OFFSET, mu()));
        assert_eq!(
            flat_combinations,
            combination(&[(3, -1), (6, 1)], EDGE_BASIS_OFFSET)
        );
        // Unset: only the inner sum is renamed, the outer one stays.
        let (inner, inner_combinations) = renamed(&nested, false);
        assert_eq!(inner, q(2, mu()) - q(EDGE_BASIS_OFFSET, mu()));
        assert_eq!(
            inner_combinations,
            combination(&[(2, 1), (3, 1), (6, -1)], EDGE_BASIS_OFFSET)
        );
        // Both are the same vector once the combinations are put back.
        for (renamed, combinations) in [(flat, flat_combinations), (inner, inner_combinations)] {
            let (terms, id) = combinations.into_iter().next().unwrap();
            let image = Atom::add_many(
                terms
                    .iter()
                    .map(|(edge, c)| c * q(*edge, mu()))
                    .collect::<Vec<_>>()
                    .iter(),
            );
            let back = renamed.replace(q(id, mu())).with(image);
            assert!((&back - &nested).expand().is_zero(), "{back}");
        }
    }

    #[test]
    fn flatten_cancellation_leaves_one_term_or_zero() {
        // Q(2,μ) - (Q(2,μ) - 2 Q(3,μ)) = 2 Q(3,μ): one term, no combination.
        let single = q(2, mu()) - (q(2, mu()) - Atom::num(2) * q(3, mu()));
        assert!(is_nested(&single), "{single}");
        let (flat, combinations) = renamed(&single, true);
        assert_eq!(flat, Atom::num(2) * q(3, mu()));
        assert!(combinations.is_empty());
        let (inner, combinations) = renamed(&single, false);
        assert_eq!(inner, q(2, mu()) - q(EDGE_BASIS_OFFSET, mu()));
        assert_eq!(
            combinations,
            combination(&[(2, 1), (3, -2)], EDGE_BASIS_OFFSET)
        );

        // Q(2,μ) + Q(3,μ) - (Q(2,μ) + Q(3,μ)) = 0.
        let zero = q(2, mu()) + q(3, mu()) - (q(2, mu()) + q(3, mu()));
        assert!(is_nested(&zero), "{zero}");
        let (flat, combinations) = renamed(&zero, true);
        assert!(flat.is_zero(), "{flat}");
        assert!(combinations.is_empty());
        // Inside a product the cancelled slot makes the product zero.
        let product = function!(symbol!("edge_rename_test::f"), q(4, nu())) * &zero;
        let (flat, combinations) = renamed(&product, true);
        assert!(flat.is_zero(), "{flat}");
        assert!(combinations.is_empty());
    }

    #[test]
    fn flatten_with_mixed_tails_falls_back_to_the_inner_rename() {
        // Q(2,ν) - (Q(3,μ) + Q(4,μ)): the expanded sum has two tails, so the
        // outer sum is not renamed and the inner one is, as without flatten.
        let mixed = q(2, nu()) - (q(3, mu()) + q(4, mu()));
        assert!(is_nested(&mixed), "{mixed}");
        let with = renamed(&mixed, true);
        let without = renamed(&mixed, false);
        assert_eq!(with.0, q(2, nu()) - q(EDGE_BASIS_OFFSET, mu()));
        assert_eq!(with.1, combination(&[(3, 1), (4, 1)], EDGE_BASIS_OFFSET));
        assert_eq!(with, without);
    }

    #[test]
    fn flatten_rejects_a_non_numeric_coefficient() {
        let vector =
            |leaf: AtomView<'_>| matches!(leaf, AtomView::Fun(f) if f.get_symbol() == GS.emr_mom);
        let x = Atom::var(symbol!("edge_rename_test::x"));
        // Q(2,μ) + x (Q(2,μ) + Q(3,μ)) is not a numeric combination of vectors.
        let symbolic = q(2, mu()) + &x * (q(2, mu()) + q(3, mu()));
        assert!(is_nested(&symbolic), "{symbolic}");
        assert_eq!(flat_combination(symbolic.as_view(), true, &vector), None);
        let with = renamed(&symbolic, true);
        assert_eq!(with.0, q(2, mu()) + &x * q(EDGE_BASIS_OFFSET, mu()));
        assert_eq!(with.1, combination(&[(2, 1), (3, 1)], EDGE_BASIS_OFFSET));
        assert_eq!(with, renamed(&symbolic, false));
        // The numeric multiple is flattened; without the flag nothing is.
        let numeric = q(2, mu()) + Atom::num(3) * (q(2, mu()) + q(3, mu()));
        assert_eq!(
            flat_combination(numeric.as_view(), true, &vector),
            Some(Atom::num(4) * q(2, mu()) + Atom::num(3) * q(3, mu()))
        );
        assert_eq!(flat_combination(numeric.as_view(), false, &vector), None);
        // A sum of vectors only is not nested: nothing to flatten.
        let plain = q(2, mu()) + q(3, mu());
        assert_eq!(flat_combination(plain.as_view(), true, &vector), None);
    }

    #[test]
    fn kept_edges_rename_flattens_numerators_and_leaves_denominators() {
        let loop_edges = BTreeSet::from([2, 3, 6]);
        let nested = |slot| q(2, slot) - (q(2, slot) + q(3, slot) - q(6, slot));
        // A denominator holding a renamable (and a nested) combination.
        let den = function!(
            GS.den,
            Atom::num(7),
            q(3, mu()) + q(6, mu()),
            nested(mu()),
            Atom::num(0)
        );
        let expression = &den * nested(nu()) * (q(2, nu()) + q(3, nu()) + q(9, nu()));
        for flatten in [true, false] {
            let mut combinations = Combinations::new();
            let renamed = rename_kept_edges(&expression, &loop_edges, flatten, &mut combinations);
            let key = |terms: &[(i64, i64)]| -> Vec<(i64, Atom)> {
                terms
                    .iter()
                    .map(|(edge, c)| (*edge, Atom::num(*c)))
                    .collect()
            };
            // With flatten -Q(3,ν) + Q(6,ν) is one kept vector; without, only
            // the inner Q(2) + Q(3) - Q(6) is, and the outer Q(2) stays.
            let first_key = if flatten {
                key(&[(3, -1), (6, 1)])
            } else {
                key(&[(2, 1), (3, 1), (6, -1)])
            };
            let second_key = key(&[(2, 1), (3, 1)]);
            assert_eq!(
                combinations.keys().cloned().collect::<BTreeSet<_>>(),
                BTreeSet::from([first_key.clone(), second_key.clone()]),
                "flatten={flatten}"
            );
            let mut ids = combinations.values().copied().collect::<Vec<_>>();
            ids.sort();
            assert_eq!(ids, vec![EDGE_OFFSET, EDGE_OFFSET + 1]);
            let first = q(combinations[&first_key], nu());
            let first = if flatten { first } else { q(2, nu()) - first };
            // Q(9) is not a loop edge of the component: it stays explicit.
            let second = q(9, nu()) + q(combinations[&second_key], nu());
            let expected = &den * first * second;
            assert_eq!(renamed, expected, "flatten={flatten}");
        }
    }
}

#[cfg(test)]
#[path = "truncate_tests.rs"]
mod truncate_tests;
