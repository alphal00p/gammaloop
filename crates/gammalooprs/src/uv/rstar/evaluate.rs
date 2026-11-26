//! Assemble the ordinary UV preparation and the UV form of the IR correction.

mod soft_pair;

use soft_pair::SoftLine;
pub(super) use soft_pair::soft_line_zero;

use std::{
    collections::BTreeMap,
    sync::Arc,
    time::{Duration, Instant},
};

use eyre::{Result, WrapErr, ensure, eyre};
use linnet::half_edge::{
    involution::EdgeIndex,
    subgraph::{SuBitGraph, SubSetLike},
};
use symbolica::{
    atom::{Atom, AtomCore, Symbol},
    parse, symbol,
};
use vakint::{Vakint, VakintSettings};

use crate::uv::approx::integrated::Integrated;
use crate::{
    debug_tags,
    graph::Graph,
    model::Model,
    utils::GS,
    uv::{UVgenerationSettings, UltravioletGraph, uv_graph::UVE},
};

use super::{
    ChildMass, CountertermCall, IrCorrection, IrForestTerm, MassiveUvEvaluator, RStarPlan,
    UvChildrenRoute, UvPreparationTerm,
    boundary::{self, BoundaryMode, BoundaryRequest, Built, ClosedRootNormalization},
    expression::{
        DiracBoundary, DiracKind, IntegrationTimings, RStarIntegrand, RootClosure, RootProjector,
    },
    ir_dirac::IrDiracMode,
    moments::hard_moments,
    physical::PreparedPhysicalUvTerm,
    top_mass::{self, RStarTerms, TopMassTerms},
};

/// The `(coefficient, insertion)` moments of one IR correction term's hard
/// part, whether the closed path computed them, and the cost of today's
/// path (`IR_CLOSED`, `IR_HARD_COST`).
struct TermMoments {
    moments: Vec<(Atom, Atom)>,
    use_closed: bool,
    taylor_seconds: f64,
    taylor_bytes: usize,
    project_seconds: f64,
    project_bytes: usize,
}

/// Where an IR outer integration sits: the IR correction, its preparation
/// term and the forest (messages, `IR_OUTER_BOUNDARY` lines; lane irb).
#[derive(Clone, Copy, Debug)]
struct IrOuterAt {
    correction: usize,
    term: usize,
    forest: usize,
}

#[cfg(test)]
thread_local! {
    /// Tests ([`with_supplied_probe`]): `(compared, identical)` admitted
    /// ordinary remainders rebuilt through the IR outer entry.
    static SUPPLIED_PROBE: std::cell::Cell<Option<(usize, usize)>> =
        const { std::cell::Cell::new(None) };
}

/// Tests: run `f` with every admitted ordinary remainder also built through
/// the IR outer entry on its own routed product
/// ([`boundary::build_ir_outer_boundary`]) and compared with its boundary;
/// returns `f`'s value and `(compared, identical)`.
#[cfg(test)]
pub(super) fn with_supplied_probe<T>(f: impl FnOnce() -> T) -> (T, (usize, usize)) {
    let previous = SUPPLIED_PROBE.with(|slot| slot.replace(Some((0, 0))));
    let value = f();
    let counts = SUPPLIED_PROBE.with(|slot| slot.replace(previous)).unwrap_or_default();
    (value, counts)
}

#[cfg(test)]
fn probe_supplied(
    remainder: &RStarIntegrand,
    built: &Built,
    request: &BoundaryRequest<'_>,
) -> Result<()> {
    let Some((compared, identical)) = SUPPLIED_PROBE.with(|slot| slot.get()) else {
        return Ok(());
    };
    if remainder.split_routed().is_err() {
        return Ok(());
    }
    let other =
        boundary::build_ir_outer_boundary(remainder, remainder.routed_expression(), request)?;
    let same = boundary::same_built(built, &other);
    if !same {
        eprintln!(
            "IR_OUTER_PROBE graph={} id={} differs",
            request.graph_name, request.integration_id
        );
    }
    SUPPLIED_PROBE.with(|slot| slot.set(Some((compared + 1, identical + usize::from(same)))));
    Ok(())
}

/// `GAMMALOOP_IR_HARD_KEYS` (any value): log the canonical identities of the
/// IR hard components (`IR_HARD`, `IR_HARD_PLAN`) and their costs
/// (`IR_HARD_COST`). Diagnostics only.
fn ir_hard_keys() -> bool {
    static KEYS: std::sync::LazyLock<bool> =
        std::sync::LazyLock::new(|| std::env::var_os("GAMMALOOP_IR_HARD_KEYS").is_some());
    *KEYS
}

/// `GAMMALOOP_IR_HARD_CENSUS=1|only` (diagnostics): one `IR_HARD_CENSUS`
/// line per IR correction of every R* plan evaluated; `only` also skips the
/// bare-term export of `pint6_dump` after the census. `Some(only)` when set.
fn ir_hard_census() -> Option<bool> {
    static MODE: std::sync::LazyLock<Option<bool>> = std::sync::LazyLock::new(|| {
        match std::env::var("GAMMALOOP_IR_HARD_CENSUS")
            .as_deref()
            .map(str::trim)
        {
            Ok("1") => Some(false),
            Ok("only") => Some(true),
            _ => None,
        }
    });
    *MODE
}

/// `GAMMALOOP_IR_HARD_DECLARE` (any value): one `IR_HARD_DECL` line per IR
/// hard term on today's path (diagnostics).
fn ir_hard_declare() -> bool {
    static ON: std::sync::LazyLock<bool> =
        std::sync::LazyLock::new(|| std::env::var_os("GAMMALOOP_IR_HARD_DECLARE").is_some());
    *ON
}

/// `GAMMALOOP_IR_HARD_DRYRUN` (any value): plan only. Every R* counterterm is
/// returned as zero after its `IR_HARD` lines; results are meaningless.
fn ir_hard_dryrun() -> bool {
    static DRY: std::sync::LazyLock<bool> =
        std::sync::LazyLock::new(|| std::env::var_os("GAMMALOOP_IR_HARD_DRYRUN").is_some());
    *DRY
}

impl RStarPlan {
    /// Complete every original proper-UV child and prepare its physical
    /// quotient without reducing or integrating the remaining loop tensors.
    ///
    /// The optional linear root projector acts on each complete quotient
    /// numerator exactly once. Its coefficients must be independent of the
    /// remaining loop momenta. Child Laurent products and their correlations
    /// remain inside the terms, including when an independently grouped bare
    /// amplitude vanishes. Group matching terms with [`super::PhysicalUvGroup`]
    /// and apply the final `-K` to the resulting preparation plus bare poles.
    pub fn prepare_physical_uv_terms(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        root_projector: Option<&RootProjector<'_>>,
    ) -> Result<Vec<PreparedPhysicalUvTerm>> {
        // The root remainders of these terms are integrated later, by
        // `PhysicalUvGroup::integrate`, which has no uncontracted hook: under
        // GAMMALOOP_UNCONTRACTED_NUMERATOR on / check a grouped diagram would
        // pass with no root record and no diagram ledger (review of the U7a
        // delta, zero-comparison lens, finding 1). Refused.
        let switch = super::uncontracted::switch();
        ensure!(
            switch.mode == super::uncontracted::Mode::Off,
            "{}={}: the grouped (physical UV term) preparation of {} is not supported: its root remainders bypass the uncontracted hook; run without skeleton grouping",
            super::uncontracted::VARIABLE,
            switch.mode.as_str(),
            graph.name
        );
        let evaluation = Evaluation::new(
            self,
            graph,
            model,
            vakint,
            uv_settings,
            None,
            None,
            ChildMass::Zero,
        )?;
        let started = Instant::now();
        let settings: Arc<str> = serde_json::to_string(&uv_settings.vakint)?.into();
        let terms = self
            .ordinary_uv
            .iter()
            .filter(|term| !term.counterterms.is_empty())
            .map(|term| {
                PreparedPhysicalUvTerm::new(
                    evaluation.physical_remainder(term)?,
                    model,
                    Arc::clone(&settings),
                    root_projector,
                )
            })
            .collect::<Result<Vec<_>>>()?;
        tracing::info!(
            uv = true, rstar = true, timing = true,
            stage = "rstar_prepare_physical_quotients",
            graph = %graph.name,
            prepared_quotients = terms.len(),
            proper_uv_seconds = evaluation.proper_uv_elapsed.as_secs_f64(),
            preparation_seconds = started.elapsed().as_secs_f64(),
            "Prepared original-forest physical quotients before integration"
        );
        Ok(terms)
    }

    /// Compute the local MS counterterm of a homogeneous massless graph.
    ///
    /// The result retains its open tensor indices and external edge momenta.
    /// Global graph prefactors and external projectors are not included.
    /// All proper UV maps use the existing massive R operation; only the
    /// remaining single-mass integrals use Vakint's p-integral backend. Include
    /// `forcer` in the evaluation methods for that backend.
    pub fn counterterm(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
    ) -> Result<Atom> {
        Evaluation::new_counterterm(
            self,
            graph,
            model,
            vakint,
            uv_settings,
            None,
        )?
        .counterterm()
    }

    /// [`Self::counterterm`] with the proper UV children supplied by the caller
    /// (the polynomials `evaluate_uv_children` would return for this graph and
    /// this plan, keyed by support, with the reference mass
    /// `sqrt(rstar_reference_mass_squared)` on the marked line). Lets a caller
    /// that evaluates many related graphs reuse identical children.
    pub fn counterterm_with_children(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        children: BTreeMap<SuBitGraph, Atom>,
    ) -> Result<Atom> {
        Evaluation::new(
            self,
            graph,
            model,
            vakint,
            uv_settings,
            None,
            Some(children),
            ChildMass::Reference,
        )?
        .counterterm()
    }

    /// Compute a root-projected local MS counterterm using the same R* forest.
    ///
    /// The linear projector acts on each complete outer Taylor polynomial,
    /// before its remaining vacuum tensor reduction. It is never applied to
    /// proper UV children or decorated IR quotient counterterms, whose open
    /// tensor boundaries are retained. Its coefficients must be regular in
    /// epsilon and it must not introduce loop momenta. Rational functions of
    /// external momenta are allowed when their denominators are scalar and
    /// independent of every loop momentum. These factors are spectators:
    /// the root Taylor operation has already finished.
    ///
    /// Root normalization factors such as `1/(d-1)` participate in the final
    /// Laurent projection. Scalar marker coefficients may carry several root
    /// projection channels through a single evaluation. Graph-wide prefactors
    /// remain excluded, as for [`Self::counterterm`].
    pub fn projected_counterterm(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        root_projector: &dyn Fn(&Atom) -> Result<Atom>,
    ) -> Result<Atom> {
        Evaluation::new_counterterm(
            self,
            graph,
            model,
            vakint,
            uv_settings,
            Some(root_projector),
        )?
        .counterterm()
    }

    /// IRH-DEPTH round 8b (release ruling R1): [`Self::projected_counterterm`]
    /// for a root projection that only multiplies by the scalar `factor`
    /// (no tensor action, no rerouting): given as data, it is the typed form
    /// the child route certifies (the order of `factor` at d = 4 − 2ε is its
    /// `k_projector`) and applies; the same projection as an opaque callback
    /// declines the child route.
    pub fn projected_counterterm_scalar(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        factor: &Atom,
    ) -> Result<Atom> {
        // Repair RC-S1: the callback IS the typed form (one object).
        let typed = TypedRoot::scalar(factor);
        let multiply = |tensor: &Atom| -> Result<Atom> { Ok(typed.apply(tensor)) };
        let mut evaluation = Evaluation::new(
            self,
            graph,
            model,
            vakint,
            uv_settings,
            Some(&multiply),
            None,
            ChildMass::Reference,
        )?;
        evaluation.typed_root = Some(typed.clone());
        evaluation.counterterm()
    }

    /// Local export patch: run only the ordinary-UV preparation terms of
    /// [`Self::projected_counterterm`] that carry no proper UV counterterm
    /// (the empty spinney), through the same root projector, outer Taylor
    /// expansion and single-mass integration. Proper UV children and IR
    /// corrections are not computed. Returns the number of terms integrated;
    /// the result values are discarded (meaningful only with requests skipped
    /// through `PINT6_SKIP_MIN_P_LOOPS`, for request export).
    pub fn projected_bare_terms_only(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        root_projector: &dyn Fn(&Atom) -> Result<Atom>,
    ) -> Result<usize> {
        self.bare_terms_only_with(graph, model, vakint, uv_settings, Some(root_projector))
    }

    /// As [`Self::projected_counterterm`] for a metric root projector whose
    /// momentum-free metric is applied in the root scope instead: every
    /// root-level remainder is multiplied by [`RStarIntegrand::root_closure`]
    /// together with its child insertions, so the remainder algebra contracts
    /// a closed scalar. IR quotient counterterms and proper UV children keep
    /// their open indices; IR corrections are closed after their quotient `K`.
    /// `root_normalization` then supplies only the momentum-dependent rest of
    /// the projector (normalization, rerouting, channel tags) after Taylor.
    pub fn projected_counterterm_closing_root(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        root_normalization: &dyn Fn(&Atom) -> Result<Atom>,
    ) -> Result<Atom> {
        Evaluation::new_counterterm(
            self,
            graph,
            model,
            vakint,
            uv_settings,
            Some(root_normalization),
        )?
        .closing_root()?
        .counterterm()
    }

    /// As [`Self::projected_counterterm_from_pole_part`], closing the root
    /// metric in the root scope (see [`Self::projected_counterterm_closing_root`]).
    /// `bare_poles` keep their open slots; they are closed where the metric
    /// projector applied before, after their own pole projection.
    pub fn projected_counterterm_from_pole_part_closing_root(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        bare_poles: &Atom,
        root_normalization: &dyn Fn(&Atom) -> Result<Atom>,
    ) -> Result<Atom> {
        Evaluation::new(
            self,
            graph,
            model,
            vakint,
            uv_settings,
            Some(root_normalization),
            None,
            ChildMass::Zero,
        )?
        .closing_root()?
        .counterterm_from_pole_part(bare_poles, false)
    }

    /// As [`Self::projected_counterterm_from_pole_part_closing_root`] for bare
    /// poles that are already closed: `closed_bare_poles` is the pole part of
    /// the root-closed graph (e.g. [`Self::closed_pole_part`] of an insertion
    /// surrogate, restored to this graph's frame), so it is not multiplied by
    /// this graph's root closure a second time. The physical proper-UV terms
    /// are closed as before; the root normalisation then acts on their sum.
    /// `GAMMALOOP_SURROGATE_CLOSED_ROOT=1` (see
    /// [`super::surrogate_closed_root`]).
    pub fn projected_counterterm_from_closed_pole_part_closing_root(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        closed_bare_poles: &Atom,
        root_normalization: &dyn Fn(&Atom) -> Result<Atom>,
    ) -> Result<Atom> {
        Evaluation::new(
            self,
            graph,
            model,
            vakint,
            uv_settings,
            Some(root_normalization),
            None,
            ChildMass::Zero,
        )?
        .closing_root()?
        .counterterm_from_pole_part(closed_bare_poles, true)
    }

    /// IRH-DEPTH round 8b (release ruling R1):
    /// [`Self::projected_counterterm_from_pole_part_closing_root`] with the
    /// closed metric-root normalisation also given as data (`closed_root`:
    /// the callback is `closed_root.factor · σ` on closed scalars). The data
    /// is the root projection's TYPED form: the child route certifies its
    /// scalar normalisation and applies it; with the callback alone it
    /// declines. Nothing else changes (the remainder-boundary path is not
    /// switched on by this entry point, as before).
    #[allow(clippy::too_many_arguments)]
    pub fn projected_counterterm_from_pole_part_closing_root_scalar(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        bare_poles: &Atom,
        root_normalization: &dyn Fn(&Atom) -> Result<Atom>,
        closed_root: &ClosedRootNormalization,
    ) -> Result<Atom> {
        // Repair RC-S1: ONE projection object for every term and route
        // (TypedRoot::project): the typed form on closed scalars, the
        // callback elsewhere.
        let typed = TypedRoot::on_closed_scalars(closed_root, RootClosure::Metric);
        let projection = |tensor: &Atom| typed.project(tensor, root_normalization);
        let mut evaluation = Evaluation::new(
            self,
            graph,
            model,
            vakint,
            uv_settings,
            Some(&projection),
            None,
            ChildMass::Zero,
        )?
        .closing_root()?;
        evaluation.typed_root = Some(typed.clone());
        evaluation.counterterm_from_pole_part(bare_poles, false)
    }

    /// IRH-DEPTH round 8b: [`Self::projected_counterterm_from_closed_pole_part_closing_root`]
    /// with the typed closed-root normalisation (see
    /// [`Self::projected_counterterm_from_pole_part_closing_root_scalar`]).
    #[allow(clippy::too_many_arguments)]
    pub fn projected_counterterm_from_closed_pole_part_closing_root_scalar(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        closed_bare_poles: &Atom,
        root_normalization: &dyn Fn(&Atom) -> Result<Atom>,
        closed_root: &ClosedRootNormalization,
    ) -> Result<Atom> {
        // Repair RC-S1: ONE projection object for every term and route
        // (TypedRoot::project): the typed form on closed scalars, the
        // callback elsewhere.
        let typed = TypedRoot::on_closed_scalars(closed_root, RootClosure::Metric);
        let projection = |tensor: &Atom| typed.project(tensor, root_normalization);
        let mut evaluation = Evaluation::new(
            self,
            graph,
            model,
            vakint,
            uv_settings,
            Some(&projection),
            None,
            ChildMass::Zero,
        )?
        .closing_root()?;
        evaluation.typed_root = Some(typed.clone());
        evaluation.counterterm_from_pole_part(closed_bare_poles, true)
    }

    /// Local export patch: as [`Self::projected_bare_terms_only`], closing the
    /// metric root in the root scope (see [`Self::projected_counterterm_closing_root`]).
    pub fn projected_bare_terms_only_closing_root(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        root_normalization: &dyn Fn(&Atom) -> Result<Atom>,
    ) -> Result<usize> {
        self.bare_terms_only_closing(
            graph,
            model,
            vakint,
            uv_settings,
            Some(root_normalization),
            true,
            None,
        )
    }

    /// [`Self::projected_counterterm_closing_root`] with the closed metric-root
    /// normalisation also given as data (`closed_root`: the callback is
    /// `closed_root.factor · σ` on closed scalars). With
    /// `GAMMALOOP_REMAINDER_BOUNDARY` unset this is
    /// [`Self::projected_counterterm_closing_root`]; otherwise the admitted
    /// root-scope remainders take the remainder-boundary path.
    pub fn projected_counterterm_closing_root_scalar(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        root_normalization: &dyn Fn(&Atom) -> Result<Atom>,
        closed_root: &ClosedRootNormalization,
    ) -> Result<Atom> {
        // Repair RC-S1: ONE projection object for every term and route
        // (TypedRoot::project): the typed form on closed scalars, the
        // callback elsewhere.
        let typed = TypedRoot::on_closed_scalars(closed_root, RootClosure::Metric);
        let projection = |tensor: &Atom| typed.project(tensor, root_normalization);
        let mut evaluation = Evaluation::new_counterterm(
            self,
            graph,
            model,
            vakint,
            uv_settings,
            Some(&projection),
        )?
        .closing_root()?;
        evaluation.closed_root = Some(closed_root);
        evaluation.typed_root = Some(typed.clone());
        evaluation.counterterm()
    }

    /// Skeleton mode (beta results/skeleton-mode, DESIGN §15): the root
    /// closed by the smart projector `closure` ([`RootClosure`]: metric,
    /// scalar, `γ_μ` trace, `p̸` trace, `p_μ`) in every root-scope remainder,
    /// with the closed-root normalisation `closed_root` as data (its
    /// `external` is the `p` of a momentum-carrying closure). As
    /// [`Self::projected_counterterm_closing_root_scalar`] otherwise; the
    /// admitted root-scope remainders take the remainder-boundary path.
    /// `root_normalization` must agree with `closed_root` on closed scalars
    /// (it is called only on inputs that are not closed scalars).
    pub fn projected_counterterm_closing_root_with(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        root_normalization: &dyn Fn(&Atom) -> Result<Atom>,
        closed_root: &ClosedRootNormalization,
        closure: RootClosure,
    ) -> Result<Atom> {
        let typed = TypedRoot::on_closed_scalars(closed_root, closure);
        let projection = |tensor: &Atom| typed.project(tensor, root_normalization);
        // Terminal sink (H3): the one entry that claims a top-level root
        // (`None` without a capture request on this thread).
        let slot = super::sink::claim_whole(
            &graph.name,
            closure,
            closed_root.external,
            self.root_boundary.is_none(),
            Some(uv_settings),
        )?;
        let mut evaluation = {
            let _claiming = slot.as_ref().map(|_| super::sink::Claiming::enter());
            Evaluation::new_counterterm(
                self,
                graph,
                model,
                vakint,
                uv_settings,
                Some(&projection),
            )?
            .closing_root_with(closure, closed_root.external)?
        };
        evaluation.closed_root = Some(closed_root);
        evaluation.typed_root = Some(typed.clone());
        evaluation.terminal = slot;
        let value = evaluation.counterterm()?;
        if let Some(slot) = evaluation.terminal.take() {
            super::sink::deliver(slot, &value)?;
        }
        Ok(value)
    }

    /// Tests: [`Self::projected_counterterm_closing_root_scalar`] with the
    /// proper UV children supplied by the caller (as
    /// [`Self::counterterm_with_children`]), e.g. a Δ as a production run's
    /// Δ cache spelled it.
    #[cfg(test)]
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn projected_counterterm_closing_root_scalar_with_children(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        root_normalization: &dyn Fn(&Atom) -> Result<Atom>,
        closed_root: &ClosedRootNormalization,
        children: BTreeMap<SuBitGraph, Atom>,
    ) -> Result<Atom> {
        let mut evaluation = Evaluation::new(
            self,
            graph,
            model,
            vakint,
            uv_settings,
            Some(root_normalization),
            Some(children),
            ChildMass::Reference,
        )?
        .closing_root()?;
        evaluation.closed_root = Some(closed_root);
        evaluation.counterterm()
    }

    /// [`Self::projected_bare_terms_only_closing_root`] with the closed
    /// metric-root normalisation as data (see
    /// [`Self::projected_counterterm_closing_root_scalar`]).
    pub fn projected_bare_terms_only_closing_root_scalar(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        root_normalization: &dyn Fn(&Atom) -> Result<Atom>,
        closed_root: &ClosedRootNormalization,
    ) -> Result<usize> {
        self.bare_terms_only_closing(
            graph,
            model,
            vakint,
            uv_settings,
            Some(root_normalization),
            true,
            Some(closed_root),
        )
    }

    /// Local export patch: as [`Self::projected_bare_terms_only`], without a
    /// root projector, i.e. the bare terms of [`Self::pole_part`] (the route
    /// of insertion surrogates above four loops).
    pub fn bare_terms_only_unprojected(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
    ) -> Result<usize> {
        self.bare_terms_only_with(graph, model, vakint, uv_settings, None)
    }

    fn bare_terms_only_with<'a>(
        &'a self,
        graph: &'a Graph,
        model: &'a Model,
        vakint: &'a Vakint,
        uv_settings: &'a UVgenerationSettings,
        root_projector: Option<&'a RootProjector<'a>>,
    ) -> Result<usize> {
        self.bare_terms_only_closing(
            graph,
            model,
            vakint,
            uv_settings,
            root_projector,
            false,
            None,
        )
    }

    fn bare_terms_only_closing<'a>(
        &'a self,
        graph: &'a Graph,
        model: &'a Model,
        vakint: &'a Vakint,
        uv_settings: &'a UVgenerationSettings,
        root_projector: Option<&'a RootProjector<'a>>,
        close_root: bool,
        closed_root: Option<&'a ClosedRootNormalization>,
    ) -> Result<usize> {
        let mut evaluation =
            // Bare terms only: no proper UV child is computed.
            Evaluation::new_with(
                self,
                graph,
                model,
                vakint,
                uv_settings,
                root_projector,
                None,
                ChildMass::Reference,
                false,
            )?;
        if close_root {
            evaluation = evaluation.closing_root()?;
        }
        evaluation.closed_root = closed_root;
        // an implicit diagram ledger (a census call outside the beta's
        // diagram ledger) is closed with the outcome, never dropped
        let result = self.bare_terms_counted(&mut evaluation, graph);
        let Some(ledger) = evaluation.ledger.take() else {
            return result;
        };
        let closed = ledger.close(result.is_ok());
        let count = result?;
        closed?;
        Ok(count)
    }

    fn bare_terms_counted(&self, evaluation: &mut Evaluation<'_>, graph: &Graph) -> Result<usize> {
        // GAMMALOOP_IR_HARD_CENSUS: the plan's IR corrections (`only`: and
        // nothing else; the bare terms are not integrated).
        if let Some(only) = ir_hard_census() {
            evaluation.log_ir_hard_census();
            if only {
                return Ok(0);
            }
        }
        let mut count = 0;
        for term in &self.ordinary_uv {
            if !term.counterterms.is_empty() || term.remainder.is_scaleless(graph, self.marked_edge)
            {
                continue;
            }
            super::pint6_dump::set_term(format!(
                "graph={} marked_edge={} term=ordinary_uv[empty spinney] remaining_loops={} taylor_order={}",
                graph.name,
                usize::from(self.marked_edge),
                term.remainder.loops,
                self.taylor_order
            ));
            if let Err(error) = evaluation.integrate_ordinary(term) {
                // The counts up to the failure, before the error propagates.
                evaluation.log_boundary_summary("error");
                return Err(error);
            }
            count += 1;
        }
        evaluation.log_boundary_summary("ok");
        Ok(count)
    }

    /// The local MS counterterm of a logarithmically divergent graph whose
    /// open slots are four Minkowski slots of one representation, through its
    /// three scalar metric channels instead of the open rank-four tensor.
    ///
    /// The counterterm is `sum_j K[P_j . X] T_j` over the metric pairings
    /// `T_j` ([`RStarIntegrand::isotropic_boundary`]) with the dual projectors
    /// `P_j = ((d+2) T_j - sum_i T_i) / (d (d-1) (d+2))`: MS acts on the
    /// coefficients of a d-dimensional basis, which these projections are.
    /// The momentum-free polynomial part of `sum_j tau_j P_j` closes every
    /// root-scope remainder (as [`Self::projected_counterterm_closing_root`]);
    /// its rational normalization joins after the Taylor step, inside this
    /// graph's `K`. Nested children and quotients keep their open slots. The
    /// channel markers `tau_j` are then replaced by `T_j`.
    pub fn isotropic_counterterm(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        pairings: &[Atom; 3],
    ) -> Result<Atom> {
        let d = Atom::var(GS.dim);
        let markers = [
            symbol!("gammalooprs::uv_isotropic_channel_1"; Scalar),
            symbol!("gammalooprs::uv_isotropic_channel_2"; Scalar),
            symbol!("gammalooprs::uv_isotropic_channel_3"; Scalar),
        ];
        // sum_j tau_j ((d+2) T_j - sum_i T_i) = sum_j ((d+2) tau_j - sum_i tau_i) T_j.
        let markers_sum = markers
            .iter()
            .fold(Atom::Zero, |sum, marker| sum + Atom::var(*marker));
        let closure =
            markers
                .iter()
                .zip(pairings)
                .fold(Atom::Zero, |closure, (marker, pairing)| {
                    closure + ((&d + 2) * Atom::var(*marker) - &markers_sum) * pairing
                });
        let normalization = Atom::one() / (&d * (&d - 1) * (&d + 2));
        // Repair RC-S1: the callback IS the typed form (one object).
        let typed = TypedRoot::scalar(&normalization);
        let normalize = |tensor: &Atom| -> Result<Atom> { Ok(typed.apply(tensor)) };
        // GAMMALOOP_CHILD_BOUNDARY=closed: the three channels stay ONE
        // evaluation; on the boundary path the markers are momentum-free
        // scalar spectators of each remainder's one boundary.
        let child_root = child_closed_root(self, graph, true, &normalization)?;
        let mut evaluation = Evaluation::new(
            self,
            graph,
            model,
            vakint,
            uv_settings,
            Some(&normalize),
            None,
            ChildMass::Reference,
        )?;
        evaluation.root_closure = Some(closure);
        evaluation.typed_root = Some(typed.clone());
        evaluation.channel = ("isotropic", "1/(d (d-1) (d+2))");
        evaluation.close_child(child_root.as_ref(), "isotropic");
        evaluation.closure_data = super::uncontracted::closure_data(
            super::uncontracted::ChildClosure::Isotropic,
            &normalization,
            None,
        );
        let channels = evaluation.counterterm()?;
        Ok(markers
            .iter()
            .zip(pairings)
            .fold(channels, |tensor, (marker, pairing)| {
                tensor.replace(Atom::var(*marker)).with(pairing.clone())
            }))
    }

    /// The local MS counterterm of a graph with one open Dirac line whose
    /// counterterm has a unique Dirac structure
    /// ([`RStarIntegrand::dirac_boundary`]), as a closed trace instead of the
    /// open matrix.
    ///
    /// A degree-0 vertex is `c gamma^mu` with `c = Tr[gamma_mu X^mu] /
    /// (Tr[1] d)`; a degree-1 self-energy is `V_nu gamma^nu` with `V_nu =
    /// Tr[gamma_nu X] / Tr[1]` (linear in the boundary momenta). MS acts on
    /// the coefficient of the basis element, which this projection is. As in
    /// [`Self::isotropic_counterterm`], the momentum-free `gamma` closure
    /// closes every root-scope remainder, the rational normalization joins
    /// after the Taylor step inside this graph's `K`, and nested children
    /// and quotients keep their open slots. The open structure is then
    /// multiplied back.
    pub fn dirac_counterterm(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        boundary: &DiracBoundary,
    ) -> Result<Atom> {
        if boundary.kind == DiracKind::SelfEnergy && self_energy_closes(self)? {
            return self.dirac_self_energy_closed(graph, model, vakint, uv_settings, boundary);
        }
        // Repair RC-S1: the callback IS the typed form (one object).
        let typed = TypedRoot::scalar(&boundary.normalization);
        let normalize = |tensor: &Atom| -> Result<Atom> { Ok(typed.apply(tensor)) };
        // GAMMALOOP_CHILD_BOUNDARY=dirac|closed: the closed vertex child's
        // admitted remainders take the remainder-boundary path.
        let child_root = child_closed_root(self, graph, false, &boundary.normalization)?;
        let mut evaluation = Evaluation::new(
            self,
            graph,
            model,
            vakint,
            uv_settings,
            Some(&normalize),
            None,
            ChildMass::Reference,
        )?;
        evaluation.root_closure = Some(boundary.closure.clone());
        evaluation.typed_root = Some(typed.clone());
        evaluation.channel = match boundary.kind {
            DiracKind::Vertex => ("dirac vertex", "1/(Tr[1] d)"),
            DiracKind::SelfEnergy => ("dirac self-energy", "1/Tr[1]"),
        };
        evaluation.close_child(
            child_root.as_ref(),
            match boundary.kind {
                DiracKind::Vertex => "dirac_vertex",
                DiracKind::SelfEnergy => "dirac_self_energy",
            },
        );
        evaluation.closure_data = super::uncontracted::closure_data(
            match boundary.kind {
                DiracKind::Vertex => super::uncontracted::ChildClosure::DiracVertex,
                DiracKind::SelfEnergy => super::uncontracted::ChildClosure::DiracSelfEnergy,
            },
            &boundary.normalization,
            matches!(boundary.kind, DiracKind::SelfEnergy).then_some(&boundary.index),
        );
        let trace = evaluation.counterterm()?;
        Ok(trace * &boundary.structure)
    }

    /// The degree-1 Dirac self-energy child as a closed child (beta
    /// results/skeleton-mode, orchestrator B.4, formerly `child_open_index`).
    ///
    /// Its counterterm is `Delta = V_nu gamma^nu` with
    /// `V_nu = Tr[gamma_nu Delta] / Tr[1]`, linear in the two crown momenta
    /// ([`Self::dirac_counterterm`]). Momentum is conserved through the
    /// child, so with `p = Q(x0)` the momentum of the first crown edge and
    /// `σ: Q(x1) -> ±Q(x0)` ([`child_crown_routing`]) `V_nu` is a vector
    /// linear in `p` alone with momentum-free coefficients: `V_nu = c p_nu`
    /// and `c = p^nu V_nu / p^2`. The index `nu` is closed with `p` after the
    /// Taylor step: `p` is homogeneous of degree one in the outer Taylor
    /// scaling, so `p^nu T^1[Tr[gamma_nu X]] = T^2[Tr[pslash X]]` term by
    /// term, i.e. the root closure `gamma(column, row, nu) Q(x0, nu)` with
    /// the root Taylor degree raised by one (as the quark root's
    /// [`RootClosure::DiracSlash`]) and the normalisation `1/(Tr[1] p^2)`
    /// (with `σ`) after Taylor. `K` and the Taylor operator are linear and
    /// `p^nu / p^2` is a constant of the loop integrations, so
    ///
    /// `Delta = c pslash`, `c = K Rbar[ Tr[pslash X] ] σ / (Tr[1] p^2)`,
    ///
    /// equal to `V_nu gamma^nu` wherever `Delta` is inserted (every
    /// remainder that contracts the child routes its crown edges through one
    /// vertex, where `σ` holds). Every remainder is a closed scalar: the
    /// child is a closed child (`dirac_self_energy`) whose admitted
    /// remainders take the remainder-boundary path with `p = Q(x0)` as the
    /// physical external momentum, as a closed quark root. `c` must come out
    /// free of every momentum (checked: an error otherwise).
    ///
    /// The first bubble of a quark hole's chain of `j >= 2` bubbles (survey
    /// point 7) has three crown edges: the hole's near boundary edge `b0` and
    /// the two strands of the next bubble ([`SelfEnergyCrown::Necklace`]).
    /// There `p = Q(b0)`, the one crown edge that is not a strand, and no `σ`:
    /// the crown momenta stay independent symbols. The closure is exact by
    /// the same check: `V_nu` is linear in the crown momenta, so
    /// `p^nu V_nu / p^2 = c` free of every momentum means
    /// `p^nu (V_nu - c p_nu) = 0` as a polynomial in the independent dots
    /// `p.p`, `p.Q(s)`, hence `V_nu = c p_nu` and `Delta = c pslash`, with no
    /// relation among the crown momenta used. (Here it holds by structure:
    /// the support's numerator is `e_j(Q(b0)) = A_j slash(Q(b0))` times unit
    /// strands, homogeneous of the plan degree 1, so
    /// `T^1[e_j X] = e_j T^0[X]` with `T^0[X]` a constant.) Its remainders
    /// stay on the expanded path, which Taylor expands in every crown
    /// momentum (`not_admitted=necklace_crown`): the boundary has one
    /// external momentum and a `σ` for the others, which three independent
    /// crown momenta do not have.
    fn dirac_self_energy_closed(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        boundary: &DiracBoundary,
    ) -> Result<Atom> {
        let (external, external_routing, crown) =
            child_crown_routing(self, graph)?.ok_or_else(|| {
                eyre!(
                    "the Dirac self-energy child of {} needs two crown edges, or one crown edge and necklace strands, each with one end on the child; its crown is {}",
                    graph.name,
                    crown_description(self, graph)
                )
            })?;
        use spenso::structure::representation::{Minkowski, RepName};
        let x0 = usize::from(external);
        let compact = symbolica::function!(
            GS.emr_mom,
            x0,
            Minkowski {}.new_rep(GS.dim).to_symbolic([])
        );
        let p_squared = symbolica::function!(
            spenso::network::tags::SPENSO_TAG.dot,
            &compact,
            &compact
        );
        let closed = ClosedRootNormalization {
            external,
            external_routing,
            factor: &boundary.normalization / &p_squared,
        };
        let child_root: Option<std::result::Result<ClosedRootNormalization, &'static str>> =
            Some(match crown {
                SelfEnergyCrown::TwoPoint => Ok(closed.clone()),
                SelfEnergyCrown::Necklace => Err("necklace_crown"),
            });
        // gammaloop's own closed root: `factor · σ` on every input.
        let typed = TypedRoot::everywhere(&closed);
        let normalize = |tensor: &Atom| -> Result<Atom> { Ok(typed.apply(tensor)) };
        let slash = GS.emr_mom.call((x0, &boundary.index));
        let mut evaluation = Evaluation::new(
            self,
            graph,
            model,
            vakint,
            uv_settings,
            Some(&normalize),
            None,
            ChildMass::Reference,
        )?;
        evaluation.root_closure = Some(&boundary.closure * &slash);
        evaluation.closure_degree = 1;
        evaluation.typed_root = Some(typed.clone());
        evaluation.channel = ("dirac self-energy pslash", "1/(Tr[1] p^2)");
        evaluation.close_child(child_root.as_ref(), "dirac_self_energy");
        let value = evaluation.counterterm()?;
        let coefficient = momentum_free_coefficient(&value, &p_squared).wrap_err_with(|| {
            format!(
                "the closed Dirac self-energy child of {} (crown edge {x0})",
                graph.name
            )
        })?;
        Ok(coefficient * &boundary.structure * slash)
    }

    /// Reconstruct all poles of the bare, infrared-finite massless propagator
    /// graph at its original off-shell momentum, including subdivergence poles.
    ///
    /// From `Delta_U(G) = -K R'_U G`, this returns
    /// `K G = -Delta_U(G) - K sum_{S != empty} Delta_U(S) G/S`.
    /// Proper UV maps use the existing massive R operation; their contracted
    /// remainders are lower-loop p-integrals, with no Taylor expansion or
    /// auxiliary mass. Vakint must support these lower-loop integrals and the
    /// extra epsilon orders required by the insertion poles. Physical IR
    /// divergences in the input are not reconstructed by this identity.
    ///
    /// As for `counterterm`, graph prefactors and external projectors are
    /// excluded; open tensor indices and external momenta are retained.
    pub fn pole_part(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
    ) -> Result<Atom> {
        let started = Instant::now();
        let counted = vakint::timing::Snapshot::now();
        let (_, external_routing) = RStarIntegrand::physical_external_routing(
            graph,
            &graph.external_filter::<SuBitGraph>(),
        )?;
        let mut evaluation = Evaluation::new(
            self,
            graph,
            model,
            vakint,
            uv_settings,
            None,
            None,
            ChildMass::Reference,
        )?;
        let result = -evaluation.counterterm()? - evaluation.physical_uv_preparation()?;
        if super::plan::uv_children_log() {
            // The whole root pole part: its evaluation (BOUNDARY_SUMMARY eval_*)
            // and the physical UV preparation that follows it.
            eprintln!(
                "RSTAR_POLE_PART graph={} seconds={:.3}{}",
                graph.name,
                started.elapsed().as_secs_f64(),
                counted.elapsed().fields()
            );
        }
        evaluation.poles(&super::linearize::linearize(
            result.replace_multiple(&external_routing),
        ))
    }

    /// Whether [`Self::closed_pole_part`] can close this graph's root: its
    /// numerator over the support has exactly two open external slots of one
    /// representation ([`RStarIntegrand::root_closure`]).
    ///
    /// An error while reading the numerator counts as "not closable" outside
    /// the strict scope; inside it (skeleton mode, G23 of its census) it is a
    /// hard error (`fallback:closes_root_error`).
    pub fn closes_root(&self, graph: &Graph) -> Result<bool> {
        match RStarIntegrand::has_metric_root_closure(graph, &self.support) {
            Ok(closes) => Ok(closes),
            Err(error) => {
                super::strict::fallback("closes_root_error", || {
                    format!("graph {}: {error:#}", graph.name)
                })?;
                Ok(false)
            }
        }
    }

    /// The nonempty proper-UV forest of this massless two-point graph at its
    /// physical momentum, grouped by the loop number of the contracted
    /// remainder, *without* the final pole map. Every remainder integral is
    /// requested with `terms` Vakint terms (a k-loop integral through
    /// `eps^(terms-k-1)`), independent of the child counterterms' poles. Together with the bare integral
    /// and `Delta(G) = -K[bare + sum]`, this is the complete `R(G)` used by the
    /// summed-insertion scheme. Prefactors and projectors are excluded.
    pub(super) fn physical_uv_terms_by_loops(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        terms: usize,
    ) -> Result<BTreeMap<usize, Atom>> {
        super::sink::refuse_if_requested("physical_uv_terms_by_loops")?;
        let (_, external_routing) = RStarIntegrand::physical_external_routing(
            graph,
            &graph.external_filter::<SuBitGraph>(),
        )?;
        let mut evaluation = Evaluation::new(
            self,
            graph,
            model,
            vakint,
            uv_settings,
            None,
            None,
            ChildMass::Reference,
        )?;
        let mut groups = BTreeMap::new();
        for term in self
            .ordinary_uv
            .iter()
            .filter(|term| !term.counterterms.is_empty())
        {
            let remainder = evaluation.physical_remainder(term)?;
            evaluation.integration_id += 1;
            let mut settings = evaluation.settings.clone();
            settings.number_of_terms_in_epsilon_expansion =
                i64::try_from(terms.max(term.remainder.loops))?;
            let value = remainder.integrate_physical(
                vakint,
                uv_settings,
                &settings,
                evaluation.integration_id,
            )?;
            let entry = groups
                .entry(term.remainder.loops)
                .or_insert_with(|| Atom::Zero);
            *entry += value.replace_multiple(&external_routing);
        }
        evaluation.close_ledger(Ok(groups))
    }

    /// [`Self::pole_part`] of the root-closed graph, `K[g_root G]`: the
    /// momentum-free root metric [`RStarIntegrand::root_closure`] is
    /// contracted in every root-scope remainder and every physical proper-UV
    /// remainder (as the metric-closing entry points do), so the result is a
    /// closed scalar in the external momentum. The closure is regular in
    /// epsilon and momentum-free, so it commutes with `K`, the Taylor step and
    /// the integration: `K[g G] = -Delta_g(G) - K sum_{S != empty} Delta(S)
    /// g G/S`, the identity of [`Self::pole_part`] for the closed graph.
    /// Proper UV children and IR quotients keep their open slots (and their
    /// counterterm-cache keys).
    ///
    /// The root projector is the external routing `σ` alone (value-preserving:
    /// [`Self::pole_part`] applies `σ` to its result anyway), and the closed
    /// root normalisation as data has factor 1 with this graph's own external
    /// edge and `σ`, so the remainder-boundary path
    /// (`GAMMALOOP_REMAINDER_BOUNDARY`) admits the root-scope remainders and
    /// its check mode compares the callback `σ(X)` with `1 · σ(X)`. A scalar
    /// `d` from the closed metric is regularised (`d = 4 - 2 epsilon`) before
    /// the pole projection. The bare/nonbare split (`GAMMALOOP_RSTAR_TERMS`)
    /// is never applied, as for [`Self::pole_part`].
    pub fn closed_pole_part(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
    ) -> Result<Atom> {
        let (external, external_routing) = RStarIntegrand::physical_external_routing(
            graph,
            &graph.external_filter::<SuBitGraph>(),
        )?;
        let closed_root = ClosedRootNormalization {
            external,
            external_routing: external_routing.clone(),
            factor: Atom::one(),
        };
        // Repair RC-S1: the callback IS the typed form (1 · σ, one object).
        let typed = TypedRoot::everywhere(&closed_root);
        let route = |tensor: &Atom| -> Result<Atom> { Ok(typed.apply(tensor)) };
        let mut evaluation = Evaluation::new(
            self,
            graph,
            model,
            vakint,
            uv_settings,
            Some(&route),
            None,
            ChildMass::Reference,
        )?
        .closing_root()?;
        evaluation.closed_root = Some(&closed_root);
        evaluation.typed_root = Some(typed.clone());
        evaluation.rstar_terms = RStarTerms::All;
        evaluation.channel = ("surrogate closed metric", "1");
        let counterterm = evaluation.counterterm()?;
        let physical = evaluation.physical_uv_preparation()?;
        let result = -counterterm - physical;
        evaluation.poles(&Integrated::dimensionally_regularized(
            &super::linearize::linearize(result.replace_multiple(&external_routing)),
        ))
    }

    /// Recover the original local MS counterterm from independently known bare
    /// poles: `Delta_U(G) = -K [K G + sum_{S != empty} Delta_U(S) G/S]`.
    ///
    /// This retains the original graph's proper UV forest. It therefore also
    /// accepts bare poles obtained by integrating propagator insertions or
    /// replacing them with normalized scalar bubbles: those substitutions need
    /// not preserve the original subdivergences or their nested pole maps.
    ///
    /// `bare_poles` must describe this infrared-finite massless two-point graph,
    /// in the supplied Vakint normalization, with its original open tensor
    /// slots and external momentum labels. Exclude graph-wide prefactors and
    /// external projectors, as in [`Self::pole_part`]. Boundary momenta are
    /// identified using the same physical routing as that method. All proper
    /// UV counterterms belong to the original graph; the root R*
    /// counterterm is not evaluated.
    pub fn counterterm_from_pole_part(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        bare_poles: &Atom,
    ) -> Result<Atom> {
        // Only the physical remainders consume the children, at zero mass.
        Evaluation::new(
            self,
            graph,
            model,
            vakint,
            uv_settings,
            None,
            None,
            ChildMass::Zero,
        )?
        .counterterm_from_pole_part(bare_poles, false)
    }

    /// Project the complete physical preparation before its final pole map.
    ///
    /// This is [`Self::counterterm_from_pole_part`] with a linear root projector
    /// whose coefficients are regular in epsilon and contain no loop momenta.
    /// Proper UV children retain their open tensor boundaries. Contractions
    /// and scalar dimensions introduced by the projector are completed before
    /// `K`, including normalization factors such as `1/(d-1)`.
    pub fn projected_counterterm_from_pole_part(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
        bare_poles: &Atom,
        root_projector: &dyn Fn(&Atom) -> Result<Atom>,
    ) -> Result<Atom> {
        Evaluation::new(
            self,
            graph,
            model,
            vakint,
            uv_settings,
            Some(root_projector),
            None,
            ChildMass::Zero,
        )?
        .counterterm_from_pole_part(bare_poles, false)
    }
}

#[cfg(test)]
impl RStarPlan {
    /// Tests: the outer Taylor polynomial of every ordinary-UV remainder of a
    /// closing-root evaluation (children included), formed exactly as
    /// [`RStarIntegrand::integrate`] forms it, with the remainder's loop
    /// count, its contracted expression and the idenso certificate of that
    /// contraction ([`RStarIntegrand::contracted_certified`]). Nothing is
    /// projected or integrated.
    pub(super) fn closing_root_outer_taylor_polynomials(
        &self,
        graph: &Graph,
        model: &Model,
        vakint: &Vakint,
        uv_settings: &UVgenerationSettings,
    ) -> Result<Vec<(usize, Atom, bool, Atom)>> {
        let evaluation = Evaluation::new(
            self,
            graph,
            model,
            vakint,
            uv_settings,
            None,
            None,
            ChildMass::Reference,
        )?
        .closing_root()?;
        let mut polynomials = Vec::new();
        for term in &self.ordinary_uv {
            if term.remainder.is_scaleless(graph, self.marked_edge) {
                continue;
            }
            let remainder = evaluation.remainder(term)?;
            let (expression, certified) = remainder.contracted_certified()?;
            let polynomial = remainder.outer_taylor(
                expression,
                &evaluation.root_edges,
                usize::try_from(self.taylor_order)?,
                evaluation.reference_mass_squared,
                &evaluation.auxiliary_mass_squared,
                &mut super::expression::IntegrationTimings::new(),
            )?;
            polynomials.push((
                remainder.region.loops,
                expression.clone(),
                *certified,
                polynomial,
            ));
        }
        Ok(polynomials)
    }
}

thread_local! {
    /// Check mode: the value of the K3 record just compared (ours), taken by
    /// the IR hard child route right after the term
    /// ([`Evaluation::ir_route_on_values`]).
    static K3_OURS: std::cell::RefCell<Option<Atom>> = const { std::cell::RefCell::new(None) };
}

/// The value [`K3_OURS`] holds (cleared).
fn take_k3_ours() -> Option<Atom> {
    K3_OURS.with(|slot| slot.borrow_mut().take())
}

/// End the hook occurrence of an uncontracted record (`GAMMALOOP_UNCONTRACTED_NUMERATOR`
/// on / check, or `GAMMALOOP_UNCONTRACTED_TIMING=1`) by `route`; nothing
/// without one ([`super::uncontracted_ledger::Hook::finish`]).
fn finish_hook(hook: Option<super::uncontracted_ledger::Hook>, route: &str) {
    if let Some(hook) = hook {
        hook.finish(route);
    }
}

/// One remainder term of an IR hard part as [`Evaluation::ir_hard_child`]
/// integrates it: the correction, the term and the depth attempt, the hard
/// part, its IR Dirac closure, `ω` (and as the degree), the quotient's extra
/// Laurent terms and the contraction basis.
struct IrHardTerm<'a> {
    correction_index: usize,
    term_index: usize,
    attempt: usize,
    hard: &'a SuBitGraph,
    closure: Option<&'a DiracBoundary>,
    omega: i32,
    degree: usize,
    extra: usize,
    edge_basis: bool,
}

/// IRH-DEPTH round 8b: the typed regular form of a root projection,
/// `X ↦ factor · σ(X)`: the routing `σ` of the external momenta (none for a
/// UV child closure) and a scalar normalisation `factor` whose order at
/// `d = 4 − 2ε` is the certificate's `k_projector`.
///
/// Repair RC-B1: the form is certifiable only when `factor` is a closed
/// scalar ([`super::expression::closed_dot_scalar`]: no tensor, trace,
/// gamma, metric or colour structure, external invariants only as dots):
/// then the scalar the certificate reads is exactly the one multiplied, with
/// one meaning on every route (a trace in the factor has a value that
/// depends on the dimension it is contracted in, and the multiplier and the
/// reader would see different objects). A factor that is not a closed
/// scalar is NOT a typed form: the child route declines it
/// (`opaque_projector`), exactly as an opaque callback.
#[derive(Clone, Debug)]
struct TypedRoot {
    factor: Atom,
    routing: Vec<symbolica::id::Replacement>,
    /// `factor` is a closed scalar (the form may be certified).
    certifiable: bool,
    /// Repair RC-S1: the evaluation's root projection IS this form on every
    /// input (gammaloop's own projections: a UV child closure, the surrogate
    /// closed root, `projected_counterterm_scalar`); otherwise (the caller's
    /// closed metric root given as data AND as a callback) it is the
    /// projection on closed scalars only, the callback acting on every other
    /// input ([`Self::project`]).
    everywhere: bool,
    /// Skeleton mode (orchestrator B.3; S3 audit finding 1): whether the
    /// caller's callback is a designed projection of the inputs this form
    /// does not cover. It is for the metric closure: the closed metric root
    /// (beta's B root, DESIGN §15.1 "the metric, as in production", and the
    /// production closed-metric entry points) projects every input that is
    /// not a closed scalar with the production metric callback, counted as
    /// `route:closed_root_callback:metric`. For every other closure (the
    /// smart projectors of Q, c, q, ccQ, qqQ) the closure is the projector,
    /// and the callback would be a second projection route
    /// (`fallback:closed_root_callback`, a hard error in the strict scope).
    metric_callback: bool,
}

impl TypedRoot {
    fn new(factor: Atom, routing: Vec<symbolica::id::Replacement>, everywhere: bool) -> Self {
        let certifiable = super::expression::closed_dot_scalar(factor.as_view());
        Self {
            factor,
            routing,
            certifiable,
            everywhere,
            metric_callback: false,
        }
    }

    /// The caller's closed root as data, closed by `closure`: the projection
    /// on closed scalars (the callback acts on every other input; a
    /// designed route for [`RootClosure::Metric`] only, see
    /// [`Self::metric_callback`]).
    fn on_closed_scalars(closed_root: &ClosedRootNormalization, closure: RootClosure) -> Self {
        Self {
            metric_callback: closure == RootClosure::Metric,
            ..Self::new(
                closed_root.factor.clone(),
                closed_root.external_routing.clone(),
                false,
            )
        }
    }

    /// gammaloop's own closed root (`factor · σ` on every input).
    fn everywhere(closed_root: &ClosedRootNormalization) -> Self {
        Self::new(
            closed_root.factor.clone(),
            closed_root.external_routing.clone(),
            true,
        )
    }

    /// A projection that only multiplies by `factor`, on every input.
    fn scalar(factor: &Atom) -> Self {
        Self::new(factor.clone(), Vec::new(), true)
    }

    /// Whether this form is the evaluation's projection of `expression` and
    /// may be certified there.
    fn covers(&self, expression: &Atom) -> bool {
        self.certifiable
            && (self.everywhere || super::expression::closed_dot_scalar(expression.as_view()))
    }

    /// Repair RC-S1: THE root projection of an evaluation that has a typed
    /// form: the typed form where it covers the input, else the callback.
    /// Every route (UV terms, the generic IR terms, the child route, the
    /// pole-part preparation) calls this one function, so the data and the
    /// callback are never two sources of truth for the same input: on a
    /// closed scalar the callback is never called (it is the caller's
    /// contract that it equals `factor · σ` there; beta's metric root is that
    /// by construction, closed_root_scalar_normalization).
    ///
    /// Skeleton mode (strict scope, orchestrator B.3): for a closure other
    /// than the metric the typed closed root is the only projection; an
    /// input it does not cover would go to the caller's callback, a second
    /// projection route, and is a hard error (`fallback:closed_root_callback`).
    /// For the metric closure the callback is the production metric
    /// projection of such an input (B's root), counted as
    /// `route:closed_root_callback:metric` ([`Self::metric_callback`]).
    fn project(&self, expression: &Atom, callback: &RootProjector<'_>) -> Result<Atom> {
        let _site = idenso::strict::site_guard("root_projection");
        if self.everywhere || self.covers(expression) {
            Ok(self.apply(expression))
        } else if expression.is_zero() {
            Ok(Atom::Zero)
        } else {
            if self.metric_callback {
                super::strict::route("closed_root_callback:metric");
            } else {
                super::strict::fallback("closed_root_callback", || {
                    format!(
                        "an input of {} bytes is not a closed dot scalar",
                        expression.as_view().get_byte_size()
                    )
                })?;
            }
            callback(expression)
        }
    }

    fn apply(&self, expression: &Atom) -> Atom {
        if self.routing.is_empty() {
            &self.factor * expression
        } else {
            &self.factor * expression.replace_multiple(&self.routing)
        }
    }
}

/// Repair RC-S1: the decline reason of an outer polynomial outside the typed
/// root form's scope ([`Evaluation::child_root_projection`]).
const PROJECTOR_SCOPE: &str = "projector_scope";

struct Evaluation<'a> {
    plan: &'a RStarPlan,
    soft_pair_zeros: Option<Vec<bool>>,
    /// What this evaluation does with the plan's marked soft-line
    /// corrections ([`RStarPlan::ir_soft_line`]), decided when it starts.
    soft_line: SoftLine,
    graph: &'a Graph,
    model: &'a Model,
    vakint: &'a Vakint,
    uv_settings: &'a UVgenerationSettings,
    settings: VakintSettings,
    epsilon: Symbol,
    reference_mass_squared: Symbol,
    auxiliary_mass_squared: Atom,
    children: BTreeMap<SuBitGraph, Atom>,
    /// Carriers scaled by the outer Taylor operation: the graph's external
    /// edges, or the full crown of a proper support root.
    root_edges: Vec<EdgeIndex>,
    uv: MassiveUvEvaluator<'a>,
    quotient_counterterms: BTreeMap<(CountertermCall, Atom), Atom>,
    integration_id: usize,
    root_projector: Option<&'a RootProjector<'a>>,
    /// The root metric closure of a closing evaluation (root scope only).
    root_closure: Option<Atom>,
    /// The powers of the root momentum the root closure carries
    /// ([`RootClosure::degree`]), added to the plan's Taylor order for every
    /// root-scope outer Taylor step.
    closure_degree: i32,
    /// The root projection channel and its normalisation, recorded in the
    /// closure dump headers (`PINT6_CLOSURE_DUMP`).
    channel: (&'static str, &'static str),
    /// The closed metric-root normalisation as data, given by the `_scalar`
    /// entry points; used only when `GAMMALOOP_REMAINDER_BOUNDARY` is set.
    closed_root: Option<&'a ClosedRootNormalization>,
    /// IRH-DEPTH round 8b (release ruling R1): the root projection in its
    /// typed regular form `X ↦ factor · σ(X)`, when the caller gives it as
    /// data (the `_scalar` entry points: beta's closed metric root) or the
    /// projection is gammaloop's own (a UV child closure's normalisation, the
    /// surrogate closed root). The child route applies THIS form (the scalar
    /// it certifies is the one it multiplies) and declines when a root
    /// projector is only an opaque callback.
    typed_root: Option<TypedRoot>,
    /// Time on the remainder-boundary path (inert when the mode is off).
    boundary_elapsed: Duration,
    /// Remainder-boundary counts of this evaluation (`BOUNDARY_SUMMARY`).
    summary: boundary::BoundarySummary,
    started: Instant,
    /// vakint::timing at `started` (`BOUNDARY_SUMMARY` eval_*).
    counted: vakint::timing::Snapshot,
    proper_uv_elapsed: Duration,
    quotient_elapsed: Duration,
    integration_elapsed: Duration,
    /// `GAMMALOOP_RSTAR_TOP_MASS_TERMS` of a top-level root (`None` for a
    /// child root): the scope of every outer integration of this evaluation.
    top_mass: Option<TopMassTerms>,
    /// `GAMMALOOP_RSTAR_TERMS` of a top-level root (`All` for a child root).
    rstar_terms: RStarTerms,
    /// Root terms skipped by `rstar_terms` (logged when nonzero).
    skipped_terms: usize,
    /// `GAMMALOOP_IR_DIRAC_CLOSURE`, read when the evaluation starts.
    ir_dirac: IrDiracMode,
    /// The IR Dirac closure of each IR correction (or its decline reason),
    /// computed on first use when `ir_dirac` is on.
    ir_dirac_boundaries: BTreeMap<usize, std::result::Result<DiracBoundary, String>>,
    /// `GAMMALOOP_CHILD_BOUNDARY`: the closure of a closed UV child whose
    /// `closed_root` is its own closed-child normalisation (`dirac_vertex`,
    /// `isotropic`); its admitted remainders take the boundary path.
    closed_child: Option<&'static str>,
    /// Why a closed UV child is not admitted (`not_admitted` reason in place
    /// of `no_closed_root`); `None` with the switch off.
    child_decline: Option<&'static str>,
    /// The closure of a closed UV child as data (isotropic, Dirac vertex,
    /// Dirac self-energy): read only by the uncontracted records
    /// (`GAMMALOOP_UNCONTRACTED_NUMERATOR`).
    closure_data: Option<super::uncontracted::ClosureData>,
    /// The diagram ledger of a root evaluation that runs outside one (on /
    /// check, or the timing lines; [`super::uncontracted_ledger`]): closed
    /// with the evaluation's outcome by [`Self::close_ledger`].
    ledger: Option<super::uncontracted_ledger::DiagramLedger>,
    /// IRH-DEPTH counts of the child-route IR corrections
    /// (`IR_HARD_DEPTH_SUMMARY`).
    depth: super::depth::DepthCounts,
    /// Terminal sink (H1): the slot of a claimed top-level root (`None`
    /// without a capture request and for every nested evaluation).
    terminal: Option<super::sink::RootSlot>,
    /// Terminal sink (H4, H5): the root term being integrated.
    term_label: Option<super::sink::TermLabel>,
}

impl<'a> Evaluation<'a> {
    /// The internal edge ids of `support` (an IR hard part, or a decorated
    /// quotient's remaining support) as a comma list, numbered as the
    /// `UV_CHILD` line's `edges=` (the graph's `EdgeIndex`); log only.
    fn edges(&self, support: &SuBitGraph) -> String {
        super::plan::join_edge_ids(&super::plan::uv_child_edge_ids(self.graph, support))
    }

    fn new(
        plan: &'a RStarPlan,
        graph: &'a Graph,
        model: &'a Model,
        vakint: &'a Vakint,
        uv_settings: &'a UVgenerationSettings,
        root_projector: Option<&'a RootProjector<'a>>,
        precomputed_children: Option<BTreeMap<SuBitGraph, Atom>>,
        child_mass: ChildMass,
    ) -> Result<Self> {
        Self::new_with(
            plan,
            graph,
            model,
            vakint,
            uv_settings,
            root_projector,
            precomputed_children,
            child_mass,
            true,
        )
    }

    fn new_with(
        plan: &'a RStarPlan,
        graph: &'a Graph,
        model: &'a Model,
        vakint: &'a Vakint,
        uv_settings: &'a UVgenerationSettings,
        root_projector: Option<&'a RootProjector<'a>>,
        precomputed_children: Option<BTreeMap<SuBitGraph, Atom>>,
        child_mass: ChildMass,
        compute_children: bool,
    ) -> Result<Self> {
        // Terminal sink (H2): I1 (a second top-level evaluation under a
        // request) and I2 (any evaluation inside a terminal lowering).
        super::sink::check_construction(plan.root_boundary.is_none(), &graph.name)?;
        let started = Instant::now();
        let counted = vakint::timing::Snapshot::now();
        // GAMMALOOP_UNCONTRACTED_NUMERATOR (on / check, or the timing lines):
        // a root evaluation outside a diagram ledger opens its own, before its
        // UV children are computed (their records are the diagram's); `None`
        // with the switch off and for a child plan
        let ledger = if plan.root_boundary.is_none() {
            super::uncontracted_ledger::DiagramLedger::implicit(&graph.name)
        } else {
            None
        };
        // The top-level switches act at a top-level root only; read before
        // any work so that a bad value fails early.
        let (top_mass, rstar_terms) = if plan.root_boundary.is_none() {
            let mode = match top_mass::top_mass_terms()? {
                // The odd orders vanish only for a projected (closed scalar)
                // root channel.
                TopMassTerms::DropOdd if root_projector.is_none() => TopMassTerms::Drop,
                mode => mode,
            };
            // The bare/nonbare split is a split of the projected diagram root
            // only, never of an unprojected propagator-insertion pole part.
            let terms = top_mass::rstar_terms()?;
            (
                Some(mode),
                if root_projector.is_some() {
                    terms
                } else {
                    RStarTerms::All
                },
            )
        } else {
            (None, RStarTerms::All)
        };
        for (_, _, edge) in graph.iter_edges_of(&plan.support) {
            ensure!(
                edge.data.mass_atom(model).is_zero(),
                "R* currently requires a massless input graph"
            );
        }
        let ir_dirac = super::ir_dirac::ir_dirac_mode()?;
        // The soft-line rule's gates, decided before any work (check mode
        // refuses a closed gate early).
        let soft_line = SoftLine::of(plan, graph, model)?;
        let settings = uv_settings.vakint.true_settings();
        let epsilon = parse!(&settings.epsilon_symbol)
            .get_symbol()
            .ok_or_else(|| eyre!("Vakint epsilon must be a symbol"))?;
        let reference_mass_squared = *super::REFERENCE_MASS_SQUARED;
        let reference_mass = Atom::var(reference_mass_squared).sqrt();
        let children_started = Instant::now();
        let children = if let Some(children) = precomputed_children {
            children
        } else if plan.counterterms.is_empty() || !compute_children {
            BTreeMap::new()
        } else {
            plan.evaluate_uv_children_for(
                graph,
                model,
                &reference_mass,
                vakint,
                uv_settings,
                child_mass,
            )
            .wrap_err(match plan.uv_children {
                UvChildrenRoute::Massive => {
                    "while computing the proper UV counterterms with massive R"
                }
                UvChildrenRoute::Rstar { .. } => {
                    "while computing the proper UV counterterms with recursive R*"
                }
            })?
        };
        let root_edges = root_edges_of(plan, graph);
        let proper_uv_elapsed = children_started.elapsed();
        let mut uv = MassiveUvEvaluator::new(graph, model, vakint, uv_settings);
        if let Some(cache) = &plan.counterterm_cache {
            uv = uv.with_counterterm_cache(cache.clone());
        }
        Ok(Self {
            plan,
            soft_pair_zeros: None,
            soft_line,
            graph,
            model,
            vakint,
            uv_settings,
            settings,
            epsilon,
            reference_mass_squared,
            auxiliary_mass_squared: Atom::var(symbol!("rstar_mass_squared"; Scalar)),
            children,
            root_edges,
            uv,
            quotient_counterterms: BTreeMap::new(),
            integration_id: 0,
            root_projector,
            root_closure: None,
            closure_degree: 0,
            channel: if root_projector.is_some() {
                (
                    "projection open-root",
                    "root projector after the outer Taylor step",
                )
            } else {
                ("none", "1")
            },
            closed_root: None,
            typed_root: None,
            boundary_elapsed: Duration::ZERO,
            summary: Default::default(),
            started,
            counted,
            proper_uv_elapsed,
            quotient_elapsed: Duration::ZERO,
            integration_elapsed: Duration::ZERO,
            top_mass,
            rstar_terms,
            skipped_terms: 0,
            ir_dirac,
            ir_dirac_boundaries: BTreeMap::new(),
            closed_child: None,
            child_decline: None,
            closure_data: None,
            ledger,
            depth: Default::default(),
            terminal: None,
            term_label: None,
        })
    }

    /// `GAMMALOOP_RSTAR_TERMS`: whether this evaluation computes a root term
    /// with (`nonbare_term`) or without proper UV children or IR counterterms.
    fn keeps_term(&mut self, nonbare_term: bool) -> bool {
        let keeps = self.rstar_terms.keeps(nonbare_term);
        if !keeps {
            self.skipped_terms += 1;
        }
        keeps
    }

    /// One line per top-level root evaluation whose switches are not at
    /// their defaults.
    fn log_top_level(&self) {
        if self.rstar_terms != RStarTerms::All
            || self.top_mass.is_some_and(|mode| mode != TopMassTerms::Keep)
        {
            eprintln!(
                "RSTAR_TOP graph={} marked_edge={} taylor_order={} rstar_terms={} top_mass_terms={} skipped_terms={}",
                self.graph.name,
                usize::from(self.plan.marked_edge),
                self.root_taylor_order(),
                self.rstar_terms.as_str(),
                self.top_mass.map_or("child", TopMassTerms::as_str),
                self.skipped_terms
            );
        }
    }

    /// `GAMMALOOP_CHILD_BOUNDARY` ([`child_closed_root`]): a closed UV child
    /// (`kind` its closure) admitted with its closed-child normalisation, or
    /// the reason it is not; `None` leaves this evaluation as today.
    fn close_child(
        &mut self,
        child: Option<&'a std::result::Result<ClosedRootNormalization, &'static str>>,
        kind: &'static str,
    ) {
        match child {
            None => {}
            Some(Ok(normalization)) => {
                self.closed_root = Some(normalization);
                self.closed_child = Some(kind);
            }
            Some(Err(reason)) => self.child_decline = Some(reason),
        }
    }

    /// Close the root metric in every root-scope remainder of this evaluation.
    fn closing_root(mut self) -> Result<Self> {
        self.root_closure = Some(RStarIntegrand::root_closure(
            self.graph,
            &self.plan.support,
        )?);
        self.channel = ("projection metric", "1/(i p^2 d_A (d-1))");
        Ok(self)
    }

    /// Close the root with the smart projector `kind` in every root-scope
    /// remainder of this evaluation ([`RootClosure`]); `external` is the edge
    /// of the physical momentum of the caller's normalisation. A closure
    /// carrying `p` raises the root Taylor degree ([`Self::root_taylor_order`]).
    fn closing_root_with(mut self, kind: RootClosure, external: EdgeIndex) -> Result<Self> {
        // A closure carrying p raises the root Taylor degree by its degree
        // k: T^(w+k)(c X) = c T^w(X) holds for the whole Taylor polynomial,
        // so the top-level mass compensation commutes with the shift only in
        // keep mode; drop / drop-odd pick ABSOLUTE orders and returned the
        // keep result plus 2 I2(R) nf M^2/(eps p^2) on Q_L1_2 (audit
        // astra-impl-1b finding 8). Enforced here, where the closure is
        // installed, so that every caller (skeleton-probe, the smart-closure
        // API, the ladder run) inherits it.
        admit_root_closure(kind, self.top_mass)?;
        super::strict::route(&format!("root_closure:{}", kind.as_str()));
        self.root_closure = Some(RStarIntegrand::root_closure_of(
            self.graph,
            &self.plan.support,
            kind,
            external,
        )?);
        self.closure_degree = kind.degree();
        self.channel = kind.channel();
        Ok(self)
    }

    /// The Taylor order of every root-scope outer Taylor step: the plan's
    /// superficial degree plus the powers of `p` in the root closure.
    fn root_taylor_order(&self) -> i32 {
        self.plan.taylor_order + self.closure_degree
    }

    fn counterterm(&mut self) -> Result<Atom> {
        let result = self.counterterm_terms();
        if result.is_err() {
            // The counts up to the failure, before the error propagates
            // (log_timing prints them on success).
            self.log_boundary_summary("error");
        }
        self.close_ledger(result)
    }

    /// The end of a root evaluation with its own diagram ledger: the
    /// ledger's lines, with the outcome of `result`, and check mode's
    /// coverage rule, an error of an otherwise successful evaluation
    /// ([`super::uncontracted_ledger::DiagramLedger::close`]); `result`
    /// unchanged without a ledger.
    fn close_ledger<T>(&mut self, result: Result<T>) -> Result<T> {
        let Some(ledger) = self.ledger.take() else {
            return result;
        };
        let closed = ledger.close(result.is_ok());
        let value = result?;
        closed?;
        Ok(value)
    }

    fn counterterm_terms(&mut self) -> Result<Atom> {
        if self.graph.compute_dod(&self.plan.support) < 0 {
            self.log_timing();
            return Ok(Atom::Zero);
        }
        let mut prepared = Atom::Zero;
        if ir_hard_keys() {
            self.log_ir_hard_keys();
        }
        if ir_hard_census().is_some() {
            self.log_ir_hard_census();
        }
        if self.rstar_terms != RStarTerms::All
            || self.top_mass.is_some_and(|mode| mode != TopMassTerms::Keep)
        {
            super::strict::fallback("rstar_partial_terms", || {
                format!(
                    "graph {}: GAMMALOOP_RSTAR_TERMS={} GAMMALOOP_RSTAR_TOP_MASS_TERMS={:?} evaluate part of the counterterm",
                    self.graph.name, self.rstar_terms.as_str(), self.top_mass
                )
            })?;
        }
        if ir_hard_dryrun() {
            // Terminal sink (review 7 finding 3): refused at the point of use
            // under a request, whatever the start-up check saw.
            if super::sink::request_installed() {
                return Err(super::sink::error(format!(
                    "graph {}: GAMMALOOP_IR_HARD_DRYRUN (memoised) is on under a capture request",
                    self.graph.name
                )));
            }
            super::strict::fallback("ir_hard_dryrun", || {
                format!(
                    "graph {}: GAMMALOOP_IR_HARD_DRYRUN returns the counterterm as zero",
                    self.graph.name
                )
            })?;
            self.log_timing();
            return Ok(Atom::Zero);
        }
        for (index, term) in self.plan.ordinary_uv.iter().enumerate() {
            if term
                .remainder
                .is_scaleless(self.graph, self.plan.marked_edge)
            {
                continue;
            }
            // GAMMALOOP_RSTAR_TERMS: the bare term is the empty spinney.
            if !self.keeps_term(!term.counterterms.is_empty()) {
                continue;
            }
            // Terminal sink (H4): the term label of this remainder; a claimed
            // root counts it (R16: one disposition at H6 each).
            self.term_label = Some(super::sink::TermLabel::Ordinary {
                index: u32::try_from(index)?,
            });
            if let Some(slot) = self.terminal.as_mut() {
                slot.note_ordinary_term();
            }
            let value = self.integrate_ordinary(term);
            self.term_label = None;
            prepared += value?;
        }
        let plan = self.plan;
        let dropping = self.soft_line == SoftLine::Drop;
        if dropping {
            self.log_soft_lines();
        }
        for (correction_index, correction) in plan.ir.iter().enumerate() {
            // The soft-line rule: a structural zero, skipped whole.
            if dropping && plan.ir_soft_line.contains(&correction_index) {
                continue;
            }
            if self.rstar_terms.keeps(true) {
                let skip = match &self.soft_pair_zeros {
                    Some(zeros) => zeros[correction_index],
                    None => self.zero_soft_pair(correction)?,
                };
                if skip { continue; }
            }
            // GAMMALOOP_IR_HARD=child|child-check: the whole correction from
            // its integrated hard part H(γ); a decline takes today's terms.
            let child_mode = super::closed::child_mode();
            if child_mode != super::closed::ChildMode::Off
                && self.rstar_terms.keeps(true)
                && let Some(value) =
                    self.ir_correction_child(correction_index, correction, child_mode)?
            {
                prepared += value;
                continue;
            }
            for (term_index, term) in correction.preparation.iter().enumerate() {
                if term
                    .remainder
                    .is_scaleless(self.graph, self.plan.marked_edge)
                {
                    continue;
                }
                // GAMMALOOP_RSTAR_TERMS: every IR correction is a nonbare term.
                if !self.keeps_term(true) {
                    continue;
                }
                prepared += self.ir_term_today(correction_index, correction, term_index, term)?;
            }
        }
        let result = -self.poles(&prepared)?;
        self.log_top_level();
        self.log_timing();
        Ok(result)
    }

    /// The corrections this evaluation drops by the soft-line rule
    /// ([`RStarPlan::ir_soft_line`], [`SoftLine::Drop`]): one
    /// `route:ir_soft_line_dropped` per correction and evaluation (a Q root
    /// counts once per closure), and an `IR_SOFT_LINE` line with the soft
    /// edges.
    fn log_soft_lines(&self) {
        for _ in &self.plan.ir_soft_line {
            super::strict::route("ir_soft_line_dropped");
        }
        if super::plan::uv_children_log() {
            let soft = self
                .plan
                .ir_soft_line
                .iter()
                .map(|&index| {
                    self.edges(&self.plan.ir[index].forest[0].steps[0].argument.remaining)
                })
                .collect::<Vec<_>>()
                .join(";");
            eprintln!(
                "IR_SOFT_LINE graph={} channel={} dropped={} kept={} soft={soft}",
                self.graph.name,
                self.channel.0.replace(' ', "_"),
                self.plan.ir_soft_line.len(),
                self.plan.ir.len() - self.plan.ir_soft_line.len()
            );
        }
    }

    /// One IR correction term on today's path (closed or projected moments,
    /// then the generic or analytic outer step): its contribution to the
    /// prepared sum.
    fn ir_term_today(
        &mut self,
        correction_index: usize,
        correction: &IrCorrection,
        term_index: usize,
        term: &UvPreparationTerm,
    ) -> Result<Atom> {
        let _kind = idenso::strict::kind_guard("ir-term-today");
        let mut prepared = Atom::Zero;
        // The hard part feeds quotient counterterms (a `K` each): it
        // keeps its open root slots, closed after the quotient below.
        let hard = self.open_remainder(term)?;
        let order = usize::try_from(correction.taylor_order)?;
        // GAMMALOOP_IR_DIRAC_CLOSURE=on|check: the moments of the hard part
        // with its open Dirac line closed into a trace, reassembled.
        let (hard, today) = if self.ir_dirac == IrDiracMode::Off {
            let today =
                self.ir_term_moments(correction_index, correction, term_index, term, &hard, order)?;
            (hard, today)
        } else {
            self.ir_term_dirac(correction_index, correction, term_index, term, hard, order)?
        };
        let TermMoments {
            moments,
            use_closed,
            taylor_seconds,
            taylor_bytes,
            project_seconds,
            project_bytes,
        } = today;
        let downstream_started = Instant::now();
        let quotient_before = self.quotient_elapsed;
        let integration_before = self.integration_elapsed;
        // GAMMALOOP_IR_OUTER (any R* root; closed moments only).
        let outer = top_mass::ir_outer()?;
        let analytic = if outer == top_mass::IrOuter::Analytic || outer == top_mass::IrOuter::Check
        {
            let started = Instant::now();
            let outcome = if !use_closed {
                Err("not_closed".to_owned())
            } else {
                self.ir_outer_analytic(&hard, &correction.forest, &moments)?
            };
            Some((outcome, started.elapsed().as_secs_f64()))
        } else {
            None
        };
        let generic_started = Instant::now();
        let analytic_value = match &analytic {
            Some((Ok((value, _)), _)) if outer == top_mass::IrOuter::Analytic => {
                Some(value.clone())
            }
            _ => None,
        };
        let generic_value = if let Some(value) = analytic_value {
            prepared += value;
            None
        } else {
            let mut generic = Atom::Zero;
            // GAMMALOOP_IR_SOFT_LINE=check: a correction the soft-line rule
            // matches must be literally zero here, in every forest.
            let checking = self.soft_line == SoftLine::Check
                && self.plan.ir_soft_line.contains(&correction_index);
            for (forest_index, forest) in correction.forest.iter().enumerate() {
                let mut expression = Atom::Zero;
                for (coefficient, insertion) in &moments {
                    expression += coefficient * self.ir_forest(forest, insertion)?;
                }
                // Decided on the integrand (closed moments times the
                // immediate quotient values), identically with and without
                // the sink: the same integration ids are consumed.
                if !expression.is_zero() {
                    if checking {
                        // A failed check, which no fallback declines.
                        return Err(super::ir_dirac::diagnostic_failure(eyre!(
                            "GAMMALOOP_IR_SOFT_LINE=check: the one-line soft correction {} corr={correction_index} term={term_index} (hard {}, soft {}) is not literally zero: {} moments give {expression}",
                            self.graph.name,
                            self.edges(&correction.hard),
                            self.edges(&forest.steps[0].argument.remaining),
                            moments.len()
                        )));
                    }
                    if let Some(closure) = &self.root_closure {
                        expression *= closure;
                    }
                    // Every IR outer integration (the total); its route is
                    // counted by `integrate_ir_outer` (lane irb).
                    super::strict::route("ir_outer_integral");
                    let at = IrOuterAt {
                        correction: correction_index,
                        term: term_index,
                        forest: forest_index,
                    };
                    // Terminal sink (H5): the label of this outer integration.
                    self.term_label = Some(super::sink::TermLabel::IrOuter {
                        correction: u32::try_from(correction_index)?,
                        term: u32::try_from(term_index)?,
                        forest: u32::try_from(forest_index)?,
                    });
                    let value = self.integrate_ir_outer(&hard, &expression, at);
                    self.term_label = None;
                    generic += value?;
                }
            }
            if checking {
                super::strict::route("ir_soft_line_checked");
                if super::plan::uv_children_log() {
                    eprintln!(
                        "IR_SOFT_LINE_CHECK graph={} channel={} corr={correction_index} term={term_index} soft={} moments={} zero=true",
                        self.graph.name,
                        self.channel.0.replace(' ', "_"),
                        self.edges(&correction.forest[0].steps[0].argument.remaining),
                        moments.len()
                    );
                }
            }
            prepared += &generic;
            Some(generic)
        };
        let generic_seconds = generic_started.elapsed().as_secs_f64();
        if outer != top_mass::IrOuter::Unset {
            let (outcome, stats, analytic_seconds) = match &analytic {
                None => ("generic".to_owned(), String::new(), 0.0),
                Some((Ok((_, stats)), seconds)) => ("analytic".to_owned(), stats.clone(), *seconds),
                Some((Err(reason), seconds)) => {
                    (format!("declined:{reason}"), String::new(), *seconds)
                }
            };
            let check = match (&analytic, &generic_value) {
                (Some((Ok((value, _)), _)), Some(generic)) if outer == top_mass::IrOuter::Check => {
                    let difference = self.poles(&(generic - value))?;
                    if !difference.is_zero() {
                        // A failed comparison, which no fallback declines.
                        return Err(super::ir_dirac::diagnostic_failure(eyre!(
                            "GAMMALOOP_IR_OUTER=check: the analytic IR outer Taylor differs for {} corr={correction_index} term={term_index}: poles {difference}",
                            self.graph.name
                        )));
                    }
                    " check=equal"
                }
                _ => "",
            };
            eprintln!(
                "IR_OUTER graph={} corr={correction_index} term={term_index} rem_loops={} order={order} moments={} forests={} outcome={outcome}{stats}{check} analytic_s={analytic_seconds:.3} generic_s={generic_seconds:.3}",
                self.graph.name,
                term.remainder.loops,
                moments.len(),
                correction.forest.len(),
            );
        }
        if ir_hard_keys() {
            eprintln!(
                "IR_HARD_COST graph={} corr={correction_index} term={term_index} rem_loops={} taylor_s={taylor_seconds:.3} taylor_bytes={taylor_bytes} project_s={project_seconds:.3} project_bytes={project_bytes} moments={} quotient_s={:.3} integrate_s={:.3} downstream_s={:.3}",
                self.graph.name,
                term.remainder.loops,
                moments.len(),
                (self.quotient_elapsed - quotient_before).as_secs_f64(),
                (self.integration_elapsed - integration_before).as_secs_f64(),
                downstream_started.elapsed().as_secs_f64(),
            );
        }
        Ok(prepared)
    }

    /// The `(coefficient, insertion)` moments of the hard part `hard` of one
    /// IR correction term at Taylor order `order`: closed
    /// (`GAMMALOOP_IR_HARD=closed|child`), else projected (today's path), with
    /// the `IR_CLOSED` line when the closed path is on.
    fn ir_term_moments(
        &self,
        correction_index: usize,
        correction: &IrCorrection,
        term_index: usize,
        term: &UvPreparationTerm,
        hard: &RStarIntegrand,
        order: usize,
    ) -> Result<TermMoments> {
        // GAMMALOOP_IR_HARD=closed|check (on under the default `child`: the
        // closed path is its fallback; `off`: the projected path).
        let mode = super::closed::closed_mode();
        let mut closed_stats = super::closed::ClosedStats::default();
        let closed_started = Instant::now();
        let closed_counted = vakint::timing::Snapshot::now();
        let closed = if mode == super::closed::ClosedMode::Off {
            None
        } else {
            Some(
                hard.closed_moments(order, &mut closed_stats)
                    .wrap_err("while computing closed hard moments")?,
            )
        };
        let closed_seconds = closed_started.elapsed().as_secs_f64();
        let closed_reduction = closed_counted.elapsed().fields();
        if mode == super::closed::ClosedMode::On
            && let Some(Err(reason)) = &closed
        {
            super::strict::fallback("ir_closed_declined", || {
                format!("graph {} IR correction {correction_index} term {term_index}: {reason}", self.graph.name)
            })?;
        }
        let use_closed = mode == super::closed::ClosedMode::On && matches!(closed, Some(Ok(_)));
        // The moments' route for this kind of run (GAMMALOOP_IR_HARD); a
        // closed decline never reaches here inside the strict scope.
        super::strict::route(if use_closed { "ir_term:closed" } else { "ir_term:projected" });
        let (mut taylor_seconds, mut taylor_bytes, mut project_seconds, mut project_bytes) =
            (0.0, 0, 0.0, 0);
        let today = if use_closed {
            None
        } else {
            if ir_hard_declare() {
                self.log_ir_hard_declaration(correction_index, correction, term_index, term, hard);
            }
            let cost_started = Instant::now();
            let polynomial = hard
                .taylor(order)
                .wrap_err("while Taylor-expanding the prepared hard component")?;
            taylor_seconds = cost_started.elapsed().as_secs_f64();
            taylor_bytes = polynomial.as_view().get_byte_size();
            let project_started = Instant::now();
            let covariant = hard.project_hard(&polynomial)?;
            drop(polynomial);
            project_seconds = project_started.elapsed().as_secs_f64();
            project_bytes = covariant.as_view().get_byte_size();
            Some(hard_moments(&covariant, hard.soft_edges()).wrap_err_with(|| {
                format!(
                    "while separating hard moments: hard={}, remaining={}, soft={:?}, covariant={covariant}",
                    correction.hard.string_label(),
                    term.remainder.remaining.string_label(),
                    hard.soft_edges(),
                )
            })?)
        };
        if let Some(closed) = &closed {
            let (outcome, check) = match (closed, &today) {
                (Err(reason), _) => (format!("declined:{reason}"), String::new()),
                (Ok(_), None) => ("closed".to_owned(), String::new()),
                (Ok(moments), Some(reference)) => {
                    let point = |rows: &[(Atom, Atom)]| {
                        rows.iter()
                            .fold(Atom::Zero, |sum, (coefficient, insertion)| {
                                sum + super::closed::random_point(coefficient)
                                    * super::closed::random_point(insertion)
                            })
                    };
                    let mut ours = moments
                        .iter()
                        .map(|(_, i)| i.to_canonical_string())
                        .collect::<Vec<_>>();
                    let mut theirs = reference
                        .iter()
                        .map(|(_, i)| i.to_canonical_string())
                        .collect::<Vec<_>>();
                    ours.sort();
                    theirs.sort();
                    let equal = (point(moments) - point(reference)).is_zero();
                    (
                        "checked".to_owned(),
                        format!(
                            " equal={equal} insertions_same={} ours={} today={}",
                            ours == theirs,
                            ours.len(),
                            theirs.len()
                        ),
                    )
                }
            };
            eprintln!(
                "IR_CLOSED graph={} corr={correction_index} term={term_index} hard_loops={} rem_loops={} order={order} outcome={outcome}{check} slots={} sectors={} odd={} closures={} seconds={closed_seconds:.3}{closed_reduction} taylor_s={:.3} polarize_s={:.3} close_s={:.3} taylor_bytes={} closed_bytes={} certified={} uncertified={} dropped_zero={} zero_test_skipped={} today_taylor_s={taylor_seconds:.3} today_project_s={project_seconds:.3} today_taylor_bytes={taylor_bytes} today_project_bytes={project_bytes} edges={}",
                self.graph.name,
                self.graph.n_loops(&correction.hard),
                term.remainder.loops,
                closed_stats.slots,
                closed_stats.sectors,
                closed_stats.odd_sectors,
                closed_stats.closures,
                closed_stats.taylor_seconds,
                closed_stats.polarize_seconds,
                closed_stats.close_seconds,
                closed_stats.taylor_bytes,
                closed_stats.closed_bytes,
                closed_stats.certified,
                closed_stats.uncertified,
                closed_stats.dropped_zero,
                closed_stats.zero_test_skipped,
                self.edges(&correction.hard),
            );
        }
        let moments = match (today, closed) {
            (Some(today), _) => today,
            (None, Some(Ok(closed))) => closed,
            _ => unreachable!("the closed path runs only when it succeeded"),
        };
        Ok(TermMoments {
            moments,
            use_closed,
            taylor_seconds,
            taylor_bytes,
            project_seconds,
            project_bytes,
        })
    }

    /// The IR Dirac closure of an IR correction (cached per correction): the
    /// closure of its hard part's open Dirac line, or the decline reason. An
    /// error while reading the shape declines too (fail closed).
    ///
    /// Skeleton mode (strict scope, G5/G7 of its census): a decline that is a
    /// case distinction ([`super::expression::dirac_decline_is_kind`]: no
    /// Dirac line, or a shape that is neither a Dirac vertex nor a
    /// self-energy) is counted as `route:ir_dirac_open:<reason>`; every other
    /// decline (`fallback:ir_dirac_declined`) and an error while reading the
    /// shape (`fallback:ir_dirac_shape_error`) are hard errors.
    fn ir_dirac_boundary(
        &mut self,
        correction_index: usize,
        correction: &IrCorrection,
    ) -> Result<std::result::Result<DiracBoundary, String>> {
        if let Some(boundary) = self.ir_dirac_boundaries.get(&correction_index) {
            return Ok(boundary.clone());
        }
        let boundary =
            match super::ir_dirac::boundary(self.graph, &correction.hard, correction.taylor_order) {
                Ok(boundary) => boundary,
                Err(error) => {
                    super::strict::fallback("ir_dirac_shape_error", || {
                        format!(
                            "graph {} IR correction {correction_index}: {error:#}",
                            self.graph.name
                        )
                    })?;
                    Err(format!("error:{error}")
                        .chars()
                        .map(|c| if c.is_whitespace() { '_' } else { c })
                        .take(160)
                        .collect())
                }
            };
        if let Err(reason) = &boundary {
            if super::expression::dirac_decline_is_kind(reason) {
                super::strict::route(&format!("ir_dirac_open:{reason}"));
            } else if !reason.starts_with("error:") {
                super::strict::fallback("ir_dirac_declined", || {
                    format!(
                        "graph {} IR correction {correction_index}: {reason}",
                        self.graph.name
                    )
                })?;
            }
        }
        self.ir_dirac_boundaries
            .insert(correction_index, boundary.clone());
        Ok(boundary)
    }

    /// One `IR_DIRAC` line (`GAMMALOOP_IR_DIRAC_CLOSURE=on|check`).
    #[allow(clippy::too_many_arguments)]
    fn log_ir_dirac(
        &self,
        correction_index: usize,
        correction: &IrCorrection,
        term: &str,
        path: &str,
        rem_loops: usize,
        boundary: Option<&DiracBoundary>,
        outcome: &str,
        seconds: f64,
        today_seconds: Option<f64>,
    ) {
        #[cfg(test)]
        super::ir_dirac::count(format!(
            "{path}:{}:{}",
            super::ir_dirac::kind_label(boundary),
            outcome.split(':').take(2).collect::<Vec<_>>().join(":")
        ));
        eprintln!(
            "IR_DIRAC graph={} corr={correction_index} term={term} path={path} hard_loops={} rem_loops={rem_loops} omega={} kind={} outcome={outcome} seconds={seconds:.3}{} edges={}",
            self.graph.name,
            self.graph.n_loops(&correction.hard),
            correction.taylor_order,
            super::ir_dirac::kind_label(boundary),
            today_seconds.map_or_else(String::new, |seconds| format!(" today_s={seconds:.3}")),
            self.edges(&correction.hard),
        );
    }

    /// `GAMMALOOP_IR_DIRAC_CLOSURE=on|check` for one IR correction term on
    /// today's path: the moments of the hard part closed by its Dirac closure
    /// (`open` times the closure, in `open`'s loop basis) and reassembled
    /// ([`super::ir_dirac::reassemble`]), with that closed hard part for the
    /// downstream integration; on a decline, `open` and its moments. In
    /// `check` the open moments are computed too and must agree
    /// (`IR_DIRAC_CHECK`, an error otherwise). One `IR_DIRAC` line.
    fn ir_term_dirac(
        &mut self,
        correction_index: usize,
        correction: &IrCorrection,
        term_index: usize,
        term: &UvPreparationTerm,
        open: RStarIntegrand,
        order: usize,
    ) -> Result<(RStarIntegrand, TermMoments)> {
        let started = Instant::now();
        let label = term_index.to_string();
        let rem_loops = term.remainder.loops;
        let boundary = match self.ir_dirac_boundary(correction_index, correction)? {
            Ok(boundary) => boundary,
            Err(reason) => {
                let today = self.ir_term_moments(
                    correction_index,
                    correction,
                    term_index,
                    term,
                    &open,
                    order,
                )?;
                self.log_ir_dirac(
                    correction_index,
                    correction,
                    &label,
                    "today",
                    rem_loops,
                    None,
                    &format!("declined:{reason}"),
                    started.elapsed().as_secs_f64(),
                    None,
                );
                return Ok((open, today));
            }
        };
        let hard = open.times_momentum_free(&boundary.closure)?;
        let closed =
            self.ir_term_moments(correction_index, correction, term_index, term, &hard, order)?;
        let rows = match super::ir_dirac::reassemble(&closed.moments, &boundary) {
            Ok(rows) => rows,
            Err(reason) => {
                // G6 of the skeleton-mode census: the open moments would be
                // recomputed; a hard error inside the strict scope.
                super::strict::fallback("ir_dirac_reassembly_declined", || {
                    format!(
                        "graph {} IR correction {correction_index} term {term_index}: {reason}",
                        self.graph.name
                    )
                })?;
                drop(hard);
                let today = self.ir_term_moments(
                    correction_index,
                    correction,
                    term_index,
                    term,
                    &open,
                    order,
                )?;
                self.log_ir_dirac(
                    correction_index,
                    correction,
                    &label,
                    "today",
                    rem_loops,
                    Some(&boundary),
                    &format!("declined:{reason}"),
                    started.elapsed().as_secs_f64(),
                    None,
                );
                return Ok((open, today));
            }
        };
        let closed_seconds = started.elapsed().as_secs_f64();
        let today_seconds = if self.ir_dirac == IrDiracMode::Check {
            let open_started = Instant::now();
            let reference =
                self.ir_term_moments(correction_index, correction, term_index, term, &open, order)?;
            let open_seconds = open_started.elapsed().as_secs_f64();
            let agreement = super::ir_dirac::agree(
                &closed.moments,
                &rows,
                &reference.moments,
                &boundary,
                None,
            )?;
            self.log_ir_dirac_check(
                correction_index,
                correction,
                &label,
                "today",
                &boundary,
                agreement,
                closed_seconds,
                open_seconds,
            )?;
            Some(open_seconds)
        } else {
            None
        };
        drop(open);
        super::strict::route(&format!(
            "ir_dirac_closed:{}",
            super::ir_dirac::kind_label(Some(&boundary))
        ));
        self.log_ir_dirac(
            correction_index,
            correction,
            &label,
            "today",
            rem_loops,
            Some(&boundary),
            "closed",
            closed_seconds,
            today_seconds,
        );
        Ok((
            hard,
            TermMoments {
                moments: rows,
                ..closed
            },
        ))
    }

    /// One `IR_DIRAC_CHECK` line; an error when the closed moments differ
    /// from the open ones (a [`super::ir_dirac::DiagnosticFailure`], which no
    /// fallback declines).
    #[allow(clippy::too_many_arguments)]
    fn log_ir_dirac_check(
        &self,
        correction_index: usize,
        correction: &IrCorrection,
        term: &str,
        path: &str,
        boundary: &DiracBoundary,
        agreement: super::ir_dirac::Agreement,
        closed_seconds: f64,
        open_seconds: f64,
    ) -> Result<()> {
        #[cfg(test)]
        super::ir_dirac::count_check(agreement);
        eprintln!(
            "IR_DIRAC_CHECK graph={} corr={correction_index} term={term} path={path} hard_loops={} omega={} kind={} identical={} equal={} structure={} coefficients={} closed_s={closed_seconds:.3} open_s={open_seconds:.3} through={} full={} first_difference={}",
            self.graph.name,
            self.graph.n_loops(&correction.hard),
            correction.taylor_order,
            super::ir_dirac::kind_label(Some(boundary)),
            agreement.identical,
            agreement.equal(),
            agreement.structure,
            agreement.coefficients,
            agreement.through_label(),
            agreement.full,
            agreement.first_difference_label(),
        );
        if !agreement.equal() {
            return Err(super::ir_dirac::diagnostic_failure(eyre!(
                "IR_DIRAC_CHECK: the Dirac-closed IR hard part of {} corr={correction_index} term={term} ({path}) differs from the open one: through={} first_difference={} full={}: {agreement:?}",
                self.graph.name,
                agreement.through_label(),
                agreement.first_difference_label(),
                agreement.full,
            )));
        }
        Ok(())
    }

    /// `GAMMALOOP_IR_HARD=child|child-check` for one IR correction: its
    /// contribution `Σ_F Σ_j T_comp[h_j Z̃_F(G/γ; E_j) closure]` from the
    /// integrated hard part ([`Self::ir_hard_child`]), or `None` when the
    /// child route declines (today's terms follow). In `child-check` today's
    /// terms are computed too, their pole parts must equal the child value's
    /// (an error otherwise), and today's value is used. One `IR_HARD_CHILD`
    /// line per correction.
    fn ir_correction_child(
        &mut self,
        correction_index: usize,
        correction: &IrCorrection,
        mode: super::closed::ChildMode,
    ) -> Result<Option<Atom>> {
        let started = Instant::now();
        let counted = vakint::timing::Snapshot::now();
        // GAMMALOOP_IR_HARD_CHILD_GUARD=1 (opt-in): the closed path's scoped
        // budget around the whole H(γ). Off by default: its RSS checks run
        // inside every vakint integration of H and cost as much system time
        // as the work itself (L4s: 370 s sys against 4 s); the process
        // budget (BETA_PROCESS_RSS_LIMIT_GIB) applies either way.
        static GUARD: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| {
            matches!(
                std::env::var("GAMMALOOP_IR_HARD_CHILD_GUARD")
                    .as_deref()
                    .map(str::trim),
                Ok("1")
            )
        });
        // GAMMALOOP_IR_HARD_CHILD_SELECT=all|omega1|omega1-spinor (default
        // omega1, production since r5i): which corrections take the child
        // route; the others stay on the closed path. `all` (or any other
        // value): every correction. `omega1`: hard Taylor order ω >= 1 only
        // (order-0 hard parts close to a few scalar channels, cheaper than an
        // open tensor integration); `omega1-spinor`: also ω = 0 with spinor
        // slots (which the closed path declines to the projected path).
        static SELECT: std::sync::LazyLock<u8> =
            std::sync::LazyLock::new(|| {
                match std::env::var("GAMMALOOP_IR_HARD_CHILD_SELECT")
                    .as_deref()
                    .map(str::trim)
                {
                    Err(std::env::VarError::NotPresent) | Ok("omega1") => 1,
                    Ok("omega1-spinor") => 2,
                    _ => 0,
                }
            });
        if *SELECT != 0 && correction.taylor_order < 1 {
            let spinor = *SELECT == 2
                && correction
                    .preparation
                    .iter()
                    .find(|term| term.counterterms.is_empty())
                    .and_then(|term| self.open_remainder(term).ok())
                    .and_then(|hard| super::closed::open_slot_list(hard.routed_expression()).ok())
                    .is_some_and(|slots| slots.iter().any(|(rep, _)| !rep.contains("mink")));
            if !spinor {
                eprintln!(
                    "IR_HARD_CHILD graph={} corr={correction_index} hard_loops={} omega={} outcome=skipped:select seconds=0.000 reduce_s=0.000 lower_s=0.000 edges={}",
                    self.graph.name,
                    self.graph.n_loops(&correction.hard),
                    correction.taylor_order,
                    self.edges(&correction.hard),
                );
                return Ok(None);
            }
        }
        #[cfg(test)]
        let attempt_scope = self
            .plan
            .root_boundary
            .is_none()
            .then(super::depth::child_attempt_scope);
        #[cfg(test)]
        let guard =
            super::depth::child_guard(super::ir_dirac::test_child_guard().unwrap_or(*GUARD));
        #[cfg(not(test))]
        let guard = super::depth::child_guard(*GUARD);
        // GAMMALOOP_UNCONTRACTED_NUMERATOR on / check: the correction's K3
        // records in a section of the diagram ledger, reclassified when the
        // correction declines (`None` off; dropped on an error: unchanged)
        let section = super::uncontracted_ledger::Section::open();
        let close_section = |end: super::uncontracted_ledger::SectionEnd| match section {
            Some(section) => section.close(end),
            None => Ok(()),
        };
        let mut route_returned = false;
        let attempt = if mode == super::closed::ChildMode::Check || !guard {
            let attempt = self.ir_hard_child(correction_index, correction)?;
            route_returned = true;
            attempt
        } else {
            // Fail-closed under the closed path's scoped budget
            // (GAMMALOOP_IR_HARD_BUDGET_GIB over the RSS now): an exhausted
            // budget, an error or a panic declines the correction; a failed
            // comparison (a diagnostic failure) fails it as without the guard.
            // IRH-DEPTH round 4: the strict alarm (super::depth::DepthAlarm)
            // is never declined either: raised by this evaluation or by any
            // nested one (a decorated quotient's or a UV child's R*, also
            // replayed by the counterterm cache), it is returned as the error.
            // A K3 CHECK mismatch or an undesigned K3 refusal is a diagnostic
            // failure on this stack (and an uncontracted::Failure).
            let limit = super::closed::budget_extra_bytes()
                .and_then(|extra| super::expression::process_rss_now().map(|rss| rss + extra));
            let guarded = super::ir_dirac::guarded_unless_diagnostic(
                limit,
                super::expression::memory_release(),
                || {
                    let attempt = self.ir_hard_child(correction_index, correction);
                    // the route's own value or decline (not a caught error)
                    route_returned = attempt.is_ok();
                    attempt
                },
            );
            let attempt = match guarded {
                Ok(attempt) => attempt,
                Err(error) => {
                    eprintln!(
                        "IR_HARD_CHILD graph={} corr={correction_index} hard_loops={} omega={} outcome={} seconds={:.3} edges={}",
                        self.graph.name,
                        self.graph.n_loops(&correction.hard),
                        correction.taylor_order,
                        if super::ir_dirac::is_diagnostic_failure(&error) {
                            "error:diagnostic"
                        } else {
                            "error:depth_strict"
                        },
                        started.elapsed().as_secs_f64(),
                        self.edges(&correction.hard),
                    );
                    return Err(error);
                }
            };
            attempt
        };
        #[cfg(test)]
        drop(attempt_scope);
        let seconds = started.elapsed().as_secs_f64();
        let reduction = counted.elapsed().fields();
        // with the switch on or check, a route decline after taken K3
        // values (on) and a panic or error the guard caught are failures
        // (pre-review of the U7a delta, findings 3 and 4): the diagram
        // fails, nothing falls back silently
        if let Err(failure) = close_section(match &attempt {
            Ok(_) => super::uncontracted_ledger::SectionEnd::Kept,
            Err(reason) if route_returned => {
                super::uncontracted_ledger::SectionEnd::RouteDeclined(reason.clone())
            }
            Err(reason) if reason == "budget" => {
                super::uncontracted_ledger::SectionEnd::GuardBudget
            }
            Err(reason) => super::uncontracted_ledger::SectionEnd::GuardFailure(reason.clone()),
        }) {
            eprintln!(
                "IR_HARD_CHILD graph={} corr={correction_index} hard_loops={} omega={} outcome=error:uncontracted:{} seconds={seconds:.3}{reduction} edges={}",
                self.graph.name,
                self.graph.n_loops(&correction.hard),
                correction.taylor_order,
                attempt.as_ref().err().map_or("?", String::as_str),
                self.edges(&correction.hard),
            );
            return Err(super::ir_dirac::diagnostic_failure(failure.wrap_err(
                format!(
                    "the IR correction corr={correction_index} of {}",
                    self.graph.name
                ),
            )));
        }
        let (value, stats) = match attempt {
            Ok(outcome) => outcome,
            Err(reason) => {
                eprintln!(
                    "IR_HARD_CHILD graph={} corr={correction_index} hard_loops={} omega={} outcome=declined:{reason} seconds={seconds:.3}{reduction} edges={}",
                    self.graph.name,
                    self.graph.n_loops(&correction.hard),
                    correction.taylor_order,
                    self.edges(&correction.hard),
                );
                return Ok(None);
            }
        };
        let (value, check) = if mode == super::closed::ChildMode::Check {
            let today_started = Instant::now();
            let mut today = Atom::Zero;
            for (term_index, term) in correction.preparation.iter().enumerate() {
                if term
                    .remainder
                    .is_scaleless(self.graph, self.plan.marked_edge)
                {
                    continue;
                }
                today += self.ir_term_today(correction_index, correction, term_index, term)?;
            }
            let difference = self.poles(&(&today - &value))?;
            // A massive-route quotient Z̃ (GAMMALOOP_IR_QUOTIENT massive or
            // off) carries non-local log(mUV) pieces that cancel only in
            // the complete sum; they depend on how the insertion is written
            // (its boundary momenta), so the two routes may differ there
            // alone. Classified, never accepted silently: `equal_mod_log_mUV`.
            let verdict = if difference.is_zero() {
                "equal"
            } else {
                let mass = GS.m_uv_vacuum;
                let without = difference
                    .replace_map(|view, _, out| {
                        if let symbolica::atom::AtomView::Fun(function) = view
                            && function.get_symbol() == Symbol::LOG
                            && view.contains_symbol(mass)
                        {
                            **out = Atom::Zero;
                        }
                    })
                    .expand();
                ensure!(
                    without.is_zero(),
                    "GAMMALOOP_IR_HARD=child-check: the child IR hard part differs for {} corr={correction_index}: poles {difference}",
                    self.graph.name
                );
                "equal_mod_log_mUV"
            };
            let today_zero = self.poles(&today)?.is_zero();
            (
                today,
                format!(
                    " check={verdict} today_poles_zero={today_zero} today_s={:.3}",
                    today_started.elapsed().as_secs_f64()
                ),
            )
        } else {
            (value, String::new())
        };
        super::depth::note(&mut self.depth, |counts| &mut counts.taken);
        if self.plan.root_boundary.is_some() {
            super::depth::note(&mut self.depth, |counts| &mut counts.nested_taken);
        }
        eprintln!(
            "IR_HARD_CHILD graph={} corr={correction_index} hard_loops={} omega={} outcome=child{stats}{check} seconds={seconds:.3}{reduction} edges={}",
            self.graph.name,
            self.graph.n_loops(&correction.hard),
            correction.taylor_order,
            self.edges(&correction.hard),
        );
        Ok(Some(value))
    }

    /// `GAMMALOOP_IR_HARD=child`: the integrated IR hard part of one
    /// correction, `H(γ) = Σ_σ ∫ T_ω[γ/σ · Π Δ(σ_i)]` with the overall `Δ(γ)`
    /// among the σ (`preparation(…, true)`, exactly today's terms), computed as
    /// its own support root: each remainder keeps its open boundary slots, is
    /// truncated to grade `ω` in the boundary momenta (the crown of γ: soft
    /// lines and root legs), contracted in the UV children's edge basis
    /// (streamed when large), Taylor-expanded at the fixed reference mass and
    /// integrated by the UV children's single-mass call
    /// ([`RStarIntegrand::integrate`] → `integrate_polynomial`: `to_vakint` +
    /// `integrate_single_mass`; no `K`, finite parts kept). The Laurent depth
    /// is the remainder's loops plus the quotient's loops, the pole bound of
    /// `Z̃_F(G/γ)`, so that every product with the quotient is exact to
    /// `ε^-1`. The σ terms are summed per remainder loop count `L` (the
    /// analytic outer Taylor acts on `(M²)^{a-εL}`), read off as `Σ_j h_j E_j`
    /// by [`hard_moments`] (the same `(coefficient, insertion)` split as
    /// today's), and passed to [`Self::ir_outer_integrated`].
    fn ir_hard_child(
        &mut self,
        correction_index: usize,
        correction: &IrCorrection,
    ) -> Result<std::result::Result<(Atom, String), String>> {
        if self.epsilon != GS.dim_epsilon {
            return Ok(Err("epsilon_symbol".into()));
        }
        let omega = correction.taylor_order;
        let Ok(degree) = usize::try_from(omega) else {
            return Ok(Err("negative_order".into()));
        };
        let hard_loops = self.graph.n_loops(&correction.hard);
        let quotient_loops = self
            .graph
            .n_loops(&self.plan.support)
            .saturating_sub(hard_loops);
        let edge_basis = super::expression::ir_hard_child_edge_basis(omega);
        let (closures_before, integrated_before) = super::integrate::single_mass_counts();
        // The Laurent depth of H beyond its own poles: the quotient's loops
        // (the pole bound of Z̃_F(G/γ)), raised when the quotient factors
        // actually carry more poles (an inserted pole part outside γ, as in
        // a propagator-insertion surrogate); then H is computed again.
        // GAMMALOOP_IR_DIRAC_CLOSURE=on|check: every remainder of H(γ) closed
        // by the hard part's Dirac closure, the moments reassembled.
        let dirac = if self.ir_dirac == IrDiracMode::Off {
            None
        } else {
            Some(self.ir_dirac_boundary(correction_index, correction)?)
        };
        let closure = dirac
            .as_ref()
            .and_then(|boundary| boundary.as_ref().ok())
            .cloned();
        let dirac_check = closure.is_some() && self.ir_dirac == IrDiracMode::Check;
        // GAMMALOOP_UNCONTRACTED_NUMERATOR=check: the K3 records' own values
        // (today's where a term has none) are summed too, and the route's
        // value-dependent steps run on them as well (pre-review of the U7a
        // delta, finding 4: what mode on would do with the new values)
        let k3_check = super::uncontracted::switch().mode == super::uncontracted::Mode::Check;
        // IRH-DEPTH round 8b: THE certificate (TOPOLOGICAL-BOUND.md, the
        // coordinator's decision): `B = L_q + Σ k`, from the graph and the
        // declared order of every factor on the quotient side, each read on
        // its own, before any expression of the correction is built
        // (super::regularity::certify_graph_correction). The measured
        // valuation of the rows is a cross-check only: a need above `B` is the
        // typed, fatal DepthAlarm. Round 5's refusals (a factor that is not
        // provably regular, the settings normalisations, the IR Dirac closure)
        // still refuse the whole correction before H(γ) is integrated.
        let nested = self.plan.root_boundary.is_some();
        let opaque = matches!(
            self.root_projection(),
            super::regularity::RootProjection::Opaque
        );
        let certificate = super::regularity::certify_graph_correction(
            self.graph,
            &self.plan.support,
            &correction.hard,
            self.root_closure.as_ref(),
            self.root_projection(),
        )?
        .and_then(|certificate| {
            #[cfg(test)]
            if super::regularity::is_round3() {
                return Ok(certificate);
            }
            super::regularity::certify_vakint_normalisations(
                &self.uv_settings.vakint.additional_normalization,
                &self.uv_settings.vakint.normalization,
            )?;
            if let Some(boundary) = &closure {
                super::regularity::certify_dirac_closure(
                    &boundary.closure,
                    &boundary.normalization,
                )?;
            }
            Ok(certificate)
        });
        let certificate = match certificate {
            Ok(certificate) => certificate,
            Err(refused) if super::depth::guards() => {
                super::depth::note(&mut self.depth, |counts| &mut counts.corrections);
                if nested {
                    super::depth::note(&mut self.depth, |counts| &mut counts.nested);
                }
                eprintln!(
                    "IR_HARD_DEPTH_REGULARITY graph={} corr={correction_index} factor={} class={} detail={}",
                    self.graph.name,
                    refused.factor,
                    refused.class.label(),
                    refused.detail,
                );
                return Ok(self.refuse_depth(
                    correction_index,
                    correction,
                    0,
                    quotient_loops,
                    None,
                    quotient_loops,
                    0,
                    refused.class.label(),
                    &super::depth::Truncation::default(),
                ));
            }
            // Tests (the planner before IRH-DEPTH): no certificate.
            Err(_) => super::regularity::Certificate {
                quotient_loops,
                declared: Vec::new(),
            },
        };
        let declared = certificate.label();
        let bound = super::depth::planner_bound(Some(certificate.bound()), nested);
        super::depth::note(&mut self.depth, |counts| &mut counts.corrections);
        if nested {
            super::depth::note(&mut self.depth, |counts| &mut counts.nested);
        }
        if bound.is_none_or(|bound| bound > quotient_loops) {
            super::depth::note(&mut self.depth, |counts| &mut counts.bounded);
            if nested {
                super::depth::note(&mut self.depth, |counts| &mut counts.nested_bounded);
            }
        }
        // The declines to the generic path (the coordinator's decision 3),
        // loud and counted, before H(γ) is integrated: an opaque root
        // projector callback (release ruling R1: nothing certifies it, and
        // it is never probed), a declared order above 0 (C2: the hard part
        // and the surrogate coefficients are truncated for B = L_q only).
        #[cfg(test)]
        let declines = super::depth::guards() && !super::regularity::is_round3();
        #[cfg(not(test))]
        let declines = super::depth::guards();
        // C5: the steps of every forest partition the quotient G/γ, so their
        // regions' loops add up to L_q (the premise of B's (a) rows: each
        // step's K has at most its region's loops of poles). An assert in
        // debug builds; in release a forest that does not partition declines
        // (`forest_loops`, counted).
        let partition = correction.forest.iter().find_map(|forest| {
            let loops = forest
                .steps
                .iter()
                .map(|step| step.argument.loops)
                .sum::<usize>();
            (loops != quotient_loops).then_some(loops)
        });
        debug_assert!(
            partition.is_none() || !declines,
            "IRH-DEPTH: the steps of a forest of {} corr={correction_index} have {partition:?} loops, the quotient {quotient_loops}",
            self.graph.name
        );
        if declines && let Some(loops) = partition {
            return Ok(self.decline_child(
                correction_index,
                correction,
                quotient_loops,
                bound,
                &declared,
                "forest_loops",
                &format!("a forest's steps have {loops} loops, the quotient {quotient_loops}"),
            ));
        }
        if declines {
            let reason = match (opaque, certificate.positive()) {
                (true, _) => Some((
                    "opaque_projector",
                    "the root projector is an opaque callback (no typed regular form)".to_owned(),
                )),
                (_, Some(positive)) => Some((
                    "declared_order",
                    format!(
                        "{} {} has declared order {}",
                        positive.factor, positive.label, positive.k
                    ),
                )),
                _ => None,
            };
            if let Some((reason, detail)) = reason {
                return Ok(self.decline_child(
                    correction_index,
                    correction,
                    quotient_loops,
                    bound,
                    &declared,
                    reason,
                    &detail,
                ));
            }
        }
        // Tests only (BoundOverride::Unknown): an unknown B refuses before H.
        if bound.is_none() && super::depth::guards() {
            return Ok(self.refuse_depth(
                correction_index,
                correction,
                0,
                quotient_loops,
                None,
                quotient_loops,
                0,
                "unbounded",
                &super::depth::Truncation::default(),
            ));
        }
        // One attempt at `extra = B` (no retry: nothing measured decides the
        // depth). Tests may start deeper (with_start_extra) or, for the
        // planners before IRH-DEPTH, at L_q.
        let extra = super::depth::start_extra(quotient_loops, bound);
        let attempts = 1_usize;
        {
            let started = Instant::now();
            let mut groups = BTreeMap::<usize, Atom>::new();
            // check mode: H(γ) per loop count from the K3 records' values
            let mut on_groups = BTreeMap::<usize, Atom>::new();
            let mut any_ours = false;
            // The open H(γ) per loop count and the times (IR_DIRAC_CHECK).
            let mut open_groups = BTreeMap::<usize, Atom>::new();
            let (mut closed_seconds, mut open_seconds) = (0.0, 0.0);
            let mut representative = None;
            let mut soft = Vec::new();
            let mut terms = 0_usize;
            for (term_index, term) in correction.preparation.iter().enumerate() {
                if term
                    .remainder
                    .is_scaleless(self.graph, self.plan.marked_edge)
                {
                    continue;
                }
                let term_started = Instant::now();
                let term_counted = vakint::timing::Snapshot::now();
                let (closures, _) = super::integrate::single_mass_counts();
                let remainder = self.open_remainder(term)?;
                soft = remainder.soft_edges().to_vec();
                let (remainder, open) = match &closure {
                    Some(boundary) => {
                        let closed = remainder.times_momentum_free(&boundary.closure)?;
                        (closed, dirac_check.then_some(remainder))
                    }
                    None => (remainder, None),
                };
                let (value, routed_bytes) = self.integrate_ir_hard(
                    IrHardTerm {
                        correction_index,
                        term_index,
                        attempt: attempts,
                        hard: &correction.hard,
                        closure: closure.as_ref(),
                        omega,
                        degree,
                        extra,
                        edge_basis,
                    },
                    term,
                    remainder,
                    &soft,
                )?;
                let ours = take_k3_ours();
                if k3_check {
                    any_ours |= ours.is_some();
                    *on_groups.entry(term.remainder.loops).or_insert(Atom::Zero) +=
                        ours.unwrap_or_else(|| value.clone());
                }
                eprintln!(
                    "IR_HARD_CHILD_TERM graph={} corr={correction_index} term={term_index} attempt={attempts} hard_loops={hard_loops} rem_loops={} children={} omega={omega} edge={edge_basis} extra_depth={extra} routed_bytes={routed_bytes} h_bytes={} closures={} seconds={:.3}{} edges={}",
                    self.graph.name,
                    term.remainder.loops,
                    term.counterterms.len(),
                    value.as_view().get_byte_size(),
                    super::integrate::single_mass_counts().0 - closures,
                    term_started.elapsed().as_secs_f64(),
                    term_counted.elapsed().fields(),
                    self.edges(&correction.hard),
                );
                let term_seconds = term_started.elapsed().as_secs_f64();
                closed_seconds += term_seconds;
                let open_term_seconds = match open {
                    Some(open) => {
                        let open_started = Instant::now();
                        let open = open.with_ir_hard_truncation(&soft, omega)?;
                        let open_value = self
                            .integrate_ir_hard_term(&open, &soft, degree, extra, edge_basis)
                            .wrap_err_with(|| {
                                format!(
                                    "while integrating the open IR hard part corr={correction_index} term={term_index} of {} (IR_DIRAC_CHECK)",
                                    self.graph.name
                                )
                            })?;
                        *open_groups
                            .entry(term.remainder.loops)
                            .or_insert(Atom::Zero) += open_value;
                        let seconds = open_started.elapsed().as_secs_f64();
                        open_seconds += seconds;
                        Some(seconds)
                    }
                    None => None,
                };
                if let Some(boundary) = &dirac {
                    let outcome = match boundary {
                        Ok(_) => "closed".to_owned(),
                        Err(reason) => format!("declined:{reason}"),
                    };
                    self.log_ir_dirac(
                        correction_index,
                        correction,
                        &term_index.to_string(),
                        "child",
                        term.remainder.loops,
                        closure.as_ref(),
                        &outcome,
                        term_seconds,
                        open_term_seconds,
                    );
                }
                representative.get_or_insert(term_index);
                *groups.entry(term.remainder.loops).or_insert(Atom::Zero) += value;
                terms += 1;
            }
            let h_seconds = started.elapsed().as_secs_f64();
            let (closures_after, integrated_after) = super::integrate::single_mass_counts();
            let Some(representative) = representative else {
                return Ok(Ok((Atom::Zero, " terms=0".into())));
            };
            #[cfg(test)]
            if closure.is_some() {
                for (loops, h) in groups.iter_mut() {
                    *h = super::ir_dirac::mutate_closed(*loops, h)?;
                }
            }
            let mut rows = Vec::new();
            let mut h_bytes = 0;
            // IRH-DEPTH: groups whose truncated value vanishes show no row.
            let mut vanished_groups = 0_usize;
            // Per loop count: the closed moments and their reassembly.
            let mut closed_moments =
                BTreeMap::<usize, (Vec<(Atom, Atom)>, Vec<(Atom, Atom)>)>::new();
            for (loops, h) in &groups {
                h_bytes += h.as_view().get_byte_size();
                if h.is_zero() {
                    vanished_groups += 1;
                    continue;
                }
                let moments = match hard_moments(h, &soft) {
                    Ok(moments) => moments,
                    Err(error) => {
                        let reason = format!("{error}")
                            .chars()
                            .map(|c| if c.is_whitespace() { '_' } else { c })
                            .take(120)
                            .collect::<String>();
                        return Ok(Err(format!("moments:{reason}")));
                    }
                };
                if moments.is_empty() {
                    // Zero after expansion (hard_moments).
                    vanished_groups += 1;
                }
                let moments = match &closure {
                    Some(boundary) => match super::ir_dirac::reassemble(&moments, boundary) {
                        Ok(reassembled) => {
                            closed_moments.insert(*loops, (moments, reassembled.clone()));
                            reassembled
                        }
                        Err(reason) => {
                            // The closed H(γ) is not of the assumed form: the
                            // correction declines to today's terms.
                            self.log_ir_dirac(
                                correction_index,
                                correction,
                                "all",
                                "child",
                                *loops,
                                Some(boundary),
                                &format!("declined:{reason}"),
                                h_seconds,
                                None,
                            );
                            return Ok(Err(format!("dirac_{reason}")));
                        }
                    },
                    None => moments,
                };
                rows.extend(
                    moments
                        .into_iter()
                        .map(|(h, insertion)| (h, insertion, *loops)),
                );
            }
            if k3_check
                && any_ours
                && let Some(head) =
                    self.ir_route_on_values(&on_groups, &soft, closure.as_ref(), &rows)?
            {
                let code = format!(
                    "ir_hard_route:{}",
                    head.split(':').next().unwrap_or_default()
                );
                super::uncontracted_ledger::record_error(super::uncontracted::Kind::IrHard, &code);
                eprintln!(
                    "IR_HARD_CHILD_ON_VALUES graph={} corr={correction_index} attempt={attempts} outcome=error:{code} reason={head} edges={}",
                    self.graph.name,
                    self.edges(&correction.hard),
                );
                return Err(super::ir_dirac::diagnostic_failure(eyre!(
                    "UNCONTRACTED check: on the K3 records' values the IR hard child route of {} corr={correction_index} declines ({head}) where today's values pass: mode on would fall back to the closed path on a failure of the new path (error:{code})",
                    self.graph.name
                )));
            }
            if let (true, Some(boundary)) = (dirac_check, &closure) {
                let mut all_loops = groups
                    .keys()
                    .copied()
                    .collect::<std::collections::BTreeSet<_>>();
                all_loops.extend(open_groups.keys().copied());
                for loops in all_loops {
                    let (closed_rows, reassembled) =
                        closed_moments.remove(&loops).unwrap_or_default();
                    let open = open_groups.remove(&loops).unwrap_or_default();
                    let open_rows = if open.is_zero() {
                        Vec::new()
                    } else {
                        hard_moments(&open, &soft).wrap_err_with(|| {
                            format!(
                                "IR_DIRAC_CHECK: the open moments of {} corr={correction_index} loops={loops}",
                                self.graph.name
                            )
                        })?
                    };
                    // Through the justified order of H(γ): `extra` Laurent
                    // terms beyond its own poles, `ε^(extra - 1)`, the K3
                    // records' `valid_through` (today's integration of the
                    // open arm carries more orders, which no product with
                    // the quotient reaches).
                    let through = super::uncontracted::valid_order(loops + extra, loops);
                    let agreement = super::ir_dirac::agree(
                        &closed_rows,
                        &reassembled,
                        &open_rows,
                        boundary,
                        Some(through),
                    )?;
                    self.log_ir_dirac_check(
                        correction_index,
                        correction,
                        &format!("all_rem{loops}"),
                        "child",
                        boundary,
                        agreement,
                        closed_seconds,
                        open_seconds,
                    )?;
                }
            }
            #[cfg(test)]
            {
                // The hook rewrites returned rows (tests).
                super::depth::apply_row_hook(
                    &super::depth::HookSite {
                        hard_loops,
                        quotient_loops,
                        extra,
                        nested: self.plan.root_boundary.is_some(),
                        edges: self.edges(&correction.hard),
                    },
                    &mut rows,
                );
            }
            // C4: every row insertion E_j is free of ε (a leaf of the hard
            // numerator's tensor structure; its scalars are h_j's); otherwise
            // the correction declines before its quotient factors are built.
            if declines
                && let Some(row) = rows
                    .iter()
                    .position(|(_, insertion, _)| !super::depth::eps_free(insertion))
            {
                return Ok(self.decline_child(
                    correction_index,
                    correction,
                    quotient_loops,
                    bound,
                    &declared,
                    "insertion_not_eps_free",
                    &format!("row {row} of {}", rows.len()),
                ));
            }
            let hard = self.open_remainder(&correction.preparation[representative])?;
            let outer_started = Instant::now();
            let outcome = self.ir_outer_integrated(&hard, &correction.forest, &rows)?;
            let (value, outer_stats, valuations, zero_rows) = match outcome {
                Ok(outcome) => outcome,
                // Repair RC-S1: the outer polynomial is outside the typed
                // form's scope: a decline, loud and counted.
                Err(reason) if reason == PROJECTOR_SCOPE && super::depth::guards() => {
                    return Ok(self.decline_child(
                        correction_index,
                        correction,
                        quotient_loops,
                        bound,
                        &declared,
                        PROJECTOR_SCOPE,
                        "the outer polynomial is not a closed scalar: the typed root form does not cover it (the callback would project it uncertified)",
                    ));
                }
                Err(reason) => return Ok(Err(reason)),
            };
            // The cross-check: the poles each shown row's quotient factors
            // need, measured on z_j and on the complete outer coefficient
            // after the root projection and the tensor finish (vanished rows
            // too, under STRICT).
            let needed = valuations
                .iter()
                .map(|valuation| usize::try_from(-(*valuation).min(0)).unwrap_or(0))
                .max()
                .unwrap_or(0);
            let truncation = super::depth::Truncation {
                groups: groups.len(),
                vanished_groups,
                rows: rows.len(),
                zero_rows: zero_rows.len(),
            };
            // A measured need above B: the certificate failed. Always a typed
            // error (the DepthAlarm: fatal through nesting, the closed-path
            // guard, vanished rows and the counterterm cache), never a decline.
            if super::depth::guards()
                && let Some(limit) = bound
                && needed > limit
            {
                super::depth::note(&mut self.depth, |counts| &mut counts.exceeded);
                return Err(super::depth::alarm(format!(
                    "IRH-DEPTH: a measured quotient pole exceeds the topological bound in {} corr={correction_index}: needed={needed} bound={limit} quotient_loops={quotient_loops} declared={declared}",
                    self.graph.name
                )));
            }
            // Backstop (tests that start below B): the depth must reach B.
            if super::depth::guards()
                && let Some(reason) = super::depth::refusal(bound, extra, needed, &truncation)
            {
                return Ok(self.refuse_depth(
                    correction_index,
                    correction,
                    attempts,
                    quotient_loops,
                    bound,
                    extra,
                    needed,
                    reason,
                    &truncation,
                ));
            }
            Ok(Ok((
                value,
                format!(
                    " quotient_loops={quotient_loops} bound={} declared={declared} extra_depth={extra} attempts={attempts} needed={needed} terms={terms} groups={} rows={} h_bytes={h_bytes} h_s={h_seconds:.3} closures={} integrated_terms={} edge={edge_basis} forests={} outer_s={:.3}{outer_stats}",
                    super::depth::bound_label(bound),
                    groups.len(),
                    rows.len(),
                    closures_after - closures_before,
                    integrated_after - integrated_before,
                    correction.forest.len(),
                    outer_started.elapsed().as_secs_f64(),
                ),
            )))
        }
    }

    /// Check mode (pre-review of the U7a delta, finding 4): the value-
    /// dependent steps of the IR hard child route ([`Self::ir_hard_child`])
    /// on `on_groups`, the `H(γ)` per remainder loop count summed from the
    /// K3 records' own values (today's for a term without one), given that
    /// they passed on today's values (`rows`): the moment split
    /// ([`hard_moments`], `moments:`), the Dirac reassembly (`dirac_*`), the
    /// mass power of every coefficient (`mass_power`) and the insertions
    /// (`rows`: an insertion today's split does not have would enter the
    /// quotient, whose valuation decides the depth retry). The first step
    /// that fails (where mode on, taking these values, would decline), or
    /// `None`.
    fn ir_route_on_values(
        &self,
        on_groups: &BTreeMap<usize, Atom>,
        soft: &[EdgeIndex],
        closure: Option<&super::expression::DiracBoundary>,
        rows: &[(Atom, Atom, usize)],
    ) -> Result<Option<String>> {
        let mass = top_mass::auxiliary_mass_squared();
        for (loops, h) in on_groups {
            if h.is_zero() {
                continue;
            }
            let moments = match hard_moments(h, soft) {
                Ok(moments) => moments,
                Err(error) => {
                    let reason = format!("{error}")
                        .chars()
                        .map(|c| if c.is_whitespace() { '_' } else { c })
                        .take(120)
                        .collect::<String>();
                    return Ok(Some(format!("moments:{reason}")));
                }
            };
            let moments = match closure {
                Some(boundary) => match super::ir_dirac::reassemble(&moments, boundary) {
                    Ok(reassembled) => reassembled,
                    Err(reason) => return Ok(Some(format!("dirac_{reason}"))),
                },
                None => moments,
            };
            for (coefficient, insertion) in &moments {
                if coefficient.is_zero() || coefficient.expand().is_zero() {
                    continue;
                }
                if top_mass::mass_power(coefficient, mass).is_none() {
                    return Ok(Some("mass_power".into()));
                }
                let known = rows.iter().any(|(_, today, today_loops)| {
                    today_loops == loops
                        && (today == insertion
                            || (today - insertion).expand().is_zero()
                            || super::uncontracted::agree(today, insertion).unwrap_or(false))
                });
                if !known {
                    return Ok(Some(format!("rows:loops={loops}")));
                }
            }
        }
        Ok(None)
    }

    /// One remainder term of an IR hard part `H(γ)` ([`Self::ir_hard_child`]),
    /// its IR Dirac closure multiplied in, untruncated: with
    /// `GAMMALOOP_UNCONTRACTED_NUMERATOR` off (the default), today's path
    /// ([`Self::integrate_ir_hard_today`]) and nothing else (with
    /// `GAMMALOOP_UNCONTRACTED_TIMING=1` also its occurrence's timing line);
    /// on or check: [`Self::integrate_ir_hard_uncontracted`]. The value and
    /// the routed bytes of its `IR_HARD_CHILD_TERM` line.
    fn integrate_ir_hard(
        &mut self,
        call: IrHardTerm<'_>,
        term: &UvPreparationTerm,
        remainder: RStarIntegrand,
        soft: &[EdgeIndex],
    ) -> Result<(Atom, usize)> {
        let _kind = idenso::strict::kind_guard("ir-hard");
        let switch = super::uncontracted::switch();
        if switch.mode == super::uncontracted::Mode::Off {
            if !super::uncontracted_ledger::timing_enabled() {
                return self.integrate_ir_hard_today(&call, remainder, soft);
            }
            let hook =
                self.ir_hard_hook(term, &call, super::uncontracted::classify_ir_hard(), false);
            let value = self.integrate_ir_hard_today(&call, remainder, soft);
            finish_hook(hook, if value.is_ok() { "today" } else { "failed" });
            return value;
        }
        self.integrate_ir_hard_uncontracted(call, term, remainder, soft, switch)
    }

    /// The occurrence of a K3 hook ([`super::uncontracted_ledger::hook`]):
    /// its forest-term label is the correction, the term, the depth attempt,
    /// the hard part and the remainder's.
    fn ir_hard_hook(
        &self,
        term: &UvPreparationTerm,
        call: &IrHardTerm<'_>,
        kind: super::uncontracted::Kind,
        enabled: bool,
    ) -> Option<super::uncontracted_ledger::Hook> {
        super::uncontracted_ledger::hook(self.graph, kind, self.integration_id + 1, enabled, || {
            format!(
                "corr{}.term{}.try{}:hard{{{}}}:{}",
                call.correction_index,
                call.term_index,
                call.attempt,
                self.edges(call.hard),
                super::uncontracted_ledger::term_label(self.graph, &term.remainder)
            )
        })
    }

    /// Today's path of one remainder term of an IR hard part: the graded
    /// truncation to grade `ω` in the crown momenta, then
    /// [`Self::integrate_ir_hard_term`].
    fn integrate_ir_hard_today(
        &mut self,
        call: &IrHardTerm<'_>,
        remainder: RStarIntegrand,
        soft: &[EdgeIndex],
    ) -> Result<(Atom, usize)> {
        let remainder = remainder.with_ir_hard_truncation(soft, call.omega)?;
        let routed_bytes = remainder.routed_bytes();
        let value = self
            .integrate_ir_hard_term(&remainder, soft, call.degree, call.extra, call.edge_basis)
            .wrap_err_with(|| {
                format!(
                    "while integrating the IR hard part corr={} term={} of {}",
                    call.correction_index, call.term_index, self.graph.name
                )
            })?;
        Ok((value, routed_bytes))
    }

    /// `GAMMALOOP_UNCONTRACTED_NUMERATOR` on or check with `ir-hard` enabled
    /// (U7b, K3): the remainder term as one uncontracted record evaluated by
    /// vakint's factorised entry ([`super::uncontracted`]), under the
    /// integration id today's path would consume, with today's depth (the
    /// remainder's loops plus the quotient's extra loops). On: its value, or
    /// today's path for this term when it is declined; an error outcome fails
    /// the diagram (R2-I1). Check: our attempt (no state changes), then
    /// today's path; the values must agree through `ε^(extra - 1)`; today's
    /// value is returned. No record (today's path; listed as `no_record=` in
    /// the diagram's lines, not expected): a zero-loop term (Δ(γ)
    /// inserted, no vakint call today, OQ-25) and a correction of order
    /// `ω = 0` (K8, out of scope).
    fn integrate_ir_hard_uncontracted(
        &mut self,
        call: IrHardTerm<'_>,
        term: &UvPreparationTerm,
        remainder: RStarIntegrand,
        soft: &[EdgeIndex],
        switch: super::uncontracted::Switch,
    ) -> Result<(Atom, usize)> {
        use super::uncontracted::{self as uncontracted, Mode, NoRecord};
        let kind = uncontracted::classify_ir_hard();
        let enabled = switch.enabled(kind);
        let hook = self.ir_hard_hook(term, &call, kind, enabled);
        if !enabled {
            super::uncontracted_ledger::inert(kind);
            let value = self.integrate_ir_hard_today(&call, remainder, soft);
            finish_hook(hook, if value.is_ok() { "today" } else { "failed" });
            return value;
        }
        // lane nocontract: every Taylor order, ω = 0 included, is a record
        let no_record = (term.remainder.loops == 0).then_some(NoRecord::ZeroLoops);
        if let Some(why) = no_record {
            let code = match why {
                NoRecord::ZeroLoops => "zero_loops",
                NoRecord::OrderZero => "order_zero",
            };
            super::uncontracted_ledger::record_no_record(kind, code);
            uncontracted::no_record(&self.graph.name, why);
            let value = self.integrate_ir_hard_today(&call, remainder, soft);
            finish_hook(hook, &format!("no_record:{code}"));
            return value;
        }
        super::uncontracted_ledger::expect(kind);
        let id = self.integration_id + 1;
        let started = Instant::now();
        let hard = self.edges(call.hard);
        let attempt = {
            let site = self.uncontracted_ir_hard_site(term, &call, &hard);
            uncontracted::attempt(&site, kind, id, switch.mode, || Ok(&remainder))?
        };
        // tests: an injected outcome (the ledger's `with_fault`); tests and
        // witness builds: a changed K3 value (`with_k3_mutation`)
        #[cfg(test)]
        let attempt = super::uncontracted_ledger::inject(attempt);
        #[cfg(any(test, feature = "uncontracted-witness"))]
        let attempt = super::uncontracted_ledger::mutate_k3(attempt);
        let uncontracted_elapsed = started.elapsed();
        if switch.mode == Mode::Check {
            // a refusal that is not designed fails the diagram (review B1/B2)
            if attempt.is_error() {
                uncontracted::report(&attempt, None);
                finish_hook(hook, &attempt.outcome_name());
                return Err(super::ir_dirac::diagnostic_failure(
                    uncontracted::error_failure(&attempt, switch.mode),
                ));
            }
            let today_started = Instant::now();
            let (today, routed_bytes) = match self.integrate_ir_hard_today(&call, remainder, soft) {
                Ok(today) => today,
                Err(error) => {
                    uncontracted::report(&attempt, None);
                    finish_hook(hook, "failed");
                    return Err(error);
                }
            };
            let check = attempt.value().map(|ours| {
                uncontracted::compare(
                    &today,
                    &ours,
                    self.epsilon,
                    attempt.order,
                    today_started.elapsed().as_secs_f64(),
                    uncontracted_elapsed.as_secs_f64(),
                )
            });
            uncontracted::report(&attempt, check.as_ref());
            finish_hook(
                hook,
                &if check.is_some() {
                    "check".to_owned()
                } else {
                    attempt.outcome_name()
                },
            );
            if let Some(check) = &check
                && !check.equal
            {
                return Err(super::ir_dirac::diagnostic_failure(
                    uncontracted::check_failure(&attempt, check, self.epsilon),
                ));
            }
            // our value, for the route's steps on the K3 values
            // ([`Self::ir_route_on_values`])
            if let Some(ours) = attempt.value() {
                K3_OURS.with(|slot| *slot.borrow_mut() = Some(ours));
            }
            return Ok((today, routed_bytes));
        }
        uncontracted::report(&attempt, None);
        if attempt.is_error() {
            // strict is the only behaviour of mode on (R2-I1)
            finish_hook(hook, &attempt.outcome_name());
            return Err(super::ir_dirac::diagnostic_failure(
                uncontracted::error_failure(&attempt, switch.mode),
            ));
        }
        match attempt.value() {
            Some(value) => {
                self.integration_id = id;
                self.integration_elapsed += uncontracted_elapsed;
                IntegrationTimings::boundary(
                    started,
                    0.0,
                    attempt.build_seconds,
                    attempt.evaluate_seconds,
                    attempt.finish_seconds,
                )
                .log(self.graph, id, term.remainder.loops, "uncontracted");
                finish_hook(hook, &attempt.outcome_name());
                Ok((value, remainder.routed_bytes()))
            }
            None => {
                let value = self.integrate_ir_hard_today(&call, remainder, soft);
                finish_hook(hook, &attempt.outcome_name());
                value
            }
        }
    }

    /// IRH-DEPTH round 8b: the child route DECLINES one correction to the
    /// generic path before H(γ) is integrated (`IR_HARD_DEPTH_DECLINED`,
    /// counted per reason, also as a refusal; the correction's
    /// `IR_HARD_CHILD … outcome=declined:depth_refused:<reason>` line follows).
    #[allow(clippy::too_many_arguments)]
    fn decline_child(
        &mut self,
        correction_index: usize,
        correction: &IrCorrection,
        quotient_loops: usize,
        bound: Option<usize>,
        declared: &str,
        reason: &'static str,
        detail: &str,
    ) -> std::result::Result<(Atom, String), String> {
        eprintln!(
            "IR_HARD_DEPTH_DECLINED graph={} corr={correction_index} reason={reason} quotient_loops={quotient_loops} bound={} declared={declared} detail={} edges={}",
            self.graph.name,
            super::depth::bound_label(bound),
            detail.replace(char::is_whitespace, "_"),
            self.edges(&correction.hard),
        );
        self.refuse_depth(
            correction_index,
            correction,
            0,
            quotient_loops,
            bound,
            quotient_loops,
            0,
            reason,
            &super::depth::Truncation::default(),
        )
    }

    /// IRH-DEPTH round 8b: the root projection of this evaluation as the
    /// certificate reads it (typed, opaque or absent).
    fn root_projection(&self) -> super::regularity::RootProjection<'_> {
        match (&self.typed_root, self.root_projector) {
            (Some(typed), _) if typed.certifiable => {
                super::regularity::RootProjection::Typed(&typed.factor)
            }
            // Repair RC-B1: a typed factor that is not a closed scalar is not
            // a certifiable form; with a projector it is opaque.
            (Some(_), _) | (None, Some(_)) => super::regularity::RootProjection::Opaque,
            (None, None) => super::regularity::RootProjection::Absent,
        }
    }

    /// The root projection of an outer polynomial on the child route: the
    /// typed form where it is the evaluation's projection of this input
    /// ([`TypedRoot::covers`]: the certified scalar is the one multiplied,
    /// and the one every other route multiplies there), then regulated.
    /// `None` (repair RC-S1): the typed form does not cover the input (not a
    /// closed scalar under the caller's metric root), so the projection
    /// would be the uncertified callback: the child route declines
    /// (`projector_scope`). The planners before IRH-DEPTH (tests, guards off)
    /// apply the evaluation's projection as it is.
    fn child_root_projection(&self, simplified: Atom) -> Result<Option<Atom>> {
        Ok(match (&self.typed_root, self.root_projector) {
            (Some(typed), _) if typed.covers(&simplified) => Some(
                Integrated::dimensionally_regularized(&typed.apply(&simplified)),
            ),
            (_, Some(_)) if super::depth::guards() => None,
            (_, Some(projector)) => Some(Integrated::dimensionally_regularized(
                &projector(&simplified)
                    .wrap_err("while projecting an IR hard child outer polynomial")?,
            )),
            // A typed form without a callback is never constructed.
            (Some(typed), None) => Some(Integrated::dimensionally_regularized(
                &typed.apply(&simplified),
            )),
            (None, None) => Some(simplified),
        })
    }

    /// IRH-DEPTH ([`super::depth`]): refuse the child route for one
    /// correction (`IR_HARD_DEPTH_REFUSED`, counted); today's terms follow.
    #[allow(clippy::too_many_arguments)]
    fn refuse_depth(
        &mut self,
        correction_index: usize,
        correction: &IrCorrection,
        attempt: usize,
        quotient_loops: usize,
        bound: Option<usize>,
        extra: usize,
        needed: usize,
        reason: &'static str,
        truncation: &super::depth::Truncation,
    ) -> std::result::Result<(Atom, String), String> {
        let hard_loops = self.graph.n_loops(&correction.hard);
        eprintln!(
            "IR_HARD_DEPTH_REFUSED graph={} corr={correction_index} attempt={attempt} hard_loops={hard_loops} quotient_loops={quotient_loops} bound={} extra_depth={extra} needed={needed} reason={reason} vanished_groups={}/{} zero_rows={}/{} edges={}",
            self.graph.name,
            super::depth::bound_label(bound),
            truncation.vanished_groups,
            truncation.groups,
            truncation.zero_rows,
            truncation.rows,
            self.edges(&correction.hard),
        );
        super::depth::refused(&mut self.depth, reason);
        Err(format!("depth_refused:{reason}"))
    }

    /// One remainder of an IR hard part `H(γ)` ([`Self::ir_hard_child`]):
    /// the UV children's outer integration (stream, else the whole
    /// contraction) in the IR hard scope, with boundary edges `soft`, degree
    /// `degree` and `quotient_loops` extra Laurent terms, no root projector.
    fn integrate_ir_hard_term(
        &mut self,
        remainder: &RStarIntegrand,
        soft: &[EdgeIndex],
        degree: usize,
        quotient_loops: usize,
        edge_basis: bool,
    ) -> Result<Atom> {
        self.integration_id += 1;
        let id = self.integration_id;
        let mut settings = self.settings.clone();
        settings.number_of_terms_in_epsilon_expansion =
            i64::try_from(remainder.region.loops + quotient_loops)?;
        let started = Instant::now();
        let (graph, reference, auxiliary, vakint, uv_settings) = (
            self.graph,
            self.reference_mass_squared,
            &self.auxiliary_mass_squared,
            self.vakint,
            self.uv_settings,
        );
        let result = super::expression::in_ir_hard_scope(edge_basis, || -> Result<Atom> {
            let integrate = |expression: &Atom| {
                remainder.integrate(
                    expression,
                    graph,
                    soft,
                    degree,
                    reference,
                    auxiliary,
                    vakint,
                    uv_settings,
                    &settings,
                    id,
                    None,
                )
            };
            if super::expression::uv_stream() != super::expression::UvStream::Off {
                let mut sum = crate::uv::approx::streamed::SumAccumulator::default();
                let streamed = remainder.stream_contracted(&mut |piece| {
                    sum.push(integrate(&piece)?);
                    Ok(())
                })?;
                if streamed {
                    return Ok(sum.finish());
                }
            }
            integrate(remainder.expression()?)
        });
        self.integration_elapsed += started.elapsed();
        result
    }

    /// The analytic outer step of [`Self::ir_outer_analytic`] for already
    /// integrated hard moments `rows = (h_j, E_j, L)`: `h_j ∝ (M²)^{a_j-εL}`
    /// (the auxiliary mass, `log(M²)` inside), `E_j` the insertion. For every
    /// forest and row: `z = Z̃_F(E_j) · closure` (the generic path's quotient
    /// call and closure), its outer orders `[λ^b] z`, times
    /// `Σ_k (-1)^k binom(a_j-εL, k)`; then the generic tail (summand
    /// simplification, root projection and regulation, tensor finish) with
    /// the `h_j` substituted last. `Err(reason)` declines the correction.
    /// Besides the value: per row, the lowest `ε` power of its quotient
    /// factors (0 when none has a pole), and the rows whose `h_j` vanishes
    /// (IRH-DEPTH, [`super::depth`]).
    #[allow(clippy::type_complexity)]
    fn ir_outer_integrated(
        &mut self,
        hard: &RStarIntegrand,
        forests: &[IrForestTerm],
        rows: &[(Atom, Atom, usize)],
    ) -> Result<std::result::Result<(Atom, String, Vec<i64>, Vec<usize>), String>> {
        let _kind = idenso::strict::kind_guard("ir-outer");
        let _site = idenso::strict::site_guard("outer");
        use symbolica::{function, id::Replacement};
        // tests: a panic after the hard part's records (`with_outer_panic`)
        #[cfg(test)]
        super::uncontracted_ledger::outer_panic();
        let mode = self.top_mass.unwrap_or(TopMassTerms::Keep);
        let degree = usize::try_from(self.root_taylor_order())?;
        let mass = top_mass::auxiliary_mass_squared();
        let mut powers = Vec::with_capacity(rows.len());
        for (h, _, _) in rows {
            let power = if h.is_zero() {
                None
            } else {
                match top_mass::mass_power(h, mass) {
                    Some(power) => Some(power),
                    None if h.expand().is_zero() => None,
                    None => return Ok(Err("mass_power".into())),
                }
            };
            powers.push(power);
        }
        let started = Instant::now();
        let placeholder = symbolica::symbol!("ir_hard_child_integral");
        let mut assembled = Vec::new();
        let mut uses = 0_usize;
        let mut valuations = vec![0_i64; rows.len()];
        for forest in forests {
            for (i, (_, insertion, loops)) in rows.iter().enumerate() {
                let Some(power) = powers[i] else {
                    // IRH-DEPTH: a row whose h_j vanishes at depth B adds
                    // nothing (its valuation is at least B, every quotient
                    // pole at most B). Round 8b: its quotient factors are
                    // measured only under STRICT, as a cross-check (a need
                    // above B is the alarm); nothing measured decides the
                    // depth.
                    if super::depth::guards() && super::depth::strict() {
                        match self.ir_quotient_valuation(hard, forest, insertion, degree)? {
                            Ok(Some(pole)) => valuations[i] = valuations[i].min(pole),
                            Ok(None) => {}
                            Err(reason) => return Ok(Err(reason)),
                        }
                    }
                    continue;
                };
                let mut z = self.ir_forest(forest, insertion)?;
                if z.is_zero() {
                    continue;
                }
                if let Some(closure) = &self.root_closure {
                    z *= closure;
                }
                let orders = match hard.ir_outer_orders(
                    &z,
                    &self.root_edges,
                    degree,
                    self.reference_mass_squared,
                )? {
                    Ok(orders) => orders,
                    Err(reason) => return Ok(Err(reason)),
                };
                let h = function!(placeholder, Atom::num(i as i64));
                for (order, value) in orders.iter().enumerate() {
                    if value.is_zero() {
                        continue;
                    }
                    let factor = top_mass::compensation_factor(
                        mode,
                        power,
                        *loops,
                        order,
                        degree,
                        GS.dim_epsilon,
                    );
                    if factor.is_zero() {
                        continue;
                    }
                    let regulated = Integrated::dimensionally_regularized(value);
                    let series = regulated
                        .series(
                            GS.dim_epsilon,
                            0,
                            symbolica::poly::series::SeriesDepth::relative(1),
                        )
                        .wrap_err("could not find the Laurent order of an IR quotient factor")?;
                    if !series.is_zero() {
                        let exponent = series.get_trailing_exponent();
                        let Some(pole) = exponent
                            .is_integer()
                            .then(|| exponent.numerator().to_i64())
                            .flatten()
                        else {
                            return Ok(Err("quotient_epsilon_power".into()));
                        };
                        valuations[i] = valuations[i].min(pole);
                    }
                    assembled.push(&h * factor * value);
                }
                uses += 1;
            }
        }
        let quotient_seconds = started.elapsed().as_secs_f64();
        self.integration_id += 1;
        let id = self.integration_id;
        let value = if assembled.is_empty() {
            Atom::Zero
        } else {
            let sum = Atom::add_many(assembled.iter());
            let simplified = RStarIntegrand::simplify_summands(sum.as_view())
                .wrap_err("while simplifying an IR hard child outer polynomial")?;
            let Some(regulated) = self.child_root_projection(simplified)? else {
                return Ok(Err(PROJECTOR_SCOPE.into()));
            };
            let finished = RStarIntegrand::finish_tensor(regulated, id)?;
            // IRH-DEPTH (MATRIX-R45 review): every row's measured need is
            // also read on its complete outer coefficient, after the root
            // projector callback, the regulation and the tensor finish, so a
            // pole the callback (or a closed-root normalisation, or a tensor
            // reduction coefficient) multiplies in is measured against the
            // row's bound like the quotient factors' own.
            if super::depth::guards() {
                match placeholder_valuations(&finished, placeholder, rows.len()) {
                    Ok(measured) => {
                        for (row, pole) in measured.into_iter().enumerate() {
                            if let Some(pole) = pole {
                                valuations[row] = valuations[row].min(pole);
                            }
                        }
                    }
                    Err(reason) => return Ok(Err(reason)),
                }
            }
            let replacements = rows
                .iter()
                .enumerate()
                .map(|(i, (h, _, _))| {
                    Replacement::new(
                        function!(placeholder, Atom::num(i as i64)).to_pattern(),
                        h.clone(),
                    )
                })
                .collect::<Vec<_>>();
            finished.replace_multiple(&replacements)
        };
        let zero_rows = powers
            .iter()
            .enumerate()
            .filter_map(|(row, power)| power.is_none().then_some(row))
            .collect();
        Ok(Ok((
            value,
            format!(
                " uses={uses} quotient_s={quotient_seconds:.3} powers={:?}",
                powers
                    .iter()
                    .flatten()
                    .collect::<std::collections::BTreeSet<_>>()
            ),
            valuations,
            zero_rows,
        )))
    }

    /// IRH-DEPTH ([`super::depth`]): the lowest `ε` power of the quotient
    /// factors `[λ^b] Z̃_F(E) · closure` of one vanished row of
    /// [`Self::ir_outer_integrated`], measured as for a shown row but without
    /// the compensation (a polynomial in `ε`, which only raises orders).
    /// `Ok(None)` when they vanish or cannot be measured (an unmeasurable
    /// order or an outer-order decline): the quotient bound then stands for
    /// the row (and the guard refuses an unknown bound). An error is never
    /// read as "no measurement": the strict alarm of a nested evaluation
    /// (super::depth::DepthAlarm, from the decorated quotient's R*)
    /// propagates, and any other error declines the whole correction
    /// (`Ok(Err(zero_row:..))`, today's terms follow).
    fn ir_quotient_valuation(
        &mut self,
        hard: &RStarIntegrand,
        forest: &IrForestTerm,
        insertion: &Atom,
        degree: usize,
    ) -> Result<std::result::Result<Option<i64>, String>> {
        #[cfg(test)]
        let _zero_row = self
            .plan
            .root_boundary
            .is_none()
            .then(super::depth::zero_row_scope);
        let declined = |error: eyre::Report| -> Result<std::result::Result<Option<i64>, String>> {
            if super::depth::is_alarm(&error) {
                return Err(error);
            }
            let reason = format!("{error}")
                .chars()
                .map(|c| if c.is_whitespace() { '_' } else { c })
                .take(120)
                .collect::<String>();
            Ok(Err(format!("zero_row:{reason}")))
        };
        let mut z = match self.ir_forest(forest, insertion) {
            Ok(z) => z,
            Err(error) => return declined(error),
        };
        if z.is_zero() {
            return Ok(Ok(None));
        }
        if let Some(closure) = &self.root_closure {
            z *= closure;
        }
        let orders =
            match hard.ir_outer_orders(&z, &self.root_edges, degree, self.reference_mass_squared) {
                Ok(Ok(orders)) => orders,
                Ok(Err(_)) => return Ok(Ok(None)),
                Err(error) => return declined(error),
            };
        let mut valuation = None::<i64>;
        // MATRIX-R45 review: with a root projector the row's outer orders are
        // also measured after the callback and the tensor finish (as a shown
        // row's in ir_outer_integrated).
        let mut measured = Vec::with_capacity(orders.len());
        for value in orders.iter().filter(|value| !value.is_zero()) {
            measured.push(value.clone());
            if self.root_projector.is_some() {
                let simplified = match RStarIntegrand::simplify_summands(value.as_view()) {
                    Ok(simplified) => simplified,
                    Err(error) => return declined(error),
                };
                let projected = match self.child_root_projection(simplified) {
                    Ok(Some(projected)) => projected,
                    Ok(None) => return Ok(Err(PROJECTOR_SCOPE.into())),
                    Err(error) => return declined(error),
                };
                self.integration_id += 1;
                match RStarIntegrand::finish_tensor(projected, self.integration_id) {
                    Ok(finished) => measured.push(finished),
                    Err(error) => return declined(error),
                }
            }
        }
        for value in measured.iter().filter(|value| !value.is_zero()) {
            let series = match Integrated::dimensionally_regularized(value).series(
                GS.dim_epsilon,
                0,
                symbolica::poly::series::SeriesDepth::relative(1),
            ) {
                Ok(series) => series,
                Err(error) => return declined(eyre::eyre!("{error}")),
            };
            if series.is_zero() {
                continue;
            }
            let exponent = series.get_trailing_exponent();
            let Some(pole) = exponent
                .is_integer()
                .then(|| exponent.numerator().to_i64())
                .flatten()
            else {
                return Ok(Ok(None));
            };
            valuation = Some(valuation.map_or(pole, |lowest| lowest.min(pole)));
        }
        Ok(Ok(valuation))
    }

    /// `GAMMALOOP_IR_OUTER=analytic` for one IR correction term of the
    /// top-level root: `Σ_F Σ_j T_comp[c_j Z̃_F(E_j) closure]` with each
    /// distinct hard coefficient `c_j` integrated once at fixed mass
    /// (`h (M²)^{a-εL}`), the quotient counterterms and the closure computed
    /// exactly as on the generic path, and the compensated outer Taylor
    /// applied analytically ([`top_mass::compensation_factor`]); then the
    /// generic path's summand simplification, root projection, regulation
    /// and tensor finish. `Err(reason)` declines the term (generic path).
    /// The hard integrals are requested deep enough for the poles of the
    /// product: the generic path's depth, raised by the pole order of the
    /// quotient factor.
    #[allow(clippy::type_complexity)]
    fn ir_outer_analytic(
        &mut self,
        hard: &RStarIntegrand,
        forests: &[IrForestTerm],
        moments: &[(Atom, Atom)],
    ) -> Result<std::result::Result<(Atom, String), String>> {
        use symbolica::{function, id::Replacement, poly::series::SeriesDepth};
        // As on the generic path: a projected root is projected and regulated
        // after the Taylor step; an unprojected one (a child root, a
        // propagator-insertion pole part) goes to the tensor finish as is.
        let projector = self.root_projector;
        if self.epsilon != GS.dim_epsilon {
            return Ok(Err("epsilon_symbol".into()));
        }
        let mode = self.top_mass.unwrap_or(TopMassTerms::Keep);
        let degree = usize::try_from(self.root_taylor_order())?;
        let loops = hard.region.loops;
        let started = Instant::now();
        // The quotient factors' orders, per use of a distinct coefficient.
        let mut distinct = Vec::<Atom>::new();
        let mut index = std::collections::HashMap::<Atom, usize>::new();
        let mut uses = Vec::<(usize, Vec<Atom>)>::new();
        for forest in forests {
            for (coefficient, insertion) in moments {
                if coefficient.is_zero() {
                    continue;
                }
                let mut z = self.ir_forest(forest, insertion)?;
                if z.is_zero() {
                    continue;
                }
                if let Some(closure) = &self.root_closure {
                    z *= closure;
                }
                let orders = match hard.ir_outer_orders(
                    &z,
                    &self.root_edges,
                    degree,
                    self.reference_mass_squared,
                )? {
                    Ok(orders) => orders,
                    Err(reason) => return Ok(Err(reason)),
                };
                if orders.iter().all(Atom::is_zero) {
                    continue;
                }
                let i = *index.entry(coefficient.clone()).or_insert_with(|| {
                    distinct.push(coefficient.clone());
                    distinct.len() - 1
                });
                uses.push((i, orders));
            }
        }
        let quotient_seconds = started.elapsed().as_secs_f64();
        // Depth: the lowest ε power of each coefficient's quotient factors.
        let mut valuation = vec![0_i64; distinct.len()];
        for (i, orders) in &uses {
            for order in orders.iter().filter(|order| !order.is_zero()) {
                let regulated = Integrated::dimensionally_regularized(order);
                let series = regulated
                    .series(GS.dim_epsilon, 0, SeriesDepth::relative(1))
                    .wrap_err("could not find the Laurent order of an IR quotient factor")?;
                if series.is_zero() {
                    continue;
                }
                let exponent = series.get_trailing_exponent();
                let Some(power) = exponent
                    .is_integer()
                    .then(|| exponent.numerator().to_i64())
                    .flatten()
                else {
                    return Ok(Err("quotient_epsilon_power".into()));
                };
                valuation[*i] = valuation[*i].min(power);
            }
        }
        let hard_started = Instant::now();
        let mass = top_mass::auxiliary_mass_squared();
        let mut integrals = Vec::with_capacity(distinct.len());
        for (i, coefficient) in distinct.iter().enumerate() {
            self.integration_id += 1;
            let mut settings = self.settings.clone();
            settings.number_of_terms_in_epsilon_expansion =
                i64::try_from(loops)? - valuation[i].min(0);
            let integral = match hard.integrate_hard_coefficient(
                coefficient,
                self.graph,
                &self.root_edges,
                self.reference_mass_squared,
                &self.auxiliary_mass_squared,
                self.vakint,
                self.uv_settings,
                &settings,
                self.integration_id,
                projector.is_some(),
            )? {
                Ok(integral) => integral,
                Err(reason) => return Ok(Err(reason)),
            };
            let power = if integral.is_zero() {
                0
            } else {
                match top_mass::mass_power(&integral, mass) {
                    Some(power) => power,
                    None => return Ok(Err("mass_power".into())),
                }
            };
            integrals.push((integral, power));
        }
        let hard_seconds = hard_started.elapsed().as_secs_f64();
        self.integration_elapsed += hard_started.elapsed();
        let assemble_started = Instant::now();
        let placeholder = symbolica::symbol!("top_mass_ir_hard_integral");
        let mut assembled = Vec::new();
        for (i, orders) in &uses {
            let (integral, power) = &integrals[*i];
            if integral.is_zero() {
                continue;
            }
            let h = function!(placeholder, Atom::num(*i as i64));
            for (order, value) in orders.iter().enumerate() {
                if value.is_zero() {
                    continue;
                }
                let factor = top_mass::compensation_factor(
                    mode,
                    *power,
                    loops,
                    order,
                    degree,
                    GS.dim_epsilon,
                );
                if factor.is_zero() {
                    continue;
                }
                assembled.push(&h * factor * value);
            }
        }
        self.integration_id += 1;
        let id = self.integration_id;
        let value = if assembled.is_empty() {
            Atom::Zero
        } else {
            let sum = Atom::add_many(assembled.iter());
            let simplified = RStarIntegrand::simplify_summands(sum.as_view())
                .wrap_err("while simplifying an analytic IR outer polynomial")?;
            let regulated = match projector {
                Some(projector) => Integrated::dimensionally_regularized(
                    &projector(&simplified)
                        .wrap_err("while projecting an analytic IR outer polynomial")?,
                ),
                None => simplified,
            };
            let finished = RStarIntegrand::finish_tensor(regulated, id)?;
            let replacements = integrals
                .iter()
                .enumerate()
                .map(|(i, (integral, _))| {
                    Replacement::new(
                        function!(placeholder, Atom::num(i as i64)).to_pattern(),
                        integral.clone(),
                    )
                })
                .collect::<Vec<_>>();
            finished.replace_multiple(&replacements)
        };
        let stats = format!(
            " distinct={} uses={} quotient_s={quotient_seconds:.3} hard_s={hard_seconds:.3} assemble_s={:.3} powers={:?}",
            distinct.len(),
            uses.len(),
            assemble_started.elapsed().as_secs_f64(),
            integrals
                .iter()
                .map(|(_, power)| *power)
                .collect::<std::collections::BTreeSet<_>>(),
        );
        Ok(Ok((value, stats)))
    }

    /// `GAMMALOOP_IR_HARD_KEYS`: one `IR_HARD` line per IR preparation term of
    /// this evaluation, with the canonical identity of its hard component
    /// (marked line coloured; `key_nomark` without it) and of the term (the
    /// contracted spinney coloured as well). Plan-only: no Taylor operation.
    /// `GAMMALOOP_IR_HARD_CENSUS=1|only` (diagnostics, plan level): one
    /// `IR_HARD_CENSUS` line per IR correction of this evaluation's plan,
    /// from the insertion-free (σ = ∅) hard remainder: its open boundary
    /// slots by representation, the boundary vectors (crown edges; root legs
    /// among them; those present in the routed product), ω and the loops.
    fn log_ir_hard_census(&self) {
        let scope = if self.plan.root_boundary.is_some() {
            "child"
        } else {
            "root"
        };
        let external = self
            .graph
            .iter_edges_of(&self.graph.external_filter::<SuBitGraph>())
            .map(|(_, edge, _)| usize::from(edge))
            .collect::<std::collections::BTreeSet<_>>();
        for (correction_index, correction) in self.plan.ir.iter().enumerate() {
            let bare = correction
                .preparation
                .iter()
                .find(|term| term.counterterms.is_empty());
            let fields = match bare.map(|term| self.open_remainder(term)) {
                None => "slots=na reason=no_bare_term".to_owned(),
                Some(Err(error)) => format!(
                    "slots=na reason={}",
                    format!("{error}").replace(char::is_whitespace, "_")
                ),
                Some(Ok(hard)) => {
                    let routed = hard.routed_expression();
                    let soft = hard
                        .soft_edges()
                        .iter()
                        .map(|edge| usize::from(*edge))
                        .collect::<Vec<_>>();
                    let present = soft
                        .iter()
                        .filter(|edge| {
                            let mut found = false;
                            routed.visitor(&mut |part| {
                                if let symbolica::atom::AtomView::Fun(momentum) = part
                                    && momentum.get_symbol() == GS.emr_mom
                                    && usize::try_from(momentum.get(0)).ok() == Some(**edge)
                                {
                                    found = true;
                                }
                                !found
                            });
                            found
                        })
                        .count();
                    let roots = soft.iter().filter(|edge| external.contains(edge)).count();
                    let (slots, reps) = match super::closed::open_slot_list(routed) {
                        Ok(list) => {
                            let mut by_rep = BTreeMap::<String, usize>::new();
                            for (rep, _) in &list {
                                *by_rep.entry(rep.clone()).or_default() += 1;
                            }
                            (
                                list.len().to_string(),
                                by_rep
                                    .iter()
                                    .map(|(rep, n)| format!("{rep}:{n}"))
                                    .collect::<Vec<_>>()
                                    .join(","),
                            )
                        }
                        Err(reason) => ("na".to_owned(), reason.replace(char::is_whitespace, "_")),
                    };
                    let mink = super::closed::open_slot_list(routed)
                        .map(|list| {
                            list.iter()
                                .filter(|(rep, _)| rep.contains("mink"))
                                .count()
                                .to_string()
                        })
                        .unwrap_or_else(|_| "na".to_owned());
                    let spinor = super::closed::open_slot_list(routed)
                        .map(|list| {
                            list.iter()
                                .filter(|(rep, _)| rep.contains("bis"))
                                .count()
                                .to_string()
                        })
                        .unwrap_or_else(|_| "na".to_owned());
                    format!(
                        "slots={slots} mink_slots={mink} spinor_slots={spinor} slot_reps={reps} softs={} roots={roots} soft_present={present} soft_edges={soft:?}",
                        soft.len()
                    )
                }
            };
            eprintln!(
                "IR_HARD_CENSUS graph={} scope={scope} support_loops={} marked={} corr={correction_index} hard_loops={} omega={} terms={} live_terms={} forests={} {fields}",
                self.graph.name,
                self.graph.n_loops(&self.plan.support),
                usize::from(self.plan.marked_edge),
                self.graph.n_loops(&correction.hard),
                correction.taylor_order,
                correction.preparation.len(),
                correction
                    .preparation
                    .iter()
                    .filter(|term| !term
                        .remainder
                        .is_scaleless(self.graph, self.plan.marked_edge))
                    .count(),
                correction.forest.len(),
            );
        }
    }

    /// `GAMMALOOP_IR_HARD_DECLARE=1` (diagnostics): the boundary declaration
    /// of one IR hard term on today's path, printed just before its hard
    /// Taylor step, with the number of the next `GAMMALOOP_ALGEBRA_DUMP` file
    /// (its `hard_routed-<n>` dump when that stage is dumped).
    fn log_ir_hard_declaration(
        &self,
        correction_index: usize,
        correction: &IrCorrection,
        term_index: usize,
        term: &UvPreparationTerm,
        hard: &RStarIntegrand,
    ) {
        let routed = hard.routed_expression();
        let external = self
            .graph
            .iter_edges_of(&self.graph.external_filter::<SuBitGraph>())
            .map(|(_, edge, _)| usize::from(edge))
            .collect::<std::collections::BTreeSet<_>>();
        let slots = match super::closed::open_slot_list(routed) {
            Ok(list) => list
                .iter()
                .map(|(rep, slot)| format!("{rep}|{slot}"))
                .collect::<Vec<_>>()
                .join(";"),
            Err(reason) => format!("error:{reason}"),
        };
        let softs = hard
            .soft_edges()
            .iter()
            .map(|edge| {
                let edge = usize::from(*edge);
                format!(
                    "{edge}:{}",
                    if external.contains(&edge) {
                        "root"
                    } else {
                        "soft"
                    }
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        let degree = usize::try_from(correction.taylor_order).unwrap_or(0);
        let sectors = match super::closed::taylor_sectors(routed, hard.soft_edges(), degree) {
            Ok(sectors) => sectors
                .iter()
                .map(|(edges, nonzero)| {
                    format!(
                        "[{}]{}",
                        edges
                            .iter()
                            .map(usize::to_string)
                            .collect::<Vec<_>>()
                            .join(","),
                        if *nonzero { "" } else { "=0" }
                    )
                })
                .collect::<Vec<_>>()
                .join(";"),
            Err(error) => format!(
                "error:{}",
                format!("{error}").replace(char::is_whitespace, "_")
            ),
        };
        let (loop_edges, routes) = hard.route_table();
        eprintln!(
            "IR_HARD_DECL graph={} next_dump={} corr={correction_index} term={term_index} hard_loops={} rem_loops={} children={:?} omega={} marked={} reference_mass={} slots={slots} softs={softs} sectors={sectors} loop_edges={loop_edges:?} routes={} routed_bytes={}",
            self.graph.name,
            crate::uv::approx::streamed::dump_next(),
            self.graph.n_loops(&correction.hard),
            term.remainder.loops,
            term.counterterms
                .iter()
                .map(|call| call.argument.support.string_label())
                .collect::<Vec<_>>(),
            correction.taylor_order,
            usize::from(self.plan.marked_edge),
            self.reference_mass_squared,
            routes
                .iter()
                .map(|(edge, momentum)| format!("{edge}:{momentum}"))
                .collect::<Vec<_>>()
                .join(";"),
            routed.as_view().get_byte_size(),
        );
    }

    fn log_ir_hard_keys(&self) {
        let scope = if self.plan.root_boundary.is_some() {
            "child"
        } else {
            "root"
        };
        let support_loops = self.graph.n_loops(&self.plan.support);
        let empty = std::collections::BTreeSet::new();
        let digest = |support: &SuBitGraph,
                      marked: Option<EdgeIndex>,
                      decorated: &std::collections::BTreeSet<usize>| {
            crate::uv::counterterm_identity::CountertermIdentity::for_rstar_hard(
                self.graph, support, self.model, marked, decorated,
            )
            .map(|identity| format!("{:016x}", identity.key_digest()))
            .unwrap_or_else(|error| format!("err:{}", format!("{error}").replace(' ', "_")))
        };
        let support_key = digest(&self.plan.support, Some(self.plan.marked_edge), &empty);
        eprintln!(
            "IR_HARD_PLAN graph={} scope={scope} support_loops={support_loops} support_key={support_key} marked={} ordinary={} ordinary_live={} corrections={} taylor_order={}",
            self.graph.name,
            usize::from(self.plan.marked_edge),
            self.plan.ordinary_uv.len(),
            self.plan
                .ordinary_uv
                .iter()
                .filter(|term| !term
                    .remainder
                    .is_scaleless(self.graph, self.plan.marked_edge))
                .count(),
            self.plan.ir.len(),
            self.root_taylor_order(),
        );
        for (correction_index, correction) in self.plan.ir.iter().enumerate() {
            let boundary = self.graph.dummy_less_full_crown(&correction.hard);
            let mut legs = Vec::new();
            let mut external_legs = 0;
            for (pair, edge, data) in self.graph.iter_edges_of(&boundary) {
                if !pair.is_paired() {
                    external_legs += 1;
                }
                legs.push(format!(
                    "{}:{}",
                    usize::from(edge),
                    data.data
                        .particle()
                        .map(|particle| particle.index() as i64)
                        .unwrap_or(-1)
                ));
            }
            let key = digest(&correction.hard, Some(self.plan.marked_edge), &empty);
            let key_nomark = digest(&correction.hard, None, &empty);
            let live = correction
                .preparation
                .iter()
                .filter(|term| {
                    !term
                        .remainder
                        .is_scaleless(self.graph, self.plan.marked_edge)
                })
                .count();
            for (term_index, term) in correction.preparation.iter().enumerate() {
                let scaleless = term
                    .remainder
                    .is_scaleless(self.graph, self.plan.marked_edge);
                let contracted = term
                    .remainder
                    .insertions
                    .iter()
                    .flat_map(|slot| {
                        self.graph
                            .iter_edges_of(&slot.support)
                            .filter(|(pair, _, _)| pair.is_paired())
                            .map(|(_, edge, _)| usize::from(edge))
                            .collect::<Vec<_>>()
                    })
                    .collect::<std::collections::BTreeSet<_>>();
                let term_key = if scaleless {
                    "-".to_owned()
                } else {
                    digest(&correction.hard, Some(self.plan.marked_edge), &contracted)
                };
                eprintln!(
                    "IR_HARD graph={} scope={scope} support_loops={support_loops} marked={} corr={correction_index} hard={} hard_loops={} order={} legs={} ext_legs={external_legs} leg_particles={} key={key} key_nomark={key_nomark} terms={} live={live} forests={} forest_steps={} term={term_index} rem_loops={} children={} scaleless={scaleless} term_key={term_key}",
                    self.graph.name,
                    usize::from(self.plan.marked_edge),
                    correction.hard.string_label(),
                    self.graph.n_loops(&correction.hard),
                    correction.taylor_order,
                    legs.len(),
                    legs.join(","),
                    correction.preparation.len(),
                    correction.forest.len(),
                    correction
                        .forest
                        .iter()
                        .map(|forest| forest.steps.len())
                        .sum::<usize>(),
                    term.remainder.loops,
                    term.counterterms.len(),
                );
            }
        }
    }

    /// The scope of this evaluation for the boundary route counters
    /// (`route:boundary_admitted:<scope>`,
    /// `route:boundary_not_admitted:<scope>:<reason>`), as the root/child
    /// classification of [`Self::log_boundary_summary`]: `closed-child`;
    /// `child` (a support root, or a root without projector such as a
    /// propagator-insertion pole part); `root` (a top-level root, closed or
    /// open).
    fn boundary_scope(&self) -> &'static str {
        if self.closed_child.is_some() {
            "closed-child"
        } else if self.plan.root_boundary.is_some() || self.root_projector.is_none() {
            "child"
        } else {
            "root"
        }
    }

    /// The remainder-boundary summary of this evaluation, when the mode is
    /// not off (`BOUNDARY_SUMMARY`, DESIGN 8).
    fn log_boundary_summary(&self, outcome: &str) {
        if !matches!(
            boundary::remainder_boundary_mode(),
            Ok(BoundaryMode::On | BoundaryMode::Check)
        ) {
            return;
        }
        if let Some(kind) = self.closed_child {
            // GAMMALOOP_CHILD_BOUNDARY: one line per closed-child evaluation,
            // with the key-plan reductions of its boundary and today's
            // intervals (the channels of a closure are spectators of one
            // boundary per remainder, so these do not scale with them).
            eprintln!(
                "CHILD_BOUNDARY graph={} kind={kind} loops={} degree={} edges={} remainders={} boundary={} zero={} fallback={} errors={} checks={} reduce_calls_boundary={} reduce_calls_today={} reduce_boundary_s={:.3} lower_boundary_s={:.3} seconds_boundary={:.3} seconds_today={:.3} outcome={outcome}",
                self.graph.name,
                self.graph.n_loops(&self.plan.support),
                self.root_taylor_order(),
                self.edges(&self.plan.support),
                self.summary.remainders,
                self.summary.boundary,
                self.summary.zero,
                self.summary.fallback,
                self.summary.errors,
                self.summary.checks,
                self.summary.reduce_calls_boundary,
                self.summary.reduce_calls_today,
                self.summary.reduce_boundary,
                self.summary.lower_boundary,
                self.summary.seconds_boundary,
                self.summary.seconds_today,
            );
        }
        let root = if self.closed_child.is_some() {
            "closed-child"
        } else if self.root_closure.is_some() && self.root_projector.is_some() {
            if self.plan.root_boundary.is_some() {
                "child"
            } else {
                "closed"
            }
        } else if self.plan.root_boundary.is_some() || self.root_projector.is_none() {
            "child"
        } else {
            "open"
        };
        self.summary.log(
            &self.graph.name,
            root,
            outcome,
            self.started.elapsed().as_secs_f64(),
            self.counted.elapsed(),
        );
    }

    fn log_timing(&self) {
        self.log_boundary_summary("ok");
        if self.depth.corrections > 0 {
            // IRH-DEPTH: this evaluation's child-route IR corrections. Not
            // an IR_HARD_CHILD* line: the census parsers count every line
            // with the IR_HARD_CHILD_DEPTH prefix as a depth retry.
            eprintln!(
                "IR_HARD_DEPTH_SUMMARY graph={} child={} corrections={} bounded={} retried={} raised={} exceeded={} refused={} unbounded={} vanished={} unverified={} unresolved_tensor={} opaque_function={} symbol_in_denominator={} outside_list={} pole_in_fixed_factor={} taken={} callback_unprobed={} declined={} opaque_projector={} declared_order={} insertion_not_eps_free={}",
                self.graph.name,
                self.plan.root_boundary.is_some(),
                self.depth.corrections,
                self.depth.bounded,
                self.depth.retried,
                self.depth.raised,
                self.depth.exceeded,
                self.depth.refused,
                self.depth.unbounded,
                self.depth.vanished,
                self.depth.unverified,
                self.depth.unresolved_tensor,
                self.depth.opaque_function,
                self.depth.symbol_in_denominator,
                self.depth.outside_list,
                self.depth.pole_in_fixed_factor,
                self.depth.taken,
                self.depth.callback_unprobed,
                self.depth.declined,
                self.depth.opaque_projector,
                self.depth.declared_order,
                self.depth.insertion_not_eps_free,
            );
        }
        let elapsed = self.started.elapsed();
        let preparation = elapsed.saturating_sub(
            self.proper_uv_elapsed + self.quotient_elapsed + self.integration_elapsed,
        );
        if super::routing::log_level() >= 1 {
            eprintln!(
                "RR_PHASE graph={} child={} total={:.3} proper_uv={:.3} ir_quotient={:.3} outer_integration={:.3} preparation={:.3} outer_integrations={}",
                self.graph.name,
                self.plan.root_boundary.is_some(),
                elapsed.as_secs_f64(),
                self.proper_uv_elapsed.as_secs_f64(),
                self.quotient_elapsed.as_secs_f64(),
                self.integration_elapsed.as_secs_f64(),
                preparation.as_secs_f64(),
                self.integration_id,
            );
        }
        tracing::info!(
            uv = true,
            rstar = true,
            timing = true,
            stage = "rstar_counterterm_phase_timing",
            graph = %self.graph.name,
            root_projected = self.root_projector.is_some(),
            total_ms = elapsed.as_millis() as u64,
            proper_uv_ms = self.proper_uv_elapsed.as_millis() as u64,
            ir_quotient_ms = self.quotient_elapsed.as_millis() as u64,
            outer_integration_ms = self.integration_elapsed.as_millis() as u64,
            preparation_ms = preparation.as_millis() as u64,
            quotient_calls = self.quotient_counterterms.len(),
            outer_integrations = self.integration_id,
            "R* counterterm phase timings"
        );
    }

    fn poles(&self, expression: &Atom) -> Result<Atom> {
        // IRH-DEPTH round 8b (C1): d = 4 − 2ε before the pole projection.
        let expression = Integrated::regulated_for_expansion_in(
            expression,
            self.epsilon,
            "rstar_pole_projection",
        )?;
        Ok(expression.series(self.epsilon, 0, -1)?.to_atom().expand())
    }

    /// `bare_closed`: the bare poles are already root-closed (a closed
    /// surrogate pole part), so the root closure is not applied to them again.
    fn counterterm_from_pole_part(&mut self, bare_poles: &Atom, bare_closed: bool) -> Result<Atom> {
        let result = self.counterterm_from_pole_part_terms(bare_poles, bare_closed);
        self.close_ledger(result)
    }

    fn counterterm_from_pole_part_terms(
        &mut self,
        bare_poles: &Atom,
        bare_closed: bool,
    ) -> Result<Atom> {
        let (_, external_routing) = RStarIntegrand::physical_external_routing(
            self.graph,
            &self.graph.external_filter::<SuBitGraph>(),
        )?;
        // Closed bare poles stand where the metric projector contracted them.
        let bare_poles = match &self.root_closure {
            Some(_) if bare_closed => bare_poles.clone(),
            Some(closure) => bare_poles * closure,
            None => {
                ensure!(!bare_closed, "closed bare poles need a closing root");
                bare_poles.clone()
            }
        };
        // GAMMALOOP_RSTAR_TERMS: here the bare term is the supplied bare poles.
        let bare_poles = if self.keeps_term(false) {
            bare_poles
        } else {
            Atom::Zero
        };
        let physical = if self.rstar_terms.keeps(true) {
            self.physical_uv_preparation()?
        } else {
            self.skipped_terms += 1;
            Atom::Zero
        };
        let mut prepared = bare_poles + physical;
        if let Some(projector) = self.root_projector {
            prepared = projector(&prepared)?;
        }
        // The independent bare-pole provider and the root projector can both
        // introduce tensor contractions with evanescent scalar coefficients.
        // Complete them before K, just as for an ordinary integrated UV node.
        let prepared = RStarIntegrand::finish_tensor(
            super::linearize::linearize(prepared.replace_multiple(&external_routing)),
            self.integration_id + 1,
        )?;
        let result = -self.poles(&prepared)?;
        self.log_timing();
        Ok(result)
    }

    /// The physical, nonempty proper-UV sum, before the root pole projection.
    /// Child counterterms remain in their original scopes and multiply their
    /// quotients before the scalar integral's Laurent depth is determined.
    fn physical_uv_preparation(&mut self) -> Result<Atom> {
        let mut result = Atom::Zero;
        for term in self
            .plan
            .ordinary_uv
            .iter()
            .filter(|term| !term.counterterms.is_empty())
        {
            let remainder = self.physical_remainder(term)?;
            self.integration_id += 1;
            let mut settings = self.settings.clone();
            settings.number_of_terms_in_epsilon_expansion = i64::try_from(term.remainder.loops)?;
            let started = Instant::now();
            result += remainder.integrate_physical(
                self.vakint,
                self.uv_settings,
                &settings,
                self.integration_id,
            )?;
            self.integration_elapsed += started.elapsed();
        }
        Ok(result)
    }

    fn physical_remainder(&self, term: &UvPreparationTerm) -> Result<RStarIntegrand> {
        let insertions = self
            .insertions(term)?
            .into_iter()
            .map(|insertion| insertion.replace(self.reference_mass_squared).with(0))
            .collect::<Vec<_>>();
        RStarIntegrand::new_with_closure(
            self.graph,
            self.model,
            &term.remainder,
            &insertions,
            self.plan.marked_edge,
            Atom::Zero,
            self.root_closure.as_ref(),
        )
    }

    fn insertions(&self, term: &UvPreparationTerm) -> Result<Vec<Atom>> {
        term.counterterms
            .iter()
            .map(|child| {
                self.children
                    .get(&child.argument.support)
                    .cloned()
                    .ok_or_else(|| eyre!("missing a completed proper UV counterterm"))
            })
            .collect()
    }

    /// A root-scope remainder, closed when this evaluation closes the root.
    fn remainder(&self, term: &UvPreparationTerm) -> Result<RStarIntegrand> {
        self.remainder_with(term, self.root_closure.as_ref())
            .and_then(|remainder| {
                remainder.with_root_truncation(
                    self.plan.root_boundary.is_some(),
                    &self.root_edges,
                    self.root_taylor_order(),
                )
            })
    }

    /// A remainder that keeps its open root slots (an IR hard part).
    fn open_remainder(&self, term: &UvPreparationTerm) -> Result<RStarIntegrand> {
        self.remainder_with(term, None)
    }

    fn remainder_with(
        &self,
        term: &UvPreparationTerm,
        closure: Option<&Atom>,
    ) -> Result<RStarIntegrand> {
        let insertions = self.insertions(term)?;
        RStarIntegrand::new_with_closure(
            self.graph,
            self.model,
            &term.remainder,
            &insertions,
            self.plan.marked_edge,
            Atom::var(self.reference_mass_squared),
            closure,
        )
    }

    fn quotient(&mut self, call: &CountertermCall, insertion: &Atom) -> Result<Atom> {
        let key = (call.clone(), insertion.clone());
        if let Some(value) = self.quotient_counterterms.get(&key) {
            return Ok(value.clone());
        }
        let started = Instant::now();
        let counted = vakint::timing::Snapshot::now();
        // GAMMALOOP_IR_QUOTIENT: R* on the decorated graph (default `rstar`,
        // production since r5k-nf1) or the massive R operation (`massive`,
        // `off`).
        let mode = top_mass::ir_quotient()?;
        let massive = |this: &Self| -> Result<Atom> {
            // GAMMALOOP_MASSIVE_ROUTES: a quotient by the massive R operation
            // (IR_QUOTIENT=massive|off|check|auto at <= 4 loops, or a decline).
            this.plan.massive_routes.guard(
                "ir_quotient_massive",
                concat!(file!(), ":", line!()),
                || {
                    format!(
                        "graph={} support={} loops={} why=GAMMALOOP_IR_QUOTIENT={mode:?} (massive quotient or an R* decline)",
                        this.graph.name,
                        this.edges(&call.argument.remaining),
                        call.argument.loops
                    )
                },
            )?;
            this.uv
                .counterterm(call, std::slice::from_ref(insertion))
                .wrap_err_with(|| {
                    format!(
                        "while applying massive R to the decorated quotient {}",
                        call.argument.remaining.string_label()
                    )
                })
        };
        let use_rstar = match mode {
            top_mass::IrQuotient::Rstar => true,
            top_mass::IrQuotient::Auto => call.argument.loops > 4,
            _ => false,
        };
        let (result, route, class) = match mode {
            top_mass::IrQuotient::Check => {
                let reference = massive(self)?;
                let massive_seconds = started.elapsed().as_secs_f64();
                let rstar_started = Instant::now();
                let outcome = match super::strict::with_owner(super::strict::Owner::Quotient, || self.quotient_rstar(call, insertion))? {
                    Ok((value, _)) => {
                        let difference = (&reference - &value).expand();
                        let without_muv =
                            difference.replace(GS.m_uv_vacuum).with(Atom::Zero).expand();
                        let sample = if without_muv.is_zero() {
                            String::new()
                        } else {
                            let text = format!(
                                " degree={:?} insertion={} difference={}",
                                insertion_degree(insertion),
                                insertion,
                                without_muv
                            );
                            text.chars().take(1500).collect()
                        };
                        format!(
                            "equal={} equal_without_muv={} massive_has_muv={} massive_s={massive_seconds:.3} rstar_s={:.3}{sample}",
                            difference.is_zero(),
                            without_muv.is_zero(),
                            reference.contains_symbol(GS.m_uv_vacuum),
                            rstar_started.elapsed().as_secs_f64()
                        )
                    }
                    Err(reason) => format!("declined:{reason}"),
                };
                eprintln!(
                    "IR_QUOTIENT_CHECK graph={} loops={} support={} {outcome}",
                    self.graph.name,
                    call.argument.loops,
                    call.argument.remaining.string_label()
                );
                (reference, "massive", None)
            }
            _ if use_rstar => match super::strict::with_owner(super::strict::Owner::Quotient, || self.quotient_rstar(call, insertion))? {
                Ok((value, class)) => (value, "rstar", class),
                Err(reason) => {
                    eprintln!(
                        "IR_QUOTIENT graph={} loops={} declined={reason} edges={}",
                        self.graph.name,
                        call.argument.loops,
                        self.edges(&call.argument.remaining)
                    );
                    // G8 of the skeleton-mode census: the massive R operation
                    // would take over; a hard error inside the strict scope.
                    super::strict::fallback("ir_quotient_declined", || {
                        format!(
                            "graph {} quotient loops {} support {}: {reason}",
                            self.graph.name,
                            call.argument.loops,
                            call.argument.remaining.string_label()
                        )
                    })?;
                    (massive(self)?, "massive_declined", None)
                }
            },
            _ => (massive(self)?, "massive", None),
        };
        super::strict::route(&format!("ir_quotient:{route}"));
        if mode != top_mass::IrQuotient::Off && mode != top_mass::IrQuotient::Check {
            // B.4: the quotient root's closure route, kind and the seconds of
            // its classification (as on `UV_CHILD` lines).
            let closure = class.as_ref().map_or_else(String::new, |class| {
                format!(
                    " closure={} child={} classify_s={:.4}",
                    class.route.as_str(),
                    class.kind,
                    class.seconds
                )
            });
            eprintln!(
                "IR_QUOTIENT graph={} loops={} route={route} seconds={:.3}{} edges={}{closure}",
                self.graph.name,
                call.argument.loops,
                started.elapsed().as_secs_f64(),
                counted.elapsed().fields(),
                self.edges(&call.argument.remaining)
            );
        }
        self.quotient_elapsed += started.elapsed();
        self.quotient_counterterms.insert(key, result.clone());
        Ok(result)
    }

    /// `GAMMALOOP_IR_QUOTIENT=rstar|auto|check` (unset: `rstar`): the
    /// decorated quotient counterterm by R* on the decorated graph the massive
    /// route builds (the contracted hard part is one vertex carrying the
    /// insertion polynomial), through [`RStarPlan::rstar_child_counterterm`] (automatic
    /// marked line, recursive R* children, Δ-cache under the R* route's key).
    /// `Err(reason)` when the quotient is not an admissible R* support root.
    /// With the R* root's [`super::plan::ChildClass`] (`None` for a quotient
    /// that vanishes before R*: no loop, a zero insertion, a negative degree).
    #[allow(clippy::type_complexity)]
    fn quotient_rstar(
        &self,
        call: &CountertermCall,
        insertion: &Atom,
    ) -> Result<std::result::Result<(Atom, Option<super::plan::ChildClass>), String>> {
        if call.argument.loops == 0 || insertion.is_zero() {
            return Ok(Ok((Atom::Zero, None)));
        }
        // The decorated vertex carries the insertion's own momentum degree:
        // R* power-counts UV and IR subgraphs with it (the massive forest
        // recomputes it from the polynomial; the structural bound would
        // misstate the IR degrees).
        let Some(degree) = insertion_degree(insertion) else {
            return Ok(Err("inhomogeneous_insertion".into()));
        };
        let graph = self.uv.decorated_graph_with_dod(
            &call.argument,
            std::slice::from_ref(insertion),
            Some(&[degree]),
        )?;
        let support = &call.argument.remaining;
        if graph.compute_dod(support) < 0 {
            return Ok(Ok((Atom::Zero, None)));
        }
        if !RStarPlan::admits_support_root(&graph, support) {
            return Ok(Err("support_structure".into()));
        }
        let cache =
            self.plan.counterterm_cache.clone().unwrap_or_else(|| {
                Arc::new(crate::uv::counterterm_cache::CountertermCache::default())
            });
        let route = match self.plan.uv_children {
            UvChildrenRoute::Massive => UvChildrenRoute::Rstar { min_loops: 1 },
            route => route,
        };
        // GAMMALOOP_UNCONTRACTED_NUMERATOR: records inside are of kind
        // quotient (a plain call with the switch off).
        let delta = super::uncontracted::scoped(super::uncontracted::Scope::Quotient, || {
            // B.4: the route of the quotient's R* root is counted as
            // `uv_child_quotient:<route>:<kind>`.
            super::plan::mark_quotient_child();
            RStarPlan::rstar_child_counterterm_classified(
                &cache,
                &graph,
                support,
                self.model,
                self.vakint,
                self.uv_settings,
                route,
                self.plan.uv_child_closure,
            )
        })
        .wrap_err_with(|| {
            format!(
                "while applying R* to the decorated quotient {}",
                call.argument.remaining.string_label()
            )
        })?;
        Ok(Ok((delta.0, Some(delta.1))))
    }

    fn ir_forest(&mut self, forest: &IrForestTerm, insertion: &Atom) -> Result<Atom> {
        let mut rows = vec![(Atom::num(forest.sign as i64), insertion.clone())];
        for (index, call) in forest.steps.iter().enumerate() {
            let mut next = Vec::new();
            for (coefficient, polynomial) in rows {
                let counterterm = self.quotient(call, &polynomial)?;
                if index + 1 == forest.steps.len() {
                    next.push((coefficient, counterterm));
                    continue;
                }
                // The c-operation product is coefficientwise in epsilon.
                // Retain the complete tensor polynomial inside the next UV
                // call: its metric contractions can depend on the dimension
                // (a Lorentz `mink(d, i)` keeps it). IRH-DEPTH round 8b (C1):
                // a SCALAR d is 4 − 2ε before the coefficients are read (at
                // fixed d a quotient factor −1 spelled 1/(1+(d−4)/ε) gave
                // 117/256 against 117/64 on the generic route too).
                let counterterm = Integrated::regulated_for_expansion_in(
                    &counterterm,
                    self.epsilon,
                    "ir_forest_c_operation",
                )?;
                for (power, tensor_polynomial) in counterterm.series(self.epsilon, 0, -1)?.terms() {
                    if !tensor_polynomial.is_zero() {
                        next.push((
                            &coefficient * Atom::var(self.epsilon).pow(power),
                            tensor_polynomial.clone(),
                        ));
                    }
                }
            }
            rows = next;
        }
        Ok(rows
            .into_iter()
            .fold(Atom::Zero, |sum, (coefficient, polynomial)| {
                sum + coefficient * polynomial
            }))
    }

    /// Remainder-boundary admission (DESIGN 10a): every reason is silent and
    /// counted, never an error, except the vakint gates under STRICT.
    /// Read from the remainder's region alone (its loop count), so that it is
    /// decided before the remainder is built.
    fn boundary_admits(&self, _region: &super::GraphRegion) -> std::result::Result<(), String> {
        if self.closed_root.is_none() {
            // GAMMALOOP_CHILD_BOUNDARY: a closed child that is not admitted
            // names its reason.
            return Err(self.child_decline.unwrap_or("no_closed_root").into());
        }
        if self.root_closure.is_none() || self.root_projector.is_none() {
            return Err("open_root".into());
        }
        // A support root only as a closed child (GAMMALOOP_CHILD_BOUNDARY).
        if self.plan.root_boundary.is_some() && self.closed_child.is_none() {
            return Err("proper_support_root".into());
        }
        // A one-loop root remainder (`region.loops < 2`, a tree cut) is admitted:
        // vakint's remainder boundary closes a loop-free pattern exactly
        // (lane vakint-single-route, fix B; orchestrator B.1).
        if !RStarIntegrand::plain_remainder_contraction() {
            return Err("edge_contraction".into());
        }
        if [
            "direct_lowering",
            "tensor_factors",
            "topology_groups",
            "term_rewrites",
            "factor_maps",
            "dot_notation",
        ]
        .iter()
        .any(|name| crate::uv::approx::streamed::legacy(name))
        {
            return Err("algebra_legacy".into());
        }
        if self.settings.verify_numerator_identification {
            return Err("strict_split_branch".into());
        }
        boundary::vakint_gates()
            .and_then(|()| boundary::settings_gate(&self.settings))
            .map_err(|reason| format!("vakint_gates:{reason}"))
    }

    /// One root-scope ordinary remainder (the ordinary loop and the census
    /// bare-term loop). `GAMMALOOP_UNCONTRACTED_NUMERATOR` off (the default):
    /// today's path, [`Self::integrate_ordinary_today`], and nothing else
    /// (with `GAMMALOOP_UNCONTRACTED_TIMING=1` also its occurrence's timing
    /// line, the off arm of a paired timing); on or check:
    /// [`Self::integrate_ordinary_uncontracted`].
    fn integrate_ordinary(&mut self, term: &UvPreparationTerm) -> Result<Atom> {
        let _kind = idenso::strict::kind_guard(super::uncontracted::classify(self.plan.root_boundary.is_some()).as_str());
        let switch = super::uncontracted::switch();
        if switch.mode == super::uncontracted::Mode::Off {
            if !super::uncontracted_ledger::timing_enabled() {
                return self.integrate_ordinary_today(term);
            }
            let kind = super::uncontracted::classify(self.plan.root_boundary.is_some());
            let hook = self.ordinary_hook(term, kind, false);
            let value = self.integrate_ordinary_today(term);
            finish_hook(hook, if value.is_ok() { "today" } else { "failed" });
            return value;
        }
        self.integrate_ordinary_uncontracted(term, switch)
    }

    /// The occurrence of an ordinary hook ([`super::uncontracted_ledger::hook`]):
    /// its forest-term label is the remainder's.
    fn ordinary_hook(
        &self,
        term: &UvPreparationTerm,
        kind: super::uncontracted::Kind,
        enabled: bool,
    ) -> Option<super::uncontracted_ledger::Hook> {
        super::uncontracted_ledger::hook(self.graph, kind, self.integration_id + 1, enabled, || {
            super::uncontracted_ledger::term_label(self.graph, &term.remainder)
        })
    }

    /// `GAMMALOOP_UNCONTRACTED_NUMERATOR` on or check (U7a): the remainder as
    /// one uncontracted record evaluated by vakint's factorised entry
    /// ([`super::uncontracted`]), under the integration id today's path would
    /// consume. On: its value, or today's path for this record when it is
    /// declined; an error outcome fails the diagram (R2-I1). Check: our
    /// attempt (no state changes), then today's path; the pole parts must
    /// agree; today's value is returned. Every remainder of an enabled kind
    /// is expected in the diagram's ledger ([`super::uncontracted_ledger`]).
    fn integrate_ordinary_uncontracted(
        &mut self,
        term: &UvPreparationTerm,
        switch: super::uncontracted::Switch,
    ) -> Result<Atom> {
        // Terminal sink (H9).
        super::sink::refuse_if_armed("integrate_ordinary_uncontracted")?;
        if self.terminal.is_some() {
            return Err(super::sink::error(format!(
                "graph {}: an uncontracted record on a claimed root (R5)",
                self.graph.name
            )));
        }
        use super::uncontracted::{self as uncontracted, Mode};
        let kind = uncontracted::classify(self.plan.root_boundary.is_some());
        let enabled = switch.enabled(kind);
        let hook = self.ordinary_hook(term, kind, enabled);
        if !enabled {
            super::uncontracted_ledger::inert(kind);
            let value = self.integrate_ordinary_today(term);
            finish_hook(hook, if value.is_ok() { "today" } else { "failed" });
            return value;
        }
        super::uncontracted_ledger::expect(kind);
        let id = self.integration_id + 1;
        let started = Instant::now();
        let attempt = {
            let site = self.uncontracted_site(term);
            uncontracted::attempt(&site, kind, id, switch.mode, || {
                self.remainder_with(term, self.root_closure.as_ref())
            })?
        };
        // tests: an injected outcome (the ledger's `with_fault`)
        #[cfg(test)]
        let attempt = super::uncontracted_ledger::inject(attempt);
        let uncontracted_elapsed = started.elapsed();
        if switch.mode == Mode::Check {
            // a refusal that is not designed fails the diagram (review B1/B2)
            if attempt.is_error() {
                uncontracted::report(&attempt, None);
                finish_hook(hook, &attempt.outcome_name());
                return Err(super::ir_dirac::diagnostic_failure(
                    uncontracted::error_failure(&attempt, switch.mode),
                ));
            }
            let today_started = Instant::now();
            let today = match self.integrate_ordinary_today(term) {
                Ok(today) => today,
                Err(error) => {
                    // today's path fails the diagram; our attempt is still
                    // logged and counted (unchecked) in the diagram's ledger
                    uncontracted::report(&attempt, None);
                    finish_hook(hook, "failed");
                    return Err(error);
                }
            };
            let check = attempt.value().map(|ours| {
                uncontracted::compare(
                    &today,
                    &ours,
                    self.epsilon,
                    attempt.order,
                    today_started.elapsed().as_secs_f64(),
                    uncontracted_elapsed.as_secs_f64(),
                )
            });
            uncontracted::report(&attempt, check.as_ref());
            finish_hook(
                hook,
                &if check.is_some() {
                    "check".to_owned()
                } else {
                    attempt.outcome_name()
                },
            );
            if let Some(check) = &check
                && !check.equal
            {
                return Err(super::ir_dirac::diagnostic_failure(
                    uncontracted::check_failure(&attempt, check, self.epsilon),
                ));
            }
            return Ok(today);
        }
        uncontracted::report(&attempt, None);
        if attempt.is_error() {
            // strict is the only behaviour of mode on (R2-I1)
            finish_hook(hook, &attempt.outcome_name());
            return Err(super::ir_dirac::diagnostic_failure(
                uncontracted::error_failure(&attempt, switch.mode),
            ));
        }
        match attempt.value() {
            Some(value) => {
                self.integration_id = id;
                self.integration_elapsed += uncontracted_elapsed;
                // today's bookkeeping for a record vakint took (review M3):
                // the remainder count, the RR_OUTER line of its id, and the
                // uncontracted interval of the boundary summary
                if matches!(
                    boundary::remainder_boundary_mode(),
                    Ok(BoundaryMode::On | BoundaryMode::Check)
                ) {
                    self.summary.remainders += 1;
                }
                self.summary.uncontracted += 1;
                self.summary.seconds_uncontracted += uncontracted_elapsed.as_secs_f64();
                if let Some(delta) = attempt.delta {
                    self.summary.add_uncontracted(delta);
                }
                IntegrationTimings::boundary(
                    started,
                    0.0,
                    attempt.build_seconds,
                    attempt.evaluate_seconds,
                    attempt.finish_seconds,
                )
                .log(self.graph, id, term.remainder.loops, "uncontracted");
                finish_hook(hook, &attempt.outcome_name());
                Ok(value)
            }
            None => {
                let value = self.integrate_ordinary_today(term);
                finish_hook(hook, &attempt.outcome_name());
                value
            }
        }
    }

    /// The borrowed view of this evaluation that an uncontracted record is
    /// built from.
    fn uncontracted_site<'s>(
        &'s self,
        term: &'s UvPreparationTerm,
    ) -> super::uncontracted::Site<'s> {
        let today = match boundary::remainder_boundary_mode() {
            Ok(BoundaryMode::Off) => "whole".to_owned(),
            Ok(_) => match self.boundary_admits(&term.remainder) {
                Ok(()) => "boundary".to_owned(),
                Err(reason) => format!("declined:{reason}"),
            },
            Err(_) => "error".to_owned(),
        };
        self.uncontracted_site_with(term, today)
    }

    /// The borrowed view of this evaluation for a K3 record: one remainder
    /// term of the IR hard part of `call` (hard edge ids `hard`).
    fn uncontracted_ir_hard_site<'s>(
        &'s self,
        term: &'s UvPreparationTerm,
        call: &IrHardTerm<'s>,
        hard: &'s str,
    ) -> super::uncontracted::Site<'s> {
        let mut site = self.uncontracted_site_with(term, "ir_hard".to_owned());
        site.ir_hard = Some(super::uncontracted::IrHardSite {
            correction: call.correction_index,
            term: call.term_index,
            attempt: call.attempt,
            hard,
            degree: call.degree,
            depth: term.remainder.loops + call.extra,
            closure: call.closure,
        });
        site
    }

    /// [`Self::uncontracted_site`] with today's route `today`.
    fn uncontracted_site_with<'s>(
        &'s self,
        term: &'s UvPreparationTerm,
        today: String,
    ) -> super::uncontracted::Site<'s> {
        super::uncontracted::Site {
            graph: self.graph,
            model: self.model,
            plan: self.plan,
            term,
            children: &self.children,
            root_closure: self.root_closure.as_ref(),
            closed_root: self.closed_root,
            closure_data: self.closure_data.as_ref(),
            root_projector: self.root_projector.is_some(),
            root_edges: &self.root_edges,
            reference_mass_squared: self.reference_mass_squared,
            auxiliary_mass_squared: &self.auxiliary_mass_squared,
            settings: &self.settings,
            vakint: self.vakint,
            uv_settings: self.uv_settings,
            top_mass: self.top_mass,
            epsilon: self.epsilon,
            today,
            ir_hard: None,
        }
    }

    /// Today's path of one root-scope ordinary remainder: [`Self::integrate`]
    /// with the remainder-boundary mode off; the remainder-boundary path for
    /// an admitted remainder otherwise (DESIGN 6a, 7).
    fn integrate_ordinary_today(&mut self, term: &UvPreparationTerm) -> Result<Atom> {
        let mode = boundary::remainder_boundary_mode()?;
        if mode == BoundaryMode::Off {
            // S3-11g of the skeleton-mode sweep: with the remainder boundary
            // off every remainder takes today's path; a hard error inside the
            // strict scope.
            super::strict::fallback(&format!("boundary_off:{}", self.boundary_scope()), || {
                format!(
                    "graph {}: GAMMALOOP_REMAINDER_BOUNDARY=off puts every remainder on today's path",
                    self.graph.name
                )
            })?;
            let remainder = self.remainder(term)?;
            if let Some(result) = self.integrate_streamed(&remainder)? {
                return Ok(result);
            }
            return self.integrate(&remainder, remainder.expression()?);
        }
        self.summary.remainders += 1;
        let strict = boundary::boundary_strict();
        if let Err(reason) = self.boundary_admits(&term.remainder) {
            let remainder = self.remainder(term)?;
            if strict && reason.starts_with("vakint_gates") {
                return Err(eyre!(
                    "BOUNDARY strict: the vakint gates reject an admissible remainder of {} ({reason})",
                    self.graph.name
                ));
            }
            // A counted route in every scope, top-level roots included (a
            // one-loop root remainder is admitted since vakint's remainder
            // boundary takes loop-free patterns: orchestrator B.1).
            super::strict::route(&format!(
                "boundary_not_admitted:{}:{reason}",
                self.boundary_scope()
            ));
            *self.summary.not_admitted.entry(reason).or_default() += 1;
            if let Some(result) = self.integrate_streamed(&remainder)? {
                return Ok(result);
            }
            return self.integrate(&remainder, remainder.expression()?);
        }
        super::strict::route(&format!("boundary_admitted:{}", self.boundary_scope()));
        // A closed child's boundary is built from the whole remainder, never
        // the root-truncated one (GAMMALOOP_UV_CHILD_TRUNCATE): its σ takes
        // the degree-0 part itself. Today's path (check mode, a decline)
        // takes today's remainder, truncated as before.
        let remainder = if self.closed_child.is_some() {
            self.remainder_with(term, self.root_closure.as_ref())?
        } else {
            self.remainder(term)?
        };
        let errors = self.summary.errors;
        let result = self.integrate_admitted(&remainder, term, mode, strict);
        if result.is_err() && self.summary.errors == errors {
            // A hard error of an admitted remainder (the build, the
            // evaluation, or today's path in check mode or as a fallback).
            self.summary.errors += 1;
        }
        result
    }

    /// One admitted remainder (DESIGN 6a, 7): the build, then a decline
    /// (fallback, or an error under STRICT or when large), the evaluation
    /// (mode on) or the comparison with today's path (check).
    fn integrate_admitted(
        &mut self,
        remainder: &RStarIntegrand,
        term: &UvPreparationTerm,
        mode: BoundaryMode,
        strict: bool,
    ) -> Result<Atom> {
        let closed_root = self
            .closed_root
            .expect("admission requires the closed-root normalisation");
        let id = self.integration_id + 1;
        let started = Instant::now();
        let counted = vakint::timing::Snapshot::now();
        let mut settings = self.settings.clone();
        settings.number_of_terms_in_epsilon_expansion = i64::try_from(remainder.region.loops)?;
        let request = self.boundary_request(id, &settings, closed_root)?;
        let built = boundary::build_boundary(remainder, &request).wrap_err_with(|| {
            format!(
                "while building the remainder boundary {id} of {}",
                self.graph.name
            )
        })?;
        // tests: the IR outer entry on this remainder's own routed product
        // builds the same boundary (lane irb, V0 equivalence).
        #[cfg(test)]
        probe_supplied(remainder, &built, &request)?;
        drop(request);
        let built = match built {
            Built::Declined(decline, stats) => {
                let large = boundary::large_reason(
                    &stats,
                    remainder.region.loops,
                    boundary::census_dump_active(),
                );
                eprintln!(
                    "BOUNDARY_FALLBACK graph={} id={id} loops={} stage={} reason={} contracted={} p_summands={} p_bytes={} large={}",
                    self.graph.name,
                    remainder.region.loops,
                    decline.stage,
                    decline.reason,
                    stats.contracted,
                    stats.p_summands,
                    stats.p_bytes,
                    large.is_some()
                );
                super::strict::fallback("boundary_declined", || {
                    format!(
                        "graph {} remainder {id} loops {}: {}:{}",
                        self.graph.name, remainder.region.loops, decline.stage, decline.reason
                    )
                })?;
                self.summary.declined(&decline);
                self.summary.contracted(&stats);
                self.boundary_elapsed += started.elapsed();
                self.summary.seconds_boundary += started.elapsed().as_secs_f64();
                self.summary.add_boundary(counted.elapsed());
                if let Some(why) = large {
                    self.summary.errors += 1;
                    return Err(eyre!(
                        "BOUNDARY_DECLINED_LARGE graph={} id={id} loops={}: {}:{} ({why}, {} the contraction; no fallback to today's path)",
                        self.graph.name,
                        remainder.region.loops,
                        decline.stage,
                        decline.reason,
                        if stats.contracted { "after" } else { "before" }
                    ));
                }
                if strict {
                    self.summary.errors += 1;
                    return Err(eyre!(
                        "BOUNDARY strict: the remainder boundary {id} of {} declined at {}: {}",
                        self.graph.name,
                        decline.stage,
                        decline.reason
                    ));
                }
                if self.closed_child.is_some() {
                    // Today's path of a closed child, as when not admitted.
                    let today = self.remainder(term)?;
                    if let Some(result) = self.integrate_streamed(&today)? {
                        return Ok(result);
                    }
                    return self.integrate(&today, today.expression()?);
                }
                return self.integrate(remainder, remainder.expression()?);
            }
            built => built,
        };
        match mode {
            BoundaryMode::Check => {
                // A closed child compares with today's (root-truncated)
                // remainder; a diagram root with the same remainder.
                let today = if self.closed_child.is_some() {
                    Some(self.remainder(term)?)
                } else {
                    None
                };
                let today = today.as_ref().unwrap_or(remainder);
                self.check_boundary(remainder, today, built, &settings, id, started, counted)
            }
            _ => self.evaluate_boundary(remainder, built, &settings, id, started, counted),
        }
    }

    /// The build request of a root-scope boundary of this evaluation under
    /// integration id `id` (an ordinary remainder or an IR outer integrand):
    /// the root's marked line, root edges, outer degree
    /// [`Self::root_taylor_order`], masses, vakint and `settings` (with the
    /// remainder's depth), the closed-root normalisation.
    fn boundary_request<'s>(
        &'s self,
        id: usize,
        settings: &'s VakintSettings,
        closed_root: &'s ClosedRootNormalization,
    ) -> Result<BoundaryRequest<'s>> {
        Ok(BoundaryRequest {
            graph_name: &self.graph.name,
            marked_edge: self.plan.marked_edge,
            integration_id: id,
            root_edges: &self.root_edges,
            degree: usize::try_from(self.root_taylor_order())?,
            reference_mass_squared: self.reference_mass_squared,
            auxiliary_mass_squared: &self.auxiliary_mass_squared,
            vakint: self.vakint,
            settings,
            additional_normalization: &self.uv_settings.vakint.additional_normalization,
            epsilon: self.epsilon,
            closed_root,
            mass_terms: self.top_mass.unwrap_or(TopMassTerms::Keep),
        })
    }

    /// The outer integration of one IR correction term's forest (lane irb,
    /// DESIGN §3.1): `expression` (`closure · Σ_j c_j · Z̃_F(E_j)`, nonzero)
    /// on the hard component `hard`, by the loops of its hard remainder and
    /// the evaluation's remainder-boundary admission ([`Self::boundary_admits`],
    /// the gate of ordinary remainders):
    ///
    /// - no loop: `route:ir_outer_local`, [`Self::integrate`] (no vakint call);
    /// - `GAMMALOOP_IR_OUTER_BOUNDARY=off` (or the remainder boundary off):
    ///   `fallback:ir_outer_boundary_off`, [`Self::integrate`];
    /// - admitted: `route:ir_outer_boundary` (hard remainder of two or more
    ///   loops) or `route:ir_outer_boundary_l1` (one loop: the shared gate
    ///   `one_loop_tree_cut` is lifted on this base, lane vakint-single-route
    ///   fix B), the remainder boundary ([`Self::integrate_ir_boundary`];
    ///   check mode compares both routes);
    /// - any other reason at a closed top-level root:
    ///   `fallback:ir_outer_not_admitted` (an error in the strict scope);
    ///   elsewhere (an open child or support root, whose ordinary remainders
    ///   are not admitted either: the boundary needs a closed root) a counted
    ///   route, `route:ir_outer_not_admitted:{scope}:{reason}` for a one-loop
    ///   hard remainder and `route:ir_outer_not_admitted_2plus:{scope}:{reason}`
    ///   for two or more loops (none at L ≤ 3; from L = 4, e.g. the 3-loop open
    ///   children of Q_L4_0199: DESIGN §6.11, the owners' question).
    ///
    /// Route names carry `:{scope}` outside a top-level root.
    fn integrate_ir_outer(
        &mut self,
        hard: &RStarIntegrand,
        expression: &Atom,
        at: IrOuterAt,
    ) -> Result<Atom> {
        let scope = self.boundary_scope();
        let scoped = |name: &str| {
            if scope == "root" {
                name.to_owned()
            } else {
                format!("{name}:{scope}")
            }
        };
        let loops = hard.region.loops;
        if loops == 0 {
            super::strict::route(&scoped("ir_outer_local"));
            return self.integrate(hard, expression);
        }
        let remainder_mode = boundary::remainder_boundary_mode()?;
        let mut mode = boundary::ir_outer_boundary_mode()?;
        // The remainder boundary's check mode checks every boundary term.
        if remainder_mode == BoundaryMode::Check && mode == boundary::IrOuterBoundary::On {
            mode = boundary::IrOuterBoundary::Check;
        }
        let off = mode == boundary::IrOuterBoundary::Off || remainder_mode == BoundaryMode::Off;
        match self.boundary_admits(&hard.region) {
            Ok(()) if off => {
                // An admitted term on the expanded path: a second route.
                super::strict::fallback("ir_outer_boundary_off", || {
                    format!(
                        "graph {} IR correction {} term {} forest {} loops {loops}: GAMMALOOP_IR_OUTER_BOUNDARY=off (or GAMMALOOP_REMAINDER_BOUNDARY=off) puts an admitted IR outer integral on the expanded path",
                        self.graph.name, at.correction, at.term, at.forest
                    )
                })?;
                self.integrate(hard, expression)
            }
            Ok(()) => {
                super::strict::route(&scoped(if loops == 1 {
                    "ir_outer_boundary_l1"
                } else {
                    "ir_outer_boundary"
                }));
                if mode == boundary::IrOuterBoundary::Check {
                    self.check_ir_boundary(hard, expression, at)
                } else {
                    self.integrate_ir_boundary(hard, expression, at, false)
                }
            }
            Err(reason) if scope == "root" && self.closed_root.is_some() => {
                super::strict::fallback("ir_outer_not_admitted", || {
                    format!(
                        "graph {} IR correction {} term {} forest {} loops {loops} scope {scope}: the IR outer integral is not admitted to the remainder boundary ({reason})",
                        self.graph.name, at.correction, at.term, at.forest
                    )
                })?;
                self.integrate(hard, expression)
            }
            Err(reason) => {
                let name = if loops >= 2 {
                    "ir_outer_not_admitted_2plus"
                } else {
                    "ir_outer_not_admitted"
                };
                super::strict::route(&format!("{name}:{scope}:{reason}"));
                self.integrate(hard, expression)
            }
        }
    }

    /// One admitted IR outer integration on the remainder boundary, as
    /// [`Self::integrate_admitted`] does for an ordinary remainder: integration
    /// id `integration_id + 1` (consumed also by a zero boundary), depth the
    /// hard remainder's loops, the root's outer degree. A decline prints
    /// `BOUNDARY_FALLBACK … kind=ir_outer` and is `fallback:ir_outer_boundary_declined`;
    /// under STRICT, when large or in check mode (`checking`) it is an
    /// error, otherwise [`Self::integrate`] takes the term. Otherwise the
    /// value of [`Self::evaluate_boundary`], unchanged.
    fn integrate_ir_boundary(
        &mut self,
        hard: &RStarIntegrand,
        expression: &Atom,
        at: IrOuterAt,
        checking: bool,
    ) -> Result<Atom> {
        let closed_root = self
            .closed_root
            .expect("admission requires the closed-root normalisation");
        let id = self.integration_id + 1;
        let loops = hard.region.loops;
        let started = Instant::now();
        let counted = vakint::timing::Snapshot::now();
        let mut settings = self.settings.clone();
        settings.number_of_terms_in_epsilon_expansion = i64::try_from(loops)?;
        let built = boundary::build_ir_outer_boundary(
            hard,
            expression,
            &self.boundary_request(id, &settings, closed_root)?,
        )
        .wrap_err_with(|| {
            format!(
                "while building the IR outer boundary {id} of {} (IR correction {} term {} forest {})",
                self.graph.name, at.correction, at.term, at.forest
            )
        })?;
        let built = match built {
            Built::Declined(decline, stats) => {
                let large = boundary::large_reason(&stats, loops, boundary::census_dump_active());
                eprintln!(
                    "BOUNDARY_FALLBACK graph={} id={id} loops={loops} stage={} reason={} contracted={} p_summands={} p_bytes={} large={} kind=ir_outer corr={} term={} forest={}",
                    self.graph.name,
                    decline.stage,
                    decline.reason,
                    stats.contracted,
                    stats.p_summands,
                    stats.p_bytes,
                    large.is_some(),
                    at.correction,
                    at.term,
                    at.forest,
                );
                super::strict::fallback("ir_outer_boundary_declined", || {
                    format!(
                        "graph {} IR correction {} term {} forest {} id {id} loops {loops}: {}:{}",
                        self.graph.name, at.correction, at.term, at.forest, decline.stage, decline.reason
                    )
                })?;
                self.summary.declined(&decline);
                self.summary.contracted(&stats);
                self.boundary_elapsed += started.elapsed();
                self.summary.seconds_boundary += started.elapsed().as_secs_f64();
                self.summary.add_boundary(counted.elapsed());
                if large.is_some() || boundary::boundary_strict() || checking {
                    self.summary.errors += 1;
                    return Err(eyre!(
                        "BOUNDARY strict: the IR outer boundary {id} of {} (IR correction {} term {} forest {}) declined at {}: {}{}",
                        self.graph.name,
                        at.correction,
                        at.term,
                        at.forest,
                        decline.stage,
                        decline.reason,
                        large.map(|why| format!(" ({why})")).unwrap_or_default()
                    ));
                }
                return self.integrate(hard, expression);
            }
            built => built,
        };
        let (outcome, groups, patterns, blocks) = match &built {
            Built::Boundary(built, stats) => (
                "boundary",
                stats.groups,
                built.boundary.patterns.len(),
                built.boundary.blocks.len(),
            ),
            Built::Zero(stats) => ("zero", stats.groups, 0, 0),
            Built::Declined(..) => unreachable!("declines are handled above"),
        };
        let value = self.evaluate_boundary(hard, built, &settings, id, started, counted)?;
        if outcome == "zero" {
            self.summary.ir_outer_zero += 1;
        } else {
            self.summary.ir_outer += 1;
        }
        eprintln!(
            "IR_OUTER_BOUNDARY graph={} corr={} term={} forest={} id={id} loops={loops} groups={groups} patterns={patterns} blocks={blocks} outcome={outcome} seconds={:.3}",
            self.graph.name,
            at.correction,
            at.term,
            at.forest,
            started.elapsed().as_secs_f64(),
        );
        Ok(value)
    }

    /// `GAMMALOOP_IR_OUTER_BOUNDARY=check` (DESIGN §4): the boundary's value
    /// under id `id0 + 1`, then the expanded path under the same id; the
    /// pole parts must agree (a difference is an error no fallback
    /// declines). Logs `IR_OUTER_BOUNDARY_CHECK`, counts
    /// `route:ir_outer_boundary_check` and returns the boundary's value.
    fn check_ir_boundary(
        &mut self,
        hard: &RStarIntegrand,
        expression: &Atom,
        at: IrOuterAt,
    ) -> Result<Atom> {
        let id0 = self.integration_id;
        let started = Instant::now();
        let boundary = self.integrate_ir_boundary(hard, expression, at, true)?;
        let boundary_seconds = started.elapsed().as_secs_f64();
        ensure!(
            self.integration_id == id0 + 1,
            "the IR outer boundary consumed ids {}..={} instead of one",
            id0 + 1,
            self.integration_id
        );
        self.integration_id = id0;
        let started = Instant::now();
        let today = self.integrate(hard, expression)?;
        let today_seconds = started.elapsed().as_secs_f64();
        ensure!(
            self.integration_id == id0 + 1,
            "the expanded IR outer path consumed ids {}..={} instead of {}",
            id0 + 1,
            self.integration_id,
            id0 + 1
        );
        let difference = &today - &boundary;
        let poles = self.poles(&difference)?;
        let exact = difference.expand().is_zero();
        let equal = poles.is_zero();
        eprintln!(
            "IR_OUTER_BOUNDARY_CHECK graph={} corr={} term={} forest={} id={} loops={} poles_equal={equal} exact={exact} boundary_s={boundary_seconds:.3} today_s={today_seconds:.3}",
            self.graph.name,
            at.correction,
            at.term,
            at.forest,
            id0 + 1,
            hard.region.loops,
        );
        if !equal {
            self.summary.errors += 1;
            return Err(super::ir_dirac::diagnostic_failure(eyre!(
                "GAMMALOOP_IR_OUTER_BOUNDARY=check: the IR outer boundary differs from the expanded path for {} corr={} term={} forest={} id={}: poles {poles}",
                self.graph.name,
                at.correction,
                at.term,
                at.forest,
                id0 + 1
            )));
        }
        self.summary.checks += 1;
        super::strict::route("ir_outer_boundary_check");
        // GAMMALOOP_REMAINDER_BOUNDARY=check returns today's values (as for
        // ordinary remainders); GAMMALOOP_IR_OUTER_BOUNDARY=check the boundary's.
        if boundary::remainder_boundary_mode()? == BoundaryMode::Check {
            return Ok(today);
        }
        Ok(boundary)
    }

    /// Mode on: the value of a built boundary, finished as today's outer
    /// integration (one integration id, kind `single_mass`).
    fn evaluate_boundary(
        &mut self,
        remainder: &RStarIntegrand,
        built: Built,
        settings: &VakintSettings,
        id: usize,
        started: Instant,
        counted: vakint::timing::Snapshot,
    ) -> Result<Atom> {
        let loops = remainder.region.loops;
        // Terminal sink (H6): a claimed root admits ordinary remainders only:
        // K1 (one loop) and K2 (two or more loops).
        let sink_term = match &self.terminal {
            Some(slot) => Some(slot.check_boundary_term(self.term_label, loops)?),
            None => None,
        };
        let (value, mut stats, built) = match built {
            Built::Zero(stats) => {
                self.summary.zero += 1;
                if let Some(slot) = self.terminal.as_mut() {
                    slot.note_built_zero();
                }
                (Atom::Zero, stats, None)
            }
            Built::Boundary(built, stats) => (Atom::Zero, stats, Some(built)),
            Built::Declined(..) => unreachable!("declines are handled by the caller"),
        };
        self.summary.contracted(&stats);
        let mut value = value;
        let evaluate_started = Instant::now();
        let mut dump_seconds = 0.0;
        let mut split = boundary::EvaluateSplit::default();
        if let Some(built) = &built {
            self.summary.boundary += 1;
            let p_loops = built.loops.saturating_sub(1);
            let skipped =
                super::pint6_dump::settings().is_some_and(|dump| p_loops >= dump.skip_min_p_loops);
            if let Some(dump) = super::pint6_dump::settings() {
                // The census record, before the evaluation (DESIGN 6b).
                let dump_started = Instant::now();
                self.dump_boundary(dump, built, &stats, settings, !skipped, None)
                    .wrap_err_with(|| {
                        format!(
                            "while dumping the remainder boundary {id} of {}",
                            self.graph.name
                        )
                    })?;
                dump_seconds = dump_started.elapsed().as_secs_f64();
            }
            if skipped {
                // Export only: the value would stay zero.
                super::strict::fallback("pint6_dump_skipped", || {
                    format!(
                        "graph {} remainder boundary {id}: PINT6_CLOSURE_DUMP exports it without evaluating it",
                        self.graph.name
                    )
                })?;
            }
            if skipped && let Some((term, _)) = sink_term {
                return Err(super::sink::error(format!(
                    "graph {} term {term}: a census dump skipped the boundary evaluation of a captured root (R5)",
                    self.graph.name
                )));
            }
            if !skipped {
                // A large remainder runs vakint strict: a pattern decline is
                // an error, never an `ordinary()` expansion (DESIGN 10c).
                let options = vakint::p_integral::BoundaryOptions {
                    strict: boundary::boundary_strict()
                        || boundary::is_large(&stats, loops)
                        || super::strict::strict(),
                };
                if let (Some(slot), Some((term, kind))) = (self.terminal.as_mut(), sink_term) {
                    // Terminal sink (H6): lowered at depth D and captured;
                    // the value added here is 0 (the captured part is the
                    // bucket's), `finish_tensor` and the id as below.
                    slot.lower_boundary(
                        &built.boundary,
                        self.vakint,
                        settings,
                        options,
                        id,
                        loops,
                        term,
                        kind,
                    )
                    .wrap_err_with(|| {
                        format!(
                            "while capturing the remainder boundary {id} of {}",
                            self.graph.name
                        )
                    })?;
                } else {
                let (evaluated, reads, hits, phases) =
                    idenso::strict::owned_by_vakint(|| boundary::evaluate_boundary(&built.boundary, self.vakint, settings, options))
                        .wrap_err_with(|| {
                            format!(
                                "while evaluating the remainder boundary {id} of {}",
                                self.graph.name
                            )
                        })?;
                value = evaluated;
                stats.block_reads = reads;
                stats.block_hits = hits;
                split = phases;
                }
            }
        }
        let evaluate_seconds = evaluate_started.elapsed().as_secs_f64() - dump_seconds;
        if super::pint6_dump::settings().is_some() {
            stats.seconds.push(("dump", dump_seconds));
        }
        stats.seconds.push(("evaluate", evaluate_seconds));
        split.push(&mut stats);
        stats.rss_gb[3] = boundary::rss_gb();
        let finish_started = Instant::now();
        let result = RStarIntegrand::finish_tensor(value, id)?;
        let finish_seconds = finish_started.elapsed().as_secs_f64();
        stats.seconds.push(("finish", finish_seconds));
        self.integration_id = id;
        let stage = |name: &str| {
            stats
                .seconds
                .iter()
                .filter(|(stage, _)| *stage == name)
                .map(|(_, seconds)| seconds)
                .sum::<f64>()
        };
        let taylor = stage("den") + stage("collect");
        let conversion = [
            "frames", "cut", "routing", "contract", "project", "assemble", "verify",
        ]
        .iter()
        .map(|name| stage(name))
        .sum::<f64>();
        IntegrationTimings::boundary(
            started,
            taylor,
            conversion,
            evaluate_seconds,
            finish_seconds,
        )
        .log(self.graph, id, loops, "single_mass");
        boundary::log_stats(&self.graph.name, id, &stats);
        boundary::record_stats(&self.graph.name, id, &stats);
        let elapsed = started.elapsed();
        self.integration_elapsed += elapsed;
        self.boundary_elapsed += elapsed;
        self.summary.seconds_boundary += elapsed.as_secs_f64();
        self.summary.add_boundary(counted.elapsed());
        Ok(result)
    }

    /// Mode check (DESIGN 7): the boundary's value, then today's path under
    /// capture (its closures, value and root callback), compared per vacuum
    /// integral; one `BOUNDARY_CHECK` line. Returns today's value; any
    /// MISMATCH is an error.
    #[allow(clippy::too_many_arguments)]
    fn check_boundary(
        &mut self,
        remainder: &RStarIntegrand,
        today: &RStarIntegrand,
        built: Built,
        settings: &VakintSettings,
        id: usize,
        started: Instant,
        counted: vakint::timing::Snapshot,
    ) -> Result<Atom> {
        // Terminal sink (H9): no check mode inside a terminal lowering or on
        // a claimed root.
        super::sink::refuse_if_armed("check_boundary")?;
        if self.terminal.is_some() {
            return Err(super::sink::error(format!(
                "graph {}: the boundary check mode on a claimed root (R5)",
                self.graph.name
            )));
        }
        let (built, mut stats) = match built {
            Built::Zero(stats) => {
                self.summary.zero += 1;
                (None, stats)
            }
            Built::Boundary(built, stats) => {
                self.summary.boundary += 1;
                (Some(built), stats)
            }
            Built::Declined(..) => unreachable!("declines are handled by the caller"),
        };
        self.summary.contracted(&stats);
        let closed_root = self
            .closed_root
            .expect("admission requires the closed-root normalisation");
        let p_loops = remainder.region.loops.saturating_sub(1);
        let skipped =
            super::pint6_dump::settings().is_some_and(|dump| p_loops >= dump.skip_min_p_loops);
        let evaluate_started = Instant::now();
        let mut split = boundary::EvaluateSplit::default();
        let new_value = match &built {
            Some(_) if skipped => None,
            Some(built) => {
                let options = vakint::p_integral::BoundaryOptions {
                    strict: boundary::boundary_strict()
                        || boundary::is_large(&stats, remainder.region.loops),
                };
                let (value, reads, hits, phases) =
                    idenso::strict::owned_by_vakint(|| boundary::evaluate_boundary(&built.boundary, self.vakint, settings, options))
                        .wrap_err_with(|| {
                            format!(
                                "while evaluating the remainder boundary {id} of {}",
                                self.graph.name
                            )
                        })?;
                stats.block_reads = reads;
                stats.block_hits = hits;
                split = phases;
                Some(value)
            }
            None => Some(Atom::Zero),
        };
        stats
            .seconds
            .push(("evaluate", evaluate_started.elapsed().as_secs_f64()));
        split.push(&mut stats);
        stats.rss_gb[3] = boundary::rss_gb();
        let seconds_new = started.elapsed().as_secs_f64();
        self.summary.seconds_boundary += seconds_new;
        self.summary.add_boundary(counted.elapsed());
        self.boundary_elapsed += started.elapsed();
        // Today's path, captured.
        let old_started = Instant::now();
        let ((today, callback), capture) = super::integrate::capturing_closures(|| {
            boundary::with_callback_check(closed_root, || -> Result<Atom> {
                let expression = today.expression()?;
                self.integrate(today, expression)
            })
        });
        let today = today?;
        let seconds_old = old_started.elapsed().as_secs_f64();
        let check_started = Instant::now();
        let old_value = if capture.closures.iter().all(|closure| closure.evaluated) {
            capture.value.as_ref()
        } else {
            None
        };
        let label = format!("graph={} id={id}", self.graph.name);
        let report = boundary::compare_pairs(
            built.as_ref(),
            &capture.closures,
            new_value.as_ref(),
            old_value,
            boundary::check_pair_max_bytes(),
            &label,
        );
        let seconds_check = check_started.elapsed().as_secs_f64();
        if let (Some(dump), Some(built)) = (super::pint6_dump::settings(), built.as_ref()) {
            // The boundary record beside today's v1 records, paired with them
            // (DESIGN 6b `ref_closure`); written before a mismatch is raised.
            let dump_started = Instant::now();
            self.dump_boundary(
                dump,
                built,
                &stats,
                settings,
                !skipped,
                Some(&report.ref_closures),
            )
            .wrap_err_with(|| {
                format!(
                    "while dumping the remainder boundary {id} of {}",
                    self.graph.name
                )
            })?;
            stats
                .seconds
                .push(("dump", dump_started.elapsed().as_secs_f64()));
        }
        boundary::log_stats(&self.graph.name, id, &stats);
        boundary::record_stats(&self.graph.name, id, &stats);
        eprintln!(
            "BOUNDARY_CHECK graph={} id={id} loops={} patterns={} zero_patterns={} classes={} old_closures={} pairs={} input={} value={} callback={callback} seconds_new={seconds_new:.3} seconds_old={seconds_old:.3} seconds_check={seconds_check:.3}",
            self.graph.name,
            remainder.region.loops,
            stats.patterns,
            stats.zero_patterns,
            stats.classes,
            report.old_closures,
            report.pairs,
            report.input,
            report.value,
        );
        for line in &report.failing {
            eprintln!("{line}");
        }
        self.summary.checks += 1;
        if report.input.starts_with("skipped") {
            self.summary.checks_skipped += 1;
        }
        if report.mismatch(callback) {
            self.summary.errors += 1;
            // A failed comparison, which no fallback declines.
            return Err(super::ir_dirac::diagnostic_failure(eyre!(
                "BOUNDARY_CHECK mismatch graph={} id={id}: input={} value={} callback={callback}",
                self.graph.name,
                report.input,
                report.value
            )));
        }
        Ok(today)
    }

    /// `GAMMALOOP_UV_STREAM=on|auto`: integrate the remainder's edge-basis
    /// contraction batch by batch ([`RStarIntegrand::stream_contracted`]),
    /// adding up only the integrated batches; all batches share one integration
    /// id (it labels the restored dummy indices of [`RStarIntegrand::integrate`]).
    /// `None` when the stream does not apply; the caller takes the whole path.
    fn integrate_streamed(&mut self, remainder: &RStarIntegrand) -> Result<Option<Atom>> {
        // Terminal sink (H9).
        super::sink::refuse_if_armed("integrate_streamed")?;
        if super::expression::uv_stream() == super::expression::UvStream::Off {
            return Ok(None);
        }
        if self.terminal.is_some() {
            return Err(super::sink::error(format!(
                "graph {}: a streamed remainder on a claimed root (R5)",
                self.graph.name
            )));
        }
        let id = self.integration_id + 1;
        let mut settings = self.settings.clone();
        settings.number_of_terms_in_epsilon_expansion = i64::try_from(remainder.region.loops)?;
        let started = Instant::now();
        let counted = vakint::timing::Snapshot::now();
        let channel = super::pint6_dump::ClosureChannel {
            channel: self.channel.0,
            taylor_order: i64::from(self.root_taylor_order()),
            normalisation: self.channel.1,
            uv_child_truncate: remainder.truncation_dump_label(),
        };
        let degree = usize::try_from(self.root_taylor_order())?;
        let (graph, root_edges, reference, auxiliary, vakint, uv_settings, projector) = (
            self.graph,
            &self.root_edges,
            self.reference_mass_squared,
            &self.auxiliary_mass_squared,
            self.vakint,
            self.uv_settings,
            self.root_projector,
        );
        let top = self.top_mass;
        let mut sum = crate::uv::approx::streamed::SumAccumulator::default();
        let streamed = remainder.stream_contracted(&mut |piece| {
            let integrated = super::pint6_dump::with_channel(channel.clone(), || {
                top_mass::in_root_scope(top, || {
                    remainder.integrate(
                        &piece,
                        graph,
                        root_edges,
                        degree,
                        reference,
                        auxiliary,
                        vakint,
                        uv_settings,
                        &settings,
                        id,
                        projector,
                    )
                })
            })?;
            sum.push(integrated);
            Ok(())
        })?;
        if !streamed {
            return Ok(None);
        }
        self.integration_id = id;
        self.integration_elapsed += started.elapsed();
        self.summary.seconds_today += started.elapsed().as_secs_f64();
        self.summary.add_today(counted.elapsed());
        Ok(Some(sum.finish()))
    }

    fn integrate(&mut self, remainder: &RStarIntegrand, expression: &Atom) -> Result<Atom> {
        // Every integral that is not on the boundary path (note 10 §6).
        super::strict::route(&format!("expanded_integral:{}", self.boundary_scope()));
        self.integration_id += 1;
        // All insertion poles and hard projector coefficients are already in
        // this expression. Only summation and the root -K follow, so request
        // poles of the complete product. The integration helper increases the
        // scalar integral's depth by the coefficient's negative valuation.
        let mut settings = self.settings.clone();
        settings.number_of_terms_in_epsilon_expansion = i64::try_from(remainder.region.loops)?;
        debug_tags!(#uv, #integrated, #rstar;
            integration_id = self.integration_id,
            loops = remainder.region.loops,
            log.expression = expression,
            "Integrating a compensated R* remainder"
        );
        let started = Instant::now();
        let counted = vakint::timing::Snapshot::now();
        let channel = super::pint6_dump::ClosureChannel {
            channel: self.channel.0,
            taylor_order: i64::from(self.root_taylor_order()),
            normalisation: self.channel.1,
            uv_child_truncate: remainder.truncation_dump_label(),
        };
        // Terminal sink (H7): a claimed root arms the term with its kind
        // (from the label and the remainder's loops); the lowering hooks
        // of the integration (H8a) capture it, the local part is returned.
        let mut slot = self.terminal.take();
        let degree = usize::try_from(self.root_taylor_order());
        let run = || {
            super::pint6_dump::with_channel(channel, || {
                top_mass::in_root_scope(self.top_mass, || {
                    remainder.integrate(
                        expression,
                        self.graph,
                        &self.root_edges,
                        degree?,
                        self.reference_mass_squared,
                        &self.auxiliary_mass_squared,
                        self.vakint,
                        self.uv_settings,
                        &settings,
                        self.integration_id,
                        self.root_projector,
                    )
                })
            })
        };
        let result = match slot.as_mut() {
            None => run(),
            Some(slot) => slot
                .kind_for(self.term_label, remainder.region.loops)
                .and_then(|kind| {
                    slot.armed(
                        self.integration_id,
                        remainder.region.loops,
                        self.term_label,
                        kind,
                        run,
                    )
                }),
        };
        self.terminal = slot;
        self.integration_elapsed += started.elapsed();
        self.summary.seconds_today += started.elapsed().as_secs_f64();
        self.summary.add_today(counted.elapsed());
        result
    }

    /// The census record of a built boundary (DESIGN 6b). `references`: the
    /// v1 records of today's path (check mode); in mode on the v1 records
    /// are written from the boundary first when `PINT6_BOUNDARY_V1=1` (6c),
    /// with this outer integration's channel, as today's path writes them.
    fn dump_boundary(
        &self,
        dump: &super::pint6_dump::DumpSettings,
        built: &boundary::BuiltBoundary,
        stats: &boundary::BoundaryStats,
        settings: &VakintSettings,
        evaluated: bool,
        references: Option<&BTreeMap<usize, usize>>,
    ) -> Result<()> {
        let references = match references {
            Some(references) => references.clone(),
            None if super::pint6_dump::boundary_v1() => {
                let channel = super::pint6_dump::ClosureChannel {
                    channel: self.channel.0,
                    taylor_order: i64::from(self.root_taylor_order()),
                    normalisation: self.channel.1,
                    uv_child_truncate: super::expression::untruncated_dump_label(),
                };
                super::pint6_dump::with_channel(channel, || {
                    super::pint6_dump::write_v1_from_boundary(dump, settings, built)
                })?
            }
            None => BTreeMap::new(),
        };
        let counts = boundary::stats_json(&self.graph.name, built.integration_id, stats);
        let written = super::pint6_dump::write_boundary(
            dump,
            settings,
            built,
            &counts,
            evaluated,
            &references,
        )?;
        eprintln!(
            "BOUNDARY_DUMP graph={} id={} sequence={} header={} block_files={} text_bytes={} ref_closures={} rss_gb={:.2}",
            self.graph.name,
            built.integration_id,
            written.sequence,
            written.header.display(),
            written.block_files,
            written.text_bytes,
            references.len(),
            boundary::rss_gb()
        );
        if super::pint6_dump::boundary_verify() {
            let started = Instant::now();
            super::pint6_dump::verify_boundary(&built.boundary, &written.header)?;
            eprintln!(
                "BOUNDARY_DUMP_VERIFY graph={} id={} sequence={} identical seconds={:.3} rss_gb={:.2}",
                self.graph.name,
                built.integration_id,
                written.sequence,
                started.elapsed().as_secs_f64(),
                boundary::rss_gb()
            );
        }
        Ok(())
    }
}

/// The carriers scaled by the outer Taylor operation of `plan`'s root: the
/// graph's external edges, or the full crown of a proper support root
/// (sorted, without repetition).

fn root_edges_of(plan: &RStarPlan, graph: &Graph) -> Vec<EdgeIndex> {
    match &plan.root_boundary {
        None => {
            let root_external = graph.external_filter::<SuBitGraph>();
            graph
                .iter_edges_of(&root_external)
                .map(|(_, edge, _)| edge)
                .collect::<Vec<_>>()
        }
        Some(boundary) => graph
            .iter_edges_of(boundary)
            .map(|(_, edge, _)| edge)
            .collect::<std::collections::BTreeSet<_>>()
            .into_iter()
            .collect(),
    }
}

/// IRH-DEPTH (MATRIX-R45 review): the lowest `ε` power of the coefficient
/// of every row placeholder `placeholder(i)` in the finished outer value of
/// [`Evaluation::ir_outer_integrated`] (`None` when it vanishes); a term
/// without exactly one placeholder is not a row's and is ignored.
/// `Err(reason)` declines the correction (an order that cannot be read).
fn placeholder_valuations(
    finished: &Atom,
    placeholder: Symbol,
    rows: usize,
) -> std::result::Result<Vec<Option<i64>>, String> {
    use symbolica::{function, poly::series::SeriesDepth};
    let mut valuations = vec![None::<i64>; rows];
    if rows == 0 || finished.is_zero() {
        return Ok(valuations);
    }
    let placeholders = (0..rows)
        .map(|row| function!(placeholder, Atom::num(row as i64)))
        .collect::<Vec<_>>();
    for (monomial, coefficient) in finished.coefficient_list::<u8>(&placeholders) {
        let Some(row) = placeholders.iter().position(|probe| *probe == monomial) else {
            continue;
        };
        let regulated = Integrated::dimensionally_regularized(&coefficient);
        if regulated.is_zero() {
            continue;
        }
        let series = regulated
            .series(GS.dim_epsilon, 0, SeriesDepth::relative(1))
            .map_err(|_| "outer_coefficient_order".to_owned())?;
        if series.is_zero() {
            continue;
        }
        let exponent = series.get_trailing_exponent();
        let pole = exponent
            .is_integer()
            .then(|| exponent.numerator().to_i64())
            .flatten()
            .ok_or_else(|| "quotient_epsilon_power".to_owned())?;
        valuations[row] = Some(valuations[row].map_or(pole, |lowest| lowest.min(pole)));
    }
    Ok(valuations)
}

/// `GAMMALOOP_CHILD_BOUNDARY`: the closed-child normalisation of a closed UV
/// child (`plan` a support root whose root scope `closure` closes every
/// remainder), as [`ClosedRootNormalization`] data for the remainder-boundary
/// path: the callback `X -> factor · X` of the child's root projector, with
///
/// * `factor`: the closure's own normalisation (`1/(Tr[1] d)` for the Dirac
///   vertex, `1/(d (d-1) (d+2))` for the isotropic channels), joined after
///   the Taylor step as before;
/// * `external`: a crown edge `x0` (the first root edge). It only labels the
///   cut head `p(x0)` of the vacuum closure; it is never a loop basis edge;
/// * `external_routing` `σ`: every crown momentum `Q(e, ..) -> 0`. A degree-0
///   child's outer Taylor operation keeps only the `λ^0` coefficient in its
///   crown momenta, which is the numerator at zero crown momenta (it is a
///   polynomial in them; the denominator orders are taken at degree 0 by the
///   build itself), so the boundary has no `p` at all: blocks and
///   coefficients are closed, momentum-free scalars in the loop dots.
///
/// `None` keeps today's path unchanged (the switch is off, the remainder
/// boundary is off, or `plan` is not a support root); `Some(Err(reason))` is
/// a closed child that is not admitted (counted as `not_admitted=reason`).
fn child_closed_root(
    plan: &RStarPlan,
    graph: &Graph,
    isotropic: bool,
    factor: &Atom,
) -> Result<Option<std::result::Result<ClosedRootNormalization, &'static str>>> {
    let mode = boundary::child_boundary_mode()?;
    if mode == boundary::ChildBoundary::Off
        || plan.root_boundary.is_none()
        || boundary::remainder_boundary_mode()? == BoundaryMode::Off
    {
        return Ok(None);
    }
    if isotropic && mode < boundary::ChildBoundary::Closed {
        return Ok(Some(Err("child_isotropic_off")));
    }
    if plan.taylor_order != 0 {
        // The Dirac self-energy (degree 1) on today's open-index path
        // (`GAMMALOOP_UNCONTRACTED_NUMERATOR` on): `Tr[gamma_nu X]` keeps the
        // open Lorentz index `nu`, outside the vakint boundary contract.
        // Otherwise it is a closed child of its own normalisation
        // ([`RStarPlan::dirac_self_energy_closed`], B.4) and never comes here.
        return Ok(Some(Err("child_open_index")));
    }
    let root_edges = root_edges_of(plan, graph);
    let Some(external) = root_edges.first().copied() else {
        return Ok(Some(Err("child_no_roots")));
    };
    let external_routing = root_edges
        .iter()
        .map(|edge| {
            symbolica::id::Replacement::new(
                symbolica::function!(GS.emr_mom, usize::from(*edge), crate::utils::W_.x___)
                    .to_pattern(),
                Atom::Zero,
            )
        })
        .collect();
    Ok(Some(Ok(ClosedRootNormalization {
        external,
        external_routing,
        factor: factor.clone(),
    })))
}

/// B.4: whether a degree-1 Dirac self-energy child of `plan` is computed as
/// a closed child ([`RStarPlan::dirac_self_energy_closed`]): a support root,
/// `GAMMALOOP_CHILD_BOUNDARY=dirac|closed`, the remainder boundary on, and no
/// uncontracted hand-over records (whose closure data describe the open
/// index). Otherwise its trace keeps the open index `nu` (today's path, not
/// admitted to the boundary path: `child_open_index`).
pub(super) fn self_energy_closes(plan: &RStarPlan) -> Result<bool> {
    Ok(plan.root_boundary.is_some()
        && boundary::child_boundary_mode()? >= boundary::ChildBoundary::Dirac
        && boundary::remainder_boundary_mode()? != BoundaryMode::Off
        && super::uncontracted::switch().mode == super::uncontracted::Mode::Off)
}

/// B.4: how a closed Dirac self-energy child meets its crown
/// ([`child_crown_routing`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum SelfEnergyCrown {
    /// Two crown edges: `p = Q(x0)`, `σ` maps the other onto `±p`; the
    /// admitted remainders take the remainder boundary.
    TwoPoint,
    /// One crown edge `x0` that is not a necklace strand, the others strands
    /// ([`super::plan::necklace_strands`]): the first bubble of a hole's
    /// chain of two or more bubbles. `p = Q(x0)`, no `σ`; the remainders stay
    /// on the expanded path (`not_admitted=necklace_crown`).
    Necklace,
}

/// B.4: the crown momentum `p = Q(x0)` of a closed Dirac self-energy child
/// (a support root whose non-dummy crown edges each have one end on the
/// support) and its `σ`:
/// - exactly two crown edges ([`SelfEnergyCrown::TwoPoint`], a two-point
///   child; dummy attachment edges of a decorated quotient are not crown
///   edges): `x0` is the smaller edge index and
///   `σ: Q(x1, ..) -> -s0 s1 Q(x0, ..)` with `s = +1` for an edge whose sink
///   is on the support (momentum flowing in) and `-1` otherwise, i.e.
///   momentum conservation `s0 Q(x0) + s1 Q(x1) = 0` through the support;
/// - three or more crown edges of which exactly one is not a necklace strand
///   ([`SelfEnergyCrown::Necklace`]): `x0` is that edge (the hole's near
///   boundary edge, whose momentum `e_j` carries) and `σ` is empty.
///
/// `None` for a diagram root, any other crown, or a crown edge with both
/// ends on the support.
pub(super) fn child_crown_routing(
    plan: &RStarPlan,
    graph: &Graph,
) -> Result<Option<(EdgeIndex, Vec<symbolica::id::Replacement>, SelfEnergyCrown)>> {
    use linnet::half_edge::involution::{Flow, HedgePair};
    let Some(crown) = &plan.root_boundary else {
        return Ok(None);
    };
    let mut inflow = BTreeMap::<EdgeIndex, i64>::new();
    for (pair, edge, _) in graph.iter_edges_of(crown) {
        let sign = match pair {
            HedgePair::Split {
                split: Flow::Sink, ..
            }
            | HedgePair::Unpaired {
                flow: Flow::Sink, ..
            } => 1,
            HedgePair::Split {
                split: Flow::Source,
                ..
            }
            | HedgePair::Unpaired {
                flow: Flow::Source,
                ..
            } => -1,
            HedgePair::Paired { .. } => return Ok(None),
        };
        if inflow.insert(edge, sign).is_some() {
            return Ok(None);
        }
    }
    if inflow.len() > 2 {
        let strands = super::plan::necklace_strands(graph);
        let mut physical = inflow.keys().filter(|edge| !strands.contains(edge));
        return Ok(match (physical.next(), physical.next()) {
            (Some(&x0), None) => Some((x0, Vec::new(), SelfEnergyCrown::Necklace)),
            _ => None,
        });
    }
    if inflow.len() != 2 {
        return Ok(None);
    }
    let mut edges = inflow.into_iter();
    let (x0, s0) = edges.next().expect("two crown edges");
    let (x1, s1) = edges.next().expect("two crown edges");
    Ok(Some((
        x0,
        vec![two_point_sigma(x0, s0, x1, s1)],
        SelfEnergyCrown::TwoPoint,
    )))
}

/// B.4: `σ: Q(x1, ..) -> -s0 s1 Q(x0, ..)` of a two-point crown, `s = +1`
/// for an edge whose momentum flows into the support and `-1` otherwise:
/// momentum conservation `s0 Q(x0) + s1 Q(x1) = 0` through the support.
pub(super) fn two_point_sigma(
    x0: EdgeIndex,
    s0: i64,
    x1: EdgeIndex,
    s1: i64,
) -> symbolica::id::Replacement {
    symbolica::id::Replacement::new(
        symbolica::function!(GS.emr_mom, usize::from(x1), crate::utils::W_.x___).to_pattern(),
        Atom::num(-s0 * s1)
            * symbolica::function!(GS.emr_mom, usize::from(x0), crate::utils::W_.x___),
    )
}

/// B.4: the crown of a child plan for an error message: each non-dummy
/// crown half-edge as `<edge>:<in|out|paired>`, `+s` on a necklace strand.
pub(super) fn crown_description(plan: &RStarPlan, graph: &Graph) -> String {
    use linnet::half_edge::involution::{Flow, HedgePair};
    let Some(crown) = &plan.root_boundary else {
        return "no crown (a diagram root)".into();
    };
    let strands = super::plan::necklace_strands(graph);
    graph
        .iter_edges_of(crown)
        .map(|(pair, edge, _)| {
            let flow = match pair {
                HedgePair::Split {
                    split: Flow::Sink, ..
                }
                | HedgePair::Unpaired {
                    flow: Flow::Sink, ..
                } => "in",
                HedgePair::Split { .. } | HedgePair::Unpaired { .. } => "out",
                HedgePair::Paired { .. } => "paired",
            };
            let strand = if strands.contains(&edge) { "+s" } else { "" };
            format!("{}:{flow}{strand}", usize::from(edge))
        })
        .collect::<Vec<_>>()
        .join(",")
}

/// B.4: the coefficient `c` of a closed Dirac self-energy child, which must be
/// free of every momentum: `p^2` (`p_squared`, the compact `dot(p, p)`) may
/// remain only as a power that cancels (it is replaced by a marker that must
/// drop out); any other momentum is an error.
pub(super) fn momentum_free_coefficient(value: &Atom, p_squared: &Atom) -> Result<Atom> {
    let expanded = value.expand();
    if !expanded.contains_symbol(GS.emr_mom) {
        return Ok(expanded);
    }
    let marker = symbol!("gammalooprs::uv_dirac_self_energy_p_squared");
    let replaced = expanded
        .replace(p_squared.to_pattern())
        .with(Atom::var(marker))
        .expand();
    ensure!(
        !replaced.contains_symbol(GS.emr_mom),
        "a momentum other than p^2 remains in the closed self-energy coefficient: {replaced}"
    );
    let cancelled = replaced.together().expand();
    ensure!(
        !cancelled.contains_symbol(marker),
        "the closed self-energy coefficient depends on p^2: {cancelled}"
    );
    Ok(cancelled)
}

/// The momentum degree of a homogeneous insertion polynomial: the common
/// number of edge momenta (`Q`) in its expanded summands; `None` when the
/// summands differ in degree.
fn insertion_degree(insertion: &Atom) -> Option<i32> {
    use symbolica::atom::AtomView;
    fn count(view: AtomView<'_>) -> Option<i64> {
        match view {
            AtomView::Fun(function) if function.get_symbol() == GS.emr_mom => Some(1),
            AtomView::Fun(function) => {
                let mut total = 0;
                for argument in function.iter() {
                    total += count(argument)?;
                }
                Some(total)
            }
            AtomView::Mul(product) => {
                let mut total = 0;
                for factor in product.iter() {
                    total += count(factor)?;
                }
                Some(total)
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let inner = count(base)?;
                if inner == 0 {
                    Some(0)
                } else {
                    Some(inner * i64::try_from(exponent).ok()?)
                }
            }
            AtomView::Add(sum) => {
                let mut degrees = sum
                    .iter()
                    .map(count)
                    .collect::<Option<std::collections::BTreeSet<_>>>()?;
                degrees.remove(&-1);
                (degrees.len() <= 1).then(|| degrees.into_iter().next().unwrap_or(0))
            }
            _ => Some(0),
        }
    }
    let expanded = insertion.expand();
    count(expanded.as_view()).and_then(|degree| i32::try_from(degree).ok())
}

/// S3 audit finding 1 (orchestrator B.3): an input the typed closed root
/// does not cover goes to the caller's callback as a counted route for the
/// metric closure (B's production metric projection) and is a strict
/// fallback for every other closure; a zero input never reaches either.
/// The precondition of installing the root closure `kind` on a top-level
/// root whose top-mass mode is `top_mass` (`None`: a child plan): a closure
/// carrying p (positive degree) admits only `keep` (audit astra-impl-1b
/// finding 8; see `closing_root_with`).
fn admit_root_closure(kind: RootClosure, top_mass: Option<TopMassTerms>) -> Result<()> {
    if kind.degree() > 0
        && let Some(mode) = top_mass.filter(|mode| *mode != TopMassTerms::Keep)
    {
        return Err(eyre!(
            "root closure {} raises the root Taylor degree by {}: GAMMALOOP_RSTAR_TOP_MASS_TERMS={} is not admitted \
             with a positive-degree closure (only keep commutes with the shift; audit 1b finding 8)",
            kind.as_str(),
            kind.degree(),
            mode.as_str()
        ));
    }
    Ok(())
}

#[cfg(test)]
mod root_closure_admission_tests {
    use super::*;

    /// Beta R2 audit finding 7 (red R2-8.3): the installation precondition of
    /// every smart closure, for every top-mass mode. Positive-degree closures
    /// (the Q, k = 2 momentum closure among them) refuse drop and drop-odd
    /// and admit keep; degree-0 closures and child plans admit every mode.
    /// The keep numerical control (-4/3 nf I2R/eps on Q_L1_2) and the refusal
    /// through the public skeleton-probe entry are red R2-8.0/8.1/8.2.
    #[test]
    fn positive_degree_closures_admit_keep_only() {
        let all = [
            RootClosure::Metric,
            RootClosure::Scalar,
            RootClosure::DiracVertex,
            RootClosure::DiracSlash,
            RootClosure::Momentum,
            RootClosure::Transverse,
            RootClosure::Longitudinal,
        ];
        assert!(all.iter().any(|kind| kind.degree() == 2), "a k = 2 closure exists");
        let mut refused = 0;
        for kind in all {
            assert!(admit_root_closure(kind, None).is_ok(), "{}: child plan", kind.as_str());
            assert!(admit_root_closure(kind, Some(TopMassTerms::Keep)).is_ok(), "{}: keep", kind.as_str());
            for mode in [TopMassTerms::Drop, TopMassTerms::DropOdd] {
                let result = admit_root_closure(kind, Some(mode));
                if kind.degree() > 0 {
                    let error = result.expect_err(kind.as_str()).to_string();
                    assert!(
                        error.contains("GAMMALOOP_RSTAR_TOP_MASS_TERMS") && error.contains(mode.as_str()),
                        "{error}"
                    );
                    refused += 1;
                } else {
                    assert!(result.is_ok(), "{} (degree 0) under {}", kind.as_str(), mode.as_str());
                }
            }
        }
        assert!(refused >= 2, "{refused}");
    }
}

#[cfg(test)]
mod typed_root_tests {
    use super::*;
    use crate::uv::rstar::strict;
    use spenso::network::tags::SPENSO_TAG;
    use symbolica::{function, symbol};

    #[test]
    fn the_callback_is_a_route_for_the_metric_closure_only() {
        let closed = ClosedRootNormalization {
            external: EdgeIndex::from(0),
            external_routing: Vec::new(),
            factor: Atom::num(3),
        };
        let open = function!(
            SPENSO_TAG.trace,
            Atom::var(symbol!("gammalooprs::typed_root_test_x"))
        );
        assert!(!super::super::expression::closed_dot_scalar(open.as_view()));
        let scalar = Atom::var(symbol!("gammalooprs::typed_root_test_y"));
        let five = Atom::num(5);
        let three = Atom::num(3);
        let callback = |tensor: &Atom| -> Result<Atom> { Ok(tensor * &five) };
        let _ = strict::take_census();
        let metric = TypedRoot::on_closed_scalars(&closed, RootClosure::Metric);
        let value = strict::in_strict_scope(|| metric.project(&open, &callback))
            .expect("the metric callback is a route");
        assert_eq!(value, &open * &five);
        let value = strict::in_strict_scope(|| metric.project(&scalar, &callback))
            .expect("a closed scalar takes the typed form");
        assert_eq!(value, &scalar * &three);
        for closure in [
            RootClosure::Scalar,
            RootClosure::DiracVertex,
            RootClosure::DiracSlash,
            RootClosure::Momentum,
            RootClosure::Transverse,
            RootClosure::Longitudinal,
        ] {
            let typed = TypedRoot::on_closed_scalars(&closed, closure);
            let error = strict::in_strict_scope(|| typed.project(&open, &callback))
                .expect_err("a second projection route");
            assert!(
                format!("{error:#}").contains("`closed_root_callback`"),
                "{closure:?}: {error:#}"
            );
            let zero = strict::in_strict_scope(|| typed.project(&Atom::Zero, &callback))
                .expect("a zero input");
            assert!(zero.is_zero(), "{closure:?}");
        }
        let census = strict::take_census();
        assert_eq!(census.get("route:closed_root_callback:metric"), Some(&1));
        assert_eq!(census.get("fallback:closed_root_callback"), Some(&6));
    }
}
