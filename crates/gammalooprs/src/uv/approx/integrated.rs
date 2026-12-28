use std::{borrow::Cow, collections::HashMap, time::Instant};

use color_eyre::Result;
use eyre::{WrapErr, eyre};
use gammaloop_tracing_filter::debug_instrument;
use idenso::{
    CookMode, CookSettings, IndexTooling,
    shorthands::UndoShorthands,
    tensor::{AlgebraSettings, ContractSettings, SymbolicNetExt, SymbolicNetParse, SymbolicTensor},
};

use linnet::half_edge::{
    HedgeGraph, NodeIndex,
    builder::HedgeGraphBuilder,
    involution::HedgePair,
    subgraph::{Inclusion, ModifySubSet, SuBitGraph, SubGraphLike, SubSetLike},
};
use spenso::{
    network::{
        library::symbolic::ETS,
        parsing::{AtomStructureExt, ParseSettings, SchoonschipExpansionMode, ShorthandParsing},
        tags::SPENSO_TAG,
    },
    shadowing::symbolica_utils::LogPrint,
    structure::{
        IndexedStructure,
        representation::{BaseRepName, Minkowski, RepName},
        slot::ParseableAind,
    },
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol},
    domains::atom::AtomField,
    function,
    id::{Pattern, Replacement},
    parse, parse_lit,
    poly::series::Series,
    solve::SolveCoverage,
};
use symbolica_utils::ReplaceBuilderExt;
use vakint::{Vakint, VakintExpression, stage_timing::StageSpan, vakint_symbol, zero_confirmations};

use super::coefficient_alias::{
    CoefficientAliases, every_outcome, scalar_memo_counts, vakint_outcomes,
};

use crate::{
    debug_tags,
    graph::LMBext,
    numerator::aind::Aind,
    utils::{GS, W_},
    uv::{
        ApproximationType, UltravioletGraph,
        approx::{ForestNodeLike, Rooted, UVCtx, counts, local_4d::Local4dCts, streamed},
        index_guards,
        lorentz::{LorentzCtx, SpectatorAliases},
        marker::{UvMarker, UvOperation},
        settings::VakintSettings,
        uv_graph::UVE,
    },
};

static DIRECT_MATERIALIZE_CHECKS: std::sync::atomic::AtomicU64 =
    std::sync::atomic::AtomicU64::new(0);

/// Laurent projections of an integrated counterterm.
///
/// Connected values store their canonical expansion. Factorized values encode
/// componentwise pole and signed nonnegative-power products under the same accessors.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(crate) struct IntegratedCts {
    expansion: Series<AtomField>,
    scale_power: i64,
    /// The ACHIEVED window of the value: its deepest pole order and the highest
    /// order of `epsilon` the integration kept, as the integration ran (`None`:
    /// the forest's root, no integration).
    window: Option<Window>,
}

/// The orders of `epsilon` an integrated value spans: from `epsilon^-poles`
/// through `epsilon^kmax`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) struct Window {
    /// The deepest pole order (the loops integrated).
    pub(crate) poles: i64,
    /// The highest order kept.
    pub(crate) kmax: i64,
}

impl Window {
    /// The window of a product of values of the windows `factors`: the poles
    /// add, and the product is known through the lowest `kmax_i - (P - p_i)`
    /// (`P` the poles of the product); `None` when a factor has none.
    pub(crate) fn of_product(factors: impl IntoIterator<Item = Option<Self>>) -> Option<Self> {
        let factors: Vec<Self> = factors.into_iter().collect::<Option<_>>()?;
        let poles: i64 = factors.iter().map(|factor| factor.poles).sum();
        let kmax = factors
            .iter()
            .map(|factor| factor.kmax - (poles - factor.poles))
            .min()?;
        Some(Self { poles, kmax })
    }
}

impl IntegratedCts {
    /// The highest order of `epsilon` the value is known through, as the
    /// integration ran.
    pub(crate) fn achieved_kmax(&self) -> Option<i64> {
        self.window.map(|window| window.kmax)
    }

    pub(crate) fn factorized_product<'a>(
        factors: impl IntoIterator<Item = &'a Self>,
        depth: usize,
    ) -> Result<Self> {
        let mut factors = factors.into_iter();
        let first = factors
            .next()
            .ok_or_else(|| eyre!("a factorized integrated counterterm cannot be empty"))?;
        let mut pole = truncate(&first.expansion, false);
        let mut finite_counterterm = -truncate(&first.expansion, true);
        let mut scale_power = first.scale_power;

        for factor in factors {
            pole *= truncate(&factor.expansion, false);
            finite_counterterm *= -truncate(&factor.expansion, true);
            scale_power += factor.scale_power;
        }

        Ok(Self {
            // The public projections add the finite-counterterm sign, so store
            // its negative while keeping the pole product unchanged.
            expansion: series(&(pole - finite_counterterm), depth)?,
            scale_power,
            // a product of truncated poles and a product of finite parts: no Laurent window (the
            // the tagged method and the conventional scheme read none)
            window: None,
        })
    }

    fn projected_atom(&self, finite: bool) -> Atom {
        truncate(&self.expansion, finite)
            * Atom::var(GS.integrated_loop_scale).pow(self.scale_power)
    }

    pub(crate) fn pole_atom(&self) -> Atom {
        self.projected_atom(false)
    }

    pub(crate) fn finite_counterterm_atom(&self) -> Atom {
        -self.projected_atom(true)
    }

    pub(crate) fn physical_pole_atom(&self) -> Atom {
        self.pole_atom()
            .replace(GS.integrated_loop_scale)
            .with(Atom::one())
    }

    pub(crate) fn physical_finite_counterterm_atom(&self) -> Atom {
        self.finite_counterterm_atom()
            .replace(GS.integrated_loop_scale)
            .with(Atom::one())
    }

    /// The coefficient of `epsilon^0` of the signed series (the series whose
    /// negative powers [`Self::pole_atom`] inserts: `-T Rbar gamma` of the
    /// node), without the loop-measure scale. The direct method projects it
    /// (`P`) for a coloured element's counterterm and a ghost-one root's
    /// readout.
    pub(crate) fn constant_coefficient(&self) -> Atom {
        self.order_coefficient(0)
    }

    /// The coefficient of `epsilon^order` of the signed series, without the
    /// loop-measure scale.
    pub(crate) fn order_coefficient(&self, order: i64) -> Atom {
        let mut constant = Atom::Zero;
        for (power, coefficient) in self.expansion.terms() {
            if power == order {
                constant += coefficient;
            }
        }
        constant
    }

    /// The loop-measure scale of the node's value (`integrated_loop_scale^p`).
    pub(crate) fn scale_atom(&self) -> Atom {
        Atom::var(GS.integrated_loop_scale).pow(self.scale_power)
    }

    /// The direct method's product for union element records: `Z(gamma_1 u ...
    /// u gamma_n) = Z(gamma_1) ... Z(gamma_n)` with each factor by its own
    /// rule, `poles_i + c_i` where `c_i` is the coloured factor's re-embedded
    /// projected constant (`None` for an uncoloured factor). The product is
    /// stored as the pole series of the result (at most one factor is coloured,
    /// so it has no `epsilon^0` term). The series guards every scalar dimension
    /// of the scheme (`dimensions`, [`LorentzCtx::scalar_dimensions`]: a stray
    /// scalar `dh` is refused there).
    pub(crate) fn mixed_factorized_product<'a>(
        factors: impl IntoIterator<Item = (&'a Self, Option<Atom>)>,
        depth: usize,
        dimensions: &[Symbol],
    ) -> Result<Self> {
        let mut product = Atom::one();
        let mut scale_power = 0;
        let mut any = false;
        let mut windows = Vec::new();
        let mut values = Vec::new();
        for (factor, constant) in factors {
            any = true;
            // each factor's window as the product takes it: its poles (truncated below eps^0) and,
            // for a coloured factor, its constant: an uncoloured factor is known through eps^-1
            // only
            let bound = if constant.is_some() { 0 } else { -1 };
            windows.push(factor.window.map(|window| Window {
                poles: window.poles,
                kmax: window.kmax.min(bound),
            }));
            let mut value = truncate(&factor.expansion, false);
            if let Some(constant) = constant {
                value += constant;
            }
            product *= &value;
            values.push(value);
            scale_power += factor.scale_power;
        }
        if !any {
            return Err(eyre!("a factorized integrated counterterm cannot be empty"));
        }
        index_guards::siblings(values.iter().map(Atom::as_view))?;
        let product = index_guards::expand("product of siblings", product.as_view())?;
        Ok(Self {
            expansion: series_guarded(&product, depth, dimensions)?,
            scale_power,
            window: Window::of_product(windows),
        })
    }
}

/// The integration route of a node's Vakint expression: the process-wide memo of scalar vacuum integrals when every
/// term is a sum of loop-scalar monomials times aliases, else one Vakint call
/// per term when the scheme separates the calls, else one call for the whole
/// expression. A pure decision, tested on its own.
///
/// On the BMHV pipeline (`Integrated::evaluate_terms_bmhv`, both BMHV methods)
/// every node is memoisable, so the two other routes are not reached there: the
/// node's aliases come from `prefactor::aliased_expression` only, whose one
/// constructor pushes each alias with its piece (`has_all_pieces`); and a
/// term's `vectors` are fixed when the integrand is split into Vakint terms
/// (`to_vakint_integrand_kept`), while its momenta are still GammaLoop's (`K`,
/// `Q`), which Vakint's `identify_vectors_in_numerator` does not count (it
/// counts Vakint's `k` and `p`); the rename to Vakint's symbols comes after the
/// split and does not refresh them. Should the direct method reach them all the
/// same, Vakint answers there per term as well (`vakint_outcomes`), so that no
/// integral can go missing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum IntegrationRoute {
    /// The memo of scalar vacuum integrals.
    Memoised,
    /// One Vakint call per term.
    TermByTerm,
    /// One Vakint call for the whole expression.
    WholeExpression,
}

impl IntegrationRoute {
    /// The route of an expression that the memo can serve (`memoisable`) and
    /// whose calls the scheme separates (`separate`).
    pub(crate) fn choose(memoisable: bool, separate: bool) -> Self {
        if memoisable {
            Self::Memoised
        } else if separate {
            Self::TermByTerm
        } else {
            Self::WholeExpression
        }
    }
}

fn series(expr: &Atom, depth: usize) -> Result<Series<AtomField>> {
    series_guarded(expr, depth, &[GS.dim])
}

/// [`series`] whose truncation guard refuses every scalar symbol of
/// `dimensions` (the Lorentz scheme's [`LorentzCtx::scalar_dimensions`];
/// the forest reaches it through [`LorentzCtx::epsilon_series`]).
pub(crate) fn series_guarded(
    expr: &Atom,
    depth: usize,
    dimensions: &[Symbol],
) -> Result<Series<AtomField>> {
    index_guards::series("series in epsilon", expr.as_view())?;
    let expr = Integrated::regulated_for_expansion_guarded(
        expr,
        GS.dim_epsilon,
        dimensions,
        "integrated_counterterm_series",
    )?;
    Ok(expr.series(GS.dim_epsilon, 0, depth)?)
}

/// IRH-DEPTH round 8b (C1): a scalar `d` that reached an expansion in `ε`
/// and could not be replaced by `4 − 2ε` ([`Integrated::regulated_for_expansion`]):
/// "dimension symbol present at truncation". Fatal: it fails the diagram on
/// every route (the depth module's `is_alarm` lets it through every
/// boundary that would turn an error into a decline).
#[derive(Debug)]
pub(crate) struct DimensionAtTruncation {
    pub site: &'static str,
    pub detail: String,
}

impl std::fmt::Display for DimensionAtTruncation {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "dimension symbol present at truncation ({}): {}",
            self.site, self.detail
        )
    }
}

impl std::error::Error for DimensionAtTruncation {}

/// [`scalar_dimension_in`] for the conventional scheme's `[d]`.
#[cfg(test)]
pub(crate) fn scalar_dimension(expression: &Atom) -> Option<String> {
    scalar_dimension_in(expression, &[GS.dim])
}

/// The first scalar occurrence of a dimension symbol of `dimensions` (`[d]`
/// in the conventional scheme; [`LorentzCtx::scalar_dimensions`]) in
/// `expression` (outside a Lorentz representation `mink(d, …)`, whose
/// dimension the tensor algebra handles), as a short text; `None` when there
/// is none.
pub(crate) fn scalar_dimension_in(expression: &Atom, dimensions: &[Symbol]) -> Option<String> {
    if !dimensions
        .iter()
        .any(|dimension| expression.contains_symbol(*dimension))
    {
        return None;
    }
    let minkowski = Minkowski {}.to_symbolic([GS.dim]).get_symbol().unwrap();
    let mut found = None;
    expression.visitor(&mut |view| {
        if found.is_some() {
            return false;
        }
        match view {
            AtomView::Fun(function) if function.get_symbol() == minkowski => false,
            AtomView::Var(variable) if dimensions.contains(&variable.get_symbol()) => {
                found = Some(view.to_owned().to_canonical_string());
                false
            }
            _ => true,
        }
    });
    // The enclosing context of the occurrence is more useful than `d` alone.
    found.map(|_| {
        let text = expression.to_canonical_string();
        if text.chars().count() > 240 {
            format!("{}…", text.chars().take(240).collect::<String>())
        } else {
            text
        }
    })
}

fn truncate(series: &Series<AtomField>, finite: bool) -> Atom {
    let mut truncated = Atom::Zero;

    for (power, p) in series.terms() {
        if (power >= 0) == finite {
            truncated += p * Atom::var(GS.dim_epsilon).pow(power);
        }
    }

    truncated
}

impl Rooted for IntegratedCts {
    fn root() -> Self {
        Self {
            expansion: series(&Atom::Zero, 1).expect("zero has a Laurent expansion"),
            scale_power: 0,
            window: None,
        }
    }
}

/// Collect all explicit representation slot labels (`mink(d, a)`, `bis(4, s)`, ...)
/// occurring anywhere in `view`.
fn collect_explicit_slot_labels(view: AtomView<'_>, out: &mut std::collections::HashSet<Atom>) {
    view.visitor(&mut |part| {
        if let AtomView::Fun(fun) = part
            && fun.get_nargs() == 2
            && fun.get_symbol().has_tag(&SPENSO_TAG.representation)
            && let Some(label) = fun.iter().nth(1)
        {
            out.insert(label.to_owned());
            return false;
        }
        true
    });
}

/// Whether `view` contains an unexpanded product (`Mul`) where an `Add` factor
/// shares at least one explicit representation slot label with another factor
/// in the same `Mul` (e.g. `(Q*g + eps(..., d0, d1, d2)) * (chain(d1, d0, d2) + ...)`
/// left unexpanded by factorized slot contraction when `epsilon` blocks linear
/// distribution). Disjoint factored products (like unexpanded pre-integration
/// numerators) return `false` so they are never spuriously expanded.
fn has_unexpanded_shared_slot_product(view: AtomView<'_>) -> bool {
    match view {
        AtomView::Add(a) => a.iter().any(has_unexpanded_shared_slot_product),
        AtomView::Mul(m) => {
            let factors: Vec<AtomView<'_>> = m.iter().collect();
            let mut add_labels: Vec<std::collections::HashSet<Atom>> = Vec::new();
            let mut all_counts: std::collections::HashMap<Atom, usize> =
                std::collections::HashMap::new();
            for &f in &factors {
                let mut set = std::collections::HashSet::new();
                collect_explicit_slot_labels(f, &mut set);
                if set.is_empty() {
                    continue;
                }
                for lbl in &set {
                    *all_counts.entry(lbl.clone()).or_insert(0) += 1;
                }
                if matches!(f, AtomView::Add(_)) {
                    add_labels.push(set);
                }
            }
            if add_labels
                .iter()
                .any(|set| set.iter().any(|lbl| all_counts.get(lbl).copied().unwrap_or(0) >= 2))
            {
                return true;
            }
            factors.into_iter().any(has_unexpanded_shared_slot_product)
        }
        _ => false,
    }
}

/// The tensor and Dirac algebra of the Lorentz scheme
/// ([`LorentzCtx::pre_integration_algebra`]), then dot products.
#[track_caller]
pub(crate) fn simplify(integrand: &Atom, algebra: &AlgebraSettings) -> Result<Atom> {
    let _frame = idenso::index_watch::word_powers::frame("simplify");
    idenso::index_watch::word_powers::words("integrated::simplify", integrand.as_view());
    index_guards::open_in_two_spaces("open in two spaces, simplify", integrand.as_view())?;
    index_guards::no_index_below("index in a denominator, simplify", integrand.as_view())?;
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let mut simplified = SymbolicTensor::infer_indexed(cooking.try_cook(integrand.as_view())?)?
        .simplify_algebra(algebra)?;
    // When `simplify_algebra` evaluates multiple Dirac words in one product
    // (e.g. a closed trace producing `epsilon` beside an open chain sharing 4D
    // bound indices), Idenso's factorized contraction can leave an unexpanded
    // `(Sum A) * (Sum B)` with unresolved repeated indices across the sums.
    // Expanding and running one bounded follow-up `simplify_algebra` pass
    // (only when `epsilon` is present and an `Add` factor actually shares an
    // explicit slot with a sibling factor) completes those exact metric/gamma
    // contractions regardless of Symbolica's symbol-ID ordering, without ever
    // expanding disjoint pre-integration integrands.
    // the counter: how the call ended, and what became of the second one
    let count = |place, kind: &str, value: &Atom| {
        idenso::index_watch::word_powers::note(place, kind.to_owned(), value.as_view());
    };
    const FIRST: &str = "integrated::simplify, the first call";
    const SECOND: &str = "integrated::simplify, the second call";
    let ended = |status| match status {
        idenso::tensor::ReductionStatus::Complete => "ended complete",
        idenso::tensor::ReductionStatus::Deferred => "ended deferred",
        idenso::tensor::ReductionStatus::Capped => "ended capped",
    };
    let first = simplified.expression().clone();
    count(FIRST, ended(simplified.reduction_status()), &first);
    if has_unexpanded_shared_slot_product(first.as_view()) {
        let epsilon = first.contains_symbol(*idenso::epsilon::EPSILON_SYMBOL);
        let kind = if epsilon {
            "two factors share a slot, an epsilon"
        } else {
            "two factors share a slot, no epsilon"
        };
        count(FIRST, kind, &first);
    }
    if simplified.reduction_status() != idenso::tensor::ReductionStatus::Capped
        && simplified
            .expression()
            .contains_symbol(*idenso::epsilon::EPSILON_SYMBOL)
        && has_unexpanded_shared_slot_product(simplified.expression().as_view())
    {
        // the two factors with names of their own: multiplied out, two sums over one name could not be told apart
        let dummies = SymbolicTensor::<IndexedStructure>::reserved_dummies([&simplified]);
        let expanded = idenso::copies::separated(simplified.expression().as_view(), &|| {
            dummies.fresh_index().to_atom()
        })
        .as_ref()
        .unwrap_or(simplified.expression())
        .expand();
        if expanded == *simplified.expression() {
            count(SECOND, "none: multiplied out already", &first);
        } else if expanded.as_view().get_byte_size() > second_call_limit() {
            count(SECOND, "none: over 512 KiB", &first);
        } else {
            // A refusal of the second call is a refusal: the first value has the same names, and a caller that went on
            // with it would not hear of them.
            let _frame = idenso::index_watch::word_powers::frame("the second call");
            let re_simplified =
                SymbolicTensor::infer_indexed(expanded)?.simplify_algebra(algebra)?;
            count(SECOND, ended(re_simplified.reduction_status()), &first);
            if re_simplified.reduction_status() != idenso::tensor::ReductionStatus::Capped {
                simplified = re_simplified;
            }
        }
    }
    let simplified = simplified.to_dots()?;
    let dotted = cooking
        .uncook(simplified.expression().as_view())
        .expand_num();
    debug_tags!(#uv, #integrated, #vakint, #profile, #trace, #gamma;
        log.expr = dotted,
        "Shared tensor and Dirac simplification of integrated UV numerator"
    );
    Ok(dotted)
}

/// Up to how many bytes a value goes into the second call of [`simplify`]: 512 KiB, or what GAMMALOOP_SECOND_CALL_LIMIT
/// says, to see what the call would give where it is left out.
fn second_call_limit() -> usize {
    static LIMIT: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| {
        std::env::var("GAMMALOOP_SECOND_CALL_LIMIT").map_or(512 * 1024, |limit| {
            limit
                .parse()
                .expect("GAMMALOOP_SECOND_CALL_LIMIT is a number of bytes")
        })
    });
    *LIMIT
}

pub(crate) struct Integrated<'a> {
    pub vakint: &'a Vakint,
    pub vakint_settings: &'a vakint::VakintSettings,
}

impl Integrated<'_> {
    pub(crate) fn new<'a>(
        vakint: &'a Vakint,
        vakint_settings: &'a vakint::VakintSettings,
    ) -> Integrated<'a> {
        Integrated {
            vakint,
            vakint_settings,
        }
    }

    pub(crate) fn run<S: super::ForestNodeLike, M: super::ForestNodeLike>(
        &self,
        integrand: &Local4dCts,
        ctx: &UVCtx<'_>,
        current: &S,
        given: &S,
        marker_current: &M,
        marker_given: &M,
    ) -> Result<IntegratedCts> {
        let _stage = StageSpan::new("gamma.integrated.run");
        let graph = ctx.graph;

        let n_loops = graph.n_loops(current.subgraph());

        let scheme = current.renormalization_scheme();
        match scheme {
            ApproximationType::MUV
            | ApproximationType::PolePart
            | ApproximationType::ColouredPolePart => {
                let lorentz = LorentzCtx::new(ctx.settings, ctx.model)?;
                let simplify_stage = StageSpan::new("gamma.integrated.pre_simplify");
                let integrand = integrand
                    .atom()
                    .replace(GS.integrated_loop_scale)
                    .with(Atom::one());
                // Four-dimensional external space: the hatted occurrences of the true external momenta that this
                // node's routing and Taylor step wrote (and those of its children's counterterms re-routed here) are
                // zero before any algebra; a parent's loop momentum is a paired edge's and is never in the
                // projector's sets.
                let integrand = match lorentz.external_projector(graph) {
                    Some(projector) => {
                        let _stage = StageSpan::new("gamma.integrated.external_space");
                        projector.apply(&integrand)?
                    }
                    None => integrand,
                };
                let simplified = simplify(&integrand, &lorentz.pre_integration_algebra())?;
                drop(integrand);
                let simplified = {
                    let _early = StageSpan::new("gamma.integrated.early_traces");
                    lorentz.closed_traces_first(&simplified)?
                };
                drop(simplify_stage);
                let marker = UvMarker::new(ctx.settings);
                // The depth a node's poles need (BMHV); the wood's otherwise.
                // The direct method's coloured top of a ghost-one graph keeps
                // its product through eps^0 under option A. The top is the node
                // that holds EVERY internal edge of the graph (a proper core
                // cut off by a bridge can have the graph's loops).
                let is_top = graph
                    .underlying
                    .iter_edges()
                    .all(|(pair, _, _)| !pair.is_paired() || current.subgraph().includes(&pair));
                let ghost_one_root = scheme == ApproximationType::ColouredPolePart
                    && is_top;
                // option C reads the root's coefficient orders (`aliased_expression`);
                // the census reads the top of every scheme
                let lorentz = if ghost_one_root {
                    lorentz.at_ghost_one_root()
                } else if is_top {
                    lorentz.at_top()
                } else {
                    lorentz
                };
                let node_settings = lorentz.node_vakint_settings_at(
                    self.vakint_settings,
                    graph.n_loops(given.subgraph()),
                    ghost_one_root,
                );
                let integration = Integrated::new(
                    self.vakint,
                    node_settings.as_ref().unwrap_or(self.vakint_settings),
                );
                // the achieved window: the terms the integration was given cut it at `nterms - own
                // loops - 1` (the cut `kmax` of `restore`); the deepest pole is the node's loops,
                // its own and its subtracted child's (a subtracted node multiplies the child's
                // poles by the cograph's) (option C's root reaches one order past its cut: every
                // root coefficient's projected constant, or its complete product, is kept at `kmax
                // + 1`; `prefactor::root_plan`; a cut below `1/eps` is refused)
                let own_loops = i64::try_from(n_loops - graph.n_loops(given.subgraph()))
                    .wrap_err("the node's own loops")?;
                let window = Window {
                    poles: i64::try_from(n_loops).wrap_err("the node's loops")?,
                    kmax: node_settings
                        .as_ref()
                        .unwrap_or(self.vakint_settings)
                        .number_of_terms_in_epsilon_expansion
                        - own_loops
                        - 1
                        + i64::from(lorentz.root_coefficient_orders()),
                };
                let integrated = marker.apply(
                    UvOperation::Integrate,
                    marker_current.subgraph(),
                    marker_given.subgraph(),
                    &integration.integrate(simplified, ctx, current, given, &lorentz)?,
                );
                let expansion_stage = StageSpan::new("gamma.integrated.final_epsilon_series");
                let expansion_depth =
                    usize::try_from(self.vakint_settings.number_of_terms_in_epsilon_expansion)
                        .wrap_err("Vakint epsilon expansion depth must be nonnegative")?;
                let expanded = lorentz
                    .epsilon_series(&integrated, expansion_depth.max(n_loops + 1))?;
                drop(integrated);
                let expanded = expanded.map_coeff(|coefficient| {
                        marker.apply(
                            UvOperation::Series,
                            marker_current.subgraph(),
                            marker_given.subgraph(),
                            coefficient,
                        )
                    });
                let expansion = expanded.map_coeff(|coefficient| {
                    marker.apply(
                        UvOperation::Truncate,
                        marker_current.subgraph(),
                        marker_given.subgraph(),
                        coefficient,
                    )
                });
                drop(expansion_stage);

                // Retain the consumed loop measures for subsequent UV rescalings. Keep this
                // marker independent of mUV so enclosing limits still rescale the vacuum mass.
                Ok(IntegratedCts {
                    expansion,
                    scale_power: 4 * n_loops as i64,
                    window: Some(window),
                })
            }
            ApproximationType::IR => Err(eyre!("Not yet implemented IR")),
            ApproximationType::VaccuumLimit => Err(eyre!("Not yet implemented VaccuumLimit")),
            ApproximationType::OS => Err(eyre!("Not yet implemented OS")),
            ApproximationType::Unsubtracted => {
                panic!("should have been kept out of the wood");
            }
        }
    }

    #[debug_instrument(
        current = %current.log_display(),
        given = %given.log_display(),
        reduced,
    )]
    fn integrate<S: ForestNodeLike>(
        &self,
        integrand: Atom,
        ctx: &UVCtx<'_>,
        current: &S,
        given: &S,
        lorentz: &LorentzCtx,
    ) -> Result<Atom> {
        let _stage = StageSpan::new("gamma.integrated.integrate");
        let prep_stage = StageSpan::new("gamma.integrated.subgraph_label");
        let graph = ctx.graph;
        let reduced = current.reduced_subgraph(given);
        let settings = ctx.settings;
        let reduced_label = reduced.string_label();
        tracing::Span::current().record("reduced", reduced_label.as_str());
        drop(prep_stage);
        debug_tags!(#uv, #integrated, #vakint, #trace, #input;
            log.integrand = integrand,
            "Integrating and truncating"
        );
        // Match the vacuum result to the unintegrated CFF loop measure through
        // Vakint's configured per-loop normalization hook. Forest-subtraction
        // signs are folded into the expression at the integrated CT composition
        // sites.
        let written = index_guards::Names::of([integrand.as_view()]);
        let integrand_vakint = to_vakint_integrand(
            integrand,
            graph,
            current.subgraph(),
            given.subgraph(),
            &settings.vakint,
            true,
        )?;
        index_guards::node_starts(
            &written,
            &index_guards::Names::of(
                integrand_vakint
                    .0
                    .iter()
                    .flat_map(|t| [t.integral.as_view(), t.numerator.as_view()]),
            ),
        );

        for (term_index, t) in integrand_vakint.0.iter().enumerate() {
            debug_tags!(#uv,#integrated,#vakint,#trace,#to_vakint;
                term_index = %term_index,
                log.integral = t.integral,
                log.numerator = t.numerator,
                "Vakint term as input"
            );
        }
        debug_tags!(#uv,#integrated,#vakint;settings = ?&self.vakint_settings,"Vakint args");

        // let mut res = vakint
        //     .0
        //     .evaluate(&vakint.1, integrand_vakint.as_view())
        //     .unwrap();

        self.evaluate_written_terms(integrand_vakint, current.topo_order(), lorentz, &written)
    }

    /// [`Self::evaluate_written_terms`] of terms that no parser made: the names they hold are the written ones.
    #[cfg(test)]
    pub(crate) fn evaluate_terms(
        &self,
        integrand_vakint: VakintExpression,
        topology_order: usize,
        lorentz: &LorentzCtx,
    ) -> Result<Atom> {
        let written = index_guards::Names::of(
            integrand_vakint
                .0
                .iter()
                .flat_map(|t| [t.integral.as_view(), t.numerator.as_view()]),
        );
        self.evaluate_written_terms(integrand_vakint, topology_order, lorentz, &written)
    }

    /// The vacuum integration of Vakint terms, from the Lorentz scheme's
    /// preparation before Vakint's topology canonicalization to its algebra
    /// after the integration (GammaLoop's names restored, topology-local
    /// dummies of `topology_order`). `written`: the names `dummy(N)` of the
    /// integrand before the parser made its own.
    fn evaluate_written_terms(
        &self,
        mut integrand_vakint: VakintExpression,
        topology_order: usize,
        lorentz: &LorentzCtx,
        written: &index_guards::Names,
    ) -> Result<Atom> {
        let mut aliases = SpectatorAliases::default();
        let before_stage = StageSpan::new("gamma.integrated.before_canonicalize");
        for term in &mut integrand_vakint.0 {
            term.numerator =
                lorentz.before_canonicalize(std::mem::take(&mut term.numerator), &mut aliases)?;
        }
        drop(before_stage);
        let topology_stage = StageSpan::new("gamma.integrated.topology_canonicalization");
        integrand_vakint.canonicalize(self.vakint_settings, &self.vakint.topologies, false)?;
        drop(topology_stage);
        for (term_index, t) in integrand_vakint.0.iter().enumerate() {
            debug_tags!(#uv,#integrated,#vakint,#trace,#canonicalize;
                term_index = %term_index,
                log.integral = t.integral,
                log.numerator = t.numerator,
                "Vakint term after canonicalization"
            );
        }
        // GammaLoop's source dimension denotes the regulated Lorentz space.
        // Declare that identification before tensor reduction: opaque source
        // tensors keep their input slots, and RustRed correctly refuses to
        // infer this relation during scalar admission. Scalar d dependence
        // must also be explicit before master-order planning: e.g. 1/(d-4)
        // promotes the finite master coefficient into the requested pole.
        let dimension_stage = StageSpan::new("gamma.integrated.dimensional_preparation");
        let minkowski = Minkowski::selfless_symbol();
        let dimension = Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon);
        for term in &mut integrand_vakint.0 {
            let numerator = Self::dimensionally_regularized(&term.numerator);
            term.numerator = numerator
                .replace(function!(minkowski, GS.dim, W_.x___))
                .with(function!(minkowski, &dimension, W_.x___));
        }
        drop(dimension_stage);
        if lorentz.is_bmhv() {
            return self.evaluate_terms_bmhv(
                integrand_vakint,
                topology_order,
                lorentz,
                &aliases,
                written,
            );
        }
        let tensor_stage = StageSpan::new("gamma.integrated.tensor_reduce");
        idenso::strict::owned_by_vakint(|| {
            integrand_vakint.tensor_reduce(self.vakint, self.vakint_settings)
        })?;
        drop(tensor_stage);
        for (term_index, t) in integrand_vakint.0.iter().enumerate() {
            debug_tags!(#uv,#integrated,#vakint,#trace,#tensor_reduce;
                term_index = %term_index,
                log.integral = t.integral,
                log.numerator = t.numerator,
                "Vakint term after tensor reduction"
            );
        }
        // BMHV with `alias_loop_coefficients`: one alias per loop-free
        // coefficient (put back right after the integration).
        let coefficient_aliases = lorentz.alias_loop_coefficients().then(|| {
            let _alias_stage = StageSpan::new("gamma.integrated.coefficient_aliases");
            CoefficientAliases::hide(&mut integrand_vakint)
        });
        let evaluation_stage = StageSpan::new("gamma.integrated.evaluate_integral");
        // The size estimate is taken only when the scheme can split (BMHV with
        // `separate_term_calls_above_bytes`): the conventional path and the
        // default are today's single call.
        let mut aliased_value = None;
        if let Some(aliases) = &coefficient_aliases {
            // The aliased terms through the process-wide memo of scalar vacuum
            // integrals; the others by Vakint's call.
            let (vakint, settings) = (self.vakint, self.vakint_settings);
            let expression = std::mem::replace(&mut integrand_vakint, VakintExpression(Vec::new()));
            aliased_value = Some(aliases.evaluate(
                expression,
                settings,
                |e| {
                    idenso::strict::owned_by_vakint(|| e.evaluate_integral(vakint, settings))?;
                    Ok(())
                },
                |terms| vakint_outcomes(vakint, settings, terms),
            )?);
            let (hits, misses, entries) = scalar_memo_counts();
            tracing::info!(
                scalar_memo_hits = hits,
                scalar_memo_misses = misses,
                scalar_memo_entries = entries,
                aliases = aliases.len(),
                "Scalar vacuum integral memo"
            );
        } else {
            let separate = integrand_vakint.0.len() >= 2
                && lorentz.separate_term_calls(
                    integrand_vakint.0.len(),
                    integrand_vakint
                        .0
                        .iter()
                        .map(|term| term.numerator.as_view().get_byte_size())
                        .sum(),
                );
            if separate {
                self.evaluate_integral_term_by_term(&mut integrand_vakint)?;
            } else {
                idenso::strict::owned_by_vakint(|| {
                    integrand_vakint.evaluate_integral(self.vakint, self.vakint_settings)
                })?;
            }
        }
        drop(evaluation_stage);
        for (term_index, t) in integrand_vakint.0.iter().enumerate() {
            debug_tags!(#uv,#integrated,#vakint,#trace,#evaluate;
                term_index = %term_index,
                log.integral = t.integral,
                log.numerator = t.numerator,
                "Vakint term after evaluation"
            );
        }

        let assembly_stage = StageSpan::new("gamma.integrated.assemble_result");
        let mut res: Atom = match aliased_value {
            Some(value) => value,
            None => integrand_vakint.into(),
        };
        if let Some(aliases) = &coefficient_aliases {
            debug_tags!(#uv,#integrated,#vakint; aliases = %aliases.len(), "Restoring coefficient aliases");
            res = aliases.restore(
                &res,
                self.vakint_settings.number_of_terms_in_epsilon_expansion,
            )?;
        }
        drop(assembly_stage);

        debug_tags!(#uv,#integrated,#vakint,#trace,#raw;
            log.res = res,
            "Raw post vakint "
        );

        let restore_stage = StageSpan::new("gamma.integrated.restore_numerator");
        res = lorentz.restore_spectators(res, &aliases);
        res = Self::restore_numerator(res, topology_order);
        drop(restore_stage);

        let cleanup_stage = StageSpan::new("gamma.integrated.final_gamma_metric_algebra");
        res = lorentz.after_integration(res)?;
        drop(cleanup_stage);
        debug_tags!(#uv, #integrated, #vakint, #profile, #trace, #collect;
            log.expr = res,
            "Integrated UV chain cleanup through native tensor contraction"
        );

        // println!("\nIntegrated CT:\n{}\n", res);
        Ok(res)
    }

    /// The BMHV pipeline of a node after the dimensional preparation
    /// ([`super::prefactor`]): prefactors collected, the distinct loop
    /// tensors reduced once, the pairings contracted into the prefactors, the
    /// scheme's algebra on the loop-free coefficients, the integration of
    /// loop-scalar monomials times aliases, the aliases put back, then the
    /// scheme's after-integration step (on reduced structures).
    fn evaluate_terms_bmhv(
        &self,
        integrand_vakint: VakintExpression,
        topology_order: usize,
        lorentz: &LorentzCtx,
        spectators: &SpectatorAliases,
        written: &index_guards::Names,
    ) -> Result<Atom> {
        use super::prefactor;
        let mut sizes = prefactor::PipelineSizes::default();
        let integrand_loops = integrand_vakint
            .0
            .iter()
            .map(|t| super::coefficient_alias::integral_loops(t.integral.as_view()))
            .max()
            .unwrap_or(0);
        let bytes_in: usize = integrand_vakint
            .0
            .iter()
            .map(|t| t.numerator.as_view().get_byte_size())
            .sum();
        if prefactor::dumping() {
            let mut objects = Vec::new();
            for (t, term) in integrand_vakint.0.iter().enumerate() {
                objects.push((format!("term {t} integral"), term.integral.clone()));
                objects.push((format!("term {t} numerator"), term.numerator.clone()));
            }
            let refs: Vec<(String, &Atom)> = objects.iter().map(|(l, a)| (l.clone(), a)).collect();
            prefactor::dump_objects("expand", "out", None, &refs);
        }
        let collect_stage = StageSpan::new("gamma.integrated.tensor_reduce");
        // Vakint's and the shield's names back to GammaLoop's on the loop-free
        // parts (the prefactors once, the table terms' metrics and momenta),
        // before the contraction multiplies them
        let restore = |value: Atom| -> Atom {
            Self::restore_numerator(
                lorentz.restore_spectators(value, spectators),
                topology_order,
            )
        };
        let contracted = prefactor::contracted_coefficients(
            self.vakint,
            self.vakint_settings,
            &integrand_vakint,
            &restore,
            lorentz,
            topology_order,
            &mut sizes,
        )?;
        drop(integrand_vakint);
        drop(collect_stage);
        let algebra_stage = StageSpan::new("gamma.integrated.prefactor_algebra");
        let nterms = self.vakint_settings.number_of_terms_in_epsilon_expansion;
        let mut channels = crate::uv::evaluation::RootChannels::default();
        let (mut expression, coefficient_aliases) =
            prefactor::aliased_expression(contracted, lorentz, &mut sizes, nterms, &mut channels)?;
        drop(algebra_stage);
        // the integral requests (option C's instrumentation; every scheme when
        // the census is asked for)
        if super::coefficient_alias::census_running() {
            super::coefficient_alias::census_record(
                &coefficient_aliases.requests(nterms),
                lorentz.is_top(),
                lorentz.root_coefficient_orders().then_some(&channels),
            );
        }
        debug_tags!(#uv,#integrated,#vakint;
            bytes_in = %bytes_in,
            sizes = ?sizes,
            "BMHV prefactor pipeline"
        );
        if prefactor::dumping() {
            let objects: Vec<(String, Atom)> = expression
                .0
                .iter()
                .enumerate()
                .map(|(t, term)| {
                    (
                        format!("term {t}: integral x numerator"),
                        term.integral.clone() * &term.numerator,
                    )
                })
                .collect();
            let refs: Vec<(String, &Atom)> = objects.iter().map(|(l, a)| (l.clone(), a)).collect();
            prefactor::dump_objects("integrate", "in", None, &refs);
        }
        let clock = Instant::now();
        let evaluation_stage = StageSpan::new("gamma.integrated.evaluate_integral");
        let separate = expression.0.len() >= 2
            && lorentz.separate_term_calls(
                expression.0.len(),
                expression
                    .0
                    .iter()
                    .map(|term| term.numerator.as_view().get_byte_size())
                    .sum(),
            );
        // Every term is a sum of loop-scalar monomials times aliases: the
        // process-wide memo of scalar vacuum integrals serves them (each
        // distinct integral evaluated once per process).
        let route = IntegrationRoute::choose(
            coefficient_aliases.has_all_pieces()
                && expression.0.iter().all(|term| term.vectors.is_empty()),
            separate,
        );
        let mut memo_value = None;
        if route == IntegrationRoute::Memoised {
            let (vakint, settings) = (self.vakint, self.vakint_settings);
            let (value, call) =
                coefficient_aliases.evaluate_pieces_counted_with(
                    settings,
                    Some(vakint),
                    &|terms| vakint_outcomes(vakint, settings, terms),
                )?;
            memo_value = Some(value);
            // the node's own count (a difference of the process-wide counters also counts another
            // thread's call)
            sizes.integral_memo_hits = Some(call.hits as usize);
            sizes.requested_integrals = Some((call.misses, call.requested));
            let (hits, misses, entries) = scalar_memo_counts();
            tracing::info!(
                scalar_memo_hits = hits,
                scalar_memo_misses = misses,
                scalar_memo_entries = entries,
                aliases = coefficient_aliases.len(),
                requested = call.misses,
                requested_fast = call.requested.fast,
                zero_no_scale = call.requested.no_scale,
                zero_numerator = call.requested.zero_numerator,
                zero_odd_numerator = call.requested.odd_numerator,
                zero_reduction = call.requested.zero_reduction,
                zero_above_window = call.requested.above_window,
                zero_confirmations = zero_confirmations().0,
                zero_confirmation_seconds = zero_confirmations().1.as_secs_f64(),
                "Scalar vacuum integral memo"
            );
        } else if lorentz.is_direct() {
            // No integral of the direct method goes missing without a word:
            // each term has a value, a zero with its reason, or an error.
            let mut value = Atom::Zero;
            let outcomes = vakint_outcomes(self.vakint, self.vakint_settings, &expression.0)?;
            for outcome in every_outcome(&expression.0, outcomes)? {
                value += outcome.into_atom();
            }
            memo_value = Some(value);
        } else if route == IntegrationRoute::TermByTerm {
            self.evaluate_integral_term_by_term(&mut expression)?;
        } else if !expression.0.is_empty() {
            idenso::strict::owned_by_vakint(|| {
                expression.evaluate_integral(self.vakint, self.vakint_settings)
            })?;
        }
        drop(evaluation_stage);
        let integrate_seconds = clock.elapsed().as_secs_f64();
        let clock = Instant::now();
        let assembly_stage = StageSpan::new("gamma.integrated.assemble_result");
        let res: Atom = match memo_value {
            Some(value) => value,
            None => expression.into(),
        };
        prefactor::dump_objects(
            "integrate",
            "out",
            None,
            &[("value (aliases)".to_owned(), &res)],
        );
        let res = coefficient_aliases.restore(
            &res,
            self.vakint_settings.number_of_terms_in_epsilon_expansion,
        )?;
        drop(assembly_stage);
        let restore_stage = StageSpan::new("gamma.integrated.restore_numerator");
        let res = Self::restore_numerator(res, topology_order);
        drop(restore_stage);
        let restore_seconds = clock.elapsed().as_secs_f64();
        prefactor::dump_objects("restore", "out", None, &[("value".to_owned(), &res)]);
        let restored_bytes = res.as_view().get_byte_size();
        let clock = Instant::now();
        let cleanup_stage = StageSpan::new("gamma.integrated.final_gamma_metric_algebra");
        let res = lorentz.after_integration(res)?;
        drop(cleanup_stage);
        let release_stage = StageSpan::new("gamma.integrated.release_labels");
        let res = prefactor::finish_labels(&res, lorentz, written)?;
        drop(release_stage);
        prefactor::dump_objects("finish", "out", None, &[("node value".to_owned(), &res)]);
        let loops = integrand_loops;
        let _trace_stage = StageSpan::new("gamma.integrated.trace_node");
        prefactor::trace_node(
            loops,
            bytes_in,
            &sizes,
            &[
                ("integrate", integrate_seconds, sizes.aliases),
                ("restore", restore_seconds, restored_bytes),
                (
                    "finish",
                    clock.elapsed().as_secs_f64(),
                    res.as_view().get_byte_size(),
                ),
            ],
            res.as_view().get_byte_size(),
        );
        Ok(res)
    }

    /// Vakint's integral evaluation of `expression` one term at a time: each
    /// term is evaluated as an expression of its own and its value (a
    /// constant integral times the integrated numerator) stays in the
    /// term's slot, so that the sum of the slots is the value of one call
    /// for all terms (the evaluation is linear in the terms). A term that
    /// evaluates to zero is dropped. Vakint's own checks (the refusal of an
    /// unknown master coefficient) run on each call; any error is returned
    /// as is.
    fn evaluate_integral_term_by_term(&self, expression: &mut VakintExpression) -> Result<()> {
        let terms = std::mem::take(&mut expression.0);
        let count = terms.len();
        for (term_index, term) in terms.into_iter().enumerate() {
            let _term_stage = StageSpan::new("gamma.integrated.evaluate_integral.term");
            let mut single = VakintExpression(vec![term]);
            idenso::strict::owned_by_vakint(|| {
                single.evaluate_integral(self.vakint, self.vakint_settings)
            })?;
            debug_tags!(#uv,#integrated,#vakint;
                term_index = %term_index,
                terms = %count,
                "Vakint term evaluated as a separate call"
            );
            expression.0.extend(single.0);
        }
        Ok(())
    }

    /// [`Self::reduce_integrated_numerator_with`] with the conventional
    /// scheme's algebra.
    #[cfg(test)]
    pub(crate) fn reduce_integrated_numerator(numerator: &Atom) -> Result<Atom> {
        Self::reduce_integrated_numerator_with(
            numerator,
            &crate::uv::lorentz::conventional_integration_algebra(),
        )
    }

    pub(crate) fn reduce_integrated_numerator_with(
        numerator: &Atom,
        algebra: &AlgebraSettings,
    ) -> Result<Atom> {
        // Vacuum tensor reduction can create contracted Clifford words even
        // when the incoming numerator was already simplified. Reduce those
        // words before taking Laurent coefficients: gamma_mu gamma^mu = d
        // contributes evanescent terms to poles and finite counterterms.
        // Open Lorentz-slot dimensions remain metadata; scalar dimensions
        // produced by the Clifford reduction must become 4 - 2 epsilon.
        let reduced = simplify(numerator, algebra)?;
        Self::warn_repeated_lorentz_indices(&reduced, "R", None);
        Ok(Self::dimensionally_regularized(&reduced))
    }

    pub(crate) fn warn_repeated_lorentz_indices(
        numerator: &Atom,
        operation: &'static str,
        reduction_status: Option<idenso::tensor::ReductionStatus>,
    ) {
        if numerator.has_repeated_lorentz_indices() {
            // One event per completed operation, not one per index or summand.
            tracing::warn!(
                uv = true,
                integrated = true,
                operation,
                reduction_status = ?reduction_status,
                stage = "unresolved_lorentz_contraction_before_poles",
                display.preview = %numerator.log_print(Some(160)).chars().take(160).collect::<String>(),
                file.expr = %numerator.to_plain_string(),
                "Repeated abstract Lorentz index remains after tensor simplification; unresolved contractions can generate D = 4 - 2 epsilon factors and change Laurent poles. Review this result before using its counterterm."
            );
        }
    }

    pub(crate) fn dimensionally_regularized(numerator: &Atom) -> Atom {
        let minkowski = Minkowski {}.to_symbolic([GS.dim]).get_symbol().unwrap();
        let dimension = Atom::var(GS.dim);
        let regulated = Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon);
        numerator.replace_map(|view, _, out| {
            if view.get_symbol() == Some(minkowski) {
                // A retained open Lorentz basis keeps its representation. All
                // scalar occurrences, including inside function coefficients,
                // must instead participate in the Laurent expansion.
                **out = view.to_owned();
            } else if view == dimension.as_view() {
                **out = regulated.clone();
            }
        })
    }

    /// IRH-DEPTH round 8b (C1): the scalar dimension `d` is `4 − 2ε` BEFORE
    /// any expansion, truncation or coefficient extraction in `ε`. Expanding
    /// at fixed `d` and substituting afterwards does not commute with a
    /// finite truncation: `1/(1+(d−4)/ε)` is −1 at `d = 4 − 2ε`, but at fixed
    /// `d` its series `ε/(d−4) − ε²/(d−4)² + …` has every term of order 0
    /// after the substitution (the review's finding 1, and the quotient-vertex
    /// refutation on the generic route). Every site that expands in `ε` takes
    /// its input through this function: the scalar `d` is substituted with the
    /// convention of [`Self::dimensionally_regularized`] (a Lorentz
    /// representation `mink(d, i)` keeps its dimension: the tensor algebra
    /// handles it, as on the ordinary UV path before vakint). An expression
    /// that still holds a scalar `d` afterwards is refused with the typed,
    /// fatal [`DimensionAtTruncation`] (a debug assertion in debug builds):
    /// the diagram fails on every route, never a value expanded at fixed `d`.
    /// Borrowed (no copy) when no scalar `d` is present.
    pub(crate) fn regulated_for_expansion<'a>(
        expression: &'a Atom,
        site: &'static str,
    ) -> Result<std::borrow::Cow<'a, Atom>> {
        Self::regulated_for_expansion_in(expression, GS.dim_epsilon, site)
    }

    /// [`Self::regulated_for_expansion`] for an expansion in `epsilon` (the
    /// Vakint settings' regulator symbol): `d = 4 − 2 epsilon`.
    pub(crate) fn regulated_for_expansion_in<'a>(
        expression: &'a Atom,
        epsilon: symbolica::atom::Symbol,
        site: &'static str,
    ) -> Result<std::borrow::Cow<'a, Atom>> {
        Self::regulated_for_expansion_guarded(expression, epsilon, &[GS.dim], site)
    }

    /// [`Self::regulated_for_expansion_in`] whose guard refuses a scalar
    /// occurrence of any symbol of `dimensions` (a Lorentz scheme's
    /// [`LorentzCtx::scalar_dimensions`]); only `d` is substituted.
    pub(crate) fn regulated_for_expansion_guarded<'a>(
        expression: &'a Atom,
        epsilon: symbolica::atom::Symbol,
        dimensions: &[Symbol],
        site: &'static str,
    ) -> Result<std::borrow::Cow<'a, Atom>> {
        if scalar_dimension_in(expression, dimensions).is_none() {
            return Ok(std::borrow::Cow::Borrowed(expression));
        }
        let regulated = if epsilon == GS.dim_epsilon {
            Self::dimensionally_regularized(expression)
        } else {
            Self::dimensionally_regularized(expression)
                .replace(Atom::var(GS.dim_epsilon))
                .with(Atom::var(epsilon))
        };
        if let Some(detail) = scalar_dimension_in(&regulated, dimensions) {
            debug_assert!(
                false,
                "dimension symbol present at truncation ({site}): {detail}"
            );
            return Err(eyre::Report::new(DimensionAtTruncation { site, detail }));
        }
        Ok(std::borrow::Cow::Owned(regulated))
    }

    pub(crate) fn restore_lorentz_dimensions(numerator: &Atom) -> Atom {
        let mink = Minkowski {}.new_rep(GS.dim);
        let minkowski = mink.to_symbolic([]).get_symbol().unwrap();
        let regulated_dimension = Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon);
        // The projector works in 4-2*epsilon while opaque source slots retain
        // d. These are the same Lorentz representation; unify only metadata,
        // leaving every scalar evanescent coefficient for the later expansion.
        // Backend d/epsilon substitutions can return an unexpanded but equal
        // dimension such as 4-(4-(4-2*epsilon)).
        numerator.replace_map(|view, _, out| {
            let AtomView::Fun(representation) = view else {
                return;
            };
            if representation.get_symbol() == minkowski
                && representation.get_nargs() > 0
                && (representation.get(0).to_owned() - &regulated_dimension)
                    .expand()
                    .is_zero()
            {
                **out = FunctionBuilder::new(minkowski)
                    .add_arg(GS.dim)
                    .add_args(representation.iter().skip(1))
                    .finish();
            }
        })
    }

    /// Expose tensor-valued vectors inside chains before covariant reduction.
    ///
    /// Scalar products remain compact, including inverse external invariants.
    /// Chain endpoints survive and newly opened contractions receive fresh
    /// dummy indices. Materialize before tensor-interface validation because
    /// an identically zero antisymmetric chain may have apparent open slots.
    ///
    /// Materialization is additive over summands and multiplicative over
    /// factors that share no index, so a large expression is materialized in
    /// pieces (see [`streamed::map_multilinear`]) instead of as one tensor
    /// network, which holds about fifty times the bytes of its input. Pieces
    /// that are pure scalars without shorthands are kept as they are, which
    /// is what the parser does with them. If a piece introduces a dummy index
    /// (numbered over the whole expression), the whole expression is
    /// materialized at once.
    pub(crate) fn materialize_tensor(expression: &Atom) -> Result<Atom> {
        Self::materialize_tensor_view(expression.as_view())
    }

    pub(crate) fn direct_materialize_enabled_raw() -> bool {
        static DIRECT_MAT: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| {
            super::parse_bool_env("GAMMALOOP_DIRECT_MATERIALIZE", true)
        });
        *DIRECT_MAT
    }

    pub(crate) fn direct_materialize_check_raw() -> bool {
        static CHECK_DIRECT_MAT: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| {
            super::parse_bool_env("GAMMALOOP_DIRECT_MATERIALIZE_CHECK", false)
        });
        *CHECK_DIRECT_MAT
    }

    pub(crate) fn direct_materialize_checks_count() -> u64 {
        DIRECT_MATERIALIZE_CHECKS.load(std::sync::atomic::Ordering::Relaxed)
    }

    pub(crate) fn materialize_tensor_view(expression: AtomView<'_>) -> Result<Atom> {
        idenso::index_watch::look("materialize_entry", expression);
        let before = crate::numerator::aind::dummy_counter() as i64;
        let materialized = Self::materialized_view(expression)?;
        index_guards::copies("materialize_tensor", materialized.as_view(), &|label| {
            index_guards::process_name(label).is_some_and(|n| n >= before)
        })?;
        Ok(materialized)
    }

    fn materialized_view(expression: AtomView<'_>) -> Result<Atom> {
        super::log_fast_path_switches_once();
        if Self::direct_materialize_enabled_raw() {
            let mode = SchoonschipExpansionMode {
                inner_products: false,
                expand_inside_chains: true,
                expand_schoonship: true,
            };
            let direct_res = if !expression.contains_symbol(SPENSO_TAG.trace)
                && !expression.contains_symbol(SPENSO_TAG.chain)
            {
                spenso::network::parsing::materialize_schoonschip_direct::<Aind>(expression, mode)
            } else {
                let explicit = expression.undo_trace::<Aind>()?.undo_chain::<Aind>()?;
                spenso::network::parsing::materialize_schoonschip_direct::<Aind>(
                    explicit.as_view(),
                    mode,
                )
            };
            if let Some(mat) = direct_res {
                if Self::direct_materialize_check_raw() {
                    DIRECT_MATERIALIZE_CHECKS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    let whole = Self::materialize_whole(expression)?;
                    if mat != whole && !(&mat - &whole).expand().is_zero() {
                        // Independent Spenso canonicalization check only (no self-checking through
                        // this branch's `bound_normal_form_signed`).
                        let cooking = idenso::CookSettings::indices()
                            .with_mode(idenso::CookMode::ReversibleEncoding)
                            .with_representation_payloads(true, true);
                        let spenso_equal = cooking
                            .try_cook(mat.expand().as_view())
                            .ok()
                            .zip(cooking.try_cook(whole.expand().as_view()).ok())
                            .and_then(|(cm, cw)| {
                                let tm = idenso::tensor::SymbolicTensor::infer_indexed(cm)
                                    .ok()?
                                    .canonize()
                                    .ok()?;
                                let tw = idenso::tensor::SymbolicTensor::infer_indexed(cw)
                                    .ok()?
                                    .canonize()
                                    .ok()?;
                                let um = cooking.uncook(tm.expression().as_view());
                                let uw = cooking.uncook(tw.expression().as_view());
                                Some((um - uw).expand().is_zero())
                            })
                            .unwrap_or(false);
                        if !spenso_equal {
                            return Err(eyre!(
                                "GAMMALOOP_DIRECT_MATERIALIZE_CHECK mismatch: direct={} vs whole={}",
                                mat.to_canonical_string()
                                    .chars()
                                    .take(1000)
                                    .collect::<String>(),
                                whole
                                    .to_canonical_string()
                                    .chars()
                                    .take(1000)
                                    .collect::<String>(),
                            ));
                        }
                    }
                }
                return Ok(mat);
            }
        }
        let limit = streamed::piece_limit();
        let materialized = if streamed::nothing_to_materialize(expression) {
            expression.to_owned()
        } else if expression.get_byte_size() >= limit
            && let Some(materialized) = streamed::map_multilinear(
                expression,
                limit,
                &streamed::nothing_to_materialize,
                &Self::materialize_whole,
            )?
        {
            materialized
        } else {
            return Self::materialize_whole(expression);
        };
        // The streamed result has no new dummy index, so the whole one is
        // repeatable and must be identical.
        if streamed::check_streamed(expression) {
            let whole = Self::materialize_whole(expression)?;
            streamed::report_check("materialize", expression, &materialized, &whole);
        }
        Ok(materialized)
    }

    /// One tensor network of the whole expression: the reference for
    /// [`Self::materialize_tensor`].
    fn materialize_whole(expression: AtomView<'_>) -> Result<Atom> {
        let explicit = expression.undo_trace::<Aind>()?.undo_chain::<Aind>()?;
        Ok(explicit
            .parse_to_symbolic_net::<Aind>(&ParseSettings {
                shorthand_parsing: ShorthandParsing::Expand {
                    schoonschip: SchoonschipExpansionMode {
                        inner_products: false,
                        expand_inside_chains: true,
                        expand_schoonship: true,
                    },
                    trace: true,
                    chain: true,
                },
                ..Default::default()
            })?
            .simple_execute::<()>()?)
    }

    pub(crate) fn restore_numerator(mut res: Atom, topology_order: usize) -> Atom {
        let mink = Minkowski {}.new_rep(GS.dim);
        res = Self::restore_lorentz_dimensions(&res);
        // Native tensor reduction also puts these backend dummies inside
        // represented gamma/metric slots. Restore their identity before
        // handling momentum and metric heads, so every occurrence shares the
        // same topology-local index without adding a second representation.
        let dot_dummy = vakint::symbols::S.dot_dummy_ind;
        if res.contains_symbol(dot_dummy) {
            res = res.replace_map(|view, _, out| {
                if let AtomView::Fun(f) = view
                    && f.get_symbol() == dot_dummy
                    && f.get_nargs() == 1
                    && f.get(0).is_integer().is_true()
                {
                    **out = function!(GS.uvaind, topology_order, f.get(0));
                }
            });
        }
        static VK_CL2: std::sync::LazyLock<Symbol> =
            std::sync::LazyLock::new(|| parse_lit!(vakint::cl2).get_symbol().unwrap());
        static VK_SQRT3: std::sync::LazyLock<Symbol> =
            std::sync::LazyLock::new(|| parse_lit!(vakint::sqrt3).get_symbol().unwrap());
        static CL2_ATOM: std::sync::LazyLock<Atom> = std::sync::LazyLock::new(|| parse_lit!(cl2));
        static SQRT3_ATOM: std::sync::LazyLock<Atom> =
            std::sync::LazyLock::new(|| parse_lit!(sqrt(3)));
        let vk_k = vakint::symbols::S.k;
        let vk_p = vakint::symbols::S.p;
        let vk_i = vakint::symbols::S.cmplx_i;
        let vk_cl2 = *VK_CL2;
        let vk_sqrt3 = *VK_SQRT3;
        if res.contains_symbol(vk_k)
            || res.contains_symbol(vk_p)
            || res.contains_symbol(vk_i)
            || res.contains_symbol(vk_cl2)
            || res.contains_symbol(vk_sqrt3)
        {
            res = res.replace_map(|view, _, out| match view {
                AtomView::Var(v) => {
                    let s = v.get_symbol();
                    if s == vk_i {
                        **out = Atom::i();
                    } else if s == vk_cl2 {
                        **out = CL2_ATOM.clone();
                    } else if s == vk_sqrt3 {
                        **out = SQRT3_ATOM.clone();
                    }
                }
                AtomView::Fun(f) => {
                    let s = f.get_symbol();
                    let target = if s == vk_k {
                        GS.loop_mom
                    } else if s == vk_p {
                        GS.emr_mom
                    } else {
                        return;
                    };
                    if f.get_nargs() == 2 {
                        let i = f.get(0);
                        let j = f.get(1);
                        if j.is_integer().is_true() {
                            **out = function!(
                                target,
                                i,
                                mink.to_symbolic([function!(GS.uvaind, topology_order, j)])
                            );
                            return;
                        } else if Aind::try_from(j).is_ok() {
                            **out = function!(target, i, mink.to_symbolic([j.to_owned()]));
                            return;
                        }
                    }
                    let mut b = symbolica::atom::FunctionBuilder::new(target);
                    for a in f.iter() {
                        b = b.add_arg(a);
                    }
                    **out = b.finish();
                }
                _ => {}
            });
        }

        let vk_metric = vakint_symbol!("g");
        if res.contains_symbol(vk_metric) {
            if res.contains_symbol(GS.emr_mom) {
                res = res
                    .replace(
                        function!(vk_metric, W_.x_, W_.y_) * function!(GS.emr_mom, W_.x___, W_.x_),
                    )
                    .with(function!(GS.emr_mom, W_.x___, W_.y_));
            }
            if res.contains_symbol(vk_metric) {
                res = res.replace_map(|view, _, output| {
                    let symbolica::atom::AtomView::Fun(metric) = view else {
                        return;
                    };
                    if metric.get_symbol() != vk_metric || metric.get_nargs() != 2 {
                        return;
                    }
                    let slots = [metric.get(0), metric.get(1)].map(|slot| {
                        let raw_index = slot;
                        if raw_index.is_integer().is_true() {
                            mink.to_symbolic([function!(GS.uvaind, topology_order, raw_index)])
                        } else if Aind::try_from(raw_index).is_ok() {
                            mink.to_symbolic([raw_index.to_owned()])
                        } else {
                            slot.to_owned()
                        }
                    });
                    **output = function!(ETS.metric, &slots[0], &slots[1]);
                });
            }
        }
        res
    }
}

/// An integrand passed to [`to_vakint_integrand`] by reference, or by value
/// so that it can be dropped as soon as it has been materialized.
pub(crate) trait IntoIntegrand<'a> {
    fn into_integrand(self) -> Cow<'a, Atom>;
}

impl<'a> IntoIntegrand<'a> for &'a Atom {
    fn into_integrand(self) -> Cow<'a, Atom> {
        Cow::Borrowed(self)
    }
}

impl IntoIntegrand<'static> for Atom {
    fn into_integrand(self) -> Cow<'static, Atom> {
        Cow::Owned(self)
    }
}

/// `map(expression)` for a map that acts on every factor of every summand
/// alone (a replacement of function patterns), computed once per distinct
/// factor: summands are rebuilt as normalized products of the factor images,
/// sums of them as normalized sums, which are the canonical atoms the whole
/// map returns. Sum factors of a product are mapped recursively.
fn map_factors_cached(
    expression: AtomView<'_>,
    cache: &mut HashMap<Atom, Atom>,
    map: &dyn Fn(AtomView<'_>) -> Atom,
) -> Atom {
    fn factor(
        view: AtomView<'_>,
        cache: &mut HashMap<Atom, Atom>,
        map: &dyn Fn(AtomView<'_>) -> Atom,
    ) -> Atom {
        if let AtomView::Add(_) = view {
            return map_factors_cached(view, cache, map);
        }
        let key = view.to_owned();
        if let Some(image) = cache.get(&key) {
            return image.clone();
        }
        let image = map(view);
        cache.insert(key, image.clone());
        image
    }
    match expression {
        AtomView::Add(sum) => {
            let terms = sum
                .iter()
                .map(|term| map_factors_cached(term, cache, map))
                .collect::<Vec<_>>();
            Atom::add_many(terms.iter())
        }
        AtomView::Mul(product) => {
            let factors = product
                .iter()
                .map(|view| factor(view, cache, map))
                .collect::<Vec<_>>();
            Atom::mul_many(factors.iter().map(Atom::as_view))
        }
        other => factor(other, cache, map),
    }
}

/// [`map_factors_cached`] with `GAMMALOOP_ALGEBRA_LEGACY=factor_maps` (the
/// whole map) and `GAMMALOOP_ALGEBRA_CHECK=factor_maps` (both compared).
fn map_factors_switched(
    stage: &str,
    expression: &Atom,
    cache: &mut HashMap<Atom, Atom>,
    map: &dyn Fn(AtomView<'_>) -> Atom,
) -> Atom {
    if streamed::legacy("factor_maps") {
        return map(expression.as_view());
    }
    let mapped = map_factors_cached(expression.as_view(), cache, map);
    if streamed::check("factor_maps") {
        let whole = map(expression.as_view());
        streamed::report_check(stage, expression.as_view(), &mapped, &whole);
    }
    mapped
}

/// The Vakint terms of an integrand, collected per topology.
#[derive(Default)]
struct TopologyGroups {
    by_topology: HashMap<Atom, streamed::SumAccumulator>,
    /// Images of summands outside the grouped form, split as before.
    rest: streamed::SumAccumulator,
}

impl TopologyGroups {
    /// The terms of `VakintExpression::try_from` of the whole image: one per
    /// topology, numerators summed, zero numerators dropped, ordered by
    /// topology.
    fn into_expression(self) -> Result<VakintExpression> {
        let mut numerators = std::collections::BTreeMap::<Atom, Atom>::new();
        for (topology, numerator) in self.by_topology {
            numerators.insert(topology, numerator.finish());
        }
        let rest = self.rest.finish();
        if !rest.is_zero() {
            for term in VakintExpression::try_from(rest)
                .wrap_err("could not split integrand into Vakint terms")?
                .0
            {
                let entry = numerators.entry(term.integral).or_insert(Atom::Zero);
                *entry = Atom::add_many([&*entry, &term.numerator].into_iter());
            }
        }
        let mut terms = Vec::with_capacity(numerators.len());
        for (integral, numerator) in numerators {
            if numerator.is_zero() {
                continue;
            }
            let vectors = vakint::VakintTerm::identify_vectors_in_numerator(numerator.as_view())
                .map_err(|error| eyre!("{error}"))?;
            terms.push(vakint::VakintTerm {
                integral,
                numerator,
                vectors,
            });
        }
        Ok(VakintExpression(terms))
    }
}

/// The summand-local rewrites of [`to_vakint_integrand`] after expansion.
pub(crate) struct TermRewrites {
    propagators: HashMap<usize, (usize, Atom)>,
    contracted_nodes: HashMap<usize, usize>,
    substitute_masses_to_m_uv: bool,
    /// [`Self::after_contraction_whole`] of each distinct product of
    /// denominator factors met so far.
    denominator_rewrites: std::cell::RefCell<HashMap<Atom, Atom>>,
    /// [`Self::contract_metrics`] of each distinct product of indexed factors.
    contraction_images: std::cell::RefCell<HashMap<Atom, Atom>>,
    /// Census: summands and bytes entering the term rewrites.
    rewritten_summands: std::cell::Cell<(usize, usize)>,
    /// Counts (see [`super::counts`]): summands of the expansion, whole or
    /// summed over its pieces.
    expanded_summands: std::cell::Cell<usize>,
    /// The (topology, other factors) split of each denominator image.
    topology_images: std::cell::RefCell<HashMap<Atom, Option<(Atom, Atom)>>>,
}

impl TermRewrites {
    /// The rewrites of the `den` factors of `reduced`'s paired edges of `graph`
    /// (the edge id becomes a 1-based `prop` id in the iteration order of
    /// `graph`, with the endpoints of the edge), with the nodes of every
    /// connected component of `dependent_subgraph` identified to its first
    /// node. Extracted from [`to_vakint_integrand`].
    pub(crate) fn new<
        E: UVE,
        V,
        H,
        S: SubGraphLike + SubSetLike<Base = SuBitGraph>,
        SS: SubGraphLike,
    >(
        graph: &HedgeGraph<E, V, H>,
        reduced: &S,
        dependent_subgraph: &SS,
        substitute_masses_to_m_uv: bool,
    ) -> Self {
        let vk_edge = vakint_symbol!("edge");
        debug_tags!(#uv, #integrated, #vakint, #graph, #dump;
            reduced = %graph.dot(reduced),
            "Den to prop for"
        );
        let mut propagators = HashMap::new();
        for (pair, index, _data) in graph.iter_edges_of(reduced) {
            if let HedgePair::Paired { source, sink } = pair {
                propagators.insert(
                    usize::from(index),
                    (
                        propagators.len() + 1,
                        function!(
                            vk_edge,
                            usize::from(graph.node_id(source)),
                            usize::from(graph.node_id(sink))
                        ),
                    ),
                );
            }
        }
        debug_tags!(#uv, #integrated, #vakint, #graph, #dump;
            reduced = %graph.dot(dependent_subgraph),
            "Shrinking subgraph for vakint"
        );
        // Each disconnected counterterm has its own contracted vertex. Identifying
        // distinct children with each other would create extra quotient cycles
        // without corresponding independent momentum coordinates.
        let mut contracted_nodes = HashMap::new();
        for component in graph.connected_components(dependent_subgraph) {
            let mut first: Option<NodeIndex> = None;
            for (id, _crown, _data) in graph.iter_nodes_of(&component) {
                debug_tags!(#uv, #integrated, #vakint, #graph, #inspect;
                    id = %id,
                    "Shrinking Node"
                );

                if let Some(first) = first {
                    contracted_nodes.insert(id.0, first.0);
                } else {
                    first = Some(id);
                }
            }
        }
        TermRewrites {
            propagators,
            contracted_nodes,
            substitute_masses_to_m_uv,
            denominator_rewrites: Default::default(),
            contraction_images: Default::default(),
            rewritten_summands: Default::default(),
            expanded_summands: Default::default(),
            topology_images: Default::default(),
        }
    }

    /// Whether a factor mentions a `den`, `prop`, `edge` or `topo`: such a
    /// factor outside the denominator product takes the whole map.
    fn structural(factor: AtomView<'_>) -> bool {
        factor.contains_symbol(GS.den)
            || factor.contains_symbol(vakint::symbols::S.prop)
            || factor.contains_symbol(vakint_symbol!("edge"))
            || factor.contains_symbol(vakint_symbol!("topo"))
    }

    /// The (topology, other factors) split of the image of a denominator
    /// product ([`Self::after_contraction_whole`]): exactly one `topo` factor
    /// and no structural rest, else `None`.
    fn split_topology_image(image: &Atom) -> Option<(Atom, Atom)> {
        let vk_topo = vakint_symbol!("topo");
        let factors = match image.as_view() {
            AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
            single => vec![single],
        };
        let (topologies, rest): (Vec<_>, Vec<_>) = factors
            .into_iter()
            .partition(|factor| matches!(factor, AtomView::Fun(f) if f.get_symbol() == vk_topo));
        match topologies[..] {
            [topology] if !rest.iter().any(|factor| Self::structural(*factor)) => {
                Some((topology.to_owned(), Atom::mul_many(rest.iter().copied())))
            }
            _ => None,
        }
    }

    /// The (topology, rest) split of the image of one product `key` of
    /// denominator factors (`den` or its powers), as
    /// [`Self::group_after_contraction`] computes it for a summand with these
    /// denominators, sharing its caches: today's grouping key of that
    /// denominator product and the factor its numerator receives. `None` when
    /// the image is not one `topo` times a non-structural rest.
    pub(crate) fn denominator_image(&self, key: &Atom) -> Option<(Atom, Atom)> {
        let mut cache = self.denominator_rewrites.borrow_mut();
        let mut images = self.topology_images.borrow_mut();
        images
            .entry(key.clone())
            .or_insert_with_key(|key| {
                let image = cache
                    .entry(key.clone())
                    .or_insert_with_key(|key| self.after_contraction_whole(key.clone()))
                    .clone();
                Self::split_topology_image(&image)
            })
            .clone()
    }

    // Nested counterterms can expose a boundary metric next to the propagator
    // metric of the reduced graph. Contract those metric-only structures before
    // the expression is split into Vakint terms.
    pub(in crate::uv) fn contract_metrics(integrand: AtomView<'_>) -> Result<Atom> {
        index_guards::no_index_below("index in a denominator, contract_metrics", integrand)?;
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let contracted = SymbolicTensor::infer_indexed(cooking.try_cook(integrand)?)?.contract(
            ContractSettings {
                rank_one: false,
                collect_chains: false,
                collect_traces: false,
                ..Default::default()
            },
        )?;
        Ok(cooking.uncook(contracted.expression().as_view()))
    }

    /// [`Self::contract_metrics`], skipped when the expression has neither a
    /// metric nor a repeated explicit index, so that nothing can contract.
    fn contract_metrics_if_any(&self, integrand: AtomView<'_>) -> Result<Atom> {
        if !integrand.contains_symbol(ETS.metric) && !integrand.has_repeated_explicit_indices() {
            return Ok(integrand.to_owned());
        }
        self.contract_metrics_by_indexed_factors(integrand)
    }

    /// [`Self::contract_metrics`] summand by summand on the indexed factors
    /// only, once per distinct product of them (see
    /// [`streamed::map_indexed_factors`]). The contraction of a five-loop
    /// integrand otherwise builds one tensor network of up to millions of
    /// summands that differ only in index-free factors.
    /// `GAMMALOOP_ALGEBRA_LEGACY=metric_contraction` restores the whole
    /// contraction, `GAMMALOOP_ALGEBRA_CHECK=metric_contraction` compares.
    fn contract_metrics_by_indexed_factors(&self, integrand: AtomView<'_>) -> Result<Atom> {
        if streamed::legacy("metric_contraction") {
            return Self::contract_metrics(integrand);
        }
        let mapped = streamed::map_indexed_factors(
            integrand,
            &mut self.contraction_images.borrow_mut(),
            &|piece| Self::contract_metrics(piece),
        )?;
        let contracted = match mapped {
            Some(contracted) => contracted,
            None => Self::contract_metrics(integrand)?,
        };
        if streamed::check("metric_contraction") {
            let whole = Self::contract_metrics(integrand)?;
            streamed::report_check("metric_contraction", integrand, &contracted, &whole);
        }
        Ok(contracted)
    }

    // Denominator identities do not overlap. Visit the expression once rather
    // than rebuilding its complete numerator for every graph edge. Normalize
    // powers after all leaves have been replaced, using the same rule as before.
    fn denominators_to_propagators(&self, integrand: Atom) -> Atom {
        if self.propagators.is_empty() {
            return integrand;
        }
        let vk_prop = vakint::symbols::S.prop;
        let integrand = integrand.replace_map(|part, _, out| {
            let AtomView::Fun(denominator) = part else {
                return;
            };
            if denominator.get_symbol() != GS.den || denominator.get_nargs() < 3 {
                return;
            }
            let Ok(edge) = usize::try_from(denominator.get(0)) else {
                return;
            };
            let Some((id, endpoints)) = self.propagators.get(&edge) else {
                return;
            };
            let mass = if self.substitute_masses_to_m_uv {
                Atom::var(GS.m_uv_vacuum)
            } else {
                denominator.get(2).to_owned()
            };
            **out = function!(vk_prop, *id, endpoints, denominator.get(1), mass, 1);
        });
        integrand
            .replace(function!(vk_prop, W_.x___, 1).pow(Atom::var(W_.e_)))
            .with(function!(vk_prop, W_.x___, -Atom::var(W_.e_)))
    }

    fn shrink_subgraph(&self, integrand: Atom) -> Atom {
        if self.contracted_nodes.is_empty() {
            return integrand;
        }
        let vk_prop = vakint::symbols::S.prop;
        let vk_edge = vakint_symbol!("edge");
        integrand.replace_map(|part, _, out| {
            let AtomView::Fun(propagator) = part else {
                return;
            };
            if propagator.get_symbol() != vk_prop || propagator.get_nargs() < 2 {
                return;
            }
            let AtomView::Fun(endpoints) = propagator.get(1) else {
                return;
            };
            if endpoints.get_symbol() != vk_edge || endpoints.get_nargs() != 2 {
                return;
            }
            let node = |original: AtomView<'_>| {
                usize::try_from(original)
                    .ok()
                    .and_then(|id| self.contracted_nodes.get(&id).copied())
                    .map_or_else(|| original.to_owned(), Atom::num)
            };
            let edge = function!(vk_edge, node(endpoints.get(0)), node(endpoints.get(1)));
            **out = FunctionBuilder::new(vk_prop)
                .add_arg(propagator.get(0))
                .add_arg(edge)
                .add_args(propagator.iter().skip(2))
                .finish();
        })
    }

    fn flip_and_fuse(integrand: Atom) -> Atom {
        let vk_prop = vakint::symbols::S.prop;
        let vk_edge = vakint_symbol!("edge");
        // flip edges to positive momentum
        // FIXME: how will this work for sums of momenta?
        let integrand = integrand
            .replace(function!(
                vk_prop,
                W_.x_,
                function!(vk_edge, W_.a_, W_.b_),
                -Atom::var(W_.y_),
                W_.e___
            ))
            .repeat()
            .with(function!(
                vk_prop,
                W_.x_,
                function!(vk_edge, W_.b_, W_.a_),
                W_.y_,
                W_.e___
            ));

        // fuse raised edges
        integrand
            .replace(
                function!(
                    vk_prop,
                    W_.x_,
                    function!(vk_edge, W_.a_, W_.b_),
                    W_.x___,
                    W_.e_
                ) * function!(
                    vk_prop,
                    W_.y_,
                    function!(vk_edge, W_.b_, W_.c_),
                    W_.x___,
                    W_.f_
                ),
            )
            .repeat()
            .with(function!(
                vk_prop,
                W_.y_,
                function!(vk_edge, W_.a_, W_.c_),
                W_.x___,
                W_.e_ + W_.f_
            ))
    }

    fn wrap_topologies(integrand: &Atom) -> Atom {
        let vk_prop = vakint::symbols::S.prop;
        let vk_topo = vakint_symbol!("topo");
        integrand
            .replace(function!(vk_prop, W_.x__))
            .with(function!(vk_topo, function!(vk_prop, W_.x__)))
            .replace(function!(vk_topo, W_.x_) * function!(vk_topo, W_.y_))
            .repeat()
            .with(function!(vk_topo, W_.x_ * W_.y_))
    }

    /// Every rewrite after the metric contraction.
    ///
    /// The rewrites only touch the `den` factors of a summand (they become
    /// `prop`s, are shrunk, flipped, fused and wrapped into one `topo`); all
    /// other factors pass through. A five-loop integrand has a few hundred
    /// distinct denominator products but up to millions of summands, so each
    /// distinct product is rewritten once (by the whole map) and every summand
    /// is rebuilt as its other factors times that result. Pattern matching no
    /// longer runs over the numerators. `GAMMALOOP_ALGEBRA_LEGACY=term_rewrites`
    /// restores the whole map, `GAMMALOOP_ALGEBRA_CHECK=term_rewrites`
    /// compares both.
    fn after_contraction(&self, integrand: Atom) -> Atom {
        if streamed::legacy("term_rewrites") {
            return self.after_contraction_whole(integrand);
        }
        let rewritten = self.after_contraction_by_denominators(integrand.as_view());
        if streamed::check("term_rewrites") {
            let input = integrand.clone();
            let whole = self.after_contraction_whole(integrand);
            streamed::report_check("term_rewrites", input.as_view(), &rewritten, &whole);
        }
        rewritten
    }

    /// The reference for [`Self::after_contraction`]: every rewrite on the
    /// whole expression.
    pub(crate) fn after_contraction_whole(&self, integrand: Atom) -> Atom {
        let integrand = self.denominators_to_propagators(integrand);
        let integrand = self.shrink_subgraph(integrand);
        let integrand = Self::flip_and_fuse(integrand);
        Self::wrap_topologies(&integrand)
    }

    /// [`Self::after_contraction_whole`] applied summand by summand to the
    /// denominator factors only. A summand is a product `N * D` of non-`den`
    /// factors `N` and `den` factors (or their powers) `D`; every pattern of
    /// the rewrites matches inside `D` only (a `prop`, a product of `prop`s
    /// or `topo`s), so the image of the summand is `N * whole(D)`. Normalized
    /// sums and products are canonical, so rebuilding the sum of these images
    /// gives the atom of the whole map. Summands whose other factors mention
    /// a `den`, `prop`, `edge` or `topo` (inside a function or a sum), or
    /// that have no denominator, take the whole map.
    fn after_contraction_by_denominators<'a>(&self, integrand: AtomView<'a>) -> Atom {
        let vk_prop = vakint::symbols::S.prop;
        let vk_edge = vakint_symbol!("edge");
        let vk_topo = vakint_symbol!("topo");
        let is_denominator = |factor: AtomView<'_>| match factor {
            AtomView::Fun(function) => function.get_symbol() == GS.den,
            AtomView::Pow(power) => matches!(
                power.get_base_exp().0,
                AtomView::Fun(function) if function.get_symbol() == GS.den
            ),
            _ => false,
        };
        if vakint::census::enabled() {
            let (summands, bytes) = self.rewritten_summands.get();
            self.rewritten_summands.set((
                summands + vakint::census::summands(integrand),
                bytes + integrand.get_byte_size(),
            ));
        }
        let mut cache = self.denominator_rewrites.borrow_mut();
        let mut denominators = Vec::new();
        let mut others = Vec::new();
        let mut rewrite = |term: AtomView<'a>| -> Atom {
            denominators.clear();
            others.clear();
            match term {
                AtomView::Mul(product) => {
                    for factor in product.iter() {
                        if is_denominator(factor) {
                            denominators.push(factor);
                        } else {
                            others.push(factor);
                        }
                    }
                }
                factor if is_denominator(factor) => denominators.push(factor),
                factor => others.push(factor),
            }
            if denominators.is_empty()
                || others.iter().any(|factor| {
                    factor.contains_symbol(GS.den)
                        || factor.contains_symbol(vk_prop)
                        || factor.contains_symbol(vk_edge)
                        || factor.contains_symbol(vk_topo)
                })
            {
                return self.after_contraction_whole(term.to_owned());
            }
            let key = match denominators[..] {
                [single] => single.to_owned(),
                _ => Atom::mul_many(denominators.iter().copied()),
            };
            let image = cache
                .entry(key)
                .or_insert_with_key(|key| self.after_contraction_whole(key.clone()));
            if others.is_empty() {
                return image.clone();
            }
            Atom::mul_many(
                others
                    .iter()
                    .copied()
                    .chain(std::iter::once(image.as_view())),
            )
        };
        match integrand {
            AtomView::Add(sum) => {
                let terms = sum.iter().map(&mut rewrite).collect::<Vec<_>>();
                Atom::add_many(terms.iter())
            }
            term => rewrite(term),
        }
    }

    /// [`Self::after_contraction`] grouped by topology: every summand
    /// `N * D` adds `N * rest` to the group of its topology, where
    /// `after_contraction_whole(D) = rest * topo(...)` (once per distinct
    /// `D`). The groups are the terms that
    /// `VakintExpression::try_from(after_contraction(integrand))` splits off
    /// (the coefficient of each `topo` in the canonical sum), without building
    /// and re-splitting that sum. Summands outside this form go to
    /// `groups.rest` as their whole-map image.
    fn group_after_contraction<'a>(&self, integrand: AtomView<'a>, groups: &mut TopologyGroups) {
        if vakint::census::enabled() {
            let (summands, bytes) = self.rewritten_summands.get();
            self.rewritten_summands.set((
                summands + vakint::census::summands(integrand),
                bytes + integrand.get_byte_size(),
            ));
        }
        let vk_prop = vakint::symbols::S.prop;
        let vk_edge = vakint_symbol!("edge");
        let vk_topo = vakint_symbol!("topo");
        let is_denominator = |factor: AtomView<'_>| match factor {
            AtomView::Fun(function) => function.get_symbol() == GS.den,
            AtomView::Pow(power) => matches!(
                power.get_base_exp().0,
                AtomView::Fun(function) if function.get_symbol() == GS.den
            ),
            _ => false,
        };
        let structural = |factor: AtomView<'_>| {
            factor.contains_symbol(GS.den)
                || factor.contains_symbol(vk_prop)
                || factor.contains_symbol(vk_edge)
                || factor.contains_symbol(vk_topo)
        };
        let mut cache = self.denominator_rewrites.borrow_mut();
        let mut images = self.topology_images.borrow_mut();
        let mut denominators = Vec::new();
        let mut others = Vec::new();
        let mut group = |term: AtomView<'a>| {
            denominators.clear();
            others.clear();
            match term {
                AtomView::Mul(product) => {
                    for factor in product.iter() {
                        if is_denominator(factor) {
                            denominators.push(factor);
                        } else {
                            others.push(factor);
                        }
                    }
                }
                factor if is_denominator(factor) => denominators.push(factor),
                factor => others.push(factor),
            }
            if denominators.is_empty() || others.iter().any(|factor| structural(*factor)) {
                groups
                    .rest
                    .push(self.after_contraction_whole(term.to_owned()));
                return;
            }
            let key = match denominators[..] {
                [single] => single.to_owned(),
                _ => Atom::mul_many(denominators.iter().copied()),
            };
            let split = images
                .entry(key.clone())
                .or_insert_with_key(|key| {
                    let image = cache
                        .entry(key.clone())
                        .or_insert_with_key(|key| self.after_contraction_whole(key.clone()))
                        .clone();
                    Self::split_topology_image(&image)
                })
                .clone();
            let Some((topology, rest)) = split else {
                let image = cache[&key].clone();
                groups.rest.push(Atom::mul_many(
                    others
                        .iter()
                        .copied()
                        .chain(std::iter::once(image.as_view())),
                ));
                return;
            };
            let numerator = if rest == Atom::num(1) {
                Atom::mul_many(others.iter().copied())
            } else {
                Atom::mul_many(
                    others
                        .iter()
                        .copied()
                        .chain(std::iter::once(rest.as_view())),
                )
            };
            groups
                .by_topology
                .entry(topology)
                .or_default()
                .push(numerator);
        };
        match integrand {
            AtomView::Add(sum) => sum.iter().for_each(&mut group),
            term => group(term),
        }
    }

    /// Counts: add the summands of an expanded piece.
    fn count_expanded(&self, piece: AtomView<'_>) {
        self.expanded_summands
            .set(self.expanded_summands.get() + vakint::census::summands(piece));
    }

    /// [`Self::streamed`] into topology groups ([`Self::group_after_contraction`]).
    fn streamed_grouped(
        &self,
        materialized: AtomView<'_>,
        limit: usize,
    ) -> Result<Option<TopologyGroups>> {
        let mut groups = TopologyGroups::default();
        let mut introduced = false;
        let outcome = streamed::expand_in_pieces(materialized, limit, &mut |piece| {
            self.count_expanded(piece.as_view());
            streamed::for_each_summand_chunk(piece.as_view(), limit, &mut |chunk| {
                let contracted = self.contract_metrics_if_any(chunk)?;
                if streamed::introduces_dummies(chunk, contracted.as_view()) {
                    introduced = true;
                    return Err(eyre!("a metric contraction introduced a dummy index"));
                }
                self.group_after_contraction(contracted.as_view(), &mut groups);
                Ok(())
            })
        });
        match outcome {
            Ok(()) => Ok(Some(groups)),
            Err(_) if introduced => Ok(None),
            Err(error) => Err(error),
        }
    }

    /// The whole map from the materialized integrand to the Vakint input, as
    /// one expression: the reference for [`Self::streamed`].
    fn whole(&self, materialized: AtomView<'_>) -> Result<Atom> {
        let expanded = index_guards::expand("integrand", materialized)?;
        let contracted = Self::contract_metrics(expanded.as_view())?;
        drop(expanded);
        Ok(self.after_contraction_whole(contracted))
    }

    /// [`Self::whole`] on pieces of the expansion of `materialized`, in
    /// chunks of summands, added up once at the end. Expansion, contraction
    /// and the rewrites act on every summand alone and are linear in its
    /// coefficient, and normalized sums are canonical, so this is the whole
    /// map. Returns `None` if a contraction introduces a dummy index.
    fn streamed(&self, materialized: AtomView<'_>, limit: usize) -> Result<Option<Atom>> {
        let mut accumulated = streamed::SumAccumulator::default();
        let mut introduced = false;
        let outcome = streamed::expand_in_pieces(materialized, limit, &mut |piece| {
            self.count_expanded(piece.as_view());
            streamed::for_each_summand_chunk(piece.as_view(), limit, &mut |chunk| {
                let contracted = self.contract_metrics_if_any(chunk)?;
                if streamed::introduces_dummies(chunk, contracted.as_view()) {
                    introduced = true;
                    return Err(eyre!("a metric contraction introduced a dummy index"));
                }
                accumulated.push(self.after_contraction(contracted));
                Ok(())
            })
        });
        match outcome {
            Ok(()) => Ok(Some(accumulated.finish())),
            Err(_) if introduced => Ok(None),
            Err(error) => Err(error),
        }
    }
}

pub(crate) fn to_vakint_integrand<
    'a,
    E: UVE,
    V,
    H,
    S: SubGraphLike + SubSetLike<Base = SuBitGraph>,
    SS: SubGraphLike,
>(
    integrand: impl IntoIntegrand<'a>,
    graph: &HedgeGraph<E, V, H>,
    reduced: &S,
    dependent_subgraph: &SS,
    settings: &VakintSettings,
    substitute_masses_to_m_uv: bool,
) -> Result<VakintExpression> {
    to_vakint_integrand_kept(
        integrand,
        graph,
        reduced,
        dependent_subgraph,
        settings,
        substitute_masses_to_m_uv,
        &[],
    )
}

/// [`to_vakint_integrand`] with the KEPT edge-momentum combinations of this
/// integrand (`Q(id, x___) -> Σ c Q(e, x___)`, applied before the momentum
/// routing of every term, factor by factor). They belong to the integrand
/// and travel as an argument (lane-r12gl thread-local audit; they were a
/// thread-local slot installed around the call).
#[debug_instrument]
#[allow(clippy::too_many_arguments)]
pub(crate) fn to_vakint_integrand_kept<
    'a,
    E: UVE,
    V,
    H,
    S: SubGraphLike + SubSetLike<Base = SuBitGraph>,
    SS: SubGraphLike,
>(
    integrand: impl IntoIntegrand<'a>,
    graph: &HedgeGraph<E, V, H>,
    reduced: &S,
    dependent_subgraph: &SS,
    settings: &VakintSettings,
    substitute_masses_to_m_uv: bool,
    combinations: &[Replacement],
) -> Result<VakintExpression> {
    let _stage = StageSpan::new("gamma.adaptor.to_vakint");
    let started = Instant::now();
    // Instrumentation (opt-in, see `counts`): sizes of this conversion and of
    // the outer Taylor product it expands. No value depends on them.
    let counting = counts::enabled();
    let taylor_shape = if counting {
        counts::take_taylor_shape()
    } else {
        None
    };
    let reduced_label = reduced.string_label();
    let dependent_subgraph_label = dependent_subgraph.string_label();
    let materialization_stage = StageSpan::new("gamma.adaptor.materialize_tensor");
    let integrand = integrand.into_integrand();
    let input_size = counting.then(|| {
        (
            vakint::census::summands(integrand.as_view()),
            integrand.as_view().get_byte_size(),
        )
    });
    let materialized = Integrated::materialize_tensor(&integrand)?;
    // An integrand passed by value is not needed any more.
    drop(integrand);
    let census_materialized_bytes = materialized.as_view().get_byte_size();
    let materialized_size = counting.then(|| {
        (
            vakint::census::summands(materialized.as_view()),
            streamed::expansion_estimate(materialized.as_view()),
        )
    });
    let materialization_seconds = started.elapsed().as_secs_f64();
    drop(materialization_stage);
    debug_tags!(#uv, #integrated, #vakint, #trace;
        stage = "to_vakint_integrand_after_undo_shorthands",
        reduced = %reduced_label,
        dependent_subgraph = %dependent_subgraph_label,
        substitute_masses_to_m_uv = substitute_masses_to_m_uv,
        log.integrand = materialized,
        "Vakint trace after undo shorthands"
    );

    let rewrites = TermRewrites::new(
        graph,
        reduced,
        dependent_subgraph,
        substitute_masses_to_m_uv,
    );
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);

    // A large integrand is expanded, contracted and rewritten in pieces, so
    // that neither its unmerged expansion nor a cooked copy, observation map
    // or contraction of the whole expansion is alive at once.
    let limit = streamed::piece_limit();
    // The summands are collected per topology directly
    // (`GAMMALOOP_ALGEBRA_LEGACY=topology_groups` builds and splits the whole
    // Vakint sum as before).
    let grouped_mode = !streamed::legacy("topology_groups") && !streamed::legacy("term_rewrites");
    let check_groups = grouped_mode && streamed::check("topology_groups");
    let check_reference = check_groups.then(|| materialized.clone());
    let mut grouped: Option<TopologyGroups> = None;
    // GAMMALOOP_STREAM_BY_ESTIMATE=1 (opt-in): also in pieces when the
    // estimated expansion reaches the limit (a small product of large sums);
    // the pieces add up to the same atom.
    let in_pieces = materialized.as_view().get_byte_size() >= limit
        || (streamed::stream_by_estimate()
            && match materialized_size {
                Some((_, (_, estimated_bytes))) => estimated_bytes >= limit as f64,
                None => streamed::expansion_size(materialized.as_view(), true) >= limit,
            });
    let streamed_input = if in_pieces {
        let expansion_stage = StageSpan::new("gamma.adaptor.expand");
        let streamed_input = if grouped_mode {
            grouped = rewrites.streamed_grouped(materialized.as_view(), limit)?;
            None
        } else {
            rewrites.streamed(materialized.as_view(), limit)?
        };
        drop(expansion_stage);
        if let Some(streamed_input) = &streamed_input
            && streamed::check_streamed(materialized.as_view())
        {
            let whole = rewrites.whole(materialized.as_view())?;
            streamed::report_check("to_vakint", materialized.as_view(), streamed_input, &whole);
        }
        streamed_input
    } else {
        None
    };
    let (vakint_input_atom, expansion_seconds, metric_seconds, topology_seconds) =
        if grouped.is_some() {
            drop(materialized);
            let seconds = started.elapsed().as_secs_f64() - materialization_seconds;
            (Atom::Zero, seconds, 0.0, 0.0)
        } else if let Some(streamed_input) = streamed_input {
            drop(materialized);
            let seconds = started.elapsed().as_secs_f64() - materialization_seconds;
            (streamed_input, seconds, 0.0, 0.0)
        } else {
            let expansion_started = Instant::now();
            let expansion_stage = StageSpan::new("gamma.adaptor.expand");
            let integrand_vakint = index_guards::expand("integrand", materialized.as_view())?;
            drop(materialized);
            rewrites.count_expanded(integrand_vakint.as_view());
            let expansion_seconds = expansion_started.elapsed().as_secs_f64();
            drop(expansion_stage);
            debug_tags!(#uv, #integrated, #vakint, #trace;
                stage = "to_vakint_integrand_after_den_strip_expand",
                reduced = %reduced_label,
                dependent_subgraph = %dependent_subgraph_label,
                log.integrand = integrand_vakint,
                "Vakint trace after denominator strip and expand"
            );

            let metrics_started = Instant::now();
            let metric_stage = StageSpan::new("gamma.adaptor.metric_contraction");
            streamed::dump("contract_metrics", integrand_vakint.as_view());
            let contracted =
                rewrites.contract_metrics_by_indexed_factors(integrand_vakint.as_view())?;
            drop(integrand_vakint);
            let integrand_vakint = contracted;
            let metric_seconds = metrics_started.elapsed().as_secs_f64();
            drop(metric_stage);
            debug_tags!(#uv, #integrated, #vakint, #trace;
                stage = "to_vakint_integrand_after_simplify_metrics",
                reduced = %reduced_label,
                dependent_subgraph = %dependent_subgraph_label,
                log.integrand = integrand_vakint,
                "Vakint trace after metric simplification"
            );

            let topology_started = Instant::now();
            let topology_stage = StageSpan::new("gamma.adaptor.propagator_topology");
            let vakint_input_atom = if grouped_mode {
                let mut groups = TopologyGroups::default();
                rewrites.group_after_contraction(integrand_vakint.as_view(), &mut groups);
                grouped = Some(groups);
                Atom::Zero
            } else if !streamed::legacy("term_rewrites") {
                rewrites.after_contraction(integrand_vakint)
            } else {
                let integrand_vakint = rewrites.denominators_to_propagators(integrand_vakint);
                debug_tags!(#uv, #integrated, #vakint, #trace;
                    stage = "to_vakint_integrand_after_den_to_prop",
                    reduced = %reduced_label,
                    dependent_subgraph = %dependent_subgraph_label,
                    log.integrand = integrand_vakint,
                    "Vakint trace after denominator-to-propagator conversion"
                );
                let integrand_vakint = rewrites.shrink_subgraph(integrand_vakint);
                debug_tags!(#uv, #integrated, #vakint, #trace;
                    stage = "to_vakint_integrand_after_shrink_subgraph",
                    reduced = %reduced_label,
                    dependent_subgraph = %dependent_subgraph_label,
                    log.integrand = integrand_vakint,
                    "Vakint trace after shrinking subgraph"
                );
                let integrand_vakint = TermRewrites::flip_and_fuse(integrand_vakint);
                debug_tags!(#uv, #integrated, #vakint, #trace;
                    stage = "to_vakint_integrand_after_flip_fuse",
                    reduced = %reduced_label,
                    dependent_subgraph = %dependent_subgraph_label,
                    log.integrand = integrand_vakint,
                    "Vakint trace after edge flip and fuse"
                );
                TermRewrites::wrap_topologies(&integrand_vakint)
            };
            let topology_seconds = topology_started.elapsed().as_secs_f64();
            drop(topology_stage);
            (
                vakint_input_atom,
                expansion_seconds,
                metric_seconds,
                topology_seconds,
            )
        };
    debug_tags!(#uv, #integrated, #vakint, #trace;
        stage = "to_vakint_integrand_before_split_terms",
        reduced = %reduced_label,
        dependent_subgraph = %dependent_subgraph_label,
        log.integrand = vakint_input_atom,
        "Vakint trace before split terms"
    );

    let census_input = vakint::census::enabled().then(|| {
        (
            vakint::census::summands(vakint_input_atom.as_view()),
            vakint_input_atom.as_view().get_byte_size(),
        )
    });
    let split_started = Instant::now();
    let split_stage = StageSpan::new("gamma.adaptor.split_terms");
    let mut a = if let Some(groups) = grouped {
        groups.into_expression()?
    } else {
        VakintExpression::try_from(vakint_input_atom)
            .wrap_err("could not split integrand into Vakint terms")?
    };
    if let Some(materialized) = check_reference {
        let reference = VakintExpression::try_from(rewrites.whole(materialized.as_view())?)
            .wrap_err("could not split integrand into Vakint terms")?;
        let sorted = |expression: &VakintExpression| {
            let mut terms = expression
                .0
                .iter()
                .map(|term| {
                    (
                        term.integral.clone(),
                        term.numerator.clone(),
                        term.vectors.clone(),
                    )
                })
                .collect::<Vec<_>>();
            terms.sort_by(|x, y| x.0.cmp(&y.0));
            terms
        };
        eprintln!(
            "STREAM_CHECK stage=topology_groups bytes={} terms={} equal={}",
            materialized.as_view().get_byte_size(),
            a.0.len(),
            sorted(&a) == sorted(&reference)
        );
    }
    let split_seconds = split_started.elapsed().as_secs_f64();
    drop(split_stage);
    let additional_normalization = parse!(&settings.additional_normalization);
    let (propagator_pattern, momentum_pattern, add_additional_args) = term_patterns();
    let mut graph_seconds = 0.0;
    let mut notation_images = HashMap::new();
    // The symbol renames do not depend on the term: one cache for all.
    let mut rename_images = HashMap::new();
    let mut routing_seconds = 0.0;
    let mut notation_seconds = 0.0;

    for (term_index, t) in a.0.iter_mut().enumerate() {
        debug_tags!(#uv, #integrated, #vakint, #inspect, #trace;
            stage = "to_vakint_integrand_term_initial",
            term_index = %term_index,
            reduced = %reduced_label,
            dependent_subgraph = %dependent_subgraph_label,
            log.integral = t.integral,
            log.numerator = t.numerator,
            "Starting integral"
        );

        let graph_started = Instant::now();
        let graph_stage = StageSpan::new("gamma.adaptor.rebuild_graph");
        let (graph, uncontracted_propagator_count, uncontracted_propagator_power_sum) =
            rebuilt_vacuum_graph(&t.integral, &propagator_pattern);
        let new_integral = rebuilt_propagators(&graph);

        // println!("{}->{}", t.integral, new_integral);
        t.integral = function!(vakint::symbols::S.topo, new_integral);
        let nloops = graph.cyclotomatic_number(&graph.full_filter());
        let contracted_propagator_count =
            graph.iter_edges().filter(|(p, _, _)| p.is_paired()).count();
        let contracted_propagator_power_sum = graph
            .iter_edges()
            .filter_map(|(p, _, e)| p.is_paired().then_some(e.data.power))
            .sum::<i32>();
        graph_seconds += graph_started.elapsed().as_secs_f64();
        drop(graph_stage);
        debug_tags!(#uv, #integrated, #vakint, #trace;
            stage = "to_vakint_integrand_term_after_graph_rebuild",
            term_index = %term_index,
            reduced = %reduced_label,
            dependent_subgraph = %dependent_subgraph_label,
            nloops = nloops,
            uncontracted_propagator_count = uncontracted_propagator_count,
            uncontracted_propagator_power_sum = uncontracted_propagator_power_sum,
            contracted_propagator_count = contracted_propagator_count,
            contracted_propagator_power_sum = contracted_propagator_power_sum,
            log.integral = t.integral,
            log.numerator = t.numerator,
            "Vakint trace"
        );

        let routing_started = Instant::now();
        let routing_stage = StageSpan::new("gamma.adaptor.momentum_routing");
        let (system, momentum_variables) = momentum_system(&graph, &momentum_pattern);

        let momentum_solution =
            VakintMomentumSolution::solve(&system, &momentum_variables, &add_additional_args)
                .wrap_err("could not solve momentum system for Vakint integrand")?;
        t.numerator = if combinations.is_empty() {
            map_factors_switched(
                "momentum_routing",
                &t.numerator,
                &mut std::collections::HashMap::new(),
                &|factor| {
                    crate::uv::rstar::linearize_momenta(
                        factor.replace_multiple(&momentum_solution.replacements),
                    )
                },
            )
        } else {
            map_factors_cached(
                t.numerator.as_view(),
                &mut std::collections::HashMap::new(),
                &|factor| {
                    crate::uv::rstar::linearize_momenta(
                        factor
                            .replace_multiple(combinations)
                            .replace_multiple(&momentum_solution.replacements),
                    )
                },
            )
        };
        t.integral = momentum_solution.rewrite_integral(&t.integral, &add_additional_args);
        momentum_solution.ensure_free_variables_eliminated(
            term_index,
            "integral",
            &t.integral,
            &add_additional_args,
        )?;
        routing_seconds += routing_started.elapsed().as_secs_f64();
        drop(routing_stage);
        debug_tags!(#uv, #integrated, #vakint, #trace;
            stage = "to_vakint_integrand_term_after_momentum_solve",
            term_index = %term_index,
            reduced = %reduced_label,
            dependent_subgraph = %dependent_subgraph_label,
            log.integral = t.integral,
            log.numerator = t.numerator,
            "Vakint trace"
        );

        // debug!(
        //     "Graph from vakint expression:\n{}\n{}",
        //     graph.dot_lmb_of(&graph.full_filter(), &graph.lmb()),
        //     term
        // );

        let notation_started = Instant::now();
        let notation_stage = StageSpan::new("gamma.adaptor.tensor_notation");
        t.numerator *= additional_normalization.clone().pow(nloops);
        debug_tags!(#uv, #integrated, #vakint, #trace;
            stage = "to_vakint_integrand_term_after_loop_normalization",
            term_index = %term_index,
            reduced = %reduced_label,
            dependent_subgraph = %dependent_subgraph_label,
            nloops = nloops,
            log.additional_normalization = additional_normalization,
            log.numerator = t.numerator,
            "Vakint trace after loop normalization"
        );

        // Vakint needs explicit tensor indices; only translate metric shorthands
        // to dot notation here, without reintroducing Schoonschip rank-1 factors.
        // Routing and loop normalization precede this one authoritative pass;
        // neither needs an intermediate cook/infer/to_dots/uncook cycle.
        streamed::dump("notation", t.numerator.as_view());
        let notation_whole = |numerator: AtomView<'_>| -> Result<Atom> {
            let notation =
                SymbolicTensor::infer_indexed(cooking.try_cook(numerator)?)?.to_dots()?;
            Ok(cooking.uncook(notation.expression().as_view()))
        };
        // Once per distinct product of indexed factors rather than one tensor
        // network of the whole numerator (`streamed::map_indexed_factors`).
        // `GAMMALOOP_ALGEBRA_LEGACY=dot_notation` restores the whole pass.
        let notated = if streamed::legacy("dot_notation") {
            notation_whole(t.numerator.as_view())?
        } else {
            let mapped = streamed::map_indexed_factors(
                t.numerator.as_view(),
                &mut notation_images,
                &notation_whole,
            )?;
            let notated = match mapped {
                Some(notated) => notated,
                None => notation_whole(t.numerator.as_view())?,
            };
            if streamed::check("dot_notation") {
                let whole = notation_whole(t.numerator.as_view())?;
                streamed::report_check("dot_notation", t.numerator.as_view(), &notated, &whole);
            }
            notated
        };
        t.numerator = notated;
        debug_tags!(#uv, #integrated, #vakint, #trace;
            stage = "to_vakint_integrand_term_after_metric_shorthand_to_dot",
            term_index = %term_index,
            reduced = %reduced_label,
            dependent_subgraph = %dependent_subgraph_label,
            log.integral = t.integral,
            log.numerator = t.numerator,
            "Vakint trace"
        );
        t.integral = vakint_integral_rename(&t.integral);
        t.numerator = map_factors_switched(
            "vakint_symbols",
            &t.numerator,
            &mut rename_images,
            &vakint_rename,
        );
        notation_seconds += notation_started.elapsed().as_secs_f64();
        drop(notation_stage);
        debug_tags!(#uv, #integrated, #vakint, #trace;
            stage = "to_vakint_integrand_term_after_vakint_symbols",
            term_index = %term_index,
            reduced = %reduced_label,
            dependent_subgraph = %dependent_subgraph_label,
            log.integral = t.integral,
            log.numerator = t.numerator,
            "Vakint trace"
        );
    }

    let call_counts = counting.then(|| {
        let topology_summands =
            a.0.iter()
                .map(|t| vakint::census::summands(t.numerator.as_view()))
                .collect::<Vec<_>>();
        let (input_summands, input_bytes) = input_size.unwrap_or_default();
        let (materialized_summands, (estimated_summands, estimated_bytes)) =
            materialized_size.unwrap_or_default();
        serde_json::json!({
            "call": counts::next_call(),
            "reduced": &reduced_label,
            "input_summands": input_summands,
            "input_bytes": input_bytes,
            "materialized_summands": materialized_summands,
            "materialized_bytes": census_materialized_bytes,
            "estimated_expanded_summands": estimated_summands,
            "estimated_expanded_bytes": estimated_bytes,
            "expanded_summands": rewrites.expanded_summands.get(),
            "in_pieces": in_pieces,
            "terms": a.0.len(),
            "output_summands": topology_summands.iter().sum::<usize>(),
            "output_bytes": a
                .0
                .iter()
                .map(|t| t.numerator.as_view().get_byte_size())
                .sum::<usize>(),
            "topology_summands": topology_summands,
            "seconds": started.elapsed().as_secs_f64(),
            "taylor": taylor_shape,
        })
    });
    if let Some((output_summands, output_bytes)) = census_input {
        let (rewritten_summands, rewritten_bytes) = rewrites.rewritten_summands.get();
        let numerator_summands =
            a.0.iter()
                .map(|t| vakint::census::summands(t.numerator.as_view()))
                .sum::<usize>();
        let numerator_bytes =
            a.0.iter()
                .map(|t| t.numerator.as_view().get_byte_size())
                .sum::<usize>();
        let max_numerator_summands =
            a.0.iter()
                .map(|t| vakint::census::summands(t.numerator.as_view()))
                .max()
                .unwrap_or(0);
        vakint::census::record(
            "to_vakint",
            serde_json::json!({
                "materialized_bytes": census_materialized_bytes,
                "rewritten_summands": rewritten_summands,
                "rewritten_bytes": rewritten_bytes,
                "distinct_denominator_products": rewrites.denominator_rewrites.borrow().len(),
                "distinct_indexed_products": rewrites.contraction_images.borrow().len(),
                "distinct_notation_products": notation_images.len(),
                "output_summands": output_summands,
                "output_bytes": output_bytes,
                "terms": a.0.len(),
                "numerator_summands": numerator_summands,
                "max_numerator_summands": max_numerator_summands,
                "numerator_bytes": numerator_bytes,
                "seconds": started.elapsed().as_secs_f64(),
                "materialization_seconds": materialization_seconds,
                "expansion_seconds": expansion_seconds,
                "metric_seconds": metric_seconds,
                "topology_seconds": topology_seconds,
                "split_seconds": split_seconds,
                "routing_seconds": routing_seconds,
                "notation_seconds": notation_seconds,
                "counts": call_counts,
            }),
        );
    }
    if let Some(call_counts) = &call_counts {
        counts::publish(call_counts);
    }
    tracing::info!(
        uv = true,
        integrated = true,
        rstar = true,
        vakint = true,
        timing = true,
        stage = "to_vakint_integrand_detail",
        terms = a.0.len(),
        materialization_seconds,
        expansion_seconds,
        metric_seconds,
        topology_seconds,
        split_seconds,
        graph_seconds,
        routing_seconds,
        notation_seconds,
        seconds = started.elapsed().as_secs_f64(),
        "Converted integrand to Vakint"
    );

    Ok(a)
}

/// The propagator pattern `prop(a_, edge(i_, j_), c_, d_, e_)`, the edge
/// momentum variable pattern `Q(a_)` and the replacements that give a
/// momentum variable its additional (slot) arguments, of the per-term
/// rebuild of [`to_vakint_integrand`].
fn term_patterns() -> (Pattern, Pattern, [Replacement; 2]) {
    let propagator_pattern = function!(
        vakint::symbols::S.prop,
        W_.a_,
        function!(vakint::symbols::S.edge, W_.i_, W_.j_),
        W_.c_,
        W_.d_,
        W_.e_
    )
    .to_pattern();
    let momentum_pattern = function!(GS.emr_mom, W_.a_).to_pattern();
    let add_additional_args = [
        Replacement::new(
            function!(GS.emr_mom, W_.i_).to_pattern(),
            function!(GS.emr_mom, W_.i_, W_.a___),
        )
        .allow_new_wildcards_on_rhs(true),
        Replacement::new(
            function!(GS.loop_mom, W_.i_).to_pattern(),
            function!(GS.loop_mom, W_.i_, W_.a___),
        )
        .allow_new_wildcards_on_rhs(true),
    ];
    (propagator_pattern, momentum_pattern, add_additional_args)
}

/// A propagator of the per-term graph rebuild ([`rebuilt_vacuum_graph`]).
struct ContractibleEdge {
    mom: Atom,
    mass: Atom,
    power: i32,
}

/// The graph of the propagators `prop(<id>, edge(<node_source>,<node_sink>),
/// <mom>, <mass>, <power>)` of one Vakint term's integral, with every
/// same-mass two-bond merged into one line (powers added) and the first node
/// of every connected component identified; and the paired propagator count
/// and power sum before the merge. Extracted from [`to_vakint_integrand`].
fn rebuilt_vacuum_graph(
    integral: &Atom,
    propagator_pattern: &Pattern,
) -> (HedgeGraph<ContractibleEdge, ()>, usize, i32) {
    let mut graph = HedgeGraphBuilder::new();
    //prop(<id>, edge(<node_source>,<node_sink>), <mom>, <mass>, <power>)
    let mut nodemap = HashMap::new();

    for m in integral.pattern_match(propagator_pattern, None, None) {
        let i: usize = m[&W_.i_].as_view().try_into().unwrap();
        let j: usize = m[&W_.j_].as_view().try_into().unwrap();
        nodemap.entry(i).or_insert_with(|| graph.add_node(()));
        nodemap.entry(j).or_insert_with(|| graph.add_node(()));

        graph.add_edge(
            nodemap[&i],
            nodemap[&j],
            ContractibleEdge {
                mom: m[&W_.c_].clone(),
                mass: m[&W_.d_].clone(),
                power: m[&W_.e_].as_view().try_into().unwrap(),
            },
            false,
        );
    }

    let mut graph: HedgeGraph<ContractibleEdge, ()> = graph.build();
    let uncontracted_propagator_count =
        graph.iter_edges().filter(|(p, _, _)| p.is_paired()).count();
    let uncontracted_propagator_power_sum = graph
        .iter_edges()
        .filter_map(|(p, _, e)| p.is_paired().then_some(e.data.power))
        .sum::<i32>();

    while let Some(same_mass_two_bond) = graph.a_bond(&|c| {
        let mut count = 0;
        let mut mass = None;
        for (_, _, d) in graph.iter_edges_of(c) {
            count += 1;

            if let Some(m) = &mass
                && m != &d.data.mass
            {
                return false;
            } else {
                mass = Some(d.data.mass.clone());
            }
            if count > 2 {
                return false;
            }
        }
        count == 2
    }) {
        let mut iter = same_mass_two_bond.included_iter();
        let first = graph[&iter.next().unwrap()];
        let second = graph[&iter.next().unwrap()];
        graph[first].power += graph[second].power;
        let mut to_contract: SuBitGraph = graph.empty_subgraph();
        to_contract.add(graph[&second].1);
        graph.contract_subgraph(&to_contract, ());
    }
    let mut nodes_to_merge = vec![];

    for c in graph.connected_components(&graph.full_filter()) {
        let Some((nid, _, _)) = graph.iter_nodes_of(&c).next() else {
            continue;
        };
        nodes_to_merge.push(nid);
    }

    if !nodes_to_merge.is_empty() {
        graph.identify_nodes(&nodes_to_merge, ());
    }

    graph.forget_identification_history();
    debug_tags!(#uv, #integrated, #vakint, #graph, #dump;
        log.graph = %graph.base_dot(),
        "Graph"
    );
    (
        graph,
        uncontracted_propagator_count,
        uncontracted_propagator_power_sum,
    )
}

/// The product of the propagators of a rebuilt graph: 1-based ids, the mass
/// squared (with `m_uv_expansion` -> `m_uv_vacuum`).
fn rebuilt_propagators(graph: &HedgeGraph<ContractibleEdge, ()>) -> Atom {
    let mut new_integral: Atom = 1.into();
    for (p, eid, e) in graph.iter_edges() {
        let HedgePair::Paired { source, sink } = p else {
            continue;
        };
        new_integral *= function!(
            vakint::symbols::S.prop,
            eid.0 + 1, //vakint propagator ids are 1-indexed
            function!(
                vakint::symbols::S.edge,
                graph.node_id(source).0,
                graph.node_id(sink).0
            ),
            &e.data.mom,
            &e.data
                .mass
                .pow(2)
                .replace(GS.m_uv_expansion)
                .with(GS.m_uv_vacuum),
            e.data.power
        )
    }
    new_integral
}

/// The momentum conservation system of a rebuilt graph (every line momentum
/// minus its loop momentum in the graph's basis) and its edge momentum
/// variables, in order of appearance.
fn momentum_system(
    graph: &HedgeGraph<ContractibleEdge, ()>,
    momentum_pattern: &Pattern,
) -> (Vec<Atom>, Vec<Atom>) {
    let mut system = vec![];
    let mut momentum_variables = vec![];
    let lmb = graph.lmb();
    for (p, e, ed) in graph.iter_edges() {
        if p.is_paired() {
            // println!("{e}");
            let loop_expr = lmb.loop_atom::<Atom>(e, GS.loop_mom, &[], false);

            ed.data
                .mom
                .pattern_match(momentum_pattern, None, None)
                .for_each(|m| {
                    let var = momentum_pattern.replace_wildcards(&m).unwrap();
                    if !momentum_variables.iter().any(|existing| existing == &var) {
                        momentum_variables.push(var);
                    }
                });

            // println!("{loop_expr}");

            // println!("{external_expr}");
            let is_zero = &ed.data.mom - loop_expr;
            // println!("Momentum check for edge {}: {}", e, is_zero);
            system.push(is_zero);
        }
    }
    (system, momentum_variables)
}

/// The final rename of a Vakint term's integral: loop momenta `K` -> `k`,
/// edge momenta `Q` -> `p` (vakint symbols).
pub(crate) fn vakint_integral_rename(integral: &Atom) -> Atom {
    integral
        .replace(function!(GS.loop_mom, W_.x___))
        .with(function!(vakint::symbols::S.k, W_.x___))
        .replace(function!(GS.emr_mom, W_.x___))
        .with(function!(vakint::symbols::S.p, W_.x___))
}

/// The final rename of a Vakint term's numerator: loop momenta `K` -> `k`,
/// edge momenta `Q` -> `p`, `d`-dimensional dot products and metrics to
/// vakint's `dot` and `g`.
pub(crate) fn vakint_rename(numerator: AtomView<'_>) -> Atom {
    numerator
        .replace(function!(GS.loop_mom, W_.x___))
        .with(function!(vakint::symbols::S.k, W_.x___))
        .replace(function!(GS.emr_mom, W_.x___))
        .with(function!(vakint::symbols::S.p, W_.x___))
        .replace(function!(
            SPENSO_TAG.dot,
            function!(W_.a_, W_.a___, Minkowski {}.new_rep(GS.dim).to_symbolic([])),
            function!(W_.b_, W_.b___, Minkowski {}.new_rep(GS.dim).to_symbolic([]))
        ))
        .with(vakint::symbols::S.dot(function!(W_.a_, W_.a___), function!(W_.b_, W_.b___)))
        .replace(function!(
            ETS.metric,
            Minkowski {}.to_symbolic([W_.a__]),
            Minkowski {}.to_symbolic([W_.b__])
        ))
        .with(function!(
            vakint::symbols::S.metric,
            Minkowski {}.to_symbolic([W_.a__]),
            Minkowski {}.to_symbolic([W_.b__])
        ))
}

/// The vacuum frame of one topology key: the per-term rebuild of
/// [`to_vakint_integrand`] without a numerator (the remainder boundary).
pub(crate) struct TermFrame {
    /// The term's integral exactly as [`to_vakint_integrand`] leaves it:
    /// rebuilt (two-bonds merged), routed by the momentum solution and in
    /// vakint symbols (`VakintTerm.integral`).
    pub(crate) integral: Atom,
    /// The loop count of the rebuilt graph (the power of the additional
    /// normalisation).
    pub(crate) nloops: usize,
    solution: VakintMomentumSolution,
}

impl TermFrame {
    /// The image of the edge momentum `Q(edge)` (without a slot) under the
    /// frame's momentum solution, in the vacuum loop momenta `k(l)` of
    /// [`Self::integral`]; `None` when the solution does not determine it.
    pub(crate) fn loop_image(&self, edge: usize) -> Option<Atom> {
        let momentum = function!(GS.emr_mom, edge);
        if self.solution.free_variables.contains(&momentum) {
            return None;
        }
        let image = momentum.replace_multiple(&self.solution.replacements);
        (image != momentum).then(|| vakint_integral_rename(&image))
    }
}

/// [`TermFrame`] of the topology key `topology` (`topo(prop(..))`, the key
/// [`TermRewrites::denominator_image`] returns).
pub(crate) fn term_frame(topology: &Atom) -> Result<TermFrame> {
    let (propagator_pattern, momentum_pattern, add_additional_args) = term_patterns();
    let (graph, _, _) = rebuilt_vacuum_graph(topology, &propagator_pattern);
    let integral = function!(vakint::symbols::S.topo, rebuilt_propagators(&graph));
    let nloops = graph.cyclotomatic_number(&graph.full_filter());
    let (system, variables) = momentum_system(&graph, &momentum_pattern);
    let solution = VakintMomentumSolution::solve(&system, &variables, &add_additional_args)
        .wrap_err("could not solve momentum system for Vakint integrand")?;
    let integral = solution.rewrite_integral(&integral, &add_additional_args);
    solution.ensure_free_variables_eliminated(0, "integral", &integral, &add_additional_args)?;
    Ok(TermFrame {
        integral: vakint_integral_rename(&integral),
        nloops,
        solution,
    })
}

struct VakintMomentumSolution {
    replacements: Vec<Replacement>,
    free_variables: Vec<Atom>,
}

impl VakintMomentumSolution {
    fn solve(
        system: &[Atom],
        variables: &[Atom],
        add_additional_args: &[Replacement],
    ) -> Result<Self> {
        if variables.is_empty() {
            return Ok(Self {
                replacements: vec![],
                free_variables: vec![],
            });
        }
        if system.is_empty() {
            return Ok(Self {
                replacements: vec![],
                free_variables: variables.to_vec(),
            });
        }

        // Momentum routing is linear, but a subgraph can leave coordinates
        // free. Preserve those explicitly without discarding native guards.
        Atom::system_to_matrix::<u8, _, _>(system, variables)?;
        let solutions = Atom::solve(system).wrt_with_exponent::<u8, _>(variables)?;
        if solutions.coverage() != SolveCoverage::Complete
            || !solutions.coverage_guard().is_empty()
            || solutions.len() != 1
            || solutions[0].is_conditional()
        {
            return Err(eyre!(
                "momentum routing requires one complete unconditional solution family: {solutions:?}"
            ));
        }
        let branch = &solutions[0];
        let solution = branch
            .coordinate_order()
            .map(|variable| {
                branch
                    .get(variable)
                    .cloned()
                    .unwrap_or_else(|| variable.to_atom())
            })
            .collect::<Vec<_>>();
        Ok(Self::from_solution(
            &solution,
            variables,
            add_additional_args,
        ))
    }

    fn from_solution(
        solution: &[Atom],
        variables: &[Atom],
        add_additional_args: &[Replacement],
    ) -> Self {
        debug_assert_eq!(solution.len(), variables.len());
        let mut replacements = vec![];
        let mut free_variables = vec![];

        for index in (0..variables.len()).rev() {
            let replacement = &solution[index];
            let variable = &variables[index];
            let replacement = replacement.replace_multiple(&replacements);
            if replacement == variable {
                free_variables.push(variable.clone());
            } else {
                replacements.push(Replacement::new(
                    variable.replace_multiple(add_additional_args).to_pattern(),
                    replacement
                        .replace_multiple(add_additional_args)
                        .to_pattern(),
                ));
            }
        }

        Self {
            replacements,
            free_variables,
        }
    }

    fn ensure_free_variables_eliminated(
        &self,
        term_index: usize,
        expression_kind: &str,
        expression: &Atom,
        add_additional_args: &[Replacement],
    ) -> Result<()> {
        self.ensure_variables_eliminated(
            term_index,
            expression_kind,
            expression,
            self.free_variables.iter(),
            add_additional_args,
        )
    }

    fn ensure_variables_eliminated<'a>(
        &self,
        term_index: usize,
        expression_kind: &str,
        expression: &Atom,
        variables: impl IntoIterator<Item = &'a Atom>,
        add_additional_args: &[Replacement],
    ) -> Result<()> {
        for variable in variables {
            let bare_pattern = variable.to_pattern();
            let indexed_pattern = variable.replace_multiple(add_additional_args).to_pattern();
            if expression
                .pattern_match(&bare_pattern, None, None)
                .next()
                .is_some()
                || expression
                    .pattern_match(&indexed_pattern, None, None)
                    .next()
                    .is_some()
            {
                return Err(eyre!(
                    "Underdetermined Vakint momentum solve left free variable {} in {} of term {}",
                    variable,
                    expression_kind,
                    term_index
                ));
            }
        }
        Ok(())
    }

    fn rewrite_integral(&self, integral: &Atom, add_additional_args: &[Replacement]) -> Atom {
        let free_variable_zero_replacements =
            self.free_variable_zero_replacements(add_additional_args);
        Self::normalize_topology_momenta(
            integral
                .replace_multiple(&self.replacements)
                .replace_multiple(&free_variable_zero_replacements),
        )
    }

    fn free_variable_zero_replacements(
        &self,
        add_additional_args: &[Replacement],
    ) -> Vec<Replacement> {
        let mut replacements = Vec::with_capacity(2 * self.free_variables.len());
        for variable in &self.free_variables {
            replacements.push(Replacement::new(variable.to_pattern(), Atom::Zero));
            let indexed_variable = variable.replace_multiple(add_additional_args);
            if indexed_variable != *variable {
                replacements.push(Replacement::new(indexed_variable.to_pattern(), Atom::Zero));
            }
        }
        replacements
    }

    fn normalize_topology_momenta(expression: Atom) -> Atom {
        if !expression
            .replace(function!(vakint::symbols::S.topo, W_.x_))
            .matches()
        {
            return expression;
        }

        expression
            .replace(function!(
                vakint::symbols::S.prop,
                W_.edgeid_,
                W_.x_,
                W_.mom_,
                W_.mass_,
                W_.prop_
            ))
            .with_map(|matches| {
                function!(
                    vakint::symbols::S.prop,
                    matches.get(W_.edgeid_).unwrap().to_atom(),
                    matches.get(W_.x_).unwrap().to_atom(),
                    matches.get(W_.mom_).unwrap().to_atom().expand(),
                    matches.get(W_.mass_).unwrap().to_atom(),
                    matches.get(W_.prop_).unwrap().to_atom()
                )
            })
    }
}

#[cfg(test)]
mod tests {
    /// The integration route is a pure decision (no process-global switch or
    /// counter): the memo wins whenever it can serve the expression, then the
    /// separated calls, then one call.
    #[test]
    fn integration_route_is_a_pure_decision() {
        use super::IntegrationRoute;
        assert_eq!(IntegrationRoute::choose(true, true), IntegrationRoute::Memoised);
        assert_eq!(IntegrationRoute::choose(true, false), IntegrationRoute::Memoised);
        assert_eq!(IntegrationRoute::choose(false, true), IntegrationRoute::TermByTerm);
        assert_eq!(IntegrationRoute::choose(false, false), IntegrationRoute::WholeExpression);
    }

    use crate::{
        finalized_runtime_dot, graph::parse::IntoFinalizedRuntimeGraph,
        initialisation::test_initialise,
    };
    use idenso::representations::Bispinor;
    use linnet::half_edge::involution::EdgeIndex;
    use spenso::structure::slot::{DummyAind, ParseableAind};

    use super::*;

    #[test]
    fn vakint_bridge_contracts_disconnected_children_separately() -> Result<()> {
        test_initialise()?;
        let scalar: crate::graph::Graph = finalized_runtime_dot!(
            digraph G {
                graph [projector=1];
                node [num=1];
                A -> A [particle="scalar_1" num=1 id=0 lmb_id=0
                    source="{ufo_order:0}" sink="{ufo_order:1}"];
            }, "scalars"
        )?;
        let edge_data = scalar.underlying[EdgeIndex(0)].clone();
        // A three-loop parent with two disjoint bubble children. Contracting
        // both bubbles leaves one cycle; identifying their distinct vertices
        // with each other incorrectly turns the connector into another loop.
        let endpoints = [
            (0, 5),
            (0, 6),
            (1, 3),
            (1, 5),
            (1, 5),
            (2, 3),
            (2, 3),
            (2, 4),
            (4, 6),
        ];
        for reverse_order in [false, true] {
            for reverse_edges in [false, true] {
                let mut builder = HedgeGraphBuilder::new();
                let mut nodes = (0..7).map(|_| builder.add_node(())).collect::<Vec<_>>();
                let mut ordered_edges = endpoints.into_iter().enumerate().collect::<Vec<_>>();
                if reverse_order {
                    nodes.reverse();
                    ordered_edges.rotate_left(3);
                }
                let mut edge_ids = [0; 9];
                for (edge, (original, (mut source, mut sink))) in
                    ordered_edges.into_iter().enumerate()
                {
                    edge_ids[original] = edge;
                    if reverse_edges {
                        std::mem::swap(&mut source, &mut sink);
                    }
                    builder.add_edge(nodes[source], nodes[sink], edge_data.clone(), false);
                }
                let graph: HedgeGraph<crate::graph::Edge, ()> = builder.build();
                let mut children: SuBitGraph = graph.empty_subgraph();
                for edge in [3, 4, 5, 6] {
                    children.add(graph[&EdgeIndex(edge_ids[edge])].1);
                }
                assert_eq!(graph.connected_components(&children).len(), 2);
                let momentum = function!(GS.emr_mom, 3);
                for substitute_masses in [true, false] {
                    // Distinct masses prevent equal-denominator fusion from hiding
                    // the spurious loop created by a global child contraction.
                    let mut input = Atom::one();
                    let mut expected = Atom::one();
                    let loop_momentum = function!(vakint::symbols::S.k, 0);
                    for (edge, sign, power) in
                        [(0, 1, 1), (1, -1, 2), (2, 1, 3), (7, 1, 1), (8, 1, 2)]
                    {
                        let sign = if reverse_edges { -sign } else { sign };
                        let mass = Atom::num(edge + 1);
                        input /=
                            function!(GS.den, edge_ids[edge], Atom::num(sign) * &momentum, &mass)
                                .pow(power);
                        let mass_squared = if substitute_masses {
                            Atom::var(GS.m_uv_vacuum).pow(2)
                        } else {
                            mass.pow(2)
                        };
                        expected /=
                            (function!(vakint::symbols::S.dot, &loop_momentum, &loop_momentum)
                                - mass_squared)
                                .pow(power);
                    }
                    let converted = to_vakint_integrand(
                        &input,
                        &graph,
                        &graph.full_filter(),
                        &children,
                        &VakintSettings {
                            additional_normalization: "1".into(),
                            ..Default::default()
                        },
                        substitute_masses,
                    )
                    .wrap_err_with(|| {
                        format!(
                            "reversed order: {reverse_order}, reversed edges: {reverse_edges}, \
                         mass substitution: {substitute_masses}"
                        )
                    })?;
                    let actual = Atom::from(converted)
                        .replace(function!(vakint::symbols::S.topo, W_.x_))
                        .with(W_.x_)
                        .replace(function!(
                            vakint::symbols::S.prop,
                            W_.a_,
                            W_.b_,
                            W_.mom_,
                            W_.mass_,
                            W_.e_
                        ))
                        .with(
                            (function!(vakint::symbols::S.dot, W_.mom_, W_.mom_)
                                - Atom::var(W_.mass_))
                            .pow(-Atom::var(W_.e_)),
                        );
                    assert!(
                        (actual - expected).expand().is_zero(),
                        "the quotient must retain one loop and all five propagator powers"
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn vakint_bridge_routes_tensor_numerators_once_across_propagator_powers() -> Result<()> {
        test_initialise()?;
        let graph: crate::graph::Graph = finalized_runtime_dot!(
            digraph G {
                graph [projector=1];
                node [num=1];
                A -> A [particle="scalar_1" num=1 id=0 lmb_id=0
                    source="{ufo_order:0}" sink="{ufo_order:1}"];
            }, "scalars"
        )?;
        let mink = Minkowski {}.new_rep(GS.dim).to_symbolic([]);
        let mixed = function!(
            ETS.metric,
            function!(GS.emr_mom, 0, &mink),
            function!(GS.emr_mom, 7, &mink)
        );
        let denominator = function!(GS.den, 0, function!(GS.emr_mom, 0), 2);
        let input = &mixed / &denominator + mixed.pow(2) / denominator.pow(3);
        let converted = to_vakint_integrand(
            &input,
            &graph.underlying,
            &graph.full_filter(),
            &graph.empty_subgraph::<SuBitGraph>(),
            &VakintSettings {
                additional_normalization: "z".into(),
                ..Default::default()
            },
            false,
        )?;
        let actual = Atom::from(converted)
            .replace(function!(vakint::symbols::S.topo, W_.x_))
            .with(W_.x_)
            .replace(function!(
                vakint::symbols::S.prop,
                W_.a_,
                W_.b_,
                W_.mom_,
                W_.mass_,
                W_.e_
            ))
            .with(
                (function!(vakint::symbols::S.dot, W_.mom_, W_.mom_) - Atom::var(W_.mass_))
                    .pow(-Atom::var(W_.e_)),
            );
        let loop_momentum = function!(vakint::symbols::S.k, 0);
        let mixed = function!(
            vakint::symbols::S.dot,
            &loop_momentum,
            function!(vakint::symbols::S.p, 7)
        );
        let denominator =
            function!(vakint::symbols::S.dot, &loop_momentum, &loop_momentum) - Atom::num(4);
        let expected = parse!("z") * (&mixed / &denominator + mixed.pow(2) / denominator.pow(3));
        assert!((actual - expected).expand().is_zero());
        Ok(())
    }

    #[test]
    fn vakint_bridge_materializes_zero_color_chains_before_parsing_sums() -> Result<()> {
        test_initialise()?;
        let graph: crate::graph::Graph = finalized_runtime_dot!(
            digraph G {
                graph [projector=1];
                node [num=1];
                A -> A [particle="scalar_1" num=1 id=0 lmb_id=0
                    source="{ufo_order:0}" sink="{ufo_order:1}"];
            }, "scalars"
        )?;
        // The last generator is f(a,b,b), so both apparent tensor summands
        // vanish. Legacy parsing used to compare their exposed interfaces
        // before opening the chain and discovering that zero.
        let chain = parse!(
            "spenso::chain(spenso::coad(8,hedge(0,1)),spenso::coad(8,hedge(11,1)),spenso::f(spenso::in,spenso::out,spenso::coad(8,hedge(1,1))),spenso::f(spenso::in,spenso::out,spenso::coad(8,hedge(11,1))))"
        );
        let mink = Minkowski {}.new_rep(GS.dim);
        let metric = function!(
            ETS.metric,
            mink.to_symbolic([Aind::Hedge(0, 1).to_atom()]),
            mink.to_symbolic([Aind::Hedge(1, 1).to_atom()])
        );
        let momentum = function!(GS.emr_mom, 0);
        let vector = function!(GS.emr_mom, 0, mink.to_symbolic([]));
        let denominator = function!(
            GS.den,
            0,
            momentum,
            Atom::var(GS.m_uv_expansion).pow(2),
            mink.inner_product(&vector, &vector) - Atom::var(GS.m_uv_vacuum).pow(2)
        );
        let integrand = (Atom::i()
            * chain
            * metric
            * (denominator.pow(-1) - Atom::var(GS.m_uv_expansion).pow(2) / denominator.pow(2)))
        .expand();
        assert!(!integrand.is_zero());
        let result = to_vakint_integrand(
            &integrand,
            &graph.underlying,
            &graph.full_filter(),
            &graph.empty_subgraph::<SuBitGraph>(),
            &VakintSettings::default(),
            false,
        )?;
        assert!(result.0.iter().all(|term| term.numerator.is_zero()));
        Ok(())
    }

    #[test]
    fn integrated_two_traces_contract_shared_lorentz_indices_before_poles() -> Result<()> {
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
        let reduced = Integrated::reduce_integrated_numerator(&source)?;
        assert!(!reduced.has_repeated_lorentz_indices());
        let poles = truncate(&series(&reduced, 1)?, false);
        // Tr(gamma_mu gamma_nu) Tr(gamma^mu gamma^nu) = 16 D.
        let expected = Atom::num(64) / epsilon.pow(2) - Atom::num(32) / epsilon;
        assert!((poles - expected).expand().is_zero());
        Ok(())
    }

    #[test]
    fn integrated_unresolved_lorentz_contractions_emit_one_warning() -> Result<()> {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };
        use tracing_subscriber::{Layer, layer::SubscriberExt};

        struct Warnings(Arc<AtomicUsize>);
        impl<S: tracing::Subscriber> Layer<S> for Warnings {
            fn on_event(
                &self,
                event: &tracing::Event<'_>,
                _context: tracing_subscriber::layer::Context<'_, S>,
            ) {
                if *event.metadata().level() == tracing::Level::WARN
                    && event.metadata().fields().field("operation").is_some()
                    && event.metadata().fields().field("stage").is_some()
                {
                    self.0.fetch_add(1, Ordering::Relaxed);
                }
            }
        }

        test_initialise()?;
        let mink = Minkowski {}.new_rep(GS.dim);
        let spin = Bispinor {}.new_rep(4);
        let ports: [_; 4] =
            std::array::from_fn(|i| spin.to_symbolic([Aind::Hedge((i + 3) as u16, 1).to_atom()]));
        let mu = mink.to_symbolic([Aind::new_dummy().to_atom()]);
        let source = function!(idenso::dirac::AGS.gamma, &ports[0], &ports[1], &mu)
            * function!(idenso::dirac::AGS.gamma, &ports[2], &ports[3], &mu)
            / Atom::var(GS.dim_epsilon);
        let count = Arc::new(AtomicUsize::new(0));
        let subscriber = tracing_subscriber::registry().with(Warnings(Arc::clone(&count)));
        let reduced = tracing::subscriber::with_default(subscriber, || {
            Integrated::reduce_integrated_numerator(&source)
        })?;
        assert!(reduced.has_repeated_lorentz_indices());
        assert_eq!(count.load(Ordering::Relaxed), 1);
        Ok(())
    }

    #[test]
    fn integrated_clifford_contractions_precede_laurent_projection() -> Result<()> {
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
        let slash = spenso::chain!(&a, &b, gamma(&momentum));
        for (word, coefficient) in [
            (
                spenso::chain!(&a, &b, gamma(&mu), gamma(&mu), gamma(&momentum)),
                Atom::var(GS.dim),
            ),
            (
                spenso::chain!(&a, &b, gamma(&mu), gamma(&momentum), gamma(&mu)),
                Atom::num(2) - Atom::var(GS.dim),
            ),
        ] {
            for pole_order in [1, 2] {
                let reduced = Integrated::reduce_integrated_numerator(
                    &(word.clone() / epsilon.pow(pole_order)),
                )?;
                let expected = Integrated::dimensionally_regularized(
                    &(&coefficient * &slash / epsilon.pow(pole_order)),
                );
                let expansion = series(&reduced, 1)?;
                let expected_expansion = series(&expected, 1)?;
                for finite in [false, true] {
                    assert!(
                        (truncate(&expansion, finite) - truncate(&expected_expansion, finite))
                            .expand()
                            .is_zero(),
                        "finite={finite}, pole_order={pole_order}, reduced={reduced}, expected={expected}"
                    );
                }
            }
        }
        // Projecting the unreduced Clifford word first, as the old integration
        // path did, leaves a finite -2 slash(p) in a purported MS pole. Once
        // inserted in a second logarithmically divergent loop, it changes the
        // overall simple pole by -2 slash(p)/epsilon.
        let unreduced = spenso::chain!(&a, &b, gamma(&mu), gamma(&mu), gamma(&momentum)) / &epsilon;
        let projected_first = truncate(&series(&unreduced, 1)?, false);
        let reduced_late = Integrated::reduce_integrated_numerator(&projected_first)?;
        let correct_pole = Atom::num(4) * &slash / &epsilon;
        let extra_parent_pole = truncate(
            &series(&((reduced_late - correct_pole) / &epsilon), 1)?,
            false,
        );
        assert!(
            (extra_parent_pole + Atom::num(2) * slash / epsilon)
                .expand()
                .is_zero()
        );
        Ok(())
    }

    #[test]
    fn projector_lorentz_metadata_is_constant_during_laurent_expansion() {
        test_initialise().unwrap();
        let epsilon = Atom::var(GS.dim_epsilon);
        let mink = Minkowski {}.new_rep(GS.dim);
        let spin = Bispinor {}.new_rep(4);
        let a = spin.to_symbolic([Aind::Hedge(3, 1).to_atom()]);
        let b = spin.to_symbolic([Aind::Hedge(4, 1).to_atom()]);
        let mu = mink.to_symbolic([Aind::Hedge(12, 1).to_atom()]);
        let dummy = mink.to_symbolic([Aind::new_dummy().to_atom()]);
        let regulated_mu = mu
            .replace(GS.dim)
            .with(Atom::num(4) - Atom::num(2) * &epsilon);
        let gamma = function!(idenso::dirac::AGS.gamma, &a, &b, &dummy);
        let scalar = (Atom::var(GS.dim) - 4) * (&epsilon + 1) / &epsilon;
        let source = &scalar * &gamma * function!(vakint::symbols::S.g, &dummy, regulated_mu);
        assert!(
            series(&source, 1)
                .unwrap()
                .to_atom()
                .contains_symbol(symbolica::atom::Symbol::DERIVATIVE),
            "a regulated tensor slot must be restored before scalar Laurent algebra"
        );
        let normalized = Integrated::restore_lorentz_dimensions(&source);
        let expected = &scalar * gamma * function!(vakint::symbols::S.g, &dummy, &mu);
        assert_eq!(normalized, expected);
        assert_eq!(
            Integrated::restore_lorentz_dimensions(&normalized),
            normalized,
            "metadata restoration is idempotent"
        );
        let regulated_dimension = Atom::num(4) - Atom::num(2) * &epsilon;
        let unexpanded_dimension = Atom::num(4) - (Atom::num(4) - &regulated_dimension);
        let unexpanded = source
            .replace(regulated_dimension.to_pattern())
            .with(unexpanded_dimension);
        assert_eq!(
            Integrated::restore_lorentz_dimensions(&unexpanded),
            normalized,
            "backend dimension substitutions need algebraic comparison"
        );
        let expanded = series(&normalized, 1).unwrap().to_atom();
        assert!(!expanded.contains_symbol(symbolica::atom::Symbol::DERIVATIVE));
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let restored = Integrated::restore_numerator(expanded, 0);
        let contracted =
            SymbolicTensor::infer_indexed(cooking.try_cook(restored.as_view()).unwrap())
                .unwrap()
                .contract(ContractSettings {
                    rank_one: false,
                    collect_chains: false,
                    collect_traces: false,
                    ..Default::default()
                })
                .unwrap();
        let restored = cooking.uncook(contracted.expression().as_view());
        let regularized = Integrated::dimensionally_regularized(&restored);
        let expected = Atom::num(-2) * function!(idenso::dirac::AGS.gamma, &a, &b, &mu);
        assert!(
            (regularized.clone() - (&epsilon + 1) * &expected)
                .expand()
                .is_zero()
        );
        let finite = truncate(&series(&regularized, 0).unwrap(), true);
        assert!((finite - expected).expand().is_zero());
        for head in [vakint::symbols::S.k, vakint::symbols::S.p] {
            assert_eq!(
                Integrated::restore_lorentz_dimensions(&function!(head, 1, &mu)),
                function!(head, 1, &mu),
                "dimension normalization must retain the Vakint momentum ABI"
            );
        }
    }

    #[test]
    fn scalar_dimensions_are_substituted_inside_functions_but_not_lorentz_slots() {
        test_initialise().unwrap();
        let slot = Minkowski {}
            .new_rep(GS.dim)
            .to_symbolic([Aind::new_dummy().to_atom()]);
        let logarithm = symbolica::symbol!("log");
        let tensor = symbolica::symbol!("dimension_test_tensor");
        let input = function!(logarithm, GS.dim) * function!(tensor, &slot);
        let expected = function!(
            logarithm,
            Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon)
        ) * function!(tensor, &slot);
        assert_eq!(Integrated::dimensionally_regularized(&input), expected);
        let dimension = Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon);
        let projected_slot = slot.replace(GS.dim).with(dimension);
        let evanescent = Atom::var(GS.dim) - Atom::num(4);
        assert_eq!(
            Integrated::restore_numerator(&evanescent * function!(tensor, projected_slot), 0),
            evanescent * function!(tensor, &slot),
            "restoration unifies Lorentz metadata without changing scalar d dependence"
        );
        let other_slot = Minkowski {}
            .new_rep(6)
            .to_symbolic([Aind::new_dummy().to_atom()]);
        let other = function!(tensor, &other_slot);
        assert_eq!(Integrated::restore_numerator(other.clone(), 0), other);
        assert_eq!(Integrated::dimensionally_regularized(&other), other);
    }

    #[test]
    fn restored_projector_metadata_closes_mixed_native_gamma_sum() {
        test_initialise().unwrap();
        let mink = Minkowski {}.new_rep(GS.dim);
        let spin = Bispinor {}.new_rep(4);
        let a = spin.to_symbolic([Aind::Hedge(3, 1).to_atom()]);
        let b = spin.to_symbolic([Aind::Hedge(4, 1).to_atom()]);
        let mu = mink.to_symbolic([Aind::Hedge(12, 1).to_atom()]);
        let dummy = mink.to_symbolic([Aind::new_dummy().to_atom()]);
        let regulated_mu = mu
            .replace(GS.dim)
            .with(Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon));
        let gamma = function!(idenso::dirac::AGS.gamma, &a, &b, &mu);
        let epsilon = Atom::var(GS.dim_epsilon);
        let scalar = (Atom::var(GS.dim) - 4) / &epsilon;
        let source = &scalar
            * function!(idenso::dirac::AGS.gamma, &a, &b, &dummy)
            * function!(vakint::symbols::S.g, &dummy, regulated_mu)
            + &gamma;
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let restored = Integrated::restore_numerator(source, 0);
        let contracted =
            SymbolicTensor::infer_indexed(cooking.try_cook(restored.as_view()).unwrap())
                .unwrap()
                .contract(ContractSettings {
                    rank_one: false,
                    collect_chains: false,
                    collect_traces: false,
                    ..Default::default()
                })
                .unwrap();
        let restored = cooking.uncook(contracted.expression().as_view());
        assert!(
            (restored.clone() - (&scalar + 1) * &gamma)
                .expand()
                .is_zero()
        );
        let regularized = Integrated::dimensionally_regularized(&restored);
        assert!((regularized + &gamma).expand().is_zero());
        assert_eq!(
            series(
                &(Integrated::dimensionally_regularized(&scalar) * &epsilon),
                1
            )
            .unwrap()
            .to_atom()
            .expand(),
            -2 * epsilon,
            "scalar evanescent terms must survive the metadata restoration"
        );
    }

    #[test]
    fn restored_vakint_source_indices_keep_identity_and_representation() {
        test_initialise().unwrap();

        let mink = Minkowski {}.new_rep(GS.dim);
        let other_dimension = Minkowski {}.new_rep(6);
        for (source, target) in [
            (vakint::symbols::S.k, GS.loop_mom),
            (vakint::symbols::S.p, GS.emr_mom),
        ] {
            for index in [
                Aind::Hedge(5, 0),
                Aind::Vertex(2, 1),
                Aind::UVTerm(3, 4),
                Aind::Dummy(7),
                Aind::Symbol(symbolica::symbol!("restored_vakint_source_label")),
            ] {
                let index = Atom::from(index);
                assert_eq!(
                    Integrated::restore_numerator(function!(source, 2, &index), 19),
                    function!(target, 2, mink.to_symbolic([index]))
                );
            }

            let index = Atom::from(Aind::Hedge(5, 0));
            for slot in [
                mink.to_symbolic([index.clone()]),
                other_dimension.to_symbolic([index]),
            ] {
                assert_eq!(
                    Integrated::restore_numerator(function!(source, 2, &slot), 19),
                    function!(target, 2, slot)
                );
            }
            for dummy in [Atom::num(5), vakint::symbols::S.dot_dummy_ind(5)] {
                assert_eq!(
                    Integrated::restore_numerator(function!(source, 2, dummy), 19),
                    function!(target, 2, mink.to_symbolic([function!(GS.uvaind, 19, 5)]))
                );
            }
            let wrapped_dummy = mink.to_symbolic([vakint::symbols::S.dot_dummy_ind(5)]);
            assert_eq!(
                Integrated::restore_numerator(function!(source, 2, wrapped_dummy), 19),
                function!(target, 2, mink.to_symbolic([function!(GS.uvaind, 19, 5)]))
            );
        }

        let spinor = Bispinor {}.new_rep(4);
        let a = spinor.to_symbolic([Atom::from(Aind::Hedge(1, 0))]);
        let b = spinor.to_symbolic([Atom::from(Aind::Hedge(2, 0))]);
        let backend_slot = mink.to_symbolic([vakint::symbols::S.dot_dummy_ind(3)]);
        let restored_slot = mink.to_symbolic([function!(GS.uvaind, 19, 3)]);
        assert_eq!(
            Integrated::restore_numerator(
                function!(idenso::dirac::AGS.gamma, &a, &b, backend_slot),
                19
            ),
            function!(idenso::dirac::AGS.gamma, a, b, restored_slot)
        );

        let source = Atom::from(Aind::Hedge(5, 0));
        let represented = other_dimension.to_symbolic([Atom::from(Aind::Hedge(7, 0))]);
        assert_eq!(
            Integrated::restore_numerator(
                function!(vakint::symbols::S.g, &source, &represented),
                19
            ),
            function!(ETS.metric, mink.to_symbolic([source]), represented)
        );
        assert_eq!(
            Integrated::restore_numerator(
                function!(vakint::symbols::S.g, 5, vakint::symbols::S.dot_dummy_ind(7)),
                19
            ),
            function!(
                ETS.metric,
                mink.to_symbolic([function!(GS.uvaind, 19, 5)]),
                mink.to_symbolic([function!(GS.uvaind, 19, 7)])
            )
        );
    }

    #[test]
    fn restored_vakint_source_indices_close_mixed_tensor_and_dot_sums() {
        test_initialise().unwrap();

        let mink = Minkowski {}.new_rep(GS.dim);
        let h5 = Atom::from(Aind::Hedge(5, 0));
        let h7 = Atom::from(Aind::Hedge(7, 0));
        let q1 = function!(GS.emr_mom, 1, mink.to_symbolic([]));
        let q4 = function!(GS.emr_mom, 4, mink.to_symbolic([]));
        let source = function!(vakint::symbols::S.p, 1, &h5)
            * function!(vakint::symbols::S.p, 1, &h7)
            * function!(GS.emr_mom, 1, mink.to_symbolic([h5]))
            * function!(GS.emr_mom, 4, mink.to_symbolic([h7]))
            + function!(SPENSO_TAG.dot, &q1, &q4);

        // A nested counterterm has restored source labels beside still-native
        // propagator slots. Both summands must have the same closed interface
        // before the next subgraph is materialized as a tensor network.
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let restored = Integrated::restore_numerator(source, 19);
        let tensor = SymbolicTensor::infer_indexed(cooking.try_cook(restored.as_view()).unwrap())
            .unwrap()
            .contract(ContractSettings::default())
            .unwrap()
            .to_dots()
            .unwrap();
        let restored = cooking.uncook(tensor.expression().as_view());
        let expected =
            (function!(SPENSO_TAG.dot, &q1, &q1) + 1) * function!(SPENSO_TAG.dot, &q1, &q4);
        assert!((restored - expected).expand().is_zero());
    }

    #[test]
    fn integrated_counterterm_projects_one_laurent_expansion() {
        test_initialise().unwrap();

        let epsilon = Atom::var(GS.dim_epsilon);
        let expansion = series(
            &(Atom::num(2) * epsilon.pow(-2)
                + Atom::num(3) * epsilon.pow(-1)
                + Atom::num(5)
                + Atom::num(7) * &epsilon),
            2,
        )
        .unwrap();
        let integrated = IntegratedCts {
            expansion,
            scale_power: 4,
            window: None,
        };
        let scale = Atom::var(GS.integrated_loop_scale).pow(4);

        assert_eq!(
            integrated.pole_atom().expand(),
            ((Atom::num(2) * epsilon.pow(-2) + Atom::num(3) * epsilon.pow(-1)) * &scale).expand()
        );
        assert_eq!(
            integrated.finite_counterterm_atom().expand(),
            (-(Atom::num(5) + Atom::num(7) * epsilon) * scale).expand()
        );
        assert_eq!(
            integrated.physical_finite_counterterm_atom(),
            -(Atom::num(5) + Atom::num(7) * Atom::var(GS.dim_epsilon))
        );
    }

    #[test]
    fn factorized_product_projects_each_component() {
        test_initialise().unwrap();

        let epsilon = Atom::var(GS.dim_epsilon);
        let factors = [2, 3, 5].map(|finite| IntegratedCts {
            expansion: series(&(epsilon.pow(-1) + Atom::num(finite)), 1).unwrap(),
            scale_power: 0,
            window: None,
        });
        let product = IntegratedCts::factorized_product(&factors[..2], 1).unwrap();

        assert_eq!(product.physical_pole_atom(), epsilon.pow(-2));
        assert_eq!(product.physical_finite_counterterm_atom(), Atom::num(6));

        let product = IntegratedCts::factorized_product(&factors, 1).unwrap();
        assert_eq!(product.physical_pole_atom(), epsilon.pow(-3));
        assert_eq!(product.physical_finite_counterterm_atom(), Atom::num(-30));
    }

    /// Two factors of a union with one name for a sum in each.
    #[test]
    fn one_name_in_two_factors_of_a_union_is_refused() -> Result<()> {
        use crate::uv::{
            open_contractions_tests::direct,
            open_places_tests::{Case, algebra, bar, check, name, pair, x},
        };
        test_initialise()?;
        let lorentz = direct()?;
        let read = algebra(&lorentz);
        let epsilon = Atom::var(GS.dim_epsilon);
        let factor = |value: Atom| -> Result<IntegratedCts> {
            Ok(IntegratedCts {
                expansion: series(&(value / &epsilon), 2)?,
                scale_power: 4,
                window: Some(Window { poles: 1, kmax: 1 }),
            })
        };
        let product = |one: Atom, other: Atom| -> Result<Atom> {
            let (one, other) = (factor(one)?, factor(other)?);
            let factors = [(&one, None), (&other, None)];
            Ok(
                IntegratedCts::mixed_factorized_product(factors, 3, &[GS.dim])?
                    .physical_pole_atom(),
            )
        };
        let second = |one: bool| name(if one { 1 } else { 2 });
        check(&[
            Case::new("two factors of a union", "siblings", &read, |one| {
                product(pair(1, &name(1), bar), pair(3, &second(one), bar))
            }),
            Case::new(
                "two factors of a union, two sums",
                "siblings",
                &read,
                |one| {
                    product(
                        pair(1, &name(1), bar) + x(),
                        pair(3, &second(one), bar) + x(),
                    )
                },
            ),
        ])
    }

    /// The direct method's union product: each factor by its own rule,
    /// `(poles_1 + E_1) poles_2` with `E_1` the coloured factor's re-embedded
    /// projected constant (here a symbol `e`) and `poles_2` the uncoloured
    /// factor's poles; neither factor's own `epsilon^0` coefficient (`c_1`,
    /// `f_2`) enters, and the loop scales multiply. With `a/eps` and `b2/eps^2
    /// + b1/eps`: `a b2/eps^3 + (a b1 + e b2)/eps^2 + e b1/eps`.
    #[test]
    fn mixed_factorized_product_takes_each_factor_by_its_rule() {
        test_initialise().unwrap();
        let epsilon = Atom::var(GS.dim_epsilon);
        let [a, b1, b2, c1, f2, e] = ["a", "b1", "b2", "c1", "f2", "e"]
            .map(|name| Atom::var(symbolica::symbol!(&format!("integrated_mixed_{name}"))));
        let coloured = IntegratedCts {
            expansion: series(&(&a / &epsilon + &c1), 2).unwrap(),
            scale_power: 4,
            window: Some(Window { poles: 1, kmax: 1 }),
        };
        let plain = IntegratedCts {
            expansion: series(&(&b2 / epsilon.pow(2) + &b1 / &epsilon + &f2), 2).unwrap(),
            scale_power: 8,
            window: Some(Window { poles: 2, kmax: 0 }),
        };
        let product = IntegratedCts::mixed_factorized_product(
            [(&coloured, Some(e.clone())), (&plain, None)],
            3,
            &[GS.dim],
        )
        .unwrap();
        let expected = &a * &b2 / epsilon.pow(3)
            + (&a * &b1 + &e * &b2) / epsilon.pow(2)
            + &e * &b1 / &epsilon;
        assert_eq!(
            product.physical_pole_atom().expand(),
            expected.expand(),
            "the union's poles"
        );
        assert!(product.constant_coefficient().is_zero());
        assert_eq!(product.scale_power, 12);
        // (the dispatch's decision is tested in `integration_route_is_a_pure_decision`) the
        // achieved window of the union: each factor's window as the product takes it, the coloured
        // factor's at most eps^0 and the plain one's at most eps^-1: the poles add (3); the product
        // is known through min(0 - 2, -1 - 1) = -2
        assert_eq!(product.achieved_kmax(), Some(-2));
        // factors whose own windows reach eps^3: a union with an uncoloured factor
        // never reaches eps^0 (before: kmax 2, a false `complete`)
        let wide = |poles: i64| IntegratedCts {
            expansion: series(&(&a / &epsilon + &c1), 2).unwrap(),
            scale_power: 4,
            window: Some(Window { poles, kmax: 3 }),
        };
        let union = IntegratedCts::mixed_factorized_product(
            [(&wide(1), Some(e.clone())), (&wide(1), None)],
            3,
            &[GS.dim],
        )
        .unwrap();
        assert_eq!(union.achieved_kmax(), Some(-2));
        assert_eq!(
            IntegratedCts::factorized_product([&wide(1), &wide(1)], 2).unwrap().achieved_kmax(),
            None,
            "a homogeneous product has no Laurent window"
        );
        assert_eq!(
            Window::of_product([Some(Window { poles: 1, kmax: 1 }), None]),
            None,
            "a factor without a window"
        );
    }

    // #[test]
    // fn integrated_triangle_norm_is_euclidean() {
    //     test_initialise().unwrap();

    //     let edge = EdgeIndex(7);
    //     let euclidean_norm = GS.emr_mom(edge, GS.cind(1)).pow(2)
    //         + GS.emr_mom(edge, GS.cind(2)).pow(2)
    //         + GS.emr_mom(edge, GS.cind(3)).pow(2);
    //     let minkowski_norm = Minkowski {}
    //         .new_rep(4)
    //         .inner_product(GS.emr_vec(edge), GS.emr_vec(edge));

    //     assert_eq!(
    //         euclidean_norm,
    //         GS.emr_mom(edge, GS.cind(1)).pow(2)
    //             + GS.emr_mom(edge, GS.cind(2)).pow(2)
    //             + GS.emr_mom(edge, GS.cind(3)).pow(2)
    //     );
    //     assert_ne!(euclidean_norm, minkowski_norm);
    // }

    #[test]
    fn vakint_dot_conversion_keeps_loop_momentum_tagged_until_to_dots() {
        test_initialise().unwrap();

        let mink = Minkowski {}.new_rep(GS.dim).to_symbolic([]);
        let numerator = function!(
            ETS.metric,
            function!(GS.emr_mom, 0, mink.clone()),
            function!(GS.loop_mom, 1, mink.clone())
        );

        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let tensor = SymbolicTensor::infer_indexed(cooking.try_cook(numerator.as_view()).unwrap())
            .unwrap()
            .contract(ContractSettings::default())
            .unwrap()
            .to_dots()
            .unwrap();
        let converted = cooking
            .uncook(tensor.expression().as_view())
            .replace(function!(GS.loop_mom, W_.x___))
            .with(function!(vakint::symbols::S.k, W_.x___))
            .replace(function!(GS.emr_mom, W_.x___))
            .with(function!(vakint::symbols::S.p, W_.x___))
            .replace(function!(
                SPENSO_TAG.dot,
                function!(W_.a_, W_.a___, Minkowski {}.new_rep(GS.dim).to_symbolic([])),
                function!(W_.b_, W_.b___, Minkowski {}.new_rep(GS.dim).to_symbolic([]))
            ))
            .with(vakint::symbols::S.dot(function!(W_.a_, W_.a___), function!(W_.b_, W_.b___)));

        assert_eq!(
            converted,
            vakint::symbols::S.dot(
                function!(vakint::symbols::S.p, 0),
                function!(vakint::symbols::S.k, 1)
            )
        );
    }

    #[test]
    fn underdetermined_vakint_momentum_solve_tracks_free_variables() {
        test_initialise().unwrap();

        let q0 = function!(GS.emr_mom, 0);
        let q1 = function!(GS.emr_mom, 1);
        let q2 = function!(GS.emr_mom, 2);
        let k0 = function!(GS.loop_mom, 0);
        let k1 = function!(GS.loop_mom, 1);
        let edge_3 = -&q0 - &q1 - &q2;
        let system = vec![&q0 - &k0, &edge_3 - &k1];
        let variables = vec![q0.clone(), q1.clone(), q2.clone()];

        let solution = VakintMomentumSolution::solve(&system, &variables, &[]).unwrap();

        assert_eq!(solution.free_variables, vec![q2]);
        assert!(
            solution
                .ensure_free_variables_eliminated(0, "numerator", &solution.free_variables[0], &[])
                .is_err()
        );
    }

    #[test]
    fn underdetermined_vakint_momentum_solve_projects_topology() {
        test_initialise().unwrap();

        let q1 = function!(GS.emr_mom, 1);
        let q2 = function!(GS.emr_mom, 2);
        let k0 = function!(GS.loop_mom, 0);
        let system = vec![-&q1 - &q2 - &k0];
        let variables = vec![q1.clone(), q2.clone()];
        let topology = function!(
            vakint::symbols::S.topo,
            function!(
                vakint::symbols::S.prop,
                1,
                function!(vakint::symbols::S.edge, 0, 0),
                -&q1 - &q2,
                GS.m_uv_vacuum,
                1
            )
        );

        let solution = VakintMomentumSolution::solve(&system, &variables, &[]).unwrap();

        solution
            .ensure_free_variables_eliminated(0, "numerator", &Atom::from(1), &[])
            .unwrap();
        assert_eq!(
            solution.rewrite_integral(&topology, &[]),
            function!(
                vakint::symbols::S.topo,
                function!(
                    vakint::symbols::S.prop,
                    1,
                    function!(vakint::symbols::S.edge, 0, 0),
                    k0,
                    GS.m_uv_vacuum,
                    1
                )
            )
        );
    }

    #[test]
    fn empty_vakint_momentum_solve_treats_variables_as_free() {
        test_initialise().unwrap();

        let q0 = function!(GS.emr_mom, 0);
        let no_variables = VakintMomentumSolution::solve(&[], &[], &[]).unwrap();
        let free_variable =
            VakintMomentumSolution::solve(&[], std::slice::from_ref(&q0), &[]).unwrap();

        assert!(no_variables.free_variables.is_empty());
        assert_eq!(free_variable.free_variables, vec![q0]);
    }

    #[test]
    fn vakint_momentum_solve_rejects_conditional_and_nonlinear_routings() {
        test_initialise().unwrap();

        let q = function!(GS.emr_mom, 0);
        let k = function!(GS.loop_mom, 0);
        let parameter = parse!("routing_parameter");
        // q/parameter = 0 retains an input-domain guard even when its solution
        // simplifies to q = 0; neither that guard nor a pivot guard may vanish.
        for equation in [&parameter * &q - &k, &q / &parameter, q.pow(2) - &k] {
            assert!(
                VakintMomentumSolution::solve(&[equation], std::slice::from_ref(&q), &[]).is_err()
            );
        }
    }
}
