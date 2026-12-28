use std::ops::Neg;

use color_eyre::Result;
use eyre::eyre;
use gammaloop_tracing_filter::debug_instrument;
use idenso::{
    CookMode, CookSettings,
    tensor::{AlgebraSettings, SymbolicTensor},
};

use linnet::half_edge::subgraph::{Inclusion, SuBitGraph, SubSetLike};
use spenso::{shadowing::FactorProjector, structure::partial::PartialStructureExt};
use symbolica::{atom::AtomCore, domains::rational::Rational, poly::series::SeriesDepth, prelude::*};
use vakint::stage_timing::StageSpan;

use crate::{
    debug_tags,
    graph::{Graph, LMBext, LoopMomentumBasis},
    utils::{GS, W_},
    uv::{
        ApproximationType, UltravioletGraph,
        approx::{ForestNodeLike, Rooted, UVCtx, integrated::IntegratedCts},
        index_guards,
        lorentz::LorentzCtx,
        marker::{UvMarker, UvOperation},
    },
};
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(crate) struct Local4dCts(Atom);
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(crate) struct Full4dCts(Atom);

impl Full4dCts {
    pub(crate) fn atom(&self) -> &Atom {
        &self.0
    }

    /// Insert completed child poles into a parent UV limit. The loop-measure
    /// marker carries precisely the integrations already consumed by these
    /// children, as in the ordinary forest's `IntegratedCts::pole_atom`.
    pub(crate) fn from_counterterm_product(poles: Atom, consumed_loops: usize) -> Self {
        Self(poles * Atom::var(GS.integrated_loop_scale).pow(4 * consumed_loops as i64))
    }

    /// Pole-part subtraction inserts only completed poles; MUV keeps the local
    /// counterterm together with its integrated finite contribution.
    pub(crate) fn recursion_input(
        local: Option<&Local4dCts>,
        integrated: &IntegratedCts,
        scheme: ApproximationType,
        is_root: bool,
    ) -> Result<Self> {
        match scheme {
            ApproximationType::MUV => {
                let local = local.ok_or_else(|| eyre!("MUV node missing local 4D counterterm"))?;
                Ok(Self(&local.0 + integrated.finite_counterterm_atom()))
            }
            ApproximationType::PolePart if !is_root => Ok(Self(integrated.pole_atom())),
            ApproximationType::PolePart => {
                let local =
                    local.ok_or_else(|| eyre!("root PolePart node missing local 4D counterterm"))?;
                Ok(Self(&local.0 + integrated.pole_atom()))
            }
            scheme => Err(eyre!("No recursive counterterm projection for {scheme}")),
        }
    }

    /// The direct method's coloured element (`ColouredPolePart`, not the
    /// top): its completed poles plus its re-embedded projected constant
    /// `embedded_constant` (`PiBar P` of the `epsilon^0` coefficient of its
    /// signed series, sign included), both with the loop-measure scale of the
    /// integrations it consumed: `Z = -K[F] - PiBar P [F]_0`.
    pub(crate) fn coloured_recursion_input(
        integrated: &IntegratedCts,
        embedded_constant: &Atom,
    ) -> Self {
        Self(integrated.pole_atom() + integrated.scale_atom() * embedded_constant)
    }

    /// A disconnected local value already contains every component's recursive
    /// projection, so it must not be projected again when used by an outer limit.
    pub(crate) fn from_factorized_local(local: &Local4dCts) -> Self {
        Self(local.0.clone())
    }
}

impl Neg for Local4dCts {
    type Output = Local4dCts;
    fn neg(self) -> Self::Output {
        Local4dCts(-&self.0)
    }
}

impl Local4dCts {
    pub(crate) fn atom(&self) -> &Atom {
        &self.0
    }

    pub(crate) fn from_full_product(factors: impl IntoIterator<Item = Full4dCts>) -> Self {
        Self(
            factors
                .into_iter()
                .fold(Atom::one(), |product, factor| product * factor.0),
        )
    }
}

impl Rooted for Local4dCts {
    fn root() -> Self {
        Self(Atom::one())
    }
}

pub struct Local4d;

impl Graph {
    pub(crate) fn uv_rescaled(
        &self,
        replacement_subgraph: &SuBitGraph,
        n_loops: usize,
        lmb: &LoopMomentumBasis,
        atom: &Atom,
    ) -> Atom {
        let _stage = StageSpan::new("gamma.local.uv_rescale");
        let momentum_stage = StageSpan::new("gamma.local.rescale_momenta");
        // only apply replacements for edges in the reduced graph
        let mom_reps = self.uv_wrapped_replacement(replacement_subgraph, lmb, &[W_.x___]);
        let mut atomarg = atom.replace_multiple(&mom_reps);

        // Keep one top-down pass per loop label if nested, OR single-pass recursive
        // replace_map on all loop edges simultaneously (handling nested momentum/index
        // metadata inside Q(edge, ...) identically in one traversal!).
        if !lmb.loop_edges.is_empty() && atomarg.contains_symbol(GS.emr_mom) {
            let loop_edges: Vec<Atom> = lmb
                .loop_edges
                .iter()
                .map(|e| Atom::num(usize::from(*e)))
                .collect();
            let loop_views: std::collections::HashSet<AtomView<'_>> =
                loop_edges.iter().map(|a| a.as_view()).collect();
            fn rescale_q(
                view: AtomView<'_>,
                loop_views: &std::collections::HashSet<AtomView<'_>>,
            ) -> Atom {
                view.replace_map(|part, _, out| {
                    if let AtomView::Fun(momentum) = part
                        && momentum.get_symbol() == GS.emr_mom
                        && momentum.get_nargs() > 0
                        && loop_views.contains(&momentum.get(0))
                    {
                        // Match sequential top-down per-edge rescaling: once an outer
                        // `Q(e, ...)` is rescaled, `e` is not rescaled again inside its
                        // own arguments, while distinct loop edges inside metadata still are.
                        let edge = momentum.get(0);
                        let mut b = symbolica::atom::FunctionBuilder::new(GS.emr_mom);
                        b = b.add_arg(edge);
                        let remaining: Option<std::collections::HashSet<AtomView<'_>>> =
                            if loop_views.len() > 1 {
                                let mut rem = loop_views.clone();
                                rem.remove(&edge);
                                Some(rem)
                            } else {
                                None
                            };
                        for arg in momentum.iter().skip(1) {
                            if let Some(ref rem) = remaining
                                && arg.contains_symbol(GS.emr_mom)
                            {
                                b = b.add_arg(rescale_q(arg, rem));
                            } else {
                                b = b.add_arg(arg);
                            }
                        }
                        **out = b.finish() / GS.rescale;
                    }
                })
            }
            atomarg = rescale_q(atomarg.as_view(), &loop_views);
        }
        drop(momentum_stage);

        // Free `mUVexp` occurrences are left untouched here: with the
        // inverse loop-momentum expansion, soft dependence is generated by
        // the shifted hard momenta and denominator expansion rather than by
        // an explicit soft rescaling pass.

        // Free `mUV` occurrences come from previously integrated CT coefficients.
        // They are hard vacuum scales in the parent UV expansion and therefore
        // carry the same weight as the parent loop momentum. The denominator
        // rewrite below introduces the unscaled vacuum mass for the parent
        // propagator basis.
        // The stored scale restores consumed loop measures independently of mUV.
        // These independent leaf substitutions commute, including inside metadata.
        let mass_stage = StageSpan::new("gamma.local.rescale_masses");
        if atomarg.contains_symbol(GS.m_uv_vacuum)
            || atomarg.contains_symbol(GS.integrated_loop_scale)
        {
            let scaled_mass = Atom::var(GS.m_uv_vacuum) / GS.rescale;
            let consumed_scale = Atom::var(GS.integrated_loop_scale) * GS.rescale;
            atomarg = atomarg.replace_map(|part, _, out| {
                if let AtomView::Var(variable) = part {
                    if variable.get_symbol() == GS.m_uv_vacuum {
                        **out = scaled_mass.clone();
                    } else if variable.get_symbol() == GS.integrated_loop_scale {
                        **out = consumed_scale.clone();
                    }
                }
            });
        }
        drop(mass_stage);

        let denominator_stage = StageSpan::new("gamma.local.deform_denominators");
        let tsquare = Atom::var(GS.rescale).pow(2);
        let m_uv_expansion_sq = Atom::var(GS.m_uv_expansion).pow(2);
        let m_uv_vacuum_sq = Atom::var(GS.m_uv_vacuum).pow(2);

        debug_tags!(#uv, #integrated, #inspect;
            log.res = atomarg,
            "Rescaled momenta expanded"
        );
        // Keep the two passes separate via fast top-down replace_map (zero Pattern matching):
        // Pass 1 deforms 4-arg `den(edge, mom, mass, prop)` top-down (matching Symbolica's
        // top-down Pattern replacement: nested `den` inside a matched 4-arg `den` is untouched).
        // Pass 2 extracts leading momentum in `den`.
        if atomarg.contains_symbol(GS.den) {
            atomarg = atomarg.replace_map(|part, _, out| {
                if let AtomView::Fun(f) = part
                    && f.get_symbol() == GS.den
                    && f.get_nargs() == 4
                {
                    let edge = f.get(0).to_owned();
                    let momentum = f.get(1).to_owned();
                    let mass = f.get(2).to_owned();
                    let propagator = f.get(3).to_owned();
                    let (mass, propagator) = if mass == m_uv_expansion_sq {
                        (mass, propagator * &tsquare)
                    } else {
                        (
                            mass * &tsquare + &m_uv_expansion_sq,
                            propagator * &tsquare + &m_uv_expansion_sq * &tsquare
                                - &m_uv_vacuum_sq,
                        )
                    };
                    **out = GS.den(edge, momentum, mass, propagator) / &tsquare;
                }
            });
            atomarg = atomarg.replace_map(|part, _, out| {
                if let AtomView::Fun(f) = part
                    && f.get_symbol() == GS.den
                    && f.get_nargs() >= 2
                {
                    let mut b = symbolica::atom::FunctionBuilder::new(GS.den);
                    b = b.add_arg(f.get(0));
                    let mom = (f.get(1).to_owned() * GS.rescale)
                        .expand()
                        .replace_map(|v, _, o| {
                            if let AtomView::Var(var) = v
                                && var.get_symbol() == GS.rescale
                            {
                                **o = Atom::Zero;
                            }
                        });
                    b = b.add_arg(mom);
                    for a in f.iter().skip(2) {
                        b = b.add_arg(a);
                    }
                    **out = b.finish();
                }
            });
        }

        atomarg *= Atom::var(GS.rescale).pow(-4 * n_loops as i64);
        drop(denominator_stage);
        atomarg
    }
}

/// Add the numerator of the reduced subgraph, (without given), to the integrand,
/// with 4d -> d-dim on minkowski indices, and apply the UV rescaling.
///
/// The Feynman rules stay factorized: the rescaling expresses every momentum
/// in the loop-momentum basis of the UV limit and scales its loop momenta, but
/// contracts and expands nothing.
#[debug_instrument(
        current = %current.log_display(),
        given = %given.log_display(),
    )]
fn grow<S: super::ForestNodeLike>(
    integrand: &Full4dCts,
    ctx: &UVCtx<'_>,
    current: &S,
    given: &S,
    lmb: &LoopMomentumBasis,
) -> Result<Atom> {
    let _stage = StageSpan::new("gamma.local.grow");
    let reduced = current.reduced_subgraph(given);
    let graph = ctx.graph;
    let n_loops = graph.n_loops(current.subgraph());

    let numerator_stage = StageSpan::new("gamma.local.feynman_numerator");
    let lorentz = LorentzCtx::new(ctx.settings, ctx.model)?;
    let mut t_arg = lorentz.numerator_dimensions(
        ctx.graph
            .numerator(&reduced, given.subgraph())
            .get_single_atom()
            .unwrap(),
    );
    drop(numerator_stage);

    let denominator_stage = StageSpan::new("gamma.local.feynman_denominator");
    t_arg /= graph.denominator(&reduced, ctx.model, |_| 1);
    let child = integrand.atom().as_view();
    index_guards::port_spaces("child value", child);
    index_guards::ports("child times numerator", [child, t_arg.as_view()]);
    let input = integrand.atom() * t_arg;
    drop(denominator_stage);

    let rescaled = graph.uv_rescaled(&reduced, n_loops, lmb, &input);
    debug_tags!(#uv, #integrated, #rescaled; log.res = rescaled, reduced = %reduced.string_label(), "Rescaled factorized integrand");
    Ok(rescaled)
}

fn local_cooking() -> CookSettings {
    CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true)
}

/// Fill in and contract a tensor product to dot products, keeping
/// factorization, with the local algebra of the Lorentz scheme
/// ([`LorentzCtx::local_algebra`]: gamma-matrix and epsilon-tensor
/// simplification in the conventional scheme).
pub(crate) fn contract_to_dots(expression: &Atom, algebra: &AlgebraSettings) -> Result<Atom> {
    index_guards::no_index_below(
        "index in a denominator, contract_to_dots",
        expression.as_view(),
    )?;
    let cooking = local_cooking();
    let contracted = SymbolicTensor::infer_indexed(cooking.try_cook(expression.as_view())?)?
        .simplify_algebra(algebra)?;
    Ok(cooking.uncook(contracted.expression().as_view()))
}

/// Upper bound on the number of truncated tensor products before the
/// expansion falls back to contracting the complete product.
const MAX_TRUNCATED_NETWORKS: usize = 4096;

/// An integer exponent of the rescaling parameter, if it is one.
fn integer_exponent(exponent: &Rational) -> Option<i64> {
    exponent
        .is_integer()
        .then(|| exponent.numerator().to_i64())
        .flatten()
}

/// Spenso's factor projectors. [`is_multilinear_head`] classifies each of them
/// with an exhaustive `match`, which stops compiling when spenso adds a
/// variant; add the new variant here as well.
const FACTOR_PROJECTORS: [FactorProjector; 3] = [
    FactorProjector::Symmetric,
    FactorProjector::Antisymmetric,
    FactorProjector::Cyclic,
];

/// Whether a function head is multilinear in its arguments.
///
/// Heads with Symbolica's `Linear` attribute (`chain`, `trace`, `gamma`, ...)
/// are multilinear by declaration. Symbolica's normalization of such a head
/// splits sums and moves scalar factors out of product arguments, but it
/// keeps an argument that is a bare power of the rescaling, `f(.., 1/t, ..)`.
/// Spenso's factor projectors (`sym`, `antisym` and `cyclic`, the last also
/// the factor list of a trace) are normalized sums of products of all their
/// factors, so they are multilinear too, but carry no `Linear` attribute.
fn is_multilinear_head(head: Symbol) -> bool {
    head.is_linear()
        || FACTOR_PROJECTORS.into_iter().any(|projector| {
            let multilinear = match projector {
                FactorProjector::Symmetric
                | FactorProjector::Antisymmetric
                | FactorProjector::Cyclic => true,
            };
            multilinear && projector.symbol() == head
        })
}

/// The orders of `expression` as a Laurent polynomial in `variable`: pairs of
/// an integer exponent and a coefficient free of `variable`, one per exponent.
/// `None` when `variable` occurs in another way, such as inside a function.
fn laurent_orders(expression: AtomView<'_>, variable: Symbol) -> Option<Vec<(i64, Atom)>> {
    if !expression.contains_symbol(variable) {
        return Some(vec![(0, expression.to_owned())]);
    }
    let orders = match expression {
        // A variable that contains `variable` is `variable` itself.
        AtomView::Var(_) => vec![(1, Atom::num(1))],
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            if !matches!(base, AtomView::Var(_)) || exponent.contains_symbol(variable) {
                return None;
            }
            vec![(i64::try_from(exponent).ok()?, Atom::num(1))]
        }
        AtomView::Add(sum) => {
            let mut orders = Vec::new();
            for term in sum.iter() {
                orders.extend(laurent_orders(term, variable)?);
            }
            orders
        }
        AtomView::Mul(product) => {
            let mut orders = vec![(0i64, Atom::num(1))];
            for factor in product.iter() {
                let factor_orders = laurent_orders(factor, variable)?;
                let mut next = Vec::with_capacity(orders.len().saturating_mul(factor_orders.len()));
                for (exponent, coefficient) in &orders {
                    for (factor_exponent, factor_coefficient) in &factor_orders {
                        let sum_exp = exponent.checked_add(*factor_exponent)?;
                        next.push((sum_exp, coefficient * factor_coefficient));
                    }
                }
                orders = next;
            }
            orders
        }
        _ => return None,
    };
    let mut merged: Vec<(i64, Atom)> = Vec::new();
    for (exponent, coefficient) in orders {
        match merged.iter_mut().find(|(known, _)| *known == exponent) {
            Some((_, known)) => *known += coefficient,
            None => merged.push((exponent, coefficient)),
        }
    }
    // Orders whose coefficients cancel would otherwise reach a projector head
    // as a zero argument, which Symbolica does not simplify to zero there.
    merged.retain(|(_, coefficient)| !coefficient.is_zero());
    Some(merged)
}

/// Move the powers of the rescaling parameter out of the arguments of
/// multilinear heads (see [`is_multilinear_head`]).
///
/// The rescaling divides the loop momenta by `t` inside the Feynman rules.
/// Symbolica moves a scalar factor out of the product arguments of a `Linear`
/// head when it normalizes the head, but not out of a factor projector: a trace
/// over `cyclic(gamma(..)/t, ..)` keeps the pole in the argument, which the
/// series expansion in `t` rejects (and a positive power there would give
/// unevaluated derivatives of the head). Each argument is split into its
/// Laurent orders in `t` and the head is distributed over them,
/// `f(.., sum_j t^j a_j, ..) = sum t^(j + ..) f(.., a_j, ..)`. A head whose
/// arguments are not Laurent polynomials in `t` is left as it is.
fn pull_rescale_out_of_multilinear_heads(expression: &Atom) -> Atom {
    expression.replace_map_bottom_up(|part, _, out| {
        let AtomView::Fun(function) = part else {
            return;
        };
        if !is_multilinear_head(function.get_symbol()) || !part.contains_symbol(GS.rescale) {
            return;
        }
        let Some(arguments) = function
            .iter()
            .map(|argument| laurent_orders(argument, GS.rescale))
            .collect::<Option<Vec<_>>>()
        else {
            return;
        };
        let mut terms = vec![(0, Vec::with_capacity(arguments.len()))];
        for orders in &arguments {
            terms = terms
                .iter()
                .flat_map(|(exponent, previous)| {
                    orders.iter().map(move |(order, argument)| {
                        let mut next: Vec<Atom> = previous.clone();
                        next.push(argument.clone());
                        (exponent + order, next)
                    })
                })
                .collect();
        }
        let mut distributed = Atom::Zero;
        for (exponent, arguments) in terms {
            let head = arguments
                .into_iter()
                .fold(
                    FunctionBuilder::new(function.get_symbol()),
                    |builder, argument| builder.add_arg(argument),
                )
                .finish();
            distributed += Atom::var(GS.rescale).pow(exponent) * head;
        }
        **out = distributed;
    })
}

/// Truncate the Taylor expansion in the rescaling parameter before the tensor
/// contraction.
///
/// The UV limit keeps the terms of `rescaled` through order zero. Each factor
/// of the product contributes at least its own leading order, so a factor
/// needs only its orders up to its leading order plus the overall depth
/// `-sum(leading orders)`. Every open-index factor is expanded to that depth
/// and only the products of total order at most zero are contracted, one at a
/// time. The contraction of the complete product instead builds all orders,
/// most of which the truncation discards.
///
/// Returns `None` when the expansion is not an integer power series or would
/// need more than [`MAX_TRUNCATED_NETWORKS`] products.
///
/// Skeleton mode (`crate::uv::rstar::strict`, G31 of its census): a
/// non-integer series is a hard error (`fallback:local_4d_series_not_integer`)
/// instead of the complete contraction, and the product count is not capped
/// (one route whatever the size; exact, since the dropped products only
/// carry orders above zero, which the UV limit discards; counted as
/// `route:local_4d_beyond_network_cap` when the cap would have acted).
fn contract_truncated(
    rescaled: &Atom,
    algebra: &AlgebraSettings,
    extra_order: i64,
) -> Result<Option<Atom>> {
    let _stage = StageSpan::new("gamma.local.truncated_contraction");
    let factors: Vec<Atom> = match rescaled.as_view() {
        AtomView::Mul(product) => product.iter().map(|factor| factor.to_owned()).collect(),
        _ => vec![rescaled.clone()],
    };
    index_guards::silent(
        "order of a factor",
        idenso::copies::sums(rescaled.as_view()),
    );
    let cooking = local_cooking();
    let mut leading_orders = Vec::with_capacity(factors.len());
    let mut cached_laurent: Vec<Option<Vec<(i64, Atom)>>> = Vec::with_capacity(factors.len());
    for factor in &factors {
        if factor.is_zero() {
            return Ok(Some(Atom::Zero));
        }
        if !factor.as_view().contains_symbol(GS.rescale) {
            leading_orders.push(0);
            cached_laurent.push(None);
            continue;
        }
        // The leading order is read behind an expansion: orders that cancel wrongly there would make a zero of the
        // factor, or cut the product off too early.
        index_guards::silent_multiplied_out("order of a factor", factor.as_view())?;
        if let Some(mut ords) = laurent_orders(factor.as_view(), GS.rescale) {
            ords.sort_by_key(|(e, _)| *e);
            ords.retain(|(_, c)| !c.is_zero() && !c.expand().is_zero());
            if ords.is_empty() {
                return Ok(Some(Atom::Zero));
            }
            leading_orders.push(ords[0].0);
            cached_laurent.push(Some(ords));
            continue;
        }
        let series = factor
            .series(GS.rescale, Atom::Zero, SeriesDepth::relative(1))
            .map_err(|error| eyre!("leading order of a local UV factor: {error}"))?;
        if series.is_zero() {
            return Ok(Some(Atom::Zero));
        }
        let Some(order) = integer_exponent(&series.get_trailing_exponent()) else {
            crate::uv::rstar::strict::fallback("local_4d_series_not_integer", || {
                format!("leading order {} of a local UV factor", series.get_trailing_exponent())
            })?;
            return Ok(None);
        };
        leading_orders.push(order);
        cached_laurent.push(None);
    }
    let mut leading_sum = 0i64;
    for &ord in &leading_orders {
        let Some(next) = leading_sum.checked_add(ord) else {
            return Ok(None);
        };
        leading_sum = next;
    }
    let Some(depth) = extra_order.checked_sub(leading_sum) else {
        return Ok(None);
    };
    if depth < 0 {
        return Ok(Some(Atom::Zero));
    }

    let mut scalars = Atom::num(1);
    let mut networks = vec![(0, Atom::num(1))];
    let mut split = index_guards::SplitProduct::default();
    for ((factor, leading), precomputed) in factors
        .iter()
        .zip(&leading_orders)
        .zip(cached_laurent.into_iter())
    {
        // Fast check: a factor containing no Spenso representation head cannot
        // hold any logical tensor slot, avoiding `cooking.try_cook` +
        // `SymbolicTensor::infer` on couplings, masses, numbers, and denominators.
        let mut has_rep = false;
        factor.as_view().visitor(&mut |n| {
            if let AtomView::Fun(f) = n
                && f.get_symbol().has_tag(&spenso::network::tags::SPENSO_TAG.representation)
            {
                has_rep = true;
                return false;
            }
            true
        });
        let open = if !has_rep {
            false
        } else {
            !SymbolicTensor::infer(cooking.try_cook(factor.as_view())?)?
                .structure()
                .logical_slots()
                .is_empty()
        };
        if has_rep {
            split.factor(factor.as_view(), open);
        }
        if !open {
            // Scalars, including the denominators, join the final series.
            scalars *= factor;
            continue;
        }
        if !factor.as_view().contains_symbol(GS.rescale) {
            for (_, network) in &mut networks {
                *network *= factor;
            }
            continue;
        }
        index_guards::series("series of the Taylor step", factor.as_view())?;
        let mut orders = Vec::new();
        if let Some(ords) = precomputed {
            let max_exp = leading + depth;
            for (exponent, coefficient) in ords {
                if exponent <= max_exp {
                    orders.push((
                        exponent - leading,
                        coefficient * Atom::var(GS.rescale).pow(exponent),
                    ));
                }
            }
        } else {
            let series = factor
                .series(GS.rescale, Atom::Zero, leading + depth)
                .map_err(|error| eyre!("expansion of a local UV factor: {error}"))?;
            for (exponent, coefficient) in series.terms() {
                if coefficient.is_zero() {
                    continue;
                }
                let Some(exponent) = integer_exponent(&exponent) else {
                    crate::uv::rstar::strict::fallback("local_4d_series_not_integer", || {
                        format!("order {exponent} of a local UV factor")
                    })?;
                    return Ok(None);
                };
                orders.push((
                    exponent - leading,
                    coefficient * Atom::var(GS.rescale).pow(exponent),
                ));
            }
        }
        let mut next = Vec::new();
        for (order, network) in &networks {
            for (relative, term) in &orders {
                if order + relative <= depth {
                    next.push((order + relative, network * term));
                }
            }
        }
        if next.len() > MAX_TRUNCATED_NETWORKS {
            if crate::uv::rstar::strict::strict() {
                crate::uv::rstar::strict::route("local_4d_beyond_network_cap");
            } else {
                // Outside the strict scope: counted, then the complete product.
                crate::uv::rstar::strict::fallback("local_4d_network_cap", String::new)?;
                return Ok(None);
            }
        }
        networks = next;
    }
    // the open factors are contracted without the others: a label of both kinds would be counted by neither
    split.check()?;
    let mut contracted = Atom::Zero;
    for (_, network) in &networks {
        contracted += contract_to_dots(network, algebra)?;
    }
    Ok(Some(scalars * contracted))
}

/// The orders through `extra_order` (zero but at the root under the
/// diagnostic setting, [`root_extra_taylor_order`]) of the expansion of
/// `rescaled` in the rescaling parameter, contracted to dot products with
/// `algebra` (the local algebra of the Lorentz scheme,
/// [`LorentzCtx::local_algebra`]) and evaluated at unit scale.
pub(crate) fn taylor_at_unit_scale(
    rescaled: &Atom,
    algebra: &AlgebraSettings,
    extra_order: i64,
) -> Result<Atom> {
    let contraction_stage = StageSpan::new("gamma.local.contraction");
    let contracted = match contract_truncated(rescaled, algebra, extra_order)? {
        Some(contracted) => contracted,
        None => contract_to_dots(rescaled, algebra)?,
    };
    drop(contraction_stage);

    let series_stage = StageSpan::new("gamma.local.taylor_series");
    index_guards::series("series of the Taylor step", contracted.as_view())?;
    let series = contracted
        .series(GS.rescale, Atom::Zero, extra_order)
        .unwrap()
        .to_atom();
    drop(series_stage);
    debug_tags!(#uv,#integrated, #series;log.res = series, "Series expanded");

    let substitution_stage = StageSpan::new("gamma.local.evaluate_scale");
    let evalutated = series.replace(GS.rescale).with(Atom::num(1));
    drop(substitution_stage);
    debug_tags!(#uv,#integrated,#series;log.res = evalutated, "Evaluated at t = 1");
    Ok(evalutated)
}

#[debug_instrument(
        current = %current.log_display(),
        given = %given.log_display(),
    )]
fn t<S: super::ForestNodeLike>(
    rescaled: &Atom,
    ctx: &UVCtx<'_>,
    current: &S,
    given: &S,
) -> Result<Local4dCts> {
    let _stage = StageSpan::new("gamma.local.taylor");
    let _ = given;
    let algebra = LorentzCtx::new(ctx.settings, ctx.model)?.local_algebra();
    let extra_order = root_extra_taylor_order(ctx, current);

    let evalutated = taylor_at_unit_scale(rescaled, &algebra, extra_order)?;
    if evalutated.is_zero() {
        return Ok(Local4dCts(Atom::Zero));
    }

    let algebra_stage = StageSpan::new("gamma.local.gamma_metric_algebra");
    let cooking = local_cooking();
    let cooked = cooking.try_cook(evalutated.as_view())?;
    let tensor = SymbolicTensor::infer_indexed(cooked)?;
    // `taylor_at_unit_scale` already ran `simplify_algebra(&algebra)` on every
    // tensor network (all remaining factors in `scalars` are slot-free). Under
    // BMHV (`gamma = None, epsilon = false`) only `.to_dots()` remains to
    // collapse scalar vector contractions into `dot(...)` / `trace(...)`.
    let simplified = if algebra.gamma.is_none() && !algebra.epsilon {
        tensor.to_dots()?
    } else {
        tensor.simplify_algebra(&algebra)?.to_dots()?
    };
    let dotted = cooking.uncook(simplified.expression().as_view());
    drop(algebra_stage);
    debug_tags!(#uv, #integrated, #vakint, #profile, #trace, #dots;
        log.expr = dotted,
        "Shared tensor and Dirac simplification of the local UV Taylor coefficient"
    );

    Ok(Local4dCts(dotted))
}

/// The orders of the rescaling parameter that the Taylor step of `current`
/// keeps beyond its degree: the diagnostic setting `root_extra_taylor_order`
/// when `current` is the root (it holds every internal edge of the graph),
/// zero for every other node.
pub(crate) fn root_extra_taylor_order<S: ForestNodeLike>(ctx: &UVCtx<'_>, current: &S) -> i64 {
    let extra = i64::from(ctx.settings.root_extra_taylor_order);
    if extra == 0 {
        return 0;
    }
    let is_root = ctx
        .graph
        .underlying
        .iter_edges()
        .all(|(pair, _, _)| !pair.is_paired() || current.subgraph().includes(&pair));
    if is_root { extra } else { 0 }
}

/// A loop-momentum basis of the current subgraph that keeps the child loops
/// as a subset, so integrating the child commutes with the outer Taylor
/// expansion.
fn uv_lmb<S: ForestNodeLike>(
    ctx: &UVCtx<'_>,
    current: &S,
    given: &S,
) -> Result<LoopMomentumBasis> {
    let graph = ctx.graph;
    let is_compatible = |candidate: &LoopMomentumBasis| {
        given
            .lmb()
            .loop_edges
            .iter()
            .all(|edge| candidate.loop_edges.contains(edge))
            && candidate
                .loop_edges
                .iter()
                .filter(|edge| given.subgraph().includes(&graph[*edge].1))
                .count()
                == given.lmb().loop_edges.len()
    };
    if given.subgraph().is_empty() || is_compatible(current.lmb()) {
        Ok(current.lmb().clone())
    } else {
        graph
            .generate_loop_momentum_bases_of(current.subgraph())
            .into_iter()
            .find(is_compatible)
            .ok_or_else(|| eyre!("no loop momentum basis compatible with nested UV subgraph"))
    }
}

pub(crate) fn uv_limit<S: ForestNodeLike, M: ForestNodeLike>(
    integrand: &Full4dCts,
    ctx: &UVCtx<'_>,
    current: &S,
    given: &S,
    marker_current: &M,
    marker_given: &M,
) -> Result<Local4dCts> {
    uv_limit_with(
        integrand,
        ctx,
        current,
        given,
        marker_current,
        marker_given,
        false,
    )
}

/// [`uv_limit`] for the plain forest. Its Taylor step first moves the powers
/// of the rescaling parameter out of multilinear heads
/// ([`pull_rescale_out_of_multilinear_heads`]), so that a closed fermion loop
/// whose trace factors sit in a `cyclic` projector, for instance one with
/// chiral projectors, has a series in `t`. R*'s counterterm cache calls
/// [`uv_limit`], which expands the grown integrand as it is.
pub(crate) fn plain_forest_uv_limit<S: ForestNodeLike, M: ForestNodeLike>(
    integrand: &Full4dCts,
    ctx: &UVCtx<'_>,
    current: &S,
    given: &S,
    marker_current: &M,
    marker_given: &M,
) -> Result<Local4dCts> {
    uv_limit_with(
        integrand,
        ctx,
        current,
        given,
        marker_current,
        marker_given,
        true,
    )
}

fn uv_limit_with<S: ForestNodeLike, M: ForestNodeLike>(
    integrand: &Full4dCts,
    ctx: &UVCtx<'_>,
    current: &S,
    given: &S,
    marker_current: &M,
    marker_given: &M,
    rescale_multilinear_heads: bool,
) -> Result<Local4dCts> {
    let _stage = StageSpan::new("gamma.local.uv_limit");
    match current.renormalization_scheme() {
        ApproximationType::MUV
        | ApproximationType::PolePart
        | ApproximationType::ColouredPolePart => {
            let lmb = uv_lmb(ctx, current, given)?;
            let grown = grow(integrand, ctx, current, given, &lmb)?;
            let grown = if rescale_multilinear_heads {
                pull_rescale_out_of_multilinear_heads(&grown)
            } else {
                grown
            };
            let result = -t(&grown, ctx, current, given)?;
            Ok(Local4dCts(UvMarker::new(ctx.settings).apply(
                UvOperation::Approx,
                marker_current.subgraph(),
                marker_given.subgraph(),
                result.atom(),
            )))
        }
        atype => Err(eyre!("Not yet implemented {:?}", atype)),
    }
}

#[cfg(test)]
mod tests {
    use std::{hint::black_box, sync::Arc, time::Instant};

    use feynkit_generator::{
        GenerationFilter, GenerationOptions, NumeratorGrouping, Process, VertexSelector,
    };

    use idenso::{
        bis,
        color::ColorSimplifySettings,
        dirac::{AGS, GammaSimplifySettings},
        gamma,
        tensor::ContractSettings,
    };
    use spenso::{
        network::tags::SPENSO_TAG,
        shadowing::{cyclic, trace},
        structure::representation::{BaseRepName, Minkowski, RepName},
    };

    use crate::{
        feyngen::feynkit::FeynmanDiagramGammaLoopExt,
        finalized_runtime_dot,
        graph::parse::IntoFinalizedRuntimeGraph,
        initialisation::test_initialise,
        utils::load_generic_model,
        uv::{
            RenormalizationPrescriptionSettings, Spinney, UVgenerationSettings,
            approx::integrated::Integrated,
            hedge_poset::ForestNode,
            lorentz::conventional_local_algebra,
            rstar::{CountertermCache, RStarPlan},
        },
    };

    use super::*;

    impl Graph {
        // The former sequential implementation is an independent traversal oracle.
        fn uv_rescaled_sequential(
            &self,
            replacement_subgraph: &SuBitGraph,
            n_loops: usize,
            lmb: &LoopMomentumBasis,
            atom: &Atom,
        ) -> Atom {
            let mom_reps = self.uv_wrapped_replacement(replacement_subgraph, lmb, &[W_.x___]);
            let mut atomarg = atom.replace_multiple(&mom_reps);

            for edge in &lmb.loop_edges {
                atomarg = atomarg
                    .replace(GS.emr_mom(*edge, W_.x___))
                    .with(GS.emr_mom(*edge, W_.x___) / GS.rescale);
            }

            atomarg = atomarg
                .replace(GS.m_uv_vacuum)
                .with(Atom::var(GS.m_uv_vacuum) / GS.rescale);

            atomarg = atomarg
                .replace(GS.integrated_loop_scale)
                .with(Atom::var(GS.integrated_loop_scale) * GS.rescale);

            let tsquare = Atom::var(GS.rescale).pow(2);
            let m_uv_expansion_sq = Atom::var(GS.m_uv_expansion).pow(2);
            let m_uv_vacuum_sq = Atom::var(GS.m_uv_vacuum).pow(2);

            atomarg = atomarg
                .replace(GS.den(W_.a_, W_.mom_, W_.mass_, W_.prop_))
                .with_map(move |m| {
                    let edge = m.get(W_.a_).unwrap().to_atom();
                    let momentum = m.get(W_.mom_).unwrap().to_atom();
                    let mass = m.get(W_.mass_).unwrap().to_atom();
                    let propagator = m.get(W_.prop_).unwrap().to_atom();

                    let (mass, propagator) = if mass == m_uv_expansion_sq {
                        (mass, propagator * &tsquare)
                    } else {
                        (
                            mass * &tsquare + &m_uv_expansion_sq,
                            propagator * &tsquare + &m_uv_expansion_sq * &tsquare - &m_uv_vacuum_sq,
                        )
                    };

                    GS.den(edge, momentum, mass, propagator) / &tsquare
                })
                .replace(function!(GS.den, W_.a_, W_.mom_, W_.a___))
                .with_map(move |m| {
                    let mut f = symbolica::atom::FunctionBuilder::new(GS.den);
                    f = f.add_arg(m.get(W_.a_).unwrap().to_atom());
                    f = f.add_arg(
                        (m.get(W_.mom_).unwrap().to_atom() * GS.rescale)
                            .expand()
                            .replace(GS.rescale)
                            .with(Atom::Zero),
                    );
                    f = f.add_arg(m.get(W_.a___).unwrap().to_atom());
                    f.finish()
                });

            atomarg *= Atom::var(GS.rescale).pow(-4 * n_loops as i64);
            atomarg
        }
    }

    #[test]
    fn uv_rescaled_preserves_sequential_nested_metadata_and_denominator_arities() -> Result<()> {
        test_initialise()?;
        let graph: Graph = finalized_runtime_dot!(
            digraph G {
                graph [projector=1];
                node [num=1];
                A -> A [particle="scalar_1" num=1 id=0 lmb_id=0
                    source="{ufo_order:0}" sink="{ufo_order:1}"];
                B -> B [particle="scalar_1" num=1 id=1 lmb_id=1
                    source="{ufo_order:0}" sink="{ufo_order:1}"];
                A -> B [particle="scalar_1" num=1 id=2
                    source="{ufo_order:2}" sink="{ufo_order:2}"];
            }, "scalars"
        )?;
        let lmb = &graph.loop_momentum_basis;
        assert_eq!(lmb.loop_edges.len(), 2);
        let empty = graph.empty_subgraph::<SuBitGraph>();
        let q = function!(GS.emr_mom, 0);
        let k = function!(GS.emr_mom, 1);
        let p = function!(GS.emr_mom, 7);
        let mass = Atom::var(GS.m_uv_vacuum);
        let consumed = Atom::var(GS.integrated_loop_scale);
        let physical_mass = Atom::var(symbol!("uv_rescaling_test_mass")).pow(2);
        let deformed_mass = Atom::var(GS.m_uv_expansion).pow(2);
        let metadata = function!(symbol!("uv_rescaling_test_index"), &mass, &consumed);
        let inner = GS.den(
            0,
            &q + &p,
            &physical_mass,
            (&q + &p).pow(2) - &physical_mass,
        );
        let nested_momenta = [
            function!(GS.emr_mom, 0, function!(GS.emr_mom, 1, &metadata)),
            function!(GS.emr_mom, 1, function!(GS.emr_mom, 0, &metadata)),
            function!(GS.emr_mom, 0, function!(GS.emr_mom, 0, &metadata)),
            function!(GS.emr_mom, 7, function!(GS.emr_mom, 1, &metadata)),
            function!(GS.emr_mom, 0, &mass, &consumed),
        ];
        let mut inputs = nested_momenta.to_vec();
        inputs.extend([
            function!(GS.emr_mom),
            &q + &k + &p + mass.pow(3) * consumed.pow(4),
            function!(GS.den),
            function!(GS.den, &inner),
            function!(GS.den, 2, &q + &p),
            function!(GS.den, 2, &q + &p, &inner),
            GS.den(2, &q + &p, &physical_mass, &inner),
            function!(GS.den, 2, &q + &p, &inner, 3, &metadata),
            GS.den(2, &q + &p, &deformed_mass, q.pow(2) - mass.pow(2)),
            (Atom::one() + &q * &k) / inner.pow(3),
        ]);
        // Repeated denominators in distinct terms exercise bounded RHS reuse.
        inputs.push((0..160).fold(Atom::Zero, |sum, i| {
            sum + function!(symbol!("uv_rescaling_test_coefficient"), i) / inner.pow(1 + i % 3)
        }));
        for (index, input) in inputs.iter().enumerate() {
            // Empty routing deliberately tests all loop labels, including those
            // outside the replacement subgraph, as in an already expanded child.
            let expected = graph.uv_rescaled_sequential(&empty, 2, lmb, input);
            let actual = graph.uv_rescaled(&empty, 2, lmb, input);
            assert_eq!(actual, expected, "sequential rescaling fixture {index}");
        }

        // Physical expressions also agree after the Laurent/Taylor projection.
        for mass_squared in [&physical_mass, &deformed_mass] {
            let denominator = GS.den(0, &q + &p, mass_squared, (&q + &p).pow(2) - mass_squared);
            let input =
                (Atom::one() + &q * &k + mass.pow(2)) * consumed.pow(4) / denominator.pow(3);
            let expected = graph.uv_rescaled_sequential(&empty, 2, lmb, &input);
            let actual = graph.uv_rescaled(&empty, 2, lmb, &input);
            assert_eq!(actual, expected);
            assert_eq!(
                actual.series(GS.rescale, Atom::Zero, 0)?.to_atom(),
                expected.series(GS.rescale, Atom::Zero, 0)?.to_atom(),
                "Taylor projection with mass {mass_squared}"
            );
        }
        Ok(())
    }

    #[test]
    fn uv_rescaled_has_expected_hard_measure_and_consumed_scale() -> Result<()> {
        test_initialise()?;
        let graph: Graph = finalized_runtime_dot!(
            digraph G {
                graph [projector=1];
                node [num=1];
                A -> A [particle="scalar_1" num=1 id=0 lmb_id=0
                    source="{ufo_order:0}" sink="{ufo_order:1}"];
            }, "scalars"
        )?;
        let q = function!(GS.emr_mom, 0);
        let p = function!(GS.emr_mom, 7);
        let t = Atom::var(GS.rescale);
        let mass = Atom::var(symbol!("uv_rescaling_physical_mass")).pow(2);
        let expansion = Atom::var(GS.m_uv_expansion).pow(2);
        let vacuum = Atom::var(GS.m_uv_vacuum).pow(2);
        let consumed = Atom::var(GS.integrated_loop_scale).pow(4);
        let input = &vacuum * &consumed / GS.den(0, &q + &p, &mass, (&q + &p).pow(2) - &mass);
        let actual = graph.uv_rescaled(
            &graph.empty_subgraph::<SuBitGraph>(),
            1,
            &graph.loop_momentum_basis,
            &input,
        );
        let expected = &vacuum * &consumed
            / GS.den(
                0,
                &q,
                &mass * t.pow(2) + &expansion,
                q.pow(2) + Atom::num(2) * &t * &q * &p + t.pow(2) * (p.pow(2) - &mass + &expansion)
                    - &vacuum,
            );
        // Expansion does not descend into function arguments automatically.
        let expand_propagator = |value: Atom| {
            value
                .replace(GS.den(W_.a_, W_.mom_, W_.mass_, W_.prop_))
                .with_map(|m| {
                    GS.den(
                        m.get(W_.a_).unwrap().to_atom(),
                        m.get(W_.mom_).unwrap().to_atom(),
                        m.get(W_.mass_).unwrap().to_atom(),
                        m.get(W_.prop_).unwrap().to_atom().expand(),
                    )
                })
        };
        assert!(
            (expand_propagator(actual) - expand_propagator(expected))
                .expand()
                .is_zero()
        );
        Ok(())
    }

    // The old contraction policy is retained only as a traversal oracle.
    fn expanded_grow_oracle(
        integrand: &Full4dCts,
        ctx: &UVCtx<'_>,
        current: &ForestNode<'_>,
        given: &ForestNode<'_>,
    ) -> Result<Atom> {
        let reduced = current.reduced_subgraph(given);
        let numerator = ctx
            .graph
            .numerator(&reduced, given.subgraph())
            .to_d_dim(GS.dim)
            .get_single_atom()
            .unwrap();
        let input =
            integrand.atom() * numerator / ctx.graph.denominator(&reduced, ctx.model, |_| 1);
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let contracted = SymbolicTensor::infer_indexed(cooking.try_cook(input.as_view())?)?
            .contract(ContractSettings {
                rank_one: false,
                collect_chains: false,
                collect_traces: false,
                expand: true,
                ..Default::default()
            })?;
        Ok(cooking.uncook(contracted.expression().as_view()))
    }

    fn canonical_growth_tensor(expression: &Atom) -> Result<Atom> {
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let tensor = SymbolicTensor::infer_indexed(cooking.try_cook(expression.as_view())?)?
            .simplify_algebra(&AlgebraSettings {
                gamma: Some(GammaSimplifySettings::canonical()),
                color: Some(ColorSimplifySettings::default()),
                epsilon: true,
                ..Default::default()
            })?
            .to_dots()?
            .expanded(None, false)?
            .canonize()?;
        Ok(cooking.uncook(tensor.expression().as_view()).expand())
    }

    fn assert_growth_tensor_eq(actual: &Atom, expected: &Atom, stage: &str) -> Result<()> {
        // Cancel identical tensor terms before canonicalizing dummy indices.
        // Canonicalizing a large rational sum as one tensor network can dwarf
        // the UV calculation itself, while exact zero needs no relabeling.
        let difference = (actual - expected).expand().together();
        if difference.is_zero() {
            return Ok(());
        }
        let difference = canonical_growth_tensor(&difference)?;
        assert!(
            difference.together().is_zero(),
            "{stage}: candidate {actual}; expanded {expected}; difference {difference}"
        );
        Ok(())
    }

    /// The settings of the growth cases.
    fn growth_settings() -> UVgenerationSettings {
        UVgenerationSettings {
            renormalization_prescription: RenormalizationPrescriptionSettings {
                log_divergent: ApproximationType::PolePart,
                massive_power_divergent: ApproximationType::PolePart,
                massless_power_divergent: ApproximationType::PolePart,
                ..Default::default()
            },
            vakint: crate::uv::settings::VakintSettings {
                evaluation_methods: vec!["rustred".into()],
                normalization: "FMFTandMATAD".into(),
                additional_normalization: "1".into(),
                ..Default::default()
            },
            ..Default::default()
        }
    }

    /// The first graph of the process with its plan and its catalogue, and the place of a one-loop child if `nested`.
    fn growth_fixture(
        model: &crate::model::Model,
        settings: &UVgenerationSettings,
        external_pdg: i64,
        loops: usize,
        rule: &str,
        nested: bool,
    ) -> Result<(Graph, RStarPlan, Vec<Spinney>, Option<usize>)> {
        let options = GenerationOptions::default()
            .with_loop_count(loops, loops)?
            .max_vertices(2 * loops)
            .allow_self_loops(false)
            .projector(Atom::one())
            .numerator_grouping(NumeratorGrouping::None)
            .with_graph_filter(GenerationFilter::VertexAllow(vec![VertexSelector::Name(
                rule.into(),
            )]))
            .with_graph_filter(GenerationFilter::LoopOneParticleIrreducible)
            .threads(1);
        let generated = Process::new([external_pdg], [external_pdg])
            .generate_diagrams(Arc::new(model.clone()), &options)?;
        let mut fixture = None;
        for diagram in generated.diagrams {
            let graph = diagram.to_gamma_loop_graph(None, true)?;
            let mark = graph
                .iter_edges()
                .find_map(|(pair, edge, _)| pair.is_paired().then_some(edge))
                .unwrap();
            let plan = RStarPlan::new(&graph, model, mark, settings)?;
            let catalogue = graph.classified_spinneys(
                &plan.support,
                model,
                settings,
                &graph.loop_momentum_basis,
            )?;
            let child = catalogue.iter().position(|spinney| {
                spinney.filter() != &plan.support
                    && graph.n_loops(spinney.filter()) == 1
                    && graph
                        .iter_edges_of(spinney.filter())
                        .filter(|(pair, _, _)| pair.is_paired())
                        .count()
                        == 2
            });
            if !nested || child.is_some() {
                fixture = Some((graph, plan, catalogue, child));
                break;
            }
        }
        fixture.ok_or_else(|| eyre!("no growth fixture for {rule} at {loops} loops"))
    }

    fn growth_parity_case(
        external_pdg: i64,
        loops: usize,
        rule: &str,
        nested: bool,
        repetitions: usize,
        integrate: bool,
    ) -> Result<()> {
        test_initialise()?;
        let model = load_generic_model("sm");
        let settings = growth_settings();
        let (graph, plan, catalogue, child) =
            growth_fixture(&model, &settings, external_pdg, loops, rule, nested)?;
        let overall = catalogue
            .iter()
            .find(|spinney| spinney.filter() == &plan.support)
            .unwrap();
        let empty = Spinney::empty(&graph);
        let given_spinney = if nested {
            &catalogue[child.unwrap()]
        } else {
            &empty
        };
        let current = ForestNode {
            spinney: overall,
            topo_order: 0,
        };
        let given = ForestNode {
            spinney: given_spinney,
            topo_order: 0,
        };
        let vakint = vakint::Vakint::new()?;
        let input = if nested {
            let poles = CountertermCache::default().counterterm(
                &graph,
                given.subgraph(),
                &model,
                &vakint,
                &settings,
            )?;
            assert!(
                !poles.is_zero(),
                "the nested tensor insertion must be nonzero"
            );
            Full4dCts::from_counterterm_product(poles, graph.n_loops(given.subgraph()))
        } else {
            Full4dCts(Atom::one())
        };
        let ctx = UVCtx::new(&graph, &model, &settings);
        let mut times = [Vec::new(), Vec::new()];
        let mut outputs = [None, None];
        for iteration in 0..repetitions {
            for old in if iteration % 2 == 0 {
                [true, false]
            } else {
                [false, true]
            } {
                let started = Instant::now();
                let lmb = uv_lmb(&ctx, &current, &given)?;
                let grown = if old {
                    let reduced = current.reduced_subgraph(&given);
                    let n_loops = graph.n_loops(current.subgraph());
                    let expanded = expanded_grow_oracle(black_box(&input), &ctx, &current, &given)?;
                    graph.uv_rescaled(&reduced, n_loops, &lmb, &expanded)
                } else {
                    grow(black_box(&input), &ctx, &current, &given, &lmb)?
                };
                let grow_seconds = started.elapsed().as_secs_f64();
                let local = -t(&grown, &ctx, &current, &given)?;
                let total_seconds = started.elapsed().as_secs_f64();
                times[usize::from(old)].push((grow_seconds, total_seconds));
                outputs[usize::from(old)] = Some(local);
            }
        }
        let [Some(actual), Some(expected)] = outputs else {
            unreachable!()
        };
        for (expanded, values) in times.iter_mut().enumerate() {
            values.sort_by(|a, b| a.1.total_cmp(&b.1));
            let (grow_seconds, local_seconds) = values[values.len() / 2];
            debug_tags!(#uv, #profile, #growth;
                rule, loops, nested, expanded = expanded != 0,
                debug_assertions = cfg!(debug_assertions), repetitions,
                grow_seconds, taylor_and_cleanup_seconds = local_seconds - grow_seconds,
                local_seconds,
                "Compared factorized and expanded local UV growth"
            );
        }
        assert_growth_tensor_eq(actual.atom(), expected.atom(), "local Taylor polynomial")?;
        let mut pole_seconds = [0.0, 0.0];
        if integrate {
            let mut integration = settings.vakint.true_settings();
            integration.number_of_terms_in_epsilon_expansion = loops as i64 + 1;
            let integrator = Integrated::new(&vakint, &integration);
            let started = Instant::now();
            let actual = integrator
                .run(&actual, &ctx, &current, &given, &current, &given)?
                .physical_pole_atom();
            pole_seconds[0] = started.elapsed().as_secs_f64();
            let started = Instant::now();
            let expected = integrator
                .run(&expected, &ctx, &current, &given, &current, &given)?
                .physical_pole_atom();
            pole_seconds[1] = started.elapsed().as_secs_f64();
            assert!(
                !canonical_growth_tensor(&expected)?.is_zero(),
                "the {rule} fixture must exercise nonzero UV poles"
            );
            assert_growth_tensor_eq(&actual, &expected, "integrated poles")?;
            debug_tags!(#uv, #profile, #growth;
                rule, loops, nested,
                factorized_pole_seconds = pole_seconds[0],
                expanded_pole_seconds = pole_seconds[1],
                "Compared factorized and expanded integrated UV poles"
            );
        }
        Ok(())
    }

    #[test]
    fn factorized_growth_matches_quartic_gluon_taylor_and_poles() -> Result<()> {
        growth_parity_case(21, 2, "V_37", false, 1, true)
    }

    #[test]
    fn factorized_growth_matches_open_quark_taylor_and_poles() -> Result<()> {
        growth_parity_case(2, 1, "V_135", false, 1, true)
    }

    #[test]
    fn factorized_growth_matches_nested_gluon_counterterm_taylor_and_poles() -> Result<()> {
        growth_parity_case(21, 2, "V_36", true, 1, true)
    }

    #[test]
    #[ignore = "manual local UV timing; includes Taylor and cleanup to detect shifted work"]
    fn factorized_growth_local_uv_timing() -> Result<()> {
        for (pdg, loops, rule, nested) in [
            (21, 2, "V_37", false),
            (2, 1, "V_135", false),
            (21, 2, "V_36", false),
            (21, 2, "V_36", true),
        ] {
            growth_parity_case(pdg, loops, rule, nested, 5, false)?;
        }
        Ok(())
    }

    #[test]
    #[ignore = "manual rescaling microbenchmark; run in release for performance comparisons"]
    fn uv_rescaled_dressed_two_loop_gluon_microbenchmark() -> Result<()> {
        test_initialise()?;
        let model = load_generic_model("sm");
        let options = GenerationOptions::default()
            .with_loop_count(2, 2)?
            .max_vertices(4)
            .allow_self_loops(false)
            .projector(Atom::one())
            .numerator_grouping(NumeratorGrouping::None)
            .with_graph_filter(GenerationFilter::VertexAllow(vec![VertexSelector::Name(
                "V_36".into(),
            )]))
            .with_graph_filter(GenerationFilter::LoopOneParticleIrreducible)
            .threads(1);
        let generated = Process::new([21_i64], [21_i64])
            .generate_diagrams(Arc::new(model.clone()), &options)?;
        let graph = generated
            .diagrams
            .into_iter()
            .next()
            .ok_or_else(|| eyre!("missing two-loop gluon fixture"))?
            .to_gamma_loop_graph(None, true)?;
        let subgraph = graph.full_filter();
        let lmb = graph.lmb_of(&subgraph);
        let input = graph
            .numerator(&subgraph, &graph.empty_subgraph())
            .to_d_dim(GS.dim)
            .get_single_atom()
            .unwrap()
            / graph.denominator(&subgraph, &model, |_| 1);
        // Graph generation, dressing, and equality checking are outside timings.
        for expanded in [false, true] {
            let input = if expanded {
                input.expand()
            } else {
                input.clone()
            };
            let expected = graph.uv_rescaled_sequential(&subgraph, 2, &lmb, &input);
            assert_eq!(graph.uv_rescaled(&subgraph, 2, &lmb, &input), expected);
            let mut sequential = Vec::new();
            let mut optimized = Vec::new();
            for iteration in 0..6 {
                // Alternate order to reduce warm-cache bias.
                for old in if iteration % 2 == 0 {
                    [true, false]
                } else {
                    [false, true]
                } {
                    let started = Instant::now();
                    let output = if old {
                        graph.uv_rescaled_sequential(&subgraph, 2, &lmb, black_box(&input))
                    } else {
                        graph.uv_rescaled(&subgraph, 2, &lmb, black_box(&input))
                    };
                    let elapsed = started.elapsed();
                    let _ = black_box(output);
                    if old {
                        sequential.push(elapsed);
                    } else {
                        optimized.push(elapsed);
                    }
                }
            }
            sequential.sort();
            optimized.sort();
            debug_tags!(#uv, #profile, #rescaling;
                expanded, debug_assertions = cfg!(debug_assertions),
                sequential_median_seconds = sequential[3].as_secs_f64(),
                optimized_median_seconds = optimized[3].as_secs_f64(),
                speedup = sequential[3].as_secs_f64() / optimized[3].as_secs_f64(),
                "Dressed two-loop gluon rescaling microbenchmark"
            );
        }
        Ok(())
    }

    #[test]
    fn rescaling_moves_out_of_multilinear_heads() -> Result<()> {
        test_initialise()?;
        let t = Atom::var(GS.rescale);
        let [a, b, c] = ["a", "b", "c"].map(|name| {
            function!(
                symbol!(&format!("local_4d_multilinear_{name}")),
                SPENSO_TAG.chain_in,
                SPENSO_TAG.chain_out
            )
        });

        // Laurent orders in a factor projector are distributed over the head.
        let input = cyclic([&a / &t + &b * &t, c.clone()]);
        let pulled = pull_rescale_out_of_multilinear_heads(&input);
        assert_eq!(
            pulled,
            cyclic([a.clone(), c.clone()]) / &t + &t * cyclic([b.clone(), c.clone()])
        );

        // A trace head moves the pulled power out of its own arguments.
        let traced = trace(
            Atom::var(symbol!("local_4d_multilinear_rep")),
            [&a / &t, c.clone()],
        );
        assert_eq!(
            pull_rescale_out_of_multilinear_heads(&traced),
            trace(
                Atom::var(symbol!("local_4d_multilinear_rep")),
                [a.clone(), c.clone()]
            ) / &t
        );

        // An order whose coefficients cancel is dropped, not left as a zero
        // argument of the head.
        let x = Atom::var(symbol!("local_4d_multilinear_x"));
        let cancelling = cyclic([(t.pow(-1) + &x) * (t.pow(-1) - &x) * &a, c.clone()]);
        assert_eq!(
            pull_rescale_out_of_multilinear_heads(&cancelling),
            cyclic([a.clone(), c.clone()]) / t.pow(2) + cyclic([-(&x * &x * &a), c.clone()])
        );

        // A `Linear` head keeps a bare power of the rescaling as an argument:
        // Symbolica moves scalar factors out of product arguments only.
        let linear = symbol!("local_4d_multilinear_linear"; Linear);
        let bare = function!(linear, t.pow(-1), &c);
        let moved = function!(linear, 1, &c) / &t;
        assert_ne!(bare, moved, "the fixture keeps 1/t inside the head");
        assert_eq!(pull_rescale_out_of_multilinear_heads(&bare), moved);

        // A power of the rescaling inside a head that is not multilinear stays.
        let opaque = function!(symbol!("local_4d_multilinear_opaque"), &a / &t);
        let untouched = cyclic([opaque, c]);
        assert_eq!(pull_rescale_out_of_multilinear_heads(&untouched), untouched);
        Ok(())
    }

    /// A closed fermion loop with chiral projectors. The factors of its trace
    /// sit in a `cyclic` projector, so the rescaled loop momentum leaves `1/t`
    /// in the projector's arguments, where the series expansion in `t` fails
    /// with a pole in a function argument. The plain forest's Taylor step
    /// moves it out first, which gives the expansion with `t^-2` moved out of
    /// the trace by hand.
    #[test]
    fn taylor_of_chiral_trace_with_rescaled_momentum() -> Result<()> {
        test_initialise()?;
        let t = Atom::var(GS.rescale);
        let momentum = function!(GS.emr_mom, 0, Minkowski {}.new_rep(GS.dim).to_symbolic([]));
        let projm = function!(AGS.projm, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out);
        let projp = function!(AGS.projp, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out);
        let chiral_trace = |slashed: &Atom| {
            trace(
                bis!(4),
                [
                    gamma!(slashed.clone()),
                    projm.clone(),
                    gamma!(slashed.clone()),
                    projp.clone(),
                ],
            )
        };
        let square = Atom::var(symbol!("local_4d_chiral_trace_q2"));
        let mass = Atom::var(symbol!("local_4d_chiral_trace_m2"));
        let scalars = t.pow(-4) / (&square + t.pow(2) * &mass).pow(2);

        let rescaled = chiral_trace(&(&momentum / &t)) * &scalars;
        let scaled_out = chiral_trace(&momentum) * t.pow(-2) * &scalars;
        assert_ne!(
            rescaled, scaled_out,
            "the fixture keeps 1/t inside the trace"
        );

        let algebra = conventional_local_algebra();
        let expected = taylor_at_unit_scale(&scaled_out, &algebra, 0)?;
        assert!(!expected.is_zero());
        let pulled = pull_rescale_out_of_multilinear_heads(&rescaled);
        assert_eq!(taylor_at_unit_scale(&pulled, &algebra, 0)?, expected);
        Ok(())
    }

    /// The value of a child and the numerator around it with one name for a sum in each: the step that sets the closed
    /// factors aside refuses it.
    #[test]
    fn one_name_in_a_child_and_in_the_numerator_is_refused() -> Result<()> {
        use crate::uv::open_places_tests::{Case, check, full, name, q, x};
        test_initialise()?;
        let model = load_generic_model("sm");
        let settings = growth_settings();
        let (graph, plan, catalogue, _) = growth_fixture(&model, &settings, 2, 1, "V_135", false)?;
        let overall = catalogue
            .iter()
            .find(|spinney| spinney.filter() == &plan.support)
            .unwrap();
        let empty = Spinney::empty(&graph);
        let node = |spinney| ForestNode {
            spinney,
            topo_order: 0,
        };
        let (current, given) = (node(overall), node(&empty));
        let ctx = UVCtx::new(&graph, &model, &settings);
        let lmb = uv_lmb(&ctx, &current, &given)?;
        let around = grow(&Full4dCts(Atom::one()), &ctx, &current, &given, &lmb)?;
        let mut slots: std::collections::BTreeMap<String, (Atom, usize)> = Default::default();
        around.as_view().visitor(&mut |part| {
            if let AtomView::Fun(f) = part
                && f.get_symbol() == Minkowski::selfless_symbol()
                && f.get_nargs() == 2
            {
                let slot = slots.entry(part.to_canonical_string());
                slot.or_insert_with(|| (part.to_owned(), 0)).1 += 1;
            }
            true
        });
        println!("the slots of the numerator: {slots:?}");
        let (own, _) = slots
            .into_values()
            .find(|(_, times)| *times == 2)
            .ok_or_else(|| eyre!("no summed index in {around}"))?;
        let read = |value: &Atom| Ok(value.expand());
        let grown = |child: Atom| -> Result<Atom> {
            let grown = grow(&Full4dCts(child), &ctx, &current, &given, &lmb)?;
            Ok(t(&grown, &ctx, &current, &given)?.atom().clone())
        };
        let slot = |one: bool| if one { own.clone() } else { full(&name(97)) };
        check(&[
            Case::new("a square in the child", "split_product", &read, |one| {
                grown(q(1, slot(one)).pow(2))
            }),
            Case::new(
                "a closed sum in the child",
                "split_product_inside",
                &read,
                |one| grown(q(1, slot(one)) * q(2, slot(one)) + x()),
            ),
        ])
    }

    /// The extra order of the root (D2A, `root_extra_taylor_order`) reaches
    /// the truncated contraction as well as the series in `t`: an open-index
    /// factor whose expansion runs past the degree keeps its higher orders.
    /// With `f = Q0^mu/t + Q1^mu + t Q2^mu + t^2 Q3^mu` times `Q0_mu / t`
    /// (degree 2), the orders through `extra` equal the complete contraction
    /// expanded to `extra`; at `extra = 2` the term `Q3.Q0` is there, which a
    /// truncation at depth zero drops.
    #[test]
    fn taylor_at_unit_scale_keeps_the_extra_orders_of_open_factors() -> Result<()> {
        test_initialise()?;
        let t = Atom::var(GS.rescale);
        let mu = Minkowski {}
            .new_rep(GS.dim)
            .to_symbolic([Atom::var(symbol!("local_4d_extra_order_mu"))]);
        let q = |id: i64| function!(GS.emr_mom, id, mu.clone());
        let open = q(0) / &t + q(1) + &t * q(2) + t.pow(2) * q(3);
        let rescaled = open * q(0) / &t;
        let algebra = conventional_local_algebra();
        let complete = contract_to_dots(&rescaled, &algebra)?;
        let reference = |extra: i64| -> Result<Atom> {
            Ok(complete
                .series(GS.rescale, Atom::Zero, extra)
                .map_err(|error| eyre!("{error}"))?
                .to_atom()
                .replace(GS.rescale)
                .with(Atom::num(1))
                .expand())
        };
        let mut values = Vec::new();
        for extra in 0..=2 {
            let value = taylor_at_unit_scale(&rescaled, &algebra, extra)?.expand();
            let expected = reference(extra)?;
            assert!(
                (&value - &expected).expand().is_zero(),
                "extra order {extra}: {value} against the complete contraction {expected}"
            );
            values.push(value);
        }
        let gained = (&values[2] - &values[0]).expand();
        let q3_q0 = contract_to_dots(&(q(3) * q(0)), &algebra)?;
        assert!(
            (&gained - &q3_q0).expand().is_zero(),
            "order 2 adds Q3.Q0 only: {gained} against {q3_q0}"
        );
        Ok(())
    }
}
