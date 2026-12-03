//! The adapter from a [`FactorizedNumerator`] to a value: idenso contracts,
//! vakint evaluates (helper VH, numerator assignment, lane rstar-interface).
//!
//! 1. CONTRACT with idenso only: `projector.tensor · Π factors` through
//!    [`contract_with_idenso`] (the R* production chain: cook with
//!    reversible encoding and representation payloads, `infer_indexed`,
//!    `simplify_algebra{gamma: canonical(), epsilon: true}`, `to_dots`,
//!    uncook). The result is a closed scalar in EDGE momentum dot products
//!    `g(Q(e, mink(D)), Q(f, mink(D)))` (idenso's dot notation).
//! 2. MAP each edge dot to vakint's `dot` of the edges' momenta in vakint's
//!    p-integral notation: the value's loop momenta become `k(1..L)` in order
//!    and its external momentum `orientation · p(1)`, `p(1)` flowing INTO the
//!    graph through the external leg of smallest edge id (among the legs
//!    carrying it: soft legs are skipped): exactly the
//!    convention of vakint's FeynKit ingress (`VakintExpression::from_diagram`
//!    for a propagator graph), so that a DOT graph reaches vakint here in the
//!    same notation as through that ingress (lane refpath's chain).
//! 3. EVALUATE with vakint's existing p path: `prefactor ×
//!    dot(p(1), p(1))^projector.p2_power × scalar × topo(Π prop(id, edge(s,t),
//!    momentum, 0, power))` with `D → 4 − 2ε`, through `Vakint::evaluate`
//!    (the direct lowering of plain requests, its zero-sector pruning switch,
//!    `fold_requests`, one RustRed reduction per folded channel, the p
//!    finaliser). The folded channel inputs are available, as for every
//!    evaluation, through the existing gate observers
//!    ([`crate::rustred_evaluation::p_gate::observe`]).
//!
//! 4. OPEN SLOTS ([`FactorizedNumerator::open_slots`]: the ports no
//!    projector closes, and slots of the projector that are not ports; e.g. a
//!    propagator-type R* remainder whose external indices the caller keeps):
//!    the edge momenta and metrics idenso leaves open carry the CALLER's
//!    indices (`mink(D, a)` -> `a`) into vakint's `k(i, a)`, `p(1, a)`,
//!    `g(a, b)`; vakint's tensor prepass (feynkit-tensor's reducer with `p(1)`
//!    external) reduces them. [`evaluate_factorized`] returns `Σ c_S T_S`,
//!    `T_S` products of vakint's `g(a, b)` and `p(1, a)` in the orientation of
//!    step 2; [`evaluate_factorized_ports`] returns the same value in the
//!    CALLER's notation (`spenso::g(slot, slot)`, `Q(x, slot)` of the
//!    external leg `x` of the value's own `p(1)`, `spenso::dot(Q(x, mink(D)),
//!    Q(x, mink(D)))`). A soft external leg (all-zero momentum vector) may
//!    carry ports. For a MARKED value (and on the ports entry, which marks
//!    what it is given) at most [`MAX_OPEN_PORTS`] open Lorentz slots, no
//!    open spinor slot, no integer index; a value without new features keeps
//!    the base's behaviour on the old entries (no such limit).
//!
//! 5. TEXTS ARE NOT IDENTIFIERS. The `input` of [`FactorizedValue`] and
//!    [`PortsValue`] is the integrand as vakint contracted it: a closed record
//!    is contracted with its edge momenta in its loop basis
//!    (`VAKINT_P_CLOSED_ROUTING=off` keeps the edge momenta), so the text of
//!    `input` changes with the route while its value does not; it is not a
//!    stable identifier of the record. The requests vakint hands to RustRed
//!    are the same on every route, but their text, as every Symbolica text,
//!    depends on the order in which symbols were first used in the process
//!    (the order of the factors of a request's label, the order of a call's
//!    channels): a digest of request or value texts identifies an evaluation
//!    only between processes with the same history of first uses.
//!
//! No numerator algebra happens here beyond idenso's; the mapping of step 2 is
//! linear substitution. `prefactor` is the caller's scalar (colour, couplings,
//! graph weight, projection normalisation: e.g. `value.prefactor.total()`
//! times a normalisation), multiplied once.

use std::time::Instant;

use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder};

use super::{Endpoint, FactorizedError, FactorizedKind, FactorizedNumerator, Result, names};
use crate::symbols::S;
use crate::utils::vakint_macros::vk_symbol;
use crate::{Vakint, VakintSettings};

/// The reference of the tests: the value of [`evaluate_factorized`] on
/// vakint's former route for an open tensor (the open loop indices mapped to
/// vakint's notation and reduced by vakint's tensor prepass inside
/// `Vakint::evaluate`), on the same pinned settings; `None` for a value whose
/// tensor the adapter does not reduce (the two routes are then one).
#[cfg(test)]
pub(crate) fn evaluate_factorized_prepass_route(
    vakint: &Vakint,
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    prefactor: &Atom,
) -> std::result::Result<Option<Atom>, String> {
    let settings = &pinned_settings(settings);
    let (_, _, reduced) =
        vakint_input_reduced(settings, value, prefactor).map_err(|e| e.to_string())?;
    if !reduced {
        return Ok(None);
    }
    let (input, _, _) =
        vakint_input_parts(settings, value, prefactor, false).map_err(|e| e.to_string())?;
    vakint
        .evaluate(settings, input.as_view())
        .map(Some)
        .map_err(|e| e.to_string())
}

/// A value of [`evaluate_factorized`] and what it was made of.
#[derive(Clone, Debug)]
pub struct FactorizedValue {
    /// The Laurent expansion vakint returns (ε of the settings).
    pub value: Atom,
    /// The integrand handed to `Vakint::evaluate` (numerator × topology, in
    /// ε), for dumps and checks; its text depends on the route (module
    /// documentation, item 5).
    pub input: Atom,
    /// Wall seconds of the idenso contraction and of the vakint evaluation.
    pub contract_seconds: f64,
    pub evaluate_seconds: f64,
}

fn evaluation(detail: impl Into<String>) -> FactorizedError {
    FactorizedError::Evaluation {
        detail: detail.into(),
    }
}

/// Whether `error` is an outcome of the tangent-field sweep (only produced
/// while `rustred_p_sweep.policy` or an entry of its `node_policy` is not
/// `Off`).
fn is_sweep_outcome(error: &crate::VakintError) -> bool {
    use crate::rustred_evaluation::RustRedEvaluationError as E;
    matches!(
        error,
        crate::VakintError::RustRedEvaluation(
            E::PSweepCampaign(_)
                | E::PSweep { .. }
                | E::PSweepOverLimit { .. }
                | E::PSweepUncertified { .. }
                | E::PSweepDataNotFound { .. }
        )
    )
}

/// The vakint momentum of every edge (module documentation, step 2), and
/// `p(1)`.
fn vakint_momenta(value: &FactorizedNumerator) -> Result<(Vec<(usize, Atom)>, Atom)> {
    if !value.has_new_features() {
        return vakint_momenta_v1(value);
    }
    vakint_momenta_oriented(value).map(|(momenta, head, _)| (momenta, head))
}

/// [`vakint_momenta`] and the orientation: vakint's `p(1)` is `into ×` the
/// value's own `p(1)` (the last component of its momentum
/// vectors). vakint's `p(1)` flows INTO the graph through the first external
/// leg (by edge id) that carries the external momentum; a leg whose momentum
/// vector is all zero is a SOFT leg (e.g. the zero-momentum legs of an R*
/// child made propagator-type) and is skipped.
/// Every edge's vakint momentum, vakint's `p(1)` and its orientation.
type OrientedMomenta = (Vec<(usize, Atom)>, Atom, Orientation);

fn vakint_momenta_oriented(value: &FactorizedNumerator) -> Result<OrientedMomenta> {
    let loops = value.loops();
    if value.externals() != 1 {
        return Err(evaluation(format!(
            "a two-point value with one independent external momentum, not {}",
            value.externals()
        )));
    }
    let head = S.p.call(1);
    let legs = value.edges.iter().filter(|edge| edge.is_external());
    let first_leg = legs
        .clone()
        .min_by_key(|edge| edge.id)
        .ok_or_else(|| evaluation("a value without external legs"))?;
    // Unchanged when the first leg by id carries momentum; a soft first leg
    // (all components zero) was refused before and now defers to the first
    // leg that carries the external momentum.
    let soft = |edge: &&super::FactorizedEdge| edge.momentum.iter().all(|c| *c == 0);
    let first = if soft(&first_leg) {
        legs.filter(|edge| !soft(edge))
            .min_by_key(|edge| edge.id)
            .ok_or_else(|| evaluation("every external leg is soft (zero momentum)"))?
    } else {
        first_leg
    };
    if first.momentum[..loops].iter().any(|c| *c != 0) {
        return Err(evaluation("an external leg carries a loop momentum"));
    }
    let along = first.momentum[loops];
    let into = if first.source == Endpoint::External {
        along
    } else {
        -along
    };
    if into != 1 && into != -1 {
        return Err(evaluation("the first external leg does not carry ±p"));
    }
    let mut out = Vec::with_capacity(value.edges.len());
    for edge in &value.edges {
        let mut momentum = Atom::Zero;
        for (i, c) in edge.momentum[..loops].iter().enumerate() {
            if *c != 0 {
                momentum += Atom::num(*c) * S.k.call(i as i64 + 1);
            }
        }
        let c = edge.momentum[loops] * into;
        if c != 0 {
            momentum += Atom::num(c) * &head;
        }
        out.push((edge.id, momentum));
    }
    Ok((
        out,
        head,
        Orientation {
            into,
            leg: first.id,
        },
    ))
}

/// How vakint's `p(1)` relates to the value's own: `p_vakint(1) = into ×
/// p_value(1)`, flowing in through the external leg `leg`.
#[derive(Clone, Copy, Debug)]
struct Orientation {
    into: i64,
    leg: usize,
}

/// The most open Lorentz ports a MARKED propagator-type value may keep (the
/// unmarked values keep the base's behaviour: no limit): the transverse Gram
/// matrix of the tensor reduction with one external momentum is regular at
/// `d = 4` through rank 7 and singular at rank 8 (a spurious `1/(d-4)`);
/// ranks above 6 are not validated. A CONSERVATIVE guard, not
/// the exact condition: the exact one is the open LOOP-tensor rank (an open
/// slot carried by an external momentum adds no loop rank).
pub const MAX_OPEN_PORTS: usize = 6;

/// The open slots ([`FactorizedNumerator::open_slots`]) the p-integral route
/// can return for a MARKED value: Lorentz slots `mink(D, a)` with a
/// non-integer index `a`, at most [`MAX_OPEN_PORTS`]. A closed value passes.
/// Applied in the marked arm of [`vakint_input`] (so in
/// [`evaluate_factorized`] and [`evaluate_factorized_ports`] for marked
/// values, as at its introduction); an unmarked value runs the base's body,
/// which has none of these rules.
fn check_open_ports(value: &FactorizedNumerator) -> Result<()> {
    let open = value.open_slots()?;
    if open.is_empty() {
        return Ok(());
    }
    let ports = |detail: String| FactorizedError::Ports { detail };
    if open.len() > MAX_OPEN_PORTS {
        return Err(ports(format!(
            "{} open slots; a propagator-type value keeps at most {MAX_OPEN_PORTS} open \
             Lorentz slots (close the others with a projector)",
            open.len()
        )));
    }
    for port in &open {
        let Some(slot) = super::as_slot(port.as_view()) else {
            return Err(ports(format!("{port} is not a slot")));
        };
        if slot.rep != names::MINK {
            return Err(ports(format!(
                "open port {port} is not a Lorentz slot: the p-integral route returns open \
                 Lorentz indices only (close the spinor line first)"
            )));
        }
        if i64::try_from(slot.index.as_view()).is_ok() {
            return Err(ports(format!(
                "open port {port} has an integer index: vakint would read a metric g(i, j) of \
                 integer indices as a vector; name the index (hedge(h, k) or a symbol)"
            )));
        }
    }
    Ok(())
}

/// The edge id of idenso's bare momentum `Q(e, mink(D))`.
fn bare_momentum(view: AtomView<'_>) -> Option<i64> {
    let AtomView::Fun(function) = view else {
        return None;
    };
    if function.get_symbol().get_name() != names::MOMENTUM || function.get_nargs() != 2 {
        return None;
    }
    let mut args = function.iter();
    let edge = i64::try_from(args.next()?).ok()?;
    let AtomView::Fun(rep) = args.next()? else {
        return None;
    };
    (rep.get_symbol().get_name() == names::MINK && rep.get_nargs() == 1).then_some(edge)
}

/// The closed scalar of `projector.tensor · Π factors` contracted by idenso
/// and mapped to vakint's dot products of the edge momenta (steps 1 and 2),
/// in the value's dimension symbol; and the seconds of the contraction.
pub fn contract_to_vakint_dots(value: &FactorizedNumerator) -> Result<(Atom, f64)> {
    contract_to_vakint_dots_with(value, true).map(|(mapped, seconds, _)| (mapped, seconds))
}

/// [`contract_to_vakint_dots`] and whether the open tensor was reduced here
/// (`reduce_open_tensor`, tried when `reduce`): then no loop momentum carries
/// an open index and the scalar goes to vakint's integral entry, as the
/// contracted route's.
fn contract_to_vakint_dots_with(
    value: &FactorizedNumerator,
    reduce: bool,
) -> Result<(Atom, f64, bool)> {
    if !value.has_new_features() {
        return contract_to_vakint_dots_v1(value).map(|(mapped, seconds)| (mapped, seconds, false));
    }
    // a marked value: the whole validation (the reserved names, the bounds,
    // the contract, the atom rules, the defined-and-finite fields), as at the
    // entries; an unmarked value is not walked (the base behaviour)
    if super::is_marked(value) {
        value.validate()?;
    }
    // A DIRECT record's analytic line markers `gammalooprs::ep(Q(e, mink(D)), m)`
    // (lane-rows: a tagged skeleton vertex's line weights in a two-point row's
    // physical integral): scalar placeholders through the contraction, vakint's
    // own `ep(q_e, 1)^m` (the line's routed momentum) after it, which
    // `Vakint::evaluate` lifts to the analytic line power (epsilon_raising).
    if matches!(value.kind, FactorizedKind::Direct)
        && let Some(stripped) = direct_line_markers(value)?
    {
        let (momenta, _) = vakint_momenta(value)?;
        let (scalar, seconds, reduced) = contract_to_vakint_dots_with(&stripped.value, reduce)?;
        return Ok((stripped.restore(&momenta, scalar)?, seconds, reduced));
    }
    let (momenta, _) = vakint_momenta(value)?;
    // Open slots (`open_slots`: the ports without a projector,
    // or what a projector leaves open); see below.
    let open_slots = if value.projector.is_none() {
        !value.ports.is_empty()
    } else {
        !value.open_slots()?.is_empty()
    };
    let started = Instant::now();
    // An open tensor is contracted and reduced here, on idenso's typed tensor,
    // the way the contracted route reduces it (`reduce_open_tensor`); vakint's
    // evaluation then receives a scalar numerator whose only open indices are
    // carried by the external momentum and metrics.
    let reduced = if open_slots && reduce && !former_route_only() {
        let phase = crate::p_integral::phases::start();
        let reduced = reduce_open_tensor(value);
        crate::p_integral::phases::end("front.open_tensor_reduction", phase);
        match reduced {
            Ok(reduced) => Some(reduced),
            Err(fallback) => {
                log_open_tensor(value, &format!("fallback:{}", fallback.as_str()));
                None
            }
        }
    } else {
        None
    };
    let reduced_here = reduced.is_some();
    let contracted = match reduced {
        Some(reduced) => reduced,
        // A closed value: idenso contracts the product routed into the loop
        // basis, a polynomial in the loops' and the leg's scalar products
        // (on a five-loop gluon row 101,890 summands in 6 s), instead of one
        // in the dependent edge momenta (11.7 M summands in 470 s); the map
        // below gives the same vakint momenta either way.
        None if !open_slots && reduce && !former_route_only() && closed_routing_enabled() => {
            contract_closed(value)?
        }
        None => value.contract_naively()?,
    };
    let seconds = started.elapsed().as_secs_f64();
    if !reduced_here {
        let phase = crate::p_integral::phases::start();
        let mapped = map_to_vakint(&momenta, contracted, open_slots)?;
        crate::p_integral::phases::end("front.map_to_vakint", phase);
        crate::p_integral::phases::sizes("front.map_to_vakint", mapped.as_view());
        return Ok((mapped, seconds, false));
    }
    // Reduced here: a refusal of the mapping, or a loop momentum that kept an
    // open index, takes the former route (its own value or its own error).
    let fallback = match map_to_vakint(&momenta, contracted, open_slots) {
        Err(_) => OpenTensorFallback::Mapping,
        Ok(_) if forced(OpenTensorFallback::Mapping) => OpenTensorFallback::Mapping,
        Ok(mapped) => {
            if has_loop_index(mapped.as_view()) || forced(OpenTensorFallback::LoopIndex) {
                OpenTensorFallback::LoopIndex
            } else {
                log_open_tensor(value, "reduced");
                return Ok((mapped, seconds, true));
            }
        }
    };
    log_open_tensor(value, &format!("fallback:{}", fallback.as_str()));
    contract_to_vakint_dots_with(value, false)
}

/// A DIRECT record with its analytic line markers replaced by scalar
/// placeholders ([`direct_line_markers`]).
struct StrippedMarkers {
    value: FactorizedNumerator,
    /// (placeholder, edge id)
    markers: Vec<(symbolica::atom::Symbol, usize)>,
}

impl StrippedMarkers {
    /// `scalar` (vakint notation) with every placeholder `x_e` replaced by
    /// vakint's `ep(q_e, 1)` (so `x_e^m` is `ep(q_e, 1)^m`, the marker power
    /// [`crate::p_integral::epsilon_raising`] reads).
    fn restore(&self, momenta: &[(usize, Atom)], scalar: Atom) -> Result<Atom> {
        let mut scalar = scalar;
        for (placeholder, edge) in &self.markers {
            let momentum = momenta
                .iter()
                .find(|(id, _)| id == edge)
                .map(|(_, momentum)| momentum.clone())
                .ok_or_else(|| {
                    evaluation(format!("the line marker of edge {edge}: no routed momentum"))
                })?;
            scalar = scalar
                .replace(Atom::var(*placeholder))
                .with(S.ep.call((&momentum, 1)));
        }
        Ok(scalar)
    }
}

/// `None` when `value` has no analytic line marker; otherwise a clone with
/// every `gammalooprs::ep(Q(e, mink(D)), m)` replaced by `x_e^m` (a scalar
/// placeholder per edge). Refused unless `e` is an internal massless line of
/// the record and `m` a positive integer (the closure kind's marker rules).
fn direct_line_markers(value: &FactorizedNumerator) -> Result<Option<StrippedMarkers>> {
    let has = |atom: &Atom| {
        let mut any = false;
        atom.visitor(&mut |part| {
            any |= matches!(part, AtomView::Fun(f) if f.get_symbol().get_name() == names::LINE_MARKER);
            !any
        });
        any
    };
    let any = value.edges.iter().any(|e| has(&e.factor))
        || value.vertices.iter().any(|v| has(&v.factor))
        || value
            .insertions
            .iter()
            .any(|i| has(&i.factor) || has(&i.coefficient));
    if !any {
        return Ok(None);
    }
    let mut markers = std::collections::BTreeMap::<usize, symbolica::atom::Symbol>::new();
    let mut error: Option<String> = None;
    let mut strip = |atom: &Atom| -> Atom {
        atom.replace_map(|part, _, out| {
            let AtomView::Fun(f) = part else { return };
            if f.get_symbol().get_name() != names::LINE_MARKER || error.is_some() {
                return;
            }
            let args = f.iter().collect::<Vec<_>>();
            let parsed = match args.as_slice() {
                [AtomView::Fun(q), m] if q.get_symbol().get_name() == names::MOMENTUM => q
                    .iter()
                    .next()
                    .and_then(|e| i64::try_from(e).ok())
                    .zip(i64::try_from(*m).ok().filter(|m| *m >= 1)),
                _ => None,
            };
            let Some((e, m)) = parsed else {
                error = Some(format!(
                    "{}: not ep(Q(e, mink(D)), m) with m >= 1",
                    part.to_owned()
                ));
                return;
            };
            let edge = usize::try_from(e).ok().and_then(|e| value.edge(e));
            if !edge.is_some_and(|edge| !edge.is_external() && edge.mass_squared.is_zero()) {
                error = Some(format!(
                    "{}: {e} is not an internal massless line",
                    part.to_owned()
                ));
                return;
            }
            let symbol = *markers
                .entry(e as usize)
                .or_insert_with(|| symbolica::symbol!(&format!("gammalooprs::direct_ep_placeholder_{e}")));
            **out = Atom::var(symbol).pow(Atom::num(m));
        })
    };
    let mut stripped = value.clone();
    for edge in &mut stripped.edges {
        edge.factor = strip(&edge.factor);
    }
    for vertex in &mut stripped.vertices {
        vertex.factor = strip(&vertex.factor);
    }
    for insertion in &mut stripped.insertions {
        insertion.factor = strip(&insertion.factor);
        insertion.coefficient = strip(&insertion.coefficient);
    }
    if let Some(detail) = error {
        return Err(FactorizedError::Graph {
            detail: format!("{}: the line marker {detail}", value.label),
        });
    }
    Ok(Some(StrippedMarkers {
        value: stripped,
        markers: markers.into_iter().map(|(e, s)| (s, e)).collect(),
    }))
}

/// A value's contracted scalar in vakint's notation (module
/// documentation, steps 2 and 4): idenso's dots of edge momenta become
/// vakint's `dot`s of the edges' momenta; with open slots, an edge momentum
/// with an open index becomes the edge's vakint momentum with that index and
/// a metric of two open slots vakint's `g`; nothing of the tensor notation
/// may be left.
fn map_to_vakint(momenta: &[(usize, Atom)], contracted: Atom, open_slots: bool) -> Result<Atom> {
    let lookup = |id: i64| {
        momenta
            .iter()
            .find(|(edge, _)| *edge as i64 == id)
            .map(|(_, momentum)| momentum.clone())
    };
    let unknown = std::cell::Cell::new(None);
    // Each pair of edges' dot is built (and normalised: `dot` is linear) once
    // and reused at every occurrence: the same atom as building it there.
    let mut dots = std::collections::HashMap::<(i64, i64), Atom>::new();
    let mapped = contracted.replace_map(|part, _, out| {
        let AtomView::Fun(function) = part else {
            return;
        };
        // idenso writes a contracted pair as `g(Q(e, mink(D)), Q(f, mink(D)))`
        // (`AlgebraContraction::Fully`) or `dot(..)` of the same arguments.
        if function.get_nargs() != 2 {
            return;
        }
        let symbol = function.get_symbol();
        let name = symbol.get_name();
        if name != names::METRIC && name != "spenso::dot" {
            return;
        }
        let mut args = function.iter();
        let (Some(a), Some(b)) = (
            args.next().and_then(bare_momentum),
            args.next().and_then(bare_momentum),
        ) else {
            return;
        };
        if let Some(dot) = dots.get(&(a, b)) {
            **out = dot.clone();
            return;
        }
        match (lookup(a), lookup(b)) {
            (Some(left), Some(right)) => {
                let dot = S.dot.call((&left, &right));
                **out = dot.clone();
                dots.insert((a, b), dot);
            }
            _ => unknown.set(Some((a, b))),
        }
    });
    if let Some((a, b)) = unknown.get() {
        return Err(evaluation(format!("a dot of unknown edges {a}, {b}")));
    }
    // Open slots: an edge momentum carrying an open index, `Q(e, mink(D, i))`,
    // becomes the edge's vakint momentum with that index (`k(j, i)`,
    // `±p(1, i)`), a metric between two open slots `g(mink(D, a), mink(D, b))`
    // vakint's `g(a, b)`; after `reduce_open_tensor` only the external momentum
    // carries open indices (where it declined, vakint's tensor prepass reduces
    // the loop momenta after its denominator match). A closed value (every
    // index contracted) is unchanged by this.
    let mapped = if open_slots {
        let port_index = |view: AtomView<'_>| match view {
            AtomView::Fun(rep)
                if rep.get_symbol().get_name() == names::MINK && rep.get_nargs() == 2 =>
            {
                rep.iter().nth(1).map(|index| index.to_owned())
            }
            _ => None,
        };
        let indexed = |momentum: &Atom, index: &Atom| {
            momentum.replace_map(|term, _, out| {
                if let AtomView::Fun(vector) = term
                    && (vector.get_symbol() == S.k || vector.get_symbol() == S.p)
                    && vector.get_nargs() == 1
                {
                    **out = FunctionBuilder::new(vector.get_symbol())
                        .add_arg(vector.iter().next().unwrap())
                        .add_arg(index)
                        .finish();
                }
            })
        };
        let unknown = std::cell::Cell::new(None);
        let open = mapped.replace_map(|part, _, out| {
            let AtomView::Fun(function) = part else {
                return;
            };
            let symbol = function.get_symbol();
            let name = symbol.get_name();
            let args = function.iter().collect::<Vec<_>>();
            if args.len() != 2 {
                return;
            }
            if name == names::METRIC
                && let (Some(a), Some(b)) = (port_index(args[0]), port_index(args[1]))
            {
                **out = FunctionBuilder::new(S.g).add_arg(&a).add_arg(&b).finish();
            } else if name == names::MOMENTUM
                && let (Ok(edge), Some(index)) = (i64::try_from(args[0]), port_index(args[1]))
            {
                match lookup(edge) {
                    Some(momentum) => **out = indexed(&momentum, &index),
                    None => unknown.set(Some(edge)),
                }
            }
        });
        if let Some(edge) = unknown.get() {
            return Err(evaluation(format!(
                "an open index on the unknown edge {edge}"
            )));
        }
        open
    } else {
        mapped
    };
    // Nothing of the tensor notation may survive.
    let mut leftover = None;
    mapped.as_view().visitor(&mut |part| {
        if let AtomView::Fun(function) = part {
            let symbol = function.get_symbol();
            let name = symbol.get_name();
            if name == names::MOMENTUM
                || name == "spenso::dot"
                || name == names::MINK
                || name == names::BIS
                || name == names::METRIC
                || name == names::GAMMA
            {
                leftover = Some(part.to_owned());
                return false;
            }
        }
        leftover.is_none()
    });
    if let Some(part) = leftover {
        return Err(evaluation(format!(
            "the contraction left tensor notation: {part}"
        )));
    }
    Ok(mapped)
}

/// Why [`reduce_open_tensor`] left an open tensor to vakint's tensor prepass
/// (the former route, which then evaluates the value exactly as before).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum OpenTensorFallback {
    /// The external leg of vakint's `p(1)` could not be oriented.
    Orientation,
    /// A loop momentum has no edge carrying exactly that momentum (the
    /// record's `loop i edge=e` line missing, or `Q(e)` not `k(i)`).
    LoopBasis,
    /// idenso's contraction of the routed product failed.
    Contraction,
    /// FeynKit's reducer (or idenso's cooking) did not accept the tensor.
    Reducer,
    /// idenso's closing of the reduced tensor failed.
    Closing,
    /// After the reduction a loop momentum still carries an open index.
    LoopIndex,
    /// A five-loop value: the former route keeps `Vakint::evaluate`'s
    /// five-loop master transport.
    FiveLoop,
    /// The reduced scalar's mapping to vakint's notation, or its integrand,
    /// was refused.
    Mapping,
    /// Vakint's integral entry refused the reduced integrand, or the result
    /// check refused its value.
    Integral,
}

impl OpenTensorFallback {
    pub(crate) fn as_str(self) -> &'static str {
        match self {
            Self::Orientation => "orientation",
            Self::LoopBasis => "loop_basis",
            Self::Contraction => "contraction",
            Self::Reducer => "reducer",
            Self::Closing => "closing",
            Self::LoopIndex => "loop_index",
            Self::FiveLoop => "five_loop",
            Self::Mapping => "mapping",
            Self::Integral => "integral",
        }
    }

    /// Every reason, in the order the route can take them.
    #[cfg(test)]
    pub(crate) const ALL: [Self; 9] = [
        Self::FiveLoop,
        Self::Orientation,
        Self::LoopBasis,
        Self::Contraction,
        Self::Reducer,
        Self::Closing,
        Self::Mapping,
        Self::LoopIndex,
        Self::Integral,
    ];
}

#[cfg(test)]
thread_local! {
    /// The tests' forced fallback: the route takes `reason` at its own site,
    /// as if that step had refused.
    pub(crate) static FORCED_FALLBACK: std::cell::Cell<Option<OpenTensorFallback>> =
        const { std::cell::Cell::new(None) };
    /// The tests' view of the last `VAKINT_OPEN_TENSOR` route taken.
    pub(crate) static LAST_ROUTE: std::cell::RefCell<Option<String>> =
        const { std::cell::RefCell::new(None) };
    /// The tests' reference: the entries take the former route everywhere
    /// (no reduction in the adapter), exactly the code before it existed.
    pub(crate) static FORMER_ROUTE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// The tests' idenso error, forced on the next routed closed product.
    static FORCE_ROUTED_CONTRACTION_ERROR: std::cell::RefCell<Option<FactorizedError>> =
        const { std::cell::RefCell::new(None) };
    /// The tests' view of the last closed routing taken.
    static LAST_CLOSED_ROUTE: std::cell::RefCell<Option<String>> =
        const { std::cell::RefCell::new(None) };
}

/// Whether a closed value's product is routed into the loop basis before
/// idenso contracts it (`VAKINT_P_CLOSED_ROUTING=off`: the edge momenta are
/// contracted as they are, the former route; read once).
fn closed_routing_enabled() -> bool {
    static ON: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| {
        !matches!(
            std::env::var("VAKINT_P_CLOSED_ROUTING").as_deref(),
            Ok("off" | "0")
        )
    });
    *ON
}

/// Closed values whose routed contraction failed in idenso and were
/// contracted again on the former route, in this process.
static CLOSED_ROUTING_RETRIES: std::sync::atomic::AtomicUsize =
    std::sync::atomic::AtomicUsize::new(0);

/// The routed contraction of a closed value (module documentation, step 1):
/// the product with its edge momenta in the record's loop basis, contracted by
/// idenso. A value whose basis cannot be used (a `loop` line naming no edge),
/// and a routed product idenso refuses, are contracted on the former route
/// (the edge momenta as they are), so the routing never loses a result the
/// former route gives. Under `VAKINT_P_PHASES` one line per value says which
/// route it took and why.
fn contract_closed(value: &FactorizedNumerator) -> Result<Atom> {
    let mut product = value.factor_product();
    if let Some(projector) = &value.projector {
        product *= &projector.tensor;
    }
    let report = |what: &str| {
        #[cfg(test)]
        LAST_CLOSED_ROUTE.with(|last| last.replace(Some(what.to_owned())));
        if crate::p_integral::phases::enabled() {
            eprintln!(
                "vakint-phase-info front.closed_routing {what} label={:?}",
                value.label
            );
        }
    };
    let (routed, basis) = match route_in_loop_basis(value, &product) {
        Ok((routed, _, _)) => (routed, "record"),
        Err(reason) => {
            let reason = reason.as_str();
            report(&format!("basis=none route=former reason={reason}"));
            return value.contract_naively();
        }
    };
    let contracted = match forced_routed_contraction_error() {
        Some(error) => Err(error),
        None => super::oracle::contract_with_idenso(&routed, false),
    };
    match contracted {
        Ok(contracted) => {
            report(&format!("basis={basis} route=routed"));
            Ok(contracted)
        }
        Err(error) => {
            let retries =
                CLOSED_ROUTING_RETRIES.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1;
            report(&format!(
                "basis={basis} route=former retry=1 retries_in_process={retries} error={:?}",
                error.to_string().lines().next().unwrap_or("")
            ));
            value.contract_naively()
        }
    }
}

/// Whether the tests force idenso to fail on a routed closed product: the
/// error they set, taken once (always `None` outside the tests).
fn forced_routed_contraction_error() -> Option<FactorizedError> {
    #[cfg(test)]
    {
        FORCE_ROUTED_CONTRACTION_ERROR.with(|forced| forced.borrow_mut().take())
    }
    #[cfg(not(test))]
    {
        None
    }
}

/// Whether the tests ask for the former route everywhere (always false
/// outside the tests).
fn former_route_only() -> bool {
    #[cfg(test)]
    {
        FORMER_ROUTE.with(|former| former.get())
    }
    #[cfg(not(test))]
    {
        false
    }
}

/// Whether the tests force the fallback `reason` (always false outside the
/// tests).
fn forced(reason: OpenTensorFallback) -> bool {
    #[cfg(test)]
    {
        FORCED_FALLBACK.with(|forced| forced.get() == Some(reason))
    }
    #[cfg(not(test))]
    {
        let _ = reason;
        false
    }
}

/// `product` (a value's factor product, with its projector) with every edge
/// momentum `Q(e, slot)` written in the loop-edge basis (`Q(loop_edge(i),
/// slot)`, the record's `loop` lines) and the momentum of the first external
/// leg that carries the external momentum (soft legs skipped): a linear
/// substitution, `Q(e) = Σ_i c_i Q(loop_edge(i)) + c_e σ Q(leg)` with `σ =
/// ±1` the leg's own component. Also the basis edges and the leg. Refused when
/// the leg cannot be oriented or a loop momentum has no edge carrying exactly
/// it.
fn route_in_loop_basis(
    value: &FactorizedNumerator,
    product: &Atom,
) -> std::result::Result<(Atom, Vec<usize>, usize), OpenTensorFallback> {
    use OpenTensorFallback as Fallback;
    let loops = value.loops();
    let (_, _, orientation) = vakint_momenta_oriented(value).map_err(|_| Fallback::Orientation)?;
    let leg = orientation.leg;
    let along = value.edge(leg).ok_or(Fallback::Orientation)?.momentum[loops];
    let mut basis = Vec::with_capacity(loops);
    for (i, edge) in value.loop_edges.iter().enumerate() {
        let edge = edge
            .and_then(|id| value.edge(id))
            .ok_or(Fallback::LoopBasis)?;
        let unit = edge
            .momentum
            .iter()
            .enumerate()
            .all(|(j, c)| *c == i64::from(j == i));
        if !unit {
            return Err(Fallback::LoopBasis);
        }
        basis.push(edge.id);
    }
    if basis.len() != loops {
        return Err(Fallback::LoopBasis);
    }
    let q = symbolica::symbol!(names::MOMENTUM);
    let routed = product.replace_map(|part, _, out| {
        let AtomView::Fun(function) = part else {
            return;
        };
        if function.get_symbol().get_name() != names::MOMENTUM || function.get_nargs() != 2 {
            return;
        }
        let mut args = function.iter();
        let (Some(id), Some(slot)) = (args.next(), args.next()) else {
            return;
        };
        let Ok(id) = usize::try_from(id) else {
            return;
        };
        if id == leg || basis.contains(&id) {
            return;
        }
        let Some(edge) = value.edge(id) else {
            return;
        };
        let mut sum = Atom::Zero;
        for (i, c) in edge.momentum[..loops].iter().enumerate() {
            if *c != 0 {
                sum += Atom::num(*c) * symbolica::function!(q, Atom::num(basis[i] as i64), slot);
            }
        }
        let c = edge.momentum[loops] * along;
        if c != 0 {
            sum += Atom::num(c) * symbolica::function!(q, Atom::num(leg as i64), slot);
        }
        **out = sum;
    });
    Ok((routed, basis, leg))
}

/// The open tensor of `value` (its factor product and projector, edge momenta
/// `Q(e, ..)`, open slots `mink(D, i)`) reduced as the contracted route
/// reduces a propagator-type tensor (gammalooprs'
/// `RStarIntegrand::integrate_physical_numerator`): every edge momentum is
/// written in the loop-edge basis (`Q(loop_edge(i), ..)`, the record's `loop`
/// lines) and the first external leg's momentum (a linear substitution), idenso
/// contracts the routed product without expanding it (the production chain:
/// `infer_indexed`, `simplify_algebra`, `to_dots`), FeynKit's
/// [`feynkit_tensor::TensorReducer`] (integrated vectors: the loop edges'
/// momenta; external vector: the first leg's momentum) reduces the cooked
/// tensor, and idenso's chain closes the reducer's metrics and dummy pairs.
/// The loop momenta then carry no open index: the tensors left are the
/// metrics and the external momentum with the open indices, with
/// scalar-product coefficients (inverse powers of the external invariant
/// included). All tensor algebra is idenso's and FeynKit's. Not in dot
/// notation of vakint yet (the caller maps it). On a fallback the evaluation
/// takes the former route (vakint's tensor prepass).
pub(crate) fn reduce_open_tensor(
    value: &FactorizedNumerator,
) -> std::result::Result<Atom, OpenTensorFallback> {
    use OpenTensorFallback as Fallback;
    use idenso::{CookMode, CookSettings};
    let _step = crate::timing::contract();
    let loops = value.loops();
    let refused = |reason: Fallback, failed: bool| {
        if failed || forced(reason) {
            Err(reason)
        } else {
            Ok(())
        }
    };
    // Five loops: Vakint::evaluate transports a five-loop master before its
    // canonicalisation, the integral entry does not.
    refused(Fallback::FiveLoop, loops >= 5)?;
    refused(Fallback::Orientation, false)?;
    let phase = crate::p_integral::phases::start();
    let mut product = value.factor_product();
    if let Some(projector) = &value.projector {
        product *= &projector.tensor;
    }
    let (routed, basis, leg) = route_in_loop_basis(value, &product)?;
    refused(Fallback::LoopBasis, false)?;
    let q = symbolica::symbol!(names::MOMENTUM);
    crate::p_integral::phases::end("open.route", phase);
    let phase = crate::p_integral::phases::start();
    let routed = super::oracle::contract_with_idenso_unexpanded(&routed, false)
        .map_err(|_| Fallback::Contraction)?;
    refused(Fallback::Contraction, false)?;
    crate::p_integral::phases::end("open.contract", phase);
    let mink = symbolica::function!(symbolica::symbol!(names::MINK), Atom::var(value.dimension));
    let mut reducer = feynkit_tensor::TensorReducer::new(Atom::var(value.dimension))
        .with_external_vector(symbolica::function!(q, Atom::num(leg as i64), &mink))
        .map_err(|_| Fallback::Reducer)?;
    for edge in &basis {
        reducer = reducer
            .with_integrated_vector(symbolica::function!(q, Atom::num(*edge as i64), &mink))
            .map_err(|_| Fallback::Reducer)?;
    }
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let phase = crate::p_integral::phases::start();
    let cooked = cooking
        .try_cook(routed.as_view())
        .map_err(|_| Fallback::Reducer)?;
    let source = reducer.admit(cooked).map_err(|_| Fallback::Reducer)?;
    let reduced = reducer
        .reduce(&source)
        .and_then(|reduction| reduction.into_expression())
        .map_err(|_| Fallback::Reducer)?;
    let reduced = cooking.uncook(reduced.expression().as_view());
    refused(Fallback::Reducer, false)?;
    crate::p_integral::phases::end("open.reduce", phase);
    let phase = crate::p_integral::phases::start();
    let closed = super::oracle::contract_with_idenso_unexpanded(&reduced, false)
        .map_err(|_| Fallback::Closing)?;
    refused(Fallback::Closing, false)?;
    crate::p_integral::phases::end("open.close", phase);
    Ok(closed)
}

/// Whether a loop momentum of vakint's notation carries an index in `atom`
/// (`k(i, a)`): the loop tensor rank vakint's tensor prepass reduces.
pub(crate) fn has_loop_index(atom: AtomView<'_>) -> bool {
    let mut found = false;
    atom.visitor(&mut |part| {
        if matches!(part, AtomView::Fun(f) if f.get_symbol() == S.k && f.get_nargs() != 1) {
            found = true;
        }
        !found
    });
    found
}

/// `VAKINT_OPEN_TENSOR route=reduced|fallback:<reason> label=".."` on stderr
/// with `VAKINT_RECORD_LOG=1` (one line per value with open slots).
fn log_open_tensor(value: &FactorizedNumerator, route: &str) {
    #[cfg(test)]
    LAST_ROUTE.with(|last| last.replace(Some(route.to_owned())));
    if crate::timing::record_log_enabled() {
        eprintln!("VAKINT_OPEN_TENSOR route={route} label={:?}", value.label);
    }
}

/// The integrand vakint receives for `value` (module documentation): the
/// prefactor, `dot(p(1), p(1))^p2_power`, the contracted scalar and the
/// topology, with `D → 4 − 2ε` (ε of the settings); and the contraction's
/// seconds. An open tensor of a value with new features arrives reduced
/// (`reduce_open_tensor`): the integrand is then the scalar p-integral of
/// vakint's integral entry.
pub fn vakint_input(
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    prefactor: &Atom,
) -> Result<(Atom, f64)> {
    vakint_input_reduced(settings, value, prefactor).map(|(input, seconds, _)| (input, seconds))
}

/// [`vakint_input`] and whether the adapter reduced its open tensor
/// (`reduce_open_tensor`): the input then goes to [`Vakint::evaluate_integral`].
fn vakint_input_reduced(
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    prefactor: &Atom,
) -> Result<(Atom, f64, bool)> {
    if !value.has_new_features() {
        return vakint_input_v1(settings, value, prefactor)
            .map(|(input, seconds)| (input, seconds, false));
    }
    if let FactorizedKind::Closure(_) = value.kind {
        return Err(FactorizedError::Reserved {
            feature: "the closure kind (R* remainder with a closing line)".into(),
        });
    }
    // a marked value called here directly: the entry check too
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
    value.validate()?;
    check_open_ports(value)?;
    value.check_insertion_epsilon(vk_symbol!(&settings.epsilon_symbol).get_name())?;
    vakint_input_parts(settings, value, prefactor, true)
}

/// [`vakint_input`] without the contract checks (the reference of the tests:
/// a numerator contracted into one vertex factor by hand, as a caller's
/// contracted path holds it).
#[cfg(test)]
pub(crate) fn vakint_input_unchecked(
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    prefactor: &Atom,
) -> Result<(Atom, f64)> {
    vakint_input_parts(settings, value, prefactor, true).map(|(input, seconds, _)| (input, seconds))
}

/// The integrand of [`vakint_input_unchecked`] and whether its open tensor
/// was reduced by the adapter (tried when `reduce`).
fn vakint_input_parts(
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    prefactor: &Atom,
    reduce: bool,
) -> Result<(Atom, f64, bool)> {
    let (momenta, head) = vakint_momenta(value)?;
    let (scalar, seconds, reduced) = contract_to_vakint_dots_with(value, reduce)?;
    let phase = crate::p_integral::phases::start();
    let integrand = vakint_integrand(settings, value, prefactor, &momenta, &head, scalar);
    crate::p_integral::phases::end("front.integrand", phase);
    if let Ok(input) = &integrand {
        crate::p_integral::phases::sizes("front.integrand", input.as_view());
    }
    match integrand {
        Ok(input) => Ok((input, seconds, reduced)),
        // the reduced route's integrand refused: the former route, its own
        // integrand or its own error
        Err(_) if reduced => {
            log_open_tensor(
                value,
                &format!("fallback:{}", OpenTensorFallback::Mapping.as_str()),
            );
            vakint_input_parts(settings, value, prefactor, false)
        }
        Err(error) => Err(error),
    }
}

/// `prefactor × dot(p(1), p(1))^p2_power × scalar × topo(Π prop(..))` with
/// `D → 4 − 2ε` (module documentation, step 3).
fn vakint_integrand(
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    prefactor: &Atom,
    momenta: &[(usize, Atom)],
    head: &Atom,
    scalar: Atom,
) -> Result<Atom> {
    let mut topology = Atom::num(1);
    for edge in value.edges.iter().filter(|edge| !edge.is_external()) {
        let (Endpoint::Vertex(source), Endpoint::Vertex(target)) = (edge.source, edge.target)
        else {
            unreachable!("internal edges have two vertices (validated)");
        };
        if !edge.mass_squared.is_zero() {
            return Err(evaluation("a massive line (p-integrals are massless)"));
        }
        let momentum = &momenta
            .iter()
            .find(|(id, _)| *id == edge.id)
            .expect("every edge has a momentum")
            .1;
        topology *= S.prop.call((
            edge.id as i64,
            S.edge.call((source as i64, target as i64)),
            momentum,
            Atom::Zero,
            Atom::num(edge.power),
        ));
    }
    let p2_power = value.projector.as_ref().map_or(0, |p| p.p2_power);
    let square = S.dot.call((head, head));
    let epsilon = Atom::var(vk_symbol!(&settings.epsilon_symbol));
    let in_epsilon = Atom::num(4) - Atom::num(2) * epsilon;
    Ok(
        (prefactor * square.pow(Atom::num(p2_power)) * scalar * S.topo.call(topology))
            .replace(Atom::var(value.dimension))
            .with(in_epsilon),
    )
}

/// Whether `value` is one of the record kinds of the R* interface (a record
/// with insertions, or a v3 direct record): its value must not depend on the
/// caller's tensor-reduction method or notation (record format, section 7).
/// Values accepted before (no insertion, v1) keep the caller's settings.
pub(crate) fn is_new_kind(value: &FactorizedNumerator) -> bool {
    value.has_new_features()
}

/// The caller's settings with the tensor reduction and the notation pinned to
/// what the R* sites use (FeynKit, dot notation), on a clone.
pub(crate) fn pinned_settings(settings: &VakintSettings) -> VakintSettings {
    let mut pinned = settings.clone();
    pinned.tensor_reduction_method = crate::TensorReductionMethod::FeynKit;
    pinned.use_dot_product_notation = true;
    pinned
}

/// Evaluate `value` (a DIRECT-kind value: one graph, one colour branch) times
/// `prefactor` with vakint's existing p path (module documentation). Wrap the
/// call in [`crate::rustred_evaluation::p_gate::observe`] to also get the
/// folded channel inputs RustRed received.
pub fn evaluate_factorized(
    vakint: &Vakint,
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    prefactor: &Atom,
) -> Result<FactorizedValue> {
    if !value.has_new_features() {
        return evaluate_factorized_v1(vakint, settings, value, prefactor);
    }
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
    let pinned;
    let settings = if is_new_kind(value) {
        pinned = pinned_settings(settings);
        &pinned
    } else {
        settings
    };
    let (mut input, mut contract_seconds, reduced) =
        vakint_input_reduced(settings, value, prefactor)?;
    let loops = value.loops();
    if value
        .edges
        .iter()
        .filter(|edge| !edge.is_external())
        .all(|edge| edge.momentum[loops] == 0)
    {
        // No internal line carries the external momentum: a scaleless
        // massless vacuum integral, an exact zero in dimensional
        // regularisation (refpath's `scaleless_contact`).
        return Ok(FactorizedValue {
            value: Atom::Zero,
            input,
            contract_seconds,
            evaluate_seconds: 0.0,
        });
    }
    let started = Instant::now();
    // A tensor reduced by the adapter is a scalar p-integral: vakint's
    // integral entry, the one the contracted route calls on its reduced
    // tensor. A refusal there, or of its value by the result check, takes the
    // former route: the whole evaluation (canonicalisation and tensor prepass
    // included) of the former integrand, with its own value or its own error.
    // A sweep outcome of the integral entry (packages written, a sweep over
    // the limit, a campaign result refused or failed) is returned as it is,
    // without the former route.
    let mut reduced_result = None;
    if reduced {
        reduced_result = match vakint.evaluate_integral(settings, input.as_view()) {
            Ok(result) => Some(result),
            // a sweep outcome is this call's outcome: the former route would
            // build another demand
            Err(error) if is_sweep_outcome(&error) => {
                return Err(FactorizedError::from_vakint("", error));
            }
            Err(_) => None,
        }
        .filter(|result| {
            !forced(OpenTensorFallback::Integral)
                && super::backstop::check_result(value, prefactor, settings, result, true).is_ok()
        });
        if reduced_result.is_none() {
            log_open_tensor(
                value,
                &format!("fallback:{}", OpenTensorFallback::Integral.as_str()),
            );
            let (former, seconds, _) = vakint_input_parts(settings, value, prefactor, false)?;
            input = former;
            contract_seconds += seconds;
        }
    }
    let result = match reduced_result {
        Some(result) => result,
        None => {
            let result = vakint
                .evaluate(settings, input.as_view())
                .map_err(|e| FactorizedError::from_vakint("", e))?;
            super::backstop::check_result(value, prefactor, settings, &result, true)?;
            result
        }
    };
    Ok(FactorizedValue {
        value: result,
        input,
        contract_seconds,
        evaluate_seconds: started.elapsed().as_secs_f64(),
    })
}

/// A value of [`evaluate_factorized_ports`]: the open tensor in the caller's
/// notation.
#[derive(Clone, Debug)]
pub struct PortsValue {
    /// The Laurent expansion in the CALLER's notation (module documentation,
    /// step 4): `spenso::g(slot, slot)`, `Q(x, slot)`, `spenso::dot(Q(x,
    /// mink(D)), Q(x, mink(D)))`, `Q(x)` the external leg of the value's own
    /// `p(1)`.
    pub value: Atom,
    /// The same value in vakint notation (what [`evaluate_factorized`]
    /// returns).
    pub vakint_value: Atom,
    /// The open slots ([`FactorizedNumerator::open_slots`]), sorted.
    pub open: Vec<Atom>,
    /// The integrand handed to vakint ([`FactorizedValue::input`]); its text
    /// depends on the route (module documentation, item 5).
    pub input: Atom,
    pub contract_seconds: f64,
    pub evaluate_seconds: f64,
    /// The `vakint::timing` counters of this call on the calling thread:
    /// contraction / lowering / reduction / finalisation
    /// ([`crate::timing::Delta::stage`]), thread CPU and sampled RSS when the
    /// resources are enabled.
    pub timing: crate::timing::Delta,
}

/// [`evaluate_factorized`] with the result mapped to the caller's notation
/// ([`to_caller_notation_p`]): the entry for a propagator-type value whose
/// open slots the caller keeps (no projector, or a projector that closes only
/// some ports). A closed value comes back as [`evaluate_factorized`]'s scalar
/// with `dot(p(1), p(1))` written `spenso::dot(Q(x, mink(D)), Q(x, mink(D)))`.
/// A value without new features is evaluated here as a MARKED one (the entry
/// marks a local clone with an empty v3 direct record), so the record kinds'
/// rules, the open-slot rules and the reserved-namespace and bare-name
/// refusals apply to whatever goes through this entry.
pub fn evaluate_factorized_ports(
    vakint: &Vakint,
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    prefactor: &Atom,
) -> Result<PortsValue> {
    // a ports record is a new kind whatever it carries: a value without new
    // features takes the record kinds' rules here (an empty v3 provenance:
    // the weights stay the v1 rule, `original_cycles` is none)
    let settings = &pinned_settings(settings);
    let marked;
    let value = if value.has_new_features() {
        value
    } else {
        marked = FactorizedNumerator {
            record: Some(super::DirectRecord {
                original_cycles: None,
                depth: None,
                weights: Vec::new(),
            }),
            ..value.clone()
        };
        &marked
    };
    value.validate()?;
    check_open_ports(value)?;
    let counted = crate::timing::Snapshot::now();
    let started = Instant::now();
    let evaluated = evaluate_factorized(vakint, settings, value, prefactor)?;
    let open = value.open_slots()?;
    let caller = to_caller_notation_p(value, &evaluated.value)?;
    super::backstop::check_result(value, prefactor, settings, &caller, false)?;
    let timing = counted.elapsed();
    if crate::timing::record_log_enabled() {
        eprintln!(
            "{}",
            crate::timing::record_line(
                "direct",
                &value.label,
                value.loops(),
                Some(settings.number_of_terms_in_epsilon_expansion),
                None,
                &timing,
                started.elapsed().as_secs_f64(),
                evaluated.input.as_view().get_byte_size(),
            )
        );
    }
    Ok(PortsValue {
        value: caller,
        vakint_value: evaluated.value,
        open,
        input: evaluated.input,
        contract_seconds: evaluated.contract_seconds,
        evaluate_seconds: evaluated.evaluate_seconds,
        timing,
    })
}

/// A value of [`evaluate_factorized`] (vakint notation) in the caller's
/// notation: `g(a, b)` of two open indices -> `spenso::g(slot_a, slot_b)`;
/// `p(1, a)` -> `σ Q(x, slot_a)` and `dot(p(1), p(1))` ->
/// `spenso::dot(Q(x, mink(D)), Q(x, mink(D)))`, with `x` the edge named for
/// `p(1)` (`external 1 edge=x`), else the leg vakint's `p(1)` flows through,
/// and `σ = ±1` such that the result is in the VALUE's own `p(1)` (the last
/// component of its momentum vectors), whatever leg vakint chose. Fails
/// closed if any of vakint's `g`, `p`, `k` survives.
pub fn to_caller_notation_p(value: &FactorizedNumerator, vakint_value: &Atom) -> Result<Atom> {
    use spenso::network::{library::symbolic::ETS, tags::SPENSO_TAG};
    let (_, _, orientation) = vakint_momenta_oriented(value)?;
    let loops = value.loops();
    let x = value.external_edges[0].unwrap_or(orientation.leg);
    let leg = value
        .edge(x)
        .ok_or_else(|| evaluation(format!("the external leg {x} of p(1) is not an edge")))?;
    let xi = leg.momentum[loops];
    if (xi != 1 && xi != -1) || leg.momentum[..loops].iter().any(|c| *c != 0) {
        return Err(evaluation(format!(
            "the leg {x} of p(1) does not carry ±p(1)"
        )));
    }
    // p_vakint(1) = into p_value(1) = into xi Q(x).
    let sigma = Atom::num(orientation.into * xi);
    let q = symbolica::symbol!(names::MOMENTUM);
    let open = value.open_slots()?;
    let slot_of = |index: AtomView<'_>| {
        open.iter()
            .find(|slot| super::as_slot(slot.as_view()).is_some_and(|s| s.index.as_view() == index))
            .cloned()
    };
    let mink = symbolica::function!(symbolica::symbol!(names::MINK), Atom::var(value.dimension));
    let head = |view: AtomView<'_>| match view {
        AtomView::Fun(f) if f.get_symbol() == S.p && f.get_nargs() == 1 => {
            f.iter().next().and_then(|id| i64::try_from(id).ok()) == Some(1)
        }
        _ => false,
    };
    let mapped = vakint_value.replace_map(|part, _, out| {
        let AtomView::Fun(function) = part else {
            return;
        };
        let args = function.iter().collect::<Vec<_>>();
        if function.get_symbol() == S.g && args.len() == 2 {
            if let (Some(a), Some(b)) = (slot_of(args[0]), slot_of(args[1])) {
                **out = symbolica::function!(ETS.metric, a, b);
            }
        } else if function.get_symbol() == S.p && args.len() == 2 {
            if i64::try_from(args[0]).ok() == Some(1)
                && let Some(slot) = slot_of(args[1])
            {
                **out = &sigma * symbolica::function!(q, Atom::num(x as i64), slot);
            }
        } else if function.get_symbol() == S.dot
            && args.len() == 2
            && head(args[0])
            && head(args[1])
        {
            let vector = symbolica::function!(q, Atom::num(x as i64), &mink);
            **out = symbolica::function!(SPENSO_TAG.dot, &vector, &vector);
        }
    });
    let mut leftover = None;
    mapped.as_view().visitor(&mut |part| {
        if let AtomView::Fun(function) = part {
            let symbol = function.get_symbol();
            if symbol == S.g || symbol == S.p || symbol == S.k {
                leftover = Some(part.to_owned());
                return false;
            }
        }
        leftover.is_none()
    });
    if let Some(part) = leftover {
        return Err(evaluation(format!(
            "vakint notation left after the mapping to the caller's notation: {part}"
        )));
    }
    Ok(mapped)
}

// The base's old entries, verbatim, for values without new features.

/// The base's `vakint_momenta`, verbatim (the rules of a value without new
/// features: [`FactorizedNumerator::has_new_features`]).
fn vakint_momenta_v1(value: &FactorizedNumerator) -> Result<(Vec<(usize, Atom)>, Atom)> {
    let loops = value.loops();
    if value.externals() != 1 {
        return Err(evaluation(format!(
            "a two-point value with one independent external momentum, not {}",
            value.externals()
        )));
    }
    let head = S.p.call(1);
    let first = value
        .edges
        .iter()
        .filter(|edge| edge.is_external())
        .min_by_key(|edge| edge.id)
        .ok_or_else(|| evaluation("a value without external legs"))?;
    if first.momentum[..loops].iter().any(|c| *c != 0) {
        return Err(evaluation("an external leg carries a loop momentum"));
    }
    let along = first.momentum[loops];
    let into = if first.source == Endpoint::External {
        along
    } else {
        -along
    };
    if into != 1 && into != -1 {
        return Err(evaluation("the first external leg does not carry ±p"));
    }
    let mut out = Vec::with_capacity(value.edges.len());
    for edge in &value.edges {
        let mut momentum = Atom::Zero;
        for (i, c) in edge.momentum[..loops].iter().enumerate() {
            if *c != 0 {
                momentum += Atom::num(*c) * S.k.call(i as i64 + 1);
            }
        }
        let c = edge.momentum[loops] * into;
        if c != 0 {
            momentum += Atom::num(c) * &head;
        }
        out.push((edge.id, momentum));
    }
    Ok((out, head))
}

/// The base's `contract_to_vakint_dots`, verbatim (the rules of a value without new
/// features: [`FactorizedNumerator::has_new_features`]).
fn contract_to_vakint_dots_v1(value: &FactorizedNumerator) -> Result<(Atom, f64)> {
    let (momenta, _) = vakint_momenta_v1(value)?;
    let started = Instant::now();
    let contracted = value.contract_naively()?;
    let seconds = started.elapsed().as_secs_f64();
    let lookup = |id: i64| {
        momenta
            .iter()
            .find(|(edge, _)| *edge as i64 == id)
            .map(|(_, momentum)| momentum.clone())
    };
    let unknown = std::cell::Cell::new(None);
    let mapped = contracted.replace_map(|part, _, out| {
        let AtomView::Fun(function) = part else {
            return;
        };
        // idenso writes a contracted pair as `g(Q(e, mink(D)), Q(f, mink(D)))`
        // (`AlgebraContraction::Fully`) or `dot(..)` of the same arguments.
        let symbol = function.get_symbol();
        let name = symbol.get_name();
        if (name != names::METRIC && name != "spenso::dot") || function.get_nargs() != 2 {
            return;
        }
        let args = function.iter().collect::<Vec<_>>();
        let (Some(a), Some(b)) = (bare_momentum(args[0]), bare_momentum(args[1])) else {
            return;
        };
        match (lookup(a), lookup(b)) {
            (Some(left), Some(right)) => **out = S.dot.call((&left, &right)),
            _ => unknown.set(Some((a, b))),
        }
    });
    if let Some((a, b)) = unknown.get() {
        return Err(evaluation(format!("a dot of unknown edges {a}, {b}")));
    }
    // Open ports (no projector; D6, helper VH): an edge momentum carrying a
    // port index, `Q(e, mink(D, i))`, becomes the edge's vakint momentum with
    // that index (`k(j, i)`, `±p(1, i)`), a metric between two ports
    // `g(mink(D, a), mink(D, b))` vakint's `g(a, b)`; vakint's tensor prepass
    // reduces them after its denominator match. With a projector every index
    // is contracted and this changes nothing.
    let mapped = if value.projector.is_none() && !value.ports.is_empty() {
        let port_index = |view: AtomView<'_>| match view {
            AtomView::Fun(rep)
                if rep.get_symbol().get_name() == names::MINK && rep.get_nargs() == 2 =>
            {
                rep.iter().nth(1).map(|index| index.to_owned())
            }
            _ => None,
        };
        let indexed = |momentum: &Atom, index: &Atom| {
            momentum.replace_map(|term, _, out| {
                if let AtomView::Fun(vector) = term
                    && (vector.get_symbol() == S.k || vector.get_symbol() == S.p)
                    && vector.get_nargs() == 1
                {
                    **out = FunctionBuilder::new(vector.get_symbol())
                        .add_arg(vector.iter().next().unwrap())
                        .add_arg(index)
                        .finish();
                }
            })
        };
        let unknown = std::cell::Cell::new(None);
        let open = mapped.replace_map(|part, _, out| {
            let AtomView::Fun(function) = part else {
                return;
            };
            let symbol = function.get_symbol();
            let name = symbol.get_name();
            let args = function.iter().collect::<Vec<_>>();
            if args.len() != 2 {
                return;
            }
            if name == names::METRIC
                && let (Some(a), Some(b)) = (port_index(args[0]), port_index(args[1]))
            {
                **out = FunctionBuilder::new(S.g).add_arg(&a).add_arg(&b).finish();
            } else if name == names::MOMENTUM
                && let (Ok(edge), Some(index)) = (i64::try_from(args[0]), port_index(args[1]))
            {
                match lookup(edge) {
                    Some(momentum) => **out = indexed(&momentum, &index),
                    None => unknown.set(Some(edge)),
                }
            }
        });
        if let Some(edge) = unknown.get() {
            return Err(evaluation(format!(
                "an open index on the unknown edge {edge}"
            )));
        }
        open
    } else {
        mapped
    };
    // Nothing of the tensor notation may survive.
    let mut leftover = None;
    mapped.as_view().visitor(&mut |part| {
        if let AtomView::Fun(function) = part {
            let symbol = function.get_symbol();
            let name = symbol.get_name();
            if name == names::MOMENTUM
                || name == "spenso::dot"
                || name == names::MINK
                || name == names::BIS
                || name == names::METRIC
                || name == names::GAMMA
            {
                leftover = Some(part.to_owned());
                return false;
            }
        }
        leftover.is_none()
    });
    if let Some(part) = leftover {
        return Err(evaluation(format!(
            "the contraction left tensor notation: {part}"
        )));
    }
    Ok((mapped, seconds))
}

/// The base's `vakint_input`, verbatim (the rules of a value without new
/// features: [`FactorizedNumerator::has_new_features`]).
fn vakint_input_v1(
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    prefactor: &Atom,
) -> Result<(Atom, f64)> {
    if let FactorizedKind::Closure(_) = value.kind {
        return Err(FactorizedError::Reserved {
            feature: "the closure kind (R* remainder with a closing line)".into(),
        });
    }
    value.validate()?;
    let (momenta, head) = vakint_momenta_v1(value)?;
    let (scalar, seconds) = contract_to_vakint_dots_v1(value)?;
    let mut topology = Atom::num(1);
    for edge in value.edges.iter().filter(|edge| !edge.is_external()) {
        let (Endpoint::Vertex(source), Endpoint::Vertex(target)) = (edge.source, edge.target)
        else {
            unreachable!("internal edges have two vertices (validated)");
        };
        if !edge.mass_squared.is_zero() {
            return Err(evaluation("a massive line (p-integrals are massless)"));
        }
        let momentum = &momenta
            .iter()
            .find(|(id, _)| *id == edge.id)
            .expect("every edge has a momentum")
            .1;
        topology *= S.prop.call((
            edge.id as i64,
            S.edge.call((source as i64, target as i64)),
            momentum,
            Atom::Zero,
            Atom::num(edge.power),
        ));
    }
    let p2_power = value.projector.as_ref().map_or(0, |p| p.p2_power);
    let square = S.dot.call((&head, &head));
    let epsilon = Atom::var(vk_symbol!(&settings.epsilon_symbol));
    let in_epsilon = Atom::num(4) - Atom::num(2) * epsilon;
    let input = (prefactor * square.pow(Atom::num(p2_power)) * scalar * S.topo.call(topology))
        .replace(Atom::var(value.dimension))
        .with(in_epsilon);
    Ok((input, seconds))
}

/// The base's `evaluate_factorized`, verbatim (the rules of a value without new
/// features: [`FactorizedNumerator::has_new_features`]).
fn evaluate_factorized_v1(
    vakint: &Vakint,
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    prefactor: &Atom,
) -> Result<FactorizedValue> {
    let (input, contract_seconds) = vakint_input_v1(settings, value, prefactor)?;
    let loops = value.loops();
    if value
        .edges
        .iter()
        .filter(|edge| !edge.is_external())
        .all(|edge| edge.momentum[loops] == 0)
    {
        // No internal line carries the external momentum: a scaleless
        // massless vacuum integral, an exact zero in dimensional
        // regularisation (refpath's `scaleless_contact`).
        return Ok(FactorizedValue {
            value: Atom::Zero,
            input,
            contract_seconds,
            evaluate_seconds: 0.0,
        });
    }
    let started = Instant::now();
    let result = vakint
        .evaluate(settings, input.as_view())
        .map_err(|e| FactorizedError::from_vakint("", e))?;
    Ok(FactorizedValue {
        value: result,
        input,
        contract_seconds,
        evaluate_seconds: started.elapsed().as_secs_f64(),
    })
}

#[cfg(test)]
mod map_to_vakint_tests {
    use super::*;

    /// The former map of idenso's edge dots: one dot built at every
    /// occurrence.
    fn mapped_per_occurrence(momenta: &[(usize, Atom)], contracted: &Atom) -> Atom {
        let lookup = |id: i64| {
            momenta
                .iter()
                .find(|(edge, _)| *edge as i64 == id)
                .map(|(_, momentum)| momentum.clone())
        };
        contracted.replace_map(|part, _, out| {
            let AtomView::Fun(function) = part else {
                return;
            };
            let symbol = function.get_symbol();
            let name = symbol.get_name();
            if (name != names::METRIC && name != "spenso::dot") || function.get_nargs() != 2 {
                return;
            }
            let args = function.iter().collect::<Vec<_>>();
            let (Some(a), Some(b)) = (bare_momentum(args[0]), bare_momentum(args[1])) else {
                return;
            };
            if let (Some(left), Some(right)) = (lookup(a), lookup(b)) {
                **out = S.dot.call((&left, &right));
            }
        })
    }

    /// Each edge pair's dot built once and reused gives the atom of building
    /// it at every occurrence (repeated pairs, both orders, powers, sums,
    /// both of idenso's spellings).
    #[test]
    fn memoised_edge_dots_equal_the_per_occurrence_map() {
        crate::Vakint::initialize_vakint_symbols();
        let q = symbolica::symbol!(names::MOMENTUM);
        let mink = symbolica::function!(
            symbolica::symbol!(names::MINK),
            Atom::var(symbolica::symbol!("gammalooprs::dim"))
        );
        let edge = |e: i64| symbolica::function!(q, Atom::num(e), &mink);
        let metric = symbolica::symbol!(names::METRIC);
        let sdot = symbolica::symbol!("spenso::dot");
        let g = |a: i64, b: i64| symbolica::function!(metric, edge(a), edge(b));
        let d = |a: i64, b: i64| symbolica::function!(sdot, edge(a), edge(b));
        let k = |i: i64| S.k.call(i);
        let p = S.p.call(1);
        let momenta = vec![
            (0, p.clone()),
            (1, k(1)),
            (2, k(1) + &p),
            (3, k(2) - k(1)),
            (4, k(2) + Atom::num(2) * &p),
        ];
        let mut contracted = Atom::Zero;
        for j in 0..30_i64 {
            let (a, b) = (1 + j % 4, 1 + (j / 4) % 4);
            contracted += Atom::num(j + 1)
                * g(a, b).pow(Atom::num(1 + j % 3))
                * d(b, a)
                * (g(0, a) + Atom::num(j) * g(1, 1));
        }
        let mapped = map_to_vakint(&momenta, contracted.clone(), false).unwrap();
        assert_eq!(mapped, mapped_per_occurrence(&momenta, &contracted));
    }
}

#[cfg(test)]
mod closed_routing_tests {
    use super::*;

    /// The polynomial of `text`'s record contracted both ways, expanded.
    fn both_ways(text: &str) -> (String, Atom, Atom) {
        let value = FactorizedNumerator::from_text(text).unwrap();
        assert!(value.open_slots().unwrap().is_empty(), "{}", value.label);
        FORMER_ROUTE.with(|former| former.set(true));
        let former = contract_to_vakint_dots(&value);
        FORMER_ROUTE.with(|former| former.set(false));
        let (former, _) = former.unwrap();
        let (routed, _) = contract_to_vakint_dots(&value).unwrap();
        (value.label.clone(), former.expand(), routed.expand())
    }

    /// A closed record contracted with its edge momenta routed into the loop
    /// basis maps to the same polynomial in vakint's scalar products as the
    /// contraction of the edge momenta themselves (the former route, which
    /// the tests' FORMER_ROUTE switch selects): four one-loop rows.
    #[test]
    fn routed_contraction_maps_to_the_former_polynomial() {
        crate::Vakint::initialize_vakint_symbols();
        for text in ONE_LOOP_ROWS {
            let (label, former, routed) = both_ways(text);
            assert_eq!(last_route(), "basis=record route=routed", "{label}");
            assert_eq!(former, routed, "{label}");
        }
    }

    const ONE_LOOP_ROWS: [&str; 4] = [
        include_str!("../../../tests/fixtures/wh_ports/k6-gluon.input.txt"),
        include_str!("../../../tests/fixtures/wh_ports/k6-quark.input.txt"),
        include_str!("../../../tests/fixtures/wh_ports/k6-gluon-qloop.input.txt"),
        include_str!("../../../tests/fixtures/wh_ports/k6-bubble.input.txt"),
    ];

    fn last_route() -> String {
        LAST_CLOSED_ROUTE.with(|last| last.borrow().clone().unwrap_or_default())
    }

    /// An idenso error on the routed product is not returned: the value is
    /// contracted again on the former route, which gives the former result
    /// exactly, and the retry is counted.
    #[test]
    fn an_idenso_error_on_the_routed_product_retries_the_former_route() {
        crate::Vakint::initialize_vakint_symbols();
        for text in ONE_LOOP_ROWS {
            let value = FactorizedNumerator::from_text(text).unwrap();
            FORMER_ROUTE.with(|former| former.set(true));
            let former = contract_to_vakint_dots(&value);
            FORMER_ROUTE.with(|former| former.set(false));
            let before = CLOSED_ROUTING_RETRIES.load(std::sync::atomic::Ordering::Relaxed);
            FORCE_ROUTED_CONTRACTION_ERROR.with(|forced| {
                forced.replace(Some(FactorizedError::Oracle {
                    detail: "forced by the tests".into(),
                }))
            });
            let retried = contract_to_vakint_dots(&value);
            FORCE_ROUTED_CONTRACTION_ERROR.with(|forced| forced.take());
            let after = CLOSED_ROUTING_RETRIES.load(std::sync::atomic::Ordering::Relaxed);
            assert_eq!(retried.unwrap().0, former.unwrap().0, "{}", value.label);
            assert!(after > before, "{}", value.label);
            assert!(
                last_route().starts_with("basis=record route=former retry=1"),
                "{}",
                last_route()
            );
        }
    }
}
