//! The R* CLOSURE kind of the uncontracted-numerator input mode: one R*
//! remainder (root remainder K1, UV child K2, IR hard part K3) as a
//! [`FactorizedNumerator`] of kind [`FactorizedKind::Closure`]: a vacuum graph
//! with ONE massive (closing) line among massless ones, external legs carrying
//! the independent external momenta `p(1..X)`, its numerator factorised and
//! uncontracted, and the R* Taylor step UNAPPLIED ([`TaylorSpec`]), or one
//! pre-expanded Taylor sector (`taylor = None`).
//!
//! What the record denotes (the record format, section 4.1): with
//! `E = projector · PROD factors · PROD_e den_e^(-power_e)`, `den_e = q_e² −
//! m_e²`, every scaled `p(j) → λ p(j)` (in every edge momentum and every
//! `Q(x_j, ..)`), the reference mass `R → (1 − λ²) M_aux²` (compensate) or
//! `R → M_aux²` (fixed) everywhere, `E` expanded to total degree `w` in `λ`,
//! the orders of [`TaylorOrders`] kept, `λ = 1`, integrated over the loop
//! momenta; times the caller's prefactor and `dot(p(1), p(1))^p2_power`.
//!
//! How it is evaluated (the composition of the R* boundary path, by existing
//! code only; no tensor algebra here):
//! 1. idenso contracts `projector · PROD factors` ONCE per record
//!    ([`super::contract_with_idenso`], streamed when large), `R` replaced by
//!    `(1 − λ²) M_aux²` / `M_aux²` first (a scalar substitution; for `w = 0`
//!    the external momenta are removed from the factors first: `Q(x, ..) → 0`
//!    on the legs, `Q(e, ..) → Q(e, ..) − r_e` on the scaled lines, an exact
//!    root-grade-0 truncation); the closed scalar is mapped to vakint's
//!    notation (`dot` of the edges' momenta, open ports as raw indices);
//! 2. GRADED SPLIT: every summand is split into its q-structure `T` (the
//!    factors carrying an external momentum, an open port or `λ`) and a closed
//!    loop-dot scalar; the scalars of one `T` form one BLOCK `S_T`;
//! 3. the DENOMINATORS alone are Taylor expanded (scalar binomial series of
//!    `(A + B λ + C λ²)^(−n)`, `B = 2 l_e·r_e`, `C = r_e·r_e` (+ `M_aux²` on the
//!    compensated closing line)): every product term is a power PATTERN (the
//!    lines' raised powers, a key change) with a coefficient of known λ-degree;
//! 4. per pattern and block, the small coefficient `T × Σ_d d_{π,d}` (degrees
//!    kept by the Taylor degree and `orders`) is tensor-reduced by vakint's
//!    vacuum tensor reduction (memoised per q-monomial: the "q averaging" and
//!    the open-port projection onto external tensors), external tensors
//!    carried as scalar placeholders;
//! 5. the cut of the closing line is derived from the lines
//!    ([`super::vacuum::vacuum_backend`]); the blocks and patterns form ONE
//!    [`RemainderBoundary`] per record, evaluated by the existing boundary path
//!    (block reuse across patterns, one key plan per closing key, one
//!    reduction): the lowering efficiency of the R* boundary path is kept.
//!
//! Refusals: [`FactorizedError::Closure`] with the reason (see
//! `validate_closure`). Insertions (child counterterms, surrogate coefficient
//! vertices) are factors of the routed network; their summed pole order
//! raises the integral's ε depth.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::time::Instant;

use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::function;

use super::vacuum::{
    self, VacuumBackend, VacuumLine, closure_inputs, contract_first_bound_bytes,
    distributed_lorentz_monomials, map_to_vakint_vacuum, stream_pieces_for, vacuum_backend,
    vacuum_lines, vacuum_topology,
};
use super::{
    ClosureSpec, FactorizedError, FactorizedKind, FactorizedNumerator, Result, TaylorSpec, names,
};
use crate::p_integral::{BoundaryOptions, BoundaryPattern, RemainderBoundary};
use crate::symbols::S;
use crate::utils::vakint_macros::vk_symbol;
use crate::{Vakint, VakintSettings};

/// Whether `settings` keep the masters as symbols (master mode Retain), the
/// mode the massive closure backend applies (the first RustRed or Forcer
/// method's master mode, Symbolic by default): its value keeps the exact ε
/// dependence, which no truncation may cut (format section 7).
fn retains_masters(settings: &VakintSettings) -> bool {
    settings
        .evaluation_order
        .0
        .iter()
        .find_map(|method| match method {
            crate::EvaluationMethod::RustRed(options) => Some(options.master_mode),
            crate::EvaluationMethod::Forcer(options) => Some(options.master_mode),
            _ => None,
        })
        == Some(crate::RustRedMasterMode::Retain)
}

/// The number of external-leg momenta `Q(x, ..)` in every summand of a
/// projector (counted on its expansion; the projector is a small tensor), or
/// `None` when the summands differ (not homogeneous).
pub(super) fn projector_momenta(value: &FactorizedNumerator, projector: &Atom) -> Option<u32> {
    let expanded = projector.expand();
    let summands = match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().map(|t| t.to_owned()).collect::<Vec<_>>(),
        _ => vec![expanded.clone()],
    };
    let mut count = None;
    for summand in &summands {
        let mut n = 0_u32;
        summand.as_view().visitor(&mut |part| match part {
            AtomView::Pow(p) => {
                let (base, exponent) = p.get_base_exp();
                if let AtomView::Fun(f) = base
                    && f.get_symbol().get_name() == names::MOMENTUM
                    && f.iter()
                        .next()
                        .and_then(|a| i64::try_from(a).ok())
                        .and_then(|a| usize::try_from(a).ok())
                        .and_then(|e| value.edge(e))
                        .is_some_and(|e| e.is_external())
                {
                    n += i64::try_from(exponent)
                        .ok()
                        .and_then(|x| u32::try_from(x).ok())
                        .unwrap_or(0);
                    return false;
                }
                true
            }
            AtomView::Fun(f) if f.get_symbol().get_name() == names::MOMENTUM => {
                if f.iter()
                    .next()
                    .and_then(|a| i64::try_from(a).ok())
                    .and_then(|a| usize::try_from(a).ok())
                    .and_then(|e| value.edge(e))
                    .is_some_and(|e| e.is_external())
                {
                    n += 1;
                }
                false
            }
            _ => true,
        });
        match count {
            None => count = Some(n),
            Some(m) if m != n => return None,
            _ => {}
        }
    }
    Some(count.unwrap_or(0))
}

fn refuse(detail: impl Into<String>) -> FactorizedError {
    FactorizedError::Closure {
        detail: detail.into(),
    }
}

/// An INTERNAL failure of the evaluation of an accepted record (lowering,
/// reduction, the ordinary closure, the truncation): `Evaluation`, never a
/// refusal variant, so that `Closure` means only "refused by the format".
fn internal(stage: &str, error: impl std::fmt::Display) -> FactorizedError {
    FactorizedError::Evaluation {
        detail: format!("closure {stage}: {error}"),
    }
}

#[cfg(test)]
thread_local! {
    /// TEST-ONLY fault injection: the internal-failure stage to fail (one of
    /// the four `internal(..)` call sites of the evaluation), per thread.
    pub(super) static INJECT_INTERNAL_FAILURE: std::cell::Cell<Option<&'static str>> =
        const { std::cell::Cell::new(None) };
}

/// TEST-ONLY fault injection INSIDE a wrapped call, a no-op in a library
/// build: when the tests asked for a failure at `stage`
/// (`INJECT_INTERNAL_FAILURE`), the wrapped operation's `result` is replaced
/// by its own NATIVE error `native()` (a `VakintError`, a `SeriesError`), so
/// that the call site's own `map_err` produces the reported error.
fn injected<T, E>(
    stage: &'static str,
    native: impl FnOnce() -> E,
    result: std::result::Result<T, E>,
) -> std::result::Result<T, E> {
    #[cfg(test)]
    if INJECT_INTERNAL_FAILURE.with(|c| c.get()) == Some(stage) {
        return Err(native());
    }
    let _ = (stage, native);
    result
}

/// The native error the injection gives a vakint call.
fn injected_vakint_error() -> crate::VakintError {
    crate::p_integral::invalid("injected failure")
}

fn lambda_symbol() -> Symbol {
    symbolica::symbol!("vakint::closure_lambda")
}

/// The scalar symbol `x_e` that stands for `(−q_e²/μ²)^(−ε)` of edge `e`
/// through stages a) and b) (an `ep(Q(e, mink(D)), m)` marker is `x_e^m`).
pub(crate) fn line_marker(edge: usize) -> Symbol {
    crate::p_integral::stages::settings_symbol(&format!("vakint::fc_ep_line_{edge}"))
}

/// The scalar symbol `x_c` of a marker on the CLOSING line (the closing
/// momentum is the head after the cut: `x_c^m` is the radial weight
/// `ep(head, m)` of every pattern, [`marked_lines`]). The name is a literal:
/// the symbol is created on the first call (where the uncached parse created
/// it before, so the creation order is unchanged) and read from a static after
/// that — [`is_marker`] runs at every variable of a contracted scalar, and the
/// parse per call was a measured overhead (lane-vkcost A: 8 of 27 samples of
/// the ir-hard record of Q L4 1657).
pub(crate) fn closing_marker() -> Symbol {
    vk_symbol!("vakint::fc_ep_closing")
}

/// Whether `symbol` is a marker symbol ([`line_marker`] or [`closing_marker`]).
fn is_marker(symbol: Symbol) -> bool {
    symbol == closing_marker() || marker_edge(symbol).is_some()
}

/// Every internal massless edge of `value` -> the line of its series class
/// that survives the cut graph's normalisation: lines of equal loop momentum
/// (up to sign) are merged in series after the Taylor step, which keeps the
/// first of each class in edge order (`PGraph::normalize`). A function of the
/// record alone, carried on its [`Prepared`] value to the lowering
/// ([`lower_prepared_boundary`]): no state is shared between records, so a
/// record evaluated between another record's preparation and lowering (a
/// coefficient callback of the linear entries) cannot change it
/// (astra-impl-9 finding 1: a thread-local map was overwritten there).
fn marker_survivors(value: &FactorizedNumerator) -> BTreeMap<usize, usize> {
    let loops = value.loops();
    let lines = value
        .edges
        .iter()
        .filter(|edge| !edge.is_external() && edge.mass_squared.is_zero())
        .collect::<Vec<_>>();
    lines
        .iter()
        .map(|edge| {
            let own = &edge.momentum[..loops];
            let negated = own.iter().map(|c| -c).collect::<Vec<_>>();
            let survivor = lines
                .iter()
                .filter(|other| other.momentum[..loops] == *own || other.momentum[..loops] == negated[..])
                .map(|other| other.id)
                .min()
                .unwrap_or(edge.id);
            (edge.id, survivor)
        })
        .collect()
}

/// The edge of a line-marker symbol ([`line_marker`]).
fn marker_edge(symbol: Symbol) -> Option<usize> {
    symbol
        .get_name()
        .strip_prefix("vakint::fc_ep_line_")
        .and_then(|edge| edge.parse().ok())
}

/// `factor` with every analytic line marker `gammalooprs::ep(Q(e, mink(D)), m)`
/// replaced by `x_e^m` ([`line_marker`]); refused unless `e` is an internal,
/// massless edge and `m` is a positive integer (the marker form,
/// lane-stages/ep PROGRESS). A marked line whose routed momentum carries an
/// external momentum (a MOVING marker) is accepted under a Taylor step
/// (`taylor`): the step expands the marker with the line's denominator,
/// `(q_λ²)^(−n) (−q_λ²/μ²)^(−mε)` as the line at power `ν = n + mε`
/// ([`denominator_terms`]); without one (a pre-expanded sector) it is refused.
///
/// A marker on the CLOSING line `closing` (where a tagged vertex's marker
/// lands when its series edges are merged into the closing line: the
/// four-gluon seagull, lane-onegraph) becomes `x_c^m` ([`closing_marker`]):
/// the cut makes the closing momentum the head, so in EVERY record (cut graph
/// loop-free or not) it is the radial weight `ep(head, m)` — the units add to
/// the context's radial shift, no line of the cut graph changes. Refused when
/// the closing line's routed momentum carries an external momentum: the
/// Taylor step expands the massive closing denominator, and the massless
/// marker `(−q_λ²)^(−mε)` of that line is no power of it (route the external
/// momenta off the closing line).
fn marked_lines(value: &FactorizedNumerator, factor: &Atom, closing: usize, taylor: bool) -> Result<Atom> {
    let mut any = false;
    factor.visitor(&mut |part| {
        any |= matches!(part, AtomView::Fun(f) if f.get_symbol().get_name() == names::LINE_MARKER);
        !any
    });
    if !any {
        return Ok(factor.clone());
    }
    let loops = value.loops();
    let mut error = None;
    let replaced = factor.replace_map(|part, _, out| {
        let AtomView::Fun(f) = part else { return };
        if f.get_symbol().get_name() != names::LINE_MARKER || error.is_some() {
            return;
        }
        let refusal = |detail: String| {
            Some(refuse(format!(
                "{}: the line marker {}: {detail}",
                value.label,
                part.to_owned().to_canonical_string()
            )))
        };
        let args = f.iter().collect::<Vec<_>>();
        let parsed = match args.as_slice() {
            [q, m] => match (q, i64::try_from(*m)) {
                (AtomView::Fun(q), Ok(m)) if m >= 1 && q.get_symbol().get_name() == names::MOMENTUM => {
                    q.iter().next().and_then(|e| i64::try_from(e).ok()).map(|e| (e, m))
                }
                _ => None,
            },
            _ => None,
        };
        let Some((e, m)) = parsed else {
            error = refusal("not ep(Q(e, mink(D)), m) with a positive integer m".to_owned());
            return;
        };
        let edge = usize::try_from(e).ok().and_then(|e| value.edge(e));
        let Some(edge) = edge else {
            error = refusal(format!("{e} is no edge of the record"));
            return;
        };
        if edge.is_external() {
            error = refusal("an external leg is not a routed propagator".to_owned());
            return;
        }
        if edge.id == closing {
            if edge.momentum[loops..].iter().any(|c| *c != 0) {
                error = refusal(
                    "a marker on the closing line whose routed momentum carries an external momentum (the Taylor \
                     step expands the massive closing denominator; route the external momenta off the closing line)"
                        .to_owned(),
                );
                return;
            }
            **out = Atom::var(closing_marker()).pow(Atom::num(m));
            return;
        }
        if !edge.mass_squared.is_zero() {
            error = refusal("the marked line is a massive propagator".to_owned());
            return;
        }
        if !taylor && edge.momentum[loops..].iter().any(|c| *c != 0) {
            error = refusal(
                "the marked line's routed momentum carries an external momentum and the record has no Taylor \
                 step (a pre-expanded sector): route the external momenta through other lines"
                    .to_owned(),
            );
            return;
        }
        // The marker keeps its OWN edge (the Taylor step expands it with that
        // line's momentum, d7f20ade55); the ε-family lowering finds the
        // surviving line of its series class in the record's
        // [`marker_survivors`] (lane-onegraph).
        **out = Atom::var(line_marker(edge.id)).pow(Atom::num(m));
    });
    match error {
        Some(error) => Err(error),
        None => Ok(replaced),
    }
}

/// The marker symbols of a record's contracted scalar for the linear form's
/// analytic weight ([`prepare`] with `weights`): every line marker `x_e` and
/// the closing marker `x_c` present. Each must stand for a power of a LOOP
/// momentum (the closing line, or a line whose routed momentum has a loop
/// component): a marker on a line of external momenta only would scale with
/// the externals, not with the closing mass — refused, never weighed 0.
fn weight_markers(value: &FactorizedNumerator, scalar: &Atom, loops: usize) -> Result<Vec<Atom>> {
    let mut found = BTreeSet::<Symbol>::new();
    scalar.visitor(&mut |part| {
        if let AtomView::Var(v) = part
            && is_marker(v.get_symbol())
        {
            found.insert(v.get_symbol());
        }
        true
    });
    let mut out = Vec::with_capacity(found.len());
    for symbol in found {
        if let Some(e) = marker_edge(symbol) {
            let carries_loop = value
                .edge(e)
                .is_some_and(|edge| edge.momentum[..loops].iter().any(|c| *c != 0));
            if !carries_loop {
                return Err(refuse(format!(
                    "{}: the line marker of edge {e} sits on a line without loop momentum: its analytic weight \
                     is not a power of the closing mass (linear form)",
                    value.label
                )));
            }
        }
        out.push(Atom::var(symbol));
    }
    Ok(out)
}

fn placeholder(n: usize) -> Atom {
    Atom::var(symbolica::symbol!(format!("vakint::closure_tensor_{n}")))
}

/// Whether `view` mentions a symbol whose name satisfies `test`.
fn mentions(view: AtomView<'_>, test: &dyn Fn(&str) -> bool) -> bool {
    let mut found = false;
    view.visitor(&mut |part| {
        match part {
            AtomView::Var(v) => found |= test(v.get_symbol().get_name()),
            AtomView::Fun(f) => found |= test(f.get_symbol().get_name()),
            _ => {}
        }
        !found
    });
    found
}

/// Whether `needle` occurs as a subexpression of `hay`.
pub(super) fn contains_atom(hay: AtomView<'_>, needle: AtomView<'_>) -> bool {
    let mut found = false;
    hay.visitor(&mut |part| {
        found |= part == needle;
        !found
    });
    found
}

/// `(fermion, ghost)` closed cycles of the carried graph, an insertion's span
/// counted as ONE node (the record format's R2; the nodes of
/// `closed_loops`, [`FactorizedNumerator::flow_nodes`]: an insertion's vertex
/// with the vertices of its boundary half-edges); a line through external
/// legs (an open quark line of a hard part) is not a cycle.
fn carried_cycles(value: &FactorizedNumerator) -> (u32, u32) {
    let nodes = value.flow_nodes();
    let node_of = |end: super::Endpoint| match end {
        super::Endpoint::Vertex(v) => Some(nodes.get(&v).copied().unwrap_or(v)),
        super::Endpoint::External => None,
    };
    let mut out = [0u32; 2];
    for (slot, kind) in [super::LineKind::Fermion, super::LineKind::Ghost]
        .into_iter()
        .enumerate()
    {
        let lines = value
            .edges
            .iter()
            .filter(|e| e.line == kind)
            .collect::<Vec<_>>();
        let mut visited = BTreeSet::new();
        for start in &lines {
            if visited.contains(&start.id) {
                continue;
            }
            let mut current = *start;
            visited.insert(current.id);
            loop {
                let next = match node_of(current.target) {
                    Some(node) => lines.iter().find(|e| node_of(e.source) == Some(node)),
                    None => None,
                };
                match next {
                    Some(next) if next.id == start.id => {
                        out[slot] += 1;
                        break;
                    }
                    Some(next) if !visited.contains(&next.id) => {
                        visited.insert(next.id);
                        current = next;
                    }
                    _ => break,
                }
            }
        }
    }
    (out[0], out[1])
}

/// The record with its open slots ([`FactorizedNumerator::open_slots`]) as
/// its ports and no projector (the vakint notation's raw port indices `PORT +
/// i` and the caller notation follow them; the projector is contracted
/// already when this view is used).
fn opened(value: &FactorizedNumerator) -> Result<FactorizedNumerator> {
    let mut opened = value.clone();
    opened.ports = value.open_slots()?;
    opened.projector = None;
    Ok(opened)
}

/// The edge ids `Q(e, ..)` in `view`.
fn momentum_ids(view: AtomView<'_>) -> BTreeSet<usize> {
    let mut ids = BTreeSet::new();
    view.visitor(&mut |part| {
        if let AtomView::Fun(f) = part
            && f.get_symbol().get_name() == names::MOMENTUM
            && f.get_nargs() == 2
            && let Some(e) = f
                .iter()
                .next()
                .and_then(|a| i64::try_from(a).ok())
                .and_then(|a| usize::try_from(a).ok())
        {
            ids.insert(e);
        }
        true
    });
    ids
}

impl FactorizedNumerator {
    /// The closure rules (of the record format):
    /// CONTRACT-v1's graph, factor, index, locality and fermion rules
    /// (momentum conservation on all components for a conserved record with a
    /// Taylor step, on the loop components otherwise), then the closure kind's.
    pub(super) fn validate_closure(&self, spec: &ClosureSpec) -> Result<()> {
        let loops = self.loops();
        let externals = self.externals();
        let conserved = if spec.taylor.is_some() && !spec.independent_externals {
            loops + externals
        } else {
            loops
        };
        // MASSES ARE PLAIN SYMBOLS: the reference mass, the auxiliary mass
        // (unless zero: refused below) and every nonzero edge mass
        let plain = |a: &Atom| matches!(a.as_view(), AtomView::Var(_));
        if !plain(&spec.mass_squared) {
            return Err(refuse(format!(
                "the reference mass {} is not a symbol (it is substituted everywhere)",
                spec.mass_squared
            )));
        }
        if !spec.auxiliary_mass_squared.is_zero() && !plain(&spec.auxiliary_mass_squared) {
            return Err(refuse(format!(
                "the auxiliary mass {} is not a plain symbol",
                spec.auxiliary_mass_squared
            )));
        }
        if let Some(edge) = self
            .edges
            .iter()
            .find(|e| !e.mass_squared.is_zero() && !plain(&e.mass_squared))
        {
            return Err(refuse(format!(
                "edge {}: mass {} is neither 0 nor a plain symbol",
                edge.id, edge.mass_squared
            )));
        }
        // ids are written as Q(id, ..) (an i64), and a loop without a loop
        // edge gets the fresh id max + 1 + i ([`loop_vector_id`]): every id,
        // fresh ones included, must be an i64 (no wrap onto an existing id)
        // loop_vector_id(i) = max + 1 + i: bounded by the LARGEST loop index
        // without a loop edge, plus one
        let fresh = self
            .loop_edges
            .iter()
            .rposition(|e| e.is_none())
            .map_or(0, |i| i + 1);
        let top = self
            .edges
            .iter()
            .map(|e| e.id)
            .chain(self.constant_vectors())
            .max()
            .unwrap_or(0);
        if top
            .checked_add(fresh)
            .is_none_or(|last| last > i64::MAX as usize)
        {
            return Err(refuse(format!(
                "edge id {top}: the ids (with fresh loop-vector ids up to {top} + {fresh} above them) must not exceed i64::MAX"
            )));
        }
        self.validate_contract(Some(conserved))?;
        // `externals=independent` (the record format, section 3: every crown
        // leg its own p(j), conservation NOT checked where crown legs meet):
        // at every vertex WITHOUT an external leg the external components are
        // conserved too (the loop components at every vertex: above)
        if spec.taylor.is_some() && spec.independent_externals {
            for vertex in &self.vertices {
                let at = super::Endpoint::Vertex(vertex.id);
                if self
                    .edges
                    .iter()
                    .any(|e| e.is_external() && (e.source == at || e.target == at))
                {
                    continue;
                }
                let mut residual = vec![0i64; loops + externals];
                for edge in &self.edges {
                    for (r, c) in residual.iter_mut().zip(&edge.momentum) {
                        if edge.target == at {
                            *r += c;
                        }
                        if edge.source == at {
                            *r -= c;
                        }
                    }
                }
                if residual.iter().any(|c| *c != 0) {
                    return Err(FactorizedError::MomentumNotConserved {
                        vertex: vertex.id,
                        residual,
                    });
                }
            }
        }
        // weights, exactly once (the record format, section 3): with
        // `original_cycles` the original graph's weights stay with the caller;
        // without, the carried graph's closed loops are applied here
        let p = &self.prefactor;
        // cycles inside insertions are the original graph's too
        let (inner_fermion, inner_ghost) = insertion_cycles(&self.insertions)
            .ok_or_else(|| refuse("the insertions' cycles overflow u32"))?;
        // a Taylor step raises a power by at most its degree w, with the
        // coefficient C(n + w - 1, w) w!: both must be i64 numbers
        if let Some(taylor) = &spec.taylor {
            let w = i64::from(taylor.degree);
            for edge in self.edges.iter().filter(|e| !e.is_external()) {
                if taylor_coefficient_bound(edge.power, w).is_none() {
                    return Err(refuse(format!(
                        "edge {}: power {} is too large for a Taylor step of degree {w} (its coefficients overflow i64)",
                        edge.id, edge.power
                    )));
                }
            }
        }
        match spec.original_cycles {
            Some((fermion, ghost)) => {
                if p.loop_sign != 1 || p.nf_power != 0 || p.overall != Atom::num(1) {
                    return Err(refuse(format!(
                        "with original_cycles the prefactor has loop_sign=1, nf_power=0, overall 1 (the original graph's weights stay with the caller); found loop_sign={} nf_power={} overall {}",
                        p.loop_sign, p.nf_power, p.overall
                    )));
                }
                let (f, g) = carried_cycles(self);
                let (Some(f), Some(g)) = (f.checked_add(inner_fermion), g.checked_add(inner_ghost))
                else {
                    return Err(refuse(
                        "the carried graph's and the insertions' cycles overflow u32",
                    ));
                };
                if f > fermion || g > ghost {
                    return Err(refuse(format!(
                        "the carried graph and its insertions have {f} fermion and {g} ghost cycles, more than original_cycles fermion={fermion} ghost={ghost}"
                    )));
                }
            }
            None => {
                let cycles = self.closed_loops()?;
                let f = cycles
                    .iter()
                    .filter(|c| c.line == super::LineKind::Fermion)
                    .count()
                    + inner_fermion as usize;
                let n = cycles.len() + inner_fermion as usize + inner_ghost as usize;
                let sign = if n.is_multiple_of(2) { 1 } else { -1 };
                if p.loop_sign != sign {
                    return Err(FactorizedError::LoopSign {
                        found: p.loop_sign,
                        loops: n,
                    });
                }
                if p.nf_power as usize != f {
                    return Err(FactorizedError::NfPower {
                        found: p.nf_power,
                        loops: f,
                    });
                }
            }
        }
        // the weights' consistency with the prefactor: every kind, in
        // `check_marked_prefactor`
        // the flavour / mUVexp / closure_lambda rule below covers the atoms
        // the evaluation multiplies (edge and vertex factors, the projector,
        // insertion coefficients and factors, prefactor_scalars and
        // prefactor_colour); prefactor_overall is 1 with original_cycles and
        // the caller's weight otherwise, the masses are plain symbols (the
        // atom rules), the weights are provenance only
        let all = self
            .edges
            .iter()
            .map(|e| e.factor.clone())
            .chain(self.vertices.iter().map(|v| v.factor.clone()))
            .chain(self.projector.iter().map(|p| p.tensor.clone()))
            .chain(
                self.insertions
                    .iter()
                    .flat_map(|i| [i.coefficient.clone(), i.factor.clone()]),
            )
            .chain([p.scalars.clone(), p.colour.clone()])
            .collect::<Vec<_>>();
        for atom in &all {
            if mentions(atom.as_view(), &|n| n == names::NF || n.ends_with("::nf")) {
                return Err(refuse(
                    "a flavour symbol in the record (n_f stays with the caller)",
                ));
            }
            if mentions(atom.as_view(), &|n| n.ends_with("mUVexp")) {
                return Err(refuse("mUVexp in the record (the producer maps it to mUV)"));
            }
            if mentions(atom.as_view(), &|n| n == "vakint::closure_lambda") {
                return Err(refuse(
                    "vakint's internal Taylor parameter occurs in the record",
                ));
            }
        }
        // the closing line: the one massive internal edge (a zero-loop record
        // has none: tree.rs)
        if loops == 0 {
            tree::validate_shape(self, spec)?;
        } else {
            let Some(closing) = self.edge(spec.edge) else {
                return Err(refuse(format!("closing edge {} does not exist", spec.edge)));
            };
            if closing.is_external() {
                return Err(refuse(format!(
                    "closing edge {} is an external leg",
                    spec.edge
                )));
            }
            if closing.mass_squared.is_zero() || closing.mass_squared != spec.mass_squared {
                return Err(refuse(format!(
                    "closing edge {}: mass {} is zero or differs from the closure line's {}",
                    spec.edge, closing.mass_squared, spec.mass_squared
                )));
            }
            if closing.power != spec.power || spec.power < 1 {
                return Err(refuse(format!(
                    "closing edge {}: power {} differs from the closure line's {} (or < 1)",
                    spec.edge, closing.power, spec.power
                )));
            }
            let massive = self
                .edges
                .iter()
                .filter(|e| !e.is_external() && !e.mass_squared.is_zero())
                .map(|e| e.id)
                .collect::<Vec<_>>();
            if massive.len() != 1 {
                return Err(refuse(format!(
                    "several massive lines ({massive:?}): a closure record has exactly one, the closing edge"
                )));
            }
            if spec.auxiliary_mass_squared.is_zero() {
                return Err(refuse("the auxiliary mass is zero"));
            }
        }
        if contains_atom(p.scalars.as_view(), spec.mass_squared.as_view())
            || contains_atom(p.colour.as_view(), spec.mass_squared.as_view())
        {
            return Err(refuse(format!(
                "the reference mass {} in the prefactor (it is substituted in the integrand only)",
                spec.mass_squared
            )));
        }
        // projector: no loop momentum. External momenta are allowed: the
        // projector acts AFTER the Taylor step (it is not lambda-scaled and its
        // momenta do not count in the grade), which needs every summand to
        // carry the same number of external momenta (`projector_momenta`).
        if let Some(projector) = &self.projector {
            if spec.taylor.is_some() && projector_momenta(self, &projector.tensor).is_none() {
                return Err(refuse(format!(
                    "the projector {} is not homogeneous in the external momenta (every summand must carry the same number)",
                    projector.tensor
                )));
            }
            for e in momentum_ids(projector.tensor.as_view()) {
                if self.edge(e).is_some_and(|edge| !edge.is_external()) {
                    return Err(refuse(format!(
                        "the projector contains the momentum of internal edge {e}"
                    )));
                }
            }
            if projector.p2_power != 0 && externals == 0 {
                return Err(refuse("p2_power without an external momentum"));
            }
        }
        // open slots (ports the projector does not close, the projector's own
        // free slots): Lorentz only
        for slot in self.open_slots()? {
            let lorentz = matches!(slot.as_view(), AtomView::Fun(f) if f.get_symbol().get_name() == names::MINK);
            if !lorentz {
                return Err(refuse(format!(
                    "open slot {slot} is not a Lorentz slot (open bispinor ports are not supported; close the line with the projector)"
                )));
            }
        }
        for soft in &spec.softs {
            if soft.external == 0
                || soft.external > externals
                || self.external_edges[soft.external - 1] != Some(soft.edge)
            {
                return Err(refuse(format!(
                    "soft line {} edge {}: not the leg of p({})",
                    soft.external, soft.edge, soft.external
                )));
            }
        }
        match &spec.taylor {
            None => {
                if spec.auxiliary_mass_squared != spec.mass_squared {
                    return Err(refuse(
                        "a pre-expanded sector (taylor none) has no auxiliary mass: it must equal the closing mass",
                    ));
                }
                if let Some(edge) = self
                    .edges
                    .iter()
                    .find(|e| !e.is_external() && e.momentum[loops..].iter().any(|c| *c != 0))
                {
                    return Err(refuse(format!(
                        "taylor none (lambda^0 denominators): internal edge {} carries an external momentum",
                        edge.id
                    )));
                }
                if let Some(expansion) = &spec.expansion {
                    self.validate_expansion(expansion)?;
                }
            }
            Some(taylor) => {
                if taylor.orders != super::TaylorOrders::All {
                    return Err(refuse(format!(
                        "orders={} is not supported: only orders=all is evaluated (the top-mass drop modes have no verified record)",
                        taylor.orders.as_str()
                    )));
                }
                if !orders_keep_any(taylor) {
                    return Err(refuse(format!(
                        "orders={} keeps no order up to degree {}",
                        taylor.orders.as_str(),
                        taylor.degree
                    )));
                }
                let mut scaled = BTreeSet::new();
                let mut seen = BTreeSet::new();
                for id in &taylor.scaled_edges {
                    let Some(leg) = self.edge(*id).filter(|e| e.is_external()) else {
                        return Err(refuse(format!("scaled_edges: {id} is not an external leg")));
                    };
                    if !seen.insert(*id) {
                        return Err(refuse(format!("scaled_edges: {id} twice")));
                    }
                    for (j, c) in leg.momentum[loops..].iter().enumerate() {
                        if *c != 0 {
                            scaled.insert(j + 1);
                        }
                    }
                }
                let expected = (1..=externals).collect::<BTreeSet<_>>();
                if scaled != expected {
                    return Err(refuse(format!(
                        "scaled_edges={:?} scale p{:?}: every independent external momentum p(1..{externals}) must be scaled",
                        taylor.scaled_edges, scaled
                    )));
                }
                if let Some(j) = self.external_edges.iter().position(Option::is_none) {
                    return Err(refuse(format!(
                        "p({}) has no external leg: the Taylor step needs Q(x_j) for every scaled momentum",
                        j + 1
                    )));
                }
                if !self.constant_vectors().is_empty() {
                    return Err(refuse(format!(
                        "constant external vectors {:?} (edges outside the graph) with a Taylor step: which momenta scale is not defined",
                        self.constant_vectors()
                    )));
                }
                if !matches!(spec.mass_squared.as_view(), AtomView::Var(_)) {
                    return Err(refuse(format!(
                        "the reference mass {} is not a symbol (it is substituted everywhere)",
                        spec.mass_squared
                    )));
                }
            }
        }
        if loops > 0 {
            // the vacuum lines the evaluation integrates (external momenta set to
            // zero, the closing line at the auxiliary mass, series merged): one
            // closing line among massless ones, or scaleless; a Taylor step only
            // raises powers, so every pattern has the same back end and the
            // evaluation never refuses for the lines' shape
            let mut sector = self.clone();
            sector.kind = FactorizedKind::Direct;
            for edge in sector.edges.iter_mut().filter(|e| !e.is_external()) {
                for c in edge.momentum[loops..].iter_mut() {
                    *c = 0;
                }
                if edge.id == spec.edge {
                    edge.mass_squared = spec.auxiliary_mass_squared.clone();
                }
            }
            // the back end's errors here are FORMAT defects of the record (several
            // massive lines after merging, a closing line without loop momentum or
            // without a unit coefficient): a Closure refusal, not "failed inside"
            let backend =
                tadpole::closure_backend(&vacuum_lines(&sector), loops).map_err(|error| match error {
                    FactorizedError::Evaluation { detail } => refuse(format!(
                        "the closure's vacuum lines are not one closing line among massless ones: {}",
                        detail.trim_start_matches("vacuum: ")
                    )),
                    other => other,
                })?;
            if let VacuumBackend::Family = backend {
                return Err(refuse(
                    "every line is massive: not a closure (after series merging the closing line is the only line)",
                ));
            }
        }
        // MASSES BY POSITION (identified by their ROLE: the symbols standing
        // in the closure line and the taylor line): the reference mass only
        // as the closure mass and the closing edge's mass, the auxiliary mass
        // only as the taylor mass; in every other field (the prefactor fields
        // and the insertions included: their own rules ran above)
        for (field, atom) in self.record_atoms() {
            if field.ends_with(" mass") {
                continue;
            }
            let insertion = field
                .strip_prefix("insertion ")
                .and_then(|rest| rest.split(' ').next())
                .and_then(|v| v.parse::<usize>().ok());
            // an insertion may carry the reference mass (substituted with
            // the rest of the network: lane sites, `mass_symbol_in`)
            // a pre-expanded record (lane-taylor): an insertion's pieces carry
            // its mass as the insertion does; the denominators' coefficients
            // may carry the closing mass
            let carries_mass = insertion.is_some()
                || field.starts_with("expansion pattern ")
                || field == "expansion numerator";
            let detail = if !carries_mass
                && contains_atom(atom.as_view(), spec.mass_squared.as_view())
            {
                Some(format!(
                    "the reference mass {} in {field}: it may occur only as the closure mass and as the closing edge's mass",
                    spec.mass_squared
                ))
            } else if spec.auxiliary_mass_squared != spec.mass_squared
                && contains_atom(atom.as_view(), spec.auxiliary_mass_squared.as_view())
            {
                Some(format!(
                    "the auxiliary mass {} in {field}: it may occur only as the taylor line's mass",
                    spec.auxiliary_mass_squared
                ))
            } else {
                None
            };
            if let Some(detail) = detail {
                return Err(match insertion {
                    Some(vertex) => FactorizedError::Insertion { vertex, detail },
                    None => refuse(detail),
                });
            }
        }
        Ok(())
    }
}

/// The value of one record of [`evaluate_factorized_closure`].
#[derive(Clone, Debug)]
pub struct ClosureRecordValue {
    /// In the caller's notation, times the prefactor and `(p²)^p2_power`.
    pub value: Atom,
    /// The same in vakint notation.
    pub vakint_value: Atom,
    /// Power patterns (nonzero, non-scaleless) and blocks of the boundary.
    pub patterns: usize,
    pub blocks: usize,
    /// Distinct q-monomials tensor-reduced.
    pub reduced_monomials: usize,
    /// Seconds: idenso contraction; graded split, den expansion and the
    /// coefficients' tensor reduction; the boundary evaluation (lowering,
    /// reduction, finalisation).
    pub contract_seconds: f64,
    pub split_seconds: f64,
    pub evaluate_seconds: f64,
    /// The boundary path's own stage seconds (lowering vs reduction).
    pub lower_seconds: f64,
    pub reduce_seconds: f64,
    /// What the boundary hands to RustRed: key plans (one reduction each),
    /// lowered key entries, distinct canonical loop monomials.
    pub key_plans: usize,
    pub lowered_entries: usize,
    pub distinct_monomials: usize,
    /// The coefficients' tensor reduction inside `split_seconds`.
    pub tensor_seconds: f64,
    /// idenso contractions made for the record.
    pub idenso_calls: usize,
}

/// The value of [`evaluate_factorized_closure`].
#[derive(Clone, Debug)]
pub struct ClosureValue {
    /// The sum over the records, caller's notation.
    pub value: Atom,
    /// The sum over the records, vakint notation.
    pub vakint_value: Atom,
    pub records: Vec<ClosureRecordValue>,
}

/// The vakint vector `Σ c_i v(i)` of `coefficients` over `head`.
impl FactorizedNumerator {
    /// The structural rules of an [`super::Expansion`]: the locations exist,
    /// sorted and once each; the tags are distinct symbols that occur nowhere
    /// but in the numerator and the blocks; every block is a distinct
    /// monomial of the tags; every pattern names existing blocks and raises
    /// internal lines by at least one. The atoms are checked with the
    /// record's other atoms (`record_atoms`).
    fn validate_expansion(&self, expansion: &super::Expansion) -> Result<()> {
        use super::FactorLocation;
        if expansion.patterns.is_empty() {
            return Err(refuse("an expansion without a pattern"));
        }
        for location in &expansion.locations {
            let exists = match location {
                FactorLocation::Edge(e) => self.edge(*e).is_some(),
                FactorLocation::Vertex(v) => self.vertex(*v).is_some(),
                FactorLocation::Insertion(v) => self.insertion(*v).is_some(),
            };
            if !exists {
                return Err(refuse(format!("expansion: no factor at {}", location.as_text())));
            }
        }
        if expansion.locations.windows(2).any(|w| w[0] >= w[1]) {
            return Err(refuse("expansion: locations not sorted or repeated"));
        }
        let tags = expansion.tags.iter().copied().collect::<BTreeSet<_>>();
        if tags.len() != expansion.tags.len() {
            return Err(refuse("expansion: a tag twice"));
        }
        for (field, atom) in self.record_atoms() {
            if field != "expansion numerator" && tags.iter().any(|t| atom.contains_symbol(*t)) {
                return Err(refuse(format!("expansion: a tag in {field} (tags occur only in the numerator)")));
            }
        }
        let variables = expansion.tags.iter().map(|t| Atom::var(*t)).collect::<Vec<_>>();
        let mut seen = BTreeSet::new();
        for (b, block) in expansion.blocks.iter().enumerate() {
            let parts = block.coefficient_list::<i16>(&variables);
            let monomial = matches!(parts.as_slice(), [(m, c)] if *c == Atom::num(1) && m == block);
            if !monomial {
                return Err(refuse(format!("expansion block {b}: {block} is not a monomial of the tags")));
            }
            if !seen.insert(block.to_canonical_string()) {
                return Err(refuse(format!("expansion block {b}: {block} twice")));
            }
        }
        for (n, pattern) in expansion.patterns.iter().enumerate() {
            for (e, r) in &pattern.raise {
                if *r < 1 || !self.edge(*e).is_some_and(|edge| !edge.is_external()) {
                    return Err(refuse(format!("expansion pattern {n}: raise {e}:{r} is not an internal line raised by >= 1")));
                }
            }
            for (b, _) in &pattern.terms {
                if *b >= expansion.blocks.len() {
                    return Err(refuse(format!("expansion pattern {n}: no block {b}")));
                }
            }
        }
        Ok(())
    }
}

fn vector(head: Symbol, coefficients: &[i64]) -> Atom {
    let mut out = Atom::Zero;
    for (i, c) in coefficients.iter().enumerate() {
        if *c != 0 {
            out += Atom::num(*c) * function!(head, Atom::num(i as i64 + 1));
        }
    }
    out
}

/// Whether the order filter of `taylor` keeps at least one order `0..=degree`.
pub(super) fn orders_keep_any(taylor: &TaylorSpec) -> bool {
    (0..=taylor.degree).any(|n| taylor.orders.keeps(n))
}

/// The summed `(fermion, ghost)` cycles of the insertions, `None` on a u32
/// overflow.
pub(super) fn insertion_cycles(insertions: &[super::Insertion]) -> Option<(u32, u32)> {
    insertions.iter().try_fold((0u32, 0u32), |(f, g), i| {
        Some((f.checked_add(i.cycles.0)?, g.checked_add(i.cycles.1)?))
    })
}

/// The largest Taylor coefficient factor of a line of power `n` raised by at
/// most `w`: `n + w` and `C(n + w - 1, w) w!` as i64, `None` on an overflow
/// (`C(n + m - 1, m) m!` grows with m for n >= 1).
fn taylor_coefficient_bound(n: i64, w: i64) -> Option<i64> {
    n.checked_add(w)?;
    binomial(n.checked_add(w - 1)?, w)?.checked_mul(factorial(w))
}

/// `C(n, k)` exactly (in i128), `None` when it is not an i64.
fn binomial(n: i64, k: i64) -> Option<i64> {
    let mut out = 1i128;
    for i in 0..k {
        out = out.checked_mul(i128::from(n) - i128::from(i))? / (i128::from(i) + 1);
    }
    i64::try_from(out).ok()
}

/// `n!` (`n` the Taylor degree; the record's degree is the caller's, and
/// `taylor_coefficient_bound` refuses a degree whose coefficients overflow).
fn factorial(n: i64) -> i64 {
    (1..=n).product::<i64>().max(1)
}

/// One term of the denominator expansion: raised powers by edge id, λ-degree,
/// coefficient (vakint notation).
#[derive(Clone)]
struct DenTerm {
    raise: BTreeMap<usize, i64>,
    degree: u32,
    coefficient: Atom,
}

/// The symbol of the power `ν_e = n_e + m_e ε` of a line `e` carrying a moving
/// marker ([`marked_lines`]) in the denominator series; replaced per block by
/// the block's marker units ([`prepare`]).
fn moving_power(edge: usize) -> Symbol {
    symbolica::symbol!(format!("vakint::closure_nu_{edge}"))
}

#[cfg(test)]
thread_local! {
    /// Tests (the owner's question): treat every marker as independent of
    /// the external momentum (its derivative forced to zero) — the marked
    /// line expanded at its integer power, the marker a constant.
    pub(crate) static FORCE_ZERO_DERIVATIVE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Step 3 of the module documentation: the Taylor terms of the denominator
/// product up to degree `w`. A line of `moving` (a moving marker) is expanded
/// at the symbolic power `ν_e` ([`moving_power`]): the coefficient
/// `(−1)^m (ν)_m / (a! b!)` (rising factorial; `(n)_m = C(n+m−1, m) m!` at an
/// integer power), a polynomial in `ν_e`.
fn denominator_terms(
    value: &FactorizedNumerator,
    spec: &ClosureSpec,
    taylor: &TaylorSpec,
    moving: &BTreeSet<usize>,
) -> Result<Vec<DenTerm>> {
    let loops = value.loops();
    let w = taylor.degree as i64;
    let mut terms = vec![DenTerm {
        raise: BTreeMap::new(),
        degree: 0,
        coefficient: Atom::num(1),
    }];
    for edge in value.edges.iter().filter(|e| !e.is_external()) {
        let l = vector(S.k, &edge.momentum[..loops]);
        let r = vector(S.p, &edge.momentum[loops..]);
        let closing = edge.id == spec.edge;
        let compensated = closing && taylor.compensate_mass;
        if r.is_zero() && !compensated {
            continue;
        }
        let b = if r.is_zero() {
            Atom::Zero
        } else {
            Atom::num(2) * S.dot.call((&l, &r))
        };
        let mut c = if r.is_zero() {
            Atom::Zero
        } else {
            S.dot.call((&r, &r))
        };
        if compensated {
            c += &spec.auxiliary_mass_squared;
        }
        let n = edge.power;
        // (A + B λ + C λ²)^(−n) = Σ (−1)^m C(n+m−1, m) m!/(a! b!) B^a C^b λ^(a+2b) / A^(n+m)
        let mut own = Vec::new();
        for b_power in 0..=w / 2 {
            for a_power in 0..=(w - 2 * b_power) {
                if (a_power > 0 && b.is_zero()) || (b_power > 0 && c.is_zero()) {
                    continue;
                }
                let m = a_power + b_power;
                if moving.contains(&edge.id) {
                    let nu = Atom::var(moving_power(edge.id));
                    let mut coefficient = Atom::num(if m % 2 == 0 { 1 } else { -1 })
                        / Atom::num(factorial(a_power) * factorial(b_power));
                    for i in 0..m {
                        coefficient *= &nu + Atom::num(i);
                    }
                    if a_power > 0 {
                        coefficient *= b.pow(Atom::num(a_power));
                    }
                    if b_power > 0 {
                        coefficient *= c.pow(Atom::num(b_power));
                    }
                    own.push((m, (a_power + 2 * b_power) as u32, coefficient));
                    continue;
                }
                let number = n
                    .checked_add(m - 1)
                    .and_then(|top| binomial(top, m))
                    .and_then(|c| c.checked_mul(factorial(m)))
                    .ok_or_else(|| {
                        internal(
                            "denominator series",
                            format!("edge {}: power {n} overflows i64 (validated)", edge.id),
                        )
                    })?
                    / (factorial(a_power) * factorial(b_power))
                    * if m % 2 == 0 { 1 } else { -1 };
                // B^0 = C^0 = 1 (also where B or C vanishes: no 0^0)
                let mut coefficient = Atom::num(number);
                if a_power > 0 {
                    coefficient *= b.pow(Atom::num(a_power));
                }
                if b_power > 0 {
                    coefficient *= c.pow(Atom::num(b_power));
                }
                own.push((m, (a_power + 2 * b_power) as u32, coefficient));
            }
        }
        let mut next = Vec::new();
        for term in &terms {
            for (m, degree, coefficient) in &own {
                if term.degree + degree > taylor.degree {
                    continue;
                }
                let mut raise = term.raise.clone();
                if *m != 0 {
                    raise.insert(edge.id, *m);
                }
                next.push(DenTerm {
                    raise,
                    degree: term.degree + degree,
                    coefficient: (&term.coefficient * coefficient).expand(),
                });
            }
        }
        terms = next;
    }
    Ok(terms)
}

/// The q-structure factors of a summand (step 2): anything carrying an
/// external momentum `p`, an open index (two-argument `k`, `g`) or `λ`.
fn is_structure(view: AtomView<'_>, lambda: Symbol) -> bool {
    let base = match view {
        AtomView::Pow(p) => p.get_base_exp().0,
        other => other,
    };
    match base {
        AtomView::Var(v) => v.get_symbol() == lambda,
        AtomView::Fun(f) => {
            let symbol = f.get_symbol();
            symbol == S.g
                || (symbol == S.p)
                || (symbol == S.k && f.get_nargs() == 2)
                || (symbol == S.dot && base.contains_symbol(S.p))
        }
        _ => false,
    }
}

/// Whether `view` contains a q-structure atom anywhere ([`is_structure`]).
fn contains_structure(view: AtomView<'_>, lambda: Symbol) -> bool {
    let mut found = false;
    view.visitor(&mut |part| {
        found |= is_structure(part, lambda);
        !found
    });
    found
}

/// `(structure, its λ-degree, block scalar)` of an expanded scalar.
fn graded_split(expanded: &Atom, lambda: Symbol, projector_grade: u32) -> Vec<(Atom, u32, Atom)> {
    let summands = match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().map(|t| t.to_owned()).collect::<Vec<_>>(),
        AtomView::Num(_) if expanded.is_zero() => Vec::new(),
        single => vec![single.to_owned()],
    };
    // a summand whose non-structure factors still hide a structure inside a
    // sum is expanded on its own (the contracted scalar is a flat sum of
    // monomials in practice: no full expansion of the whole scalar)
    let mut flat = Vec::with_capacity(summands.len());
    for summand in summands {
        let hidden = match summand.as_view() {
            AtomView::Mul(product) => product
                .iter()
                .any(|f| !is_structure(f, lambda) && contains_structure(f, lambda)),
            AtomView::Add(_) => true,
            single => !is_structure(single, lambda) && contains_structure(single, lambda),
        };
        if hidden {
            let expanded = summand.expand();
            match expanded.as_view() {
                AtomView::Add(sum) => flat.extend(sum.iter().map(|t| t.to_owned())),
                AtomView::Num(_) if expanded.is_zero() => {}
                _ => flat.push(expanded),
            }
        } else {
            flat.push(summand);
        }
    }
    let mut groups: Vec<(Atom, Vec<Atom>)> = Vec::new();
    let mut index = HashMap::<Atom, usize>::new();
    for summand in &flat {
        let factors = match summand.as_view() {
            AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
            single => vec![single],
        };
        let (structure, scalar): (Vec<_>, Vec<_>) =
            factors.into_iter().partition(|f| is_structure(*f, lambda));
        let structure = Atom::mul_many(structure.iter().copied());
        let scalar = Atom::mul_many(scalar.iter().copied());
        match index.get(&structure) {
            Some(i) => groups[*i].1.push(scalar),
            None => {
                index.insert(structure.clone(), groups.len());
                groups.push((structure, vec![scalar]));
            }
        }
    }
    groups
        .into_iter()
        .map(|(structure, scalars)| {
            // the projector's own external momenta are not graded (it acts
            // after the Taylor step)
            let degree = lambda_degree(structure.as_view(), lambda).saturating_sub(projector_grade);
            (
                structure.replace(Atom::var(lambda)).with(Atom::num(1)),
                degree,
                Atom::add_many(scalars.iter()),
            )
        })
        .collect()
}

/// The λ-degree of a q-structure monomial: its number of external momenta
/// (the routing's lambda sat on each of them) plus its power of λ (the mass
/// compensation's λ² on M_aux²).
fn lambda_degree(view: AtomView<'_>, lambda: Symbol) -> u32 {
    // external momenta: p(j) (an open index or inside a dot) count one each
    let one = |view: AtomView<'_>| -> u32 {
        match view {
            AtomView::Fun(f) if f.get_symbol() == S.p => 1,
            AtomView::Fun(f) if f.get_symbol() == S.dot => f
                .iter()
                .filter(|a| matches!(a, AtomView::Fun(g) if g.get_symbol() == S.p))
                .count() as u32,
            _ => 0,
        }
    };
    let factor = |view: AtomView<'_>| -> u32 {
        match view {
            AtomView::Pow(p) => {
                let (base, exponent) = p.get_base_exp();
                one(base).saturating_mul(degree_exponent(exponent))
            }
            other => one(other),
        }
    };
    let momenta = match view {
        AtomView::Mul(m) => m.iter().map(factor).fold(0, u32::saturating_add),
        other => factor(other),
    };
    // plus the lambda^2 of a compensated reference mass inside the factors
    momenta.saturating_add(lambda_power(view, lambda))
}

/// The per-record preparation: the boundary (or `None`: exactly zero) and
/// its statistics.
struct Prepared {
    boundary: Option<RemainderBoundary>,
    /// A zero-loop record (tree.rs): `Σ_j placeholder_j · S_j · prefactor`,
    /// the value without an integral.
    tree: Option<Atom>,
    tensors: Vec<(Atom, Atom)>,
    /// Per entry of `tensors`: the ANALYTIC WEIGHT `m` of the scalar blocks
    /// that placeholder multiplies, the total power of the line markers in
    /// them (review 12 finding 6: a block with `L` loops and weight `m`
    /// scales as `(M²)^(a-(L+m)ε)` in the closing mass). Only the linear
    /// form ([`prepare`] with `weights`) splits the placeholders by weight;
    /// elsewhere every weight is 0 and a placeholder is one tensor.
    weights: Vec<u32>,
    blocks: usize,
    reduced_monomials: usize,
    contract_seconds: f64,
    split_seconds: f64,
    /// The part of `split_seconds` spent in the vacuum tensor reduction of
    /// the q-monomials (stage b); the rest is the graded split and the
    /// denominator expansion.
    tensor_seconds: f64,
    /// idenso contractions made for the record (lane-taylor measurement).
    idenso_calls: usize,
    /// The record's [`marker_survivors`], for the lowering of its marked
    /// patterns (empty without a boundary).
    survivors: BTreeMap<usize, usize>,
}

/// The edge id whose `Q(id, ..)` stands for the loop momentum `k(i+1)` in the
/// routed factors: the record's loop edge `b_i` (its momentum is exactly
/// `k(i+1)`, as the producer routes onto its basis edges), else a fresh id
/// above every edge id of the record.
fn loop_vector_id(value: &FactorizedNumerator, i: usize) -> usize {
    match value.loop_edges.get(i).copied().flatten() {
        Some(edge) => edge,
        // above every edge id AND every constant external vector Q(x, ..) of
        // an absent edge the record names (a pre-expanded sector may carry
        // one): a fresh id no caller atom can contain
        // (validate_closure bounds max + fresh count by i64::MAX: no wrap)
        None => value
            .edges
            .iter()
            .map(|e| e.id)
            .chain(value.constant_vectors())
            .max()
            .unwrap_or(0)
            .saturating_add(1 + i),
    }
}

/// The ROUTING of a factor before the contraction (a linear substitution of
/// its momenta, no tensor algebra): every `Q(e, s)` of an internal edge becomes
/// `SUM_i eta_ei Q(b_i, s) + lam SUM_j xi_ej Q(x_j, s)` (x_j = the
/// leg of p(j)), every `Q(x, s)` of an external leg `lam Q(x, s)`; `lam` is
/// the Taylor parameter (lambda), 0 for degree 0, 1 for a pre-expanded sector.
/// Then, for a Taylor step of degree `w`, the factor's terms of lambda-degree
/// above `w` are dropped (they cannot survive the expansion: every other
/// factor is regular at lambda = 0).
fn routed_factor(
    value: &FactorizedNumerator,
    factor: &Atom,
    lam: &Atom,
    lambda: Symbol,
    degree: Option<u32>,
) -> Atom {
    let loops = value.loops();
    let routed = factor.replace_map(|part, _, out| {
        let AtomView::Fun(f) = part else { return };
        if f.get_symbol().get_name() != names::MOMENTUM || f.get_nargs() != 2 {
            return;
        }
        let mut args = f.iter();
        let (Some(e), Some(slot)) = (args.next(), args.next()) else {
            return;
        };
        let Some(edge) = i64::try_from(e)
            .ok()
            .and_then(|e| usize::try_from(e).ok())
            .and_then(|e| value.edge(e))
        else {
            return;
        };
        let q = |id: usize| function!(f.get_symbol(), Atom::num(id as i64), slot.to_owned());
        if edge.is_external() {
            // a leg through the legs of the independent momenta it carries
            // (the dependent leg of a two-point root becomes -Q(x0): one
            // external vector per p(j), as the R* sigma does)
            let mut image = Atom::Zero;
            let mut own = true;
            for (j, c) in edge.momentum[loops..].iter().enumerate() {
                if *c != 0 {
                    match value.external_edges[j] {
                        Some(leg) if leg != edge.id || *c != 1 => {
                            own = false;
                            image += Atom::num(*c) * q(leg);
                        }
                        Some(_) => image += q(edge.id),
                        None => own = true,
                    }
                }
            }
            **out = if own {
                lam * part.to_owned()
            } else {
                lam * image
            };
            return;
        }
        let mut image = Atom::Zero;
        for (i, c) in edge.momentum[..loops].iter().enumerate() {
            if *c != 0 {
                image += Atom::num(*c) * q(loop_vector_id(value, i));
            }
        }
        for (j, c) in edge.momentum[loops..].iter().enumerate() {
            if *c != 0 {
                let leg = value.external_edges[j].expect("validated: every p(j) has a leg");
                image += Atom::num(*c) * lam * q(leg);
            }
        }
        **out = image;
    });
    // flatten the substituted sums (`c (sum)` inside a sum), as the R* producer's
    // linearisation does before its contraction: the factor keeps its products
    let routed = linearized(routed);
    match degree {
        // truncate only a factor whose lambda-degree can exceed w (a bound read
        // off the tree without expanding): the usual vertex and propagator
        // factors are linear in the momenta and keep their factored form
        Some(w) if w > 0 && lambda_degree_bound(routed.as_view(), lambda) > w => {
            let expanded = routed.expand();
            let summands = match expanded.as_view() {
                AtomView::Add(sum) => sum.iter().map(|t| t.to_owned()).collect::<Vec<_>>(),
                _ => vec![expanded.clone()],
            };
            Atom::add_many(
                summands
                    .iter()
                    .filter(|t| lambda_power(t.as_view(), lambda) <= w),
            )
        }
        _ => routed,
    }
}

/// An upper bound of the lambda-degree of an expression, without expanding:
/// products add, sums take the maximum, `x^n` multiplies by n.
fn lambda_degree_bound(view: AtomView<'_>, lambda: Symbol) -> u32 {
    match view {
        AtomView::Var(v) => u32::from(v.get_symbol() == lambda),
        AtomView::Num(_) => 0,
        AtomView::Add(a) => a
            .iter()
            .map(|t| lambda_degree_bound(t, lambda))
            .max()
            .unwrap_or(0),
        AtomView::Mul(m) => m
            .iter()
            .map(|t| lambda_degree_bound(t, lambda))
            .fold(0, u32::saturating_add),
        AtomView::Pow(p) => {
            let (base, exponent) = p.get_base_exp();
            lambda_degree_bound(base, lambda).saturating_mul(degree_exponent(exponent))
        }
        AtomView::Fun(f) => f
            .iter()
            .map(|t| lambda_degree_bound(t, lambda))
            .fold(0, u32::saturating_add),
    }
}

/// `c (sum)` with a number `c`.
fn is_scaled_sum(view: AtomView<'_>) -> bool {
    match view {
        AtomView::Mul(product) => {
            product.get_nargs() == 2
                && product.iter().any(|f| matches!(f, AtomView::Num(_)))
                && product.iter().any(|f| matches!(f, AtomView::Add(_)))
        }
        _ => false,
    }
}

/// A sum with a nested (scaled) sum among its terms.
fn is_nested_sum(view: AtomView<'_>) -> bool {
    matches!(view, AtomView::Add(sum) if sum
        .iter()
        .any(|t| is_scaled_sum(t) || matches!(t, AtomView::Add(_))))
}

/// The expression with every nested sum flattened by distributing its numbers
/// (`q5 - q8 + q11 - (-q9 - q11)` -> `q5 + 2 q11 - q8 + q9`); products of
/// sums stay products. The same normalisation as the R* producer's
/// momentum linearisation; the value is unchanged.
fn linearized(atom: Atom) -> Atom {
    let mut nested = false;
    atom.as_view().visitor(&mut |part| {
        nested |= is_nested_sum(part);
        !nested
    });
    if !nested {
        return atom;
    }
    atom.replace_map(|term, _, out| {
        if is_nested_sum(term) {
            **out = term.expand_num();
        }
    })
}

/// The power of `lambda` in a product.
fn lambda_power(view: AtomView<'_>, lambda: Symbol) -> u32 {
    let one = |view: AtomView<'_>| -> u32 {
        match view {
            AtomView::Var(v) if v.get_symbol() == lambda => 1,
            AtomView::Pow(p) => match p.get_base_exp() {
                (AtomView::Var(v), exp) if v.get_symbol() == lambda => degree_exponent(exp),
                _ => 0,
            },
            _ => 0,
        }
    };
    match view {
        AtomView::Mul(m) => m.iter().map(one).fold(0, u32::saturating_add),
        other => one(other),
    }
}

/// The exponent of a power as a DEGREE multiplier: a nonnegative integer,
/// saturated at `u32::MAX` (a degree is only compared with the Taylor degree
/// `w <= 2`: a saturated degree is dropped as the true one would be, where a
/// truncation to the low 32 bits read `x^(2^32)` as order 0); a negative or
/// non-integer exponent counts 0 (as before).
fn degree_exponent(exponent: AtomView<'_>) -> u32 {
    match i64::try_from(exponent) {
        Ok(n) if n >= 0 => u32::try_from(n).unwrap_or(u32::MAX),
        Ok(_) => 0,
        Err(_) => match exponent {
            AtomView::Num(n)
                if matches!(
                    n.get_coeff_view(),
                    symbolica::coefficient::CoefficientView::Large(..)
                ) && exponent.to_owned().is_positive().is_true() =>
            {
                u32::MAX
            }
            _ => 0,
        },
    }
}

/// The record for the mapping to vakint notation after a routed contraction:
/// its open slots as ports and the loop-momentum vectors of loops without a loop edge as
/// edges carrying `k(i+1)` (external, so that they are never lines).
fn mapping_view(value: &FactorizedNumerator) -> Result<FactorizedNumerator> {
    let mut view = opened(value)?;
    let n = value.loops() + value.externals();
    for i in (0..value.loops()).filter(|i| value.loop_edges[*i].is_none()) {
        let mut momentum = vec![0; n];
        momentum[i] = 1;
        view.edges.push(super::FactorizedEdge {
            id: loop_vector_id(value, i),
            source: super::Endpoint::External,
            target: super::Endpoint::External,
            source_hedge: None,
            target_hedge: None,
            particle: "loop".into(),
            line: super::LineKind::Scalar,
            power: 0,
            mass_squared: Atom::Zero,
            momentum,
            factor: Atom::num(1),
        });
    }
    Ok(view)
}

fn prepare(
    vakint: &Vakint,
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    spec: &ClosureSpec,
    prefactor: &Atom,
    weights: bool,
) -> Result<Prepared> {
    let _step = crate::timing::contract();
    let lambda = lambda_symbol();
    let loops = value.loops();
    let epsilon = Atom::var(vk_symbol!(&settings.epsilon_symbol));
    let in_epsilon = Atom::num(4) - Atom::num(2) * &epsilon;
    let d = Atom::var(value.dimension);
    // the caller's prefactor rides in every pattern coefficient (inside the
    // Laurent expansion, as on the boundary path); (p²)^p2_power with the
    // external tensors
    let prefactor = prefactor.replace(d.clone()).with(in_epsilon.clone());
    let p2 = match &value.projector {
        Some(projector) if projector.p2_power != 0 => S
            .dot
            .call((S.p.call(1), S.p.call(1)))
            .pow(Atom::num(projector.p2_power)),
        _ => Atom::num(1),
    };
    // a pre-expanded record (R* did the Taylor step): closure/expanded.rs
    if let Some(expansion) = &spec.expansion {
        return expanded::prepare(vakint, settings, value, spec, expansion, &prefactor, &p2, &d, &in_epsilon, weights);
    }
    // step 1: the network, R substituted, w = 0 truncated; idenso
    let started = Instant::now();
    let degree_zero = spec.taylor.as_ref().is_some_and(|t| t.degree == 0);
    let lam = match &spec.taylor {
        Some(_) if degree_zero => Atom::Zero,
        Some(_) => Atom::var(lambda),
        None => Atom::num(1),
    };
    let degree = spec.taylor.as_ref().map(|t| t.degree);
    let mut network = Atom::num(1);
    for factor in value
        .edges
        .iter()
        .map(|e| &e.factor)
        .chain(value.vertices.iter().map(|v| &v.factor))
    {
        let factor = marked_lines(value, factor, spec.edge, spec.taylor.is_some())?;
        network *= routed_factor(value, &factor, &lam, lambda, degree);
    }
    // the projector acts after the Taylor step: routed without lambda (never
    // truncated), its external momenta subtracted from the grade below
    let projector_grade = match &value.projector {
        Some(projector) => {
            network *= routed_factor(value, &projector.tensor, &Atom::num(1), lambda, None);
            if spec.taylor.is_some() {
                projector_momenta(value, &projector.tensor).unwrap_or(0)
            } else {
                0
            }
        }
        None => 0,
    };
    // insertions (validated by `check_insertions`): coefficient x factor, a
    // factor like any other: routed and lambda-scaled (its boundary momenta),
    // truncated, R-substituted, contracted with the rest
    for insertion in &value.insertions {
        let product = marked_lines(
            value,
            &(&insertion.coefficient * &insertion.factor),
            spec.edge,
            spec.taylor.is_some(),
        )?;
        network *= routed_factor(value, &product, &lam, lambda, degree);
    }
    // lambda has done its work (the per-factor truncation): every lambda
    // accompanies exactly one external leg vector, so the grade of a term is
    // read after the contraction as its number of external momenta; idenso
    // gets the producer's product without a symbolic coefficient on the
    // external momenta (with Dirac traces that coefficient costs ~25 %)
    network = network.replace(Atom::var(lambda)).with(Atom::num(1));
    if let Some(taylor) = &spec.taylor {
        let image = if taylor.compensate_mass && !degree_zero {
            (Atom::num(1) - Atom::var(lambda).pow(Atom::num(2))) * &spec.auxiliary_mass_squared
        } else {
            spec.auxiliary_mass_squared.clone()
        };
        network = network.replace(spec.mass_squared.clone()).with(image);
    }
    let routing_seconds = started.elapsed().as_secs_f64();
    if let Ok(path) = std::env::var("VAKINT_CLOSURE_DUMP_NETWORK") {
        let _ = std::fs::write(path, network.to_canonical_string());
    }
    // The routed product is contracted WHOLE, as the R* boundary path does
    // (one idenso call); the streamed contraction (pieces contracted one after
    // another) is only the memory fallback when the caller sets a process
    // budget that the contract-first bound of the size predictor exceeds.
    let predicted = distributed_lorentz_monomials(network.as_view());
    let pieces = match settings.rustred_resources.max_process_rss_bytes {
        Some(limit) if contract_first_bound_bytes(predicted) > limit as f64 => {
            stream_pieces_for(predicted)
        }
        _ => 1,
    };
    let contracted = match pieces {
        1 => super::oracle::contract_with_idenso_unexpanded(&network, false)?,
        n => vacuum::contract_streamed(settings, &network, n)?.0,
    };
    let idenso_seconds = started.elapsed().as_secs_f64();
    // the dimension is substituted per block after the split (no expansion of
    // the D-dependent coefficients into epsilon terms)
    let scalar = map_to_vakint_vacuum(&mapping_view(value)?, &contracted)?;
    let contract_seconds = started.elapsed().as_secs_f64();
    if std::env::var("VAKINT_CLOSURE_PROFILE").is_ok() {
        eprintln!(
            "CLOSURE_PROFILE label=\"{}\" loop_terms={} root_terms={} predicted_monomials={predicted:.3e} pieces={} network_bytes={} routing_s={routing_seconds:.4} idenso_s={idenso_seconds:.4} map_expand_s={:.4} contracted_terms={} contracted_bytes={} scalar_terms={}",
            value.label,
            value
                .edges
                .iter()
                .filter(|e| !e.is_external())
                .map(|e| e.momentum[..value.loops()]
                    .iter()
                    .filter(|c| **c != 0)
                    .count())
                .sum::<usize>(),
            value
                .edges
                .iter()
                .filter(|e| !e.is_external() && e.momentum[value.loops()..].iter().any(|c| *c != 0))
                .count(),
            pieces,
            network.as_view().get_byte_size(),
            contract_seconds - idenso_seconds,
            crate::census::summands(contracted.as_view()),
            contracted.as_view().get_byte_size(),
            crate::census::summands(scalar.as_view())
        );
    }

    // a zero-loop record: no denominators, no integral (tree.rs)
    if loops == 0 {
        // the linear form: a marker of a zero-loop record sits on a line of
        // external momenta only; its weight is no power of the closing mass
        if weights && mentions(scalar.as_view(), &|name| {
            name.starts_with("vakint::fc_ep_line_") || name == "vakint::fc_ep_closing"
        }) {
            return Err(refuse(format!(
                "{}: a line marker in a zero-loop record of the linear form (its analytic weight is not a power of \
                 the closing mass)",
                value.label
            )));
        }
        return tree::prepare(
            spec,
            &scalar,
            lambda,
            projector_grade,
            &prefactor,
            &p2,
            &d,
            &in_epsilon,
            contract_seconds,
        );
    }
    // step 2: blocks; a block of a moving marker's units (its line carries an
    // external momentum, [`marked_lines`]) holds one monomial of those units
    let started = Instant::now();
    let moving = match &spec.taylor {
        #[cfg(test)]
        Some(_) if FORCE_ZERO_DERIVATIVE.with(|f| f.get()) => BTreeSet::new(),
        Some(_) => value
            .edges
            .iter()
            .filter(|e| {
                !e.is_external()
                    && e.momentum[loops..].iter().any(|c| *c != 0)
                    && scalar.contains_symbol(line_marker(e.id))
            })
            .map(|e| e.id)
            .collect::<BTreeSet<_>>(),
        None => BTreeSet::new(),
    };
    // the linear form (review 12 finding 6): every block homogeneous in ALL
    // line markers, its analytic weight the total marker power (each marked
    // line carries a loop momentum: the cut's loops, or the closing line)
    let weighted = if weights {
        weight_markers(value, &scalar, loops)?
    } else {
        Vec::new()
    };
    let split = if moving.is_empty() && weighted.is_empty() {
        graded_split(&scalar, lambda, projector_grade)
            .into_iter()
            .map(|(s, d, b)| (s, d, b, BTreeMap::new(), 0_u32))
            .collect::<Vec<_>>()
    } else {
        let moving_variables = moving
            .iter()
            .map(|e| Atom::var(line_marker(*e)))
            .collect::<Vec<_>>();
        let mut variables = moving_variables.clone();
        for x in &weighted {
            if !variables.contains(x) {
                variables.push(x.clone());
            }
        }
        let mut split = Vec::new();
        for (monomial, part) in crate::utils::coefficient_list_linear(scalar.as_view(), &variables) {
            let units = moving
                .iter()
                .zip(&moving_variables)
                .map(|(e, x)| (*e, monomial_power(&monomial, x) as i64))
                .filter(|(_, m)| *m != 0)
                .collect::<BTreeMap<_, _>>();
            let weight = weighted
                .iter()
                .map(|x| monomial_power(&monomial, x))
                .sum::<usize>();
            let weight = u32::try_from(weight).map_err(|_| internal("analytic weight", "overflows u32"))?;
            for (s, d, b) in graded_split(&part, lambda, projector_grade) {
                split.push((s, d, &b * &monomial, units.clone(), weight));
            }
        }
        split
    };
    if split.is_empty() {
        return Ok(Prepared {
            boundary: None,
            tree: None,
            tensors: Vec::new(),
            weights: Vec::new(),
            blocks: 0,
            reduced_monomials: 0,
            contract_seconds,
            split_seconds: started.elapsed().as_secs_f64(),
            tensor_seconds: 0.0,
            idenso_calls: 1,
            survivors: BTreeMap::new(),
        });
    }
    // step 3: the denominator terms (or the sector as it is)
    let (den, w, orders) = match &spec.taylor {
        Some(taylor) => (
            denominator_terms(value, spec, taylor, &moving)?,
            taylor.degree,
            taylor.orders,
        ),
        None => (
            vec![DenTerm {
                raise: BTreeMap::new(),
                degree: 0,
                coefficient: Atom::num(1),
            }],
            // a pre-expanded sector: every grade is kept as written
            u32::MAX,
            super::TaylorOrders::All,
        ),
    };
    // patterns: the raised powers; per pattern Σ over den terms by degree
    let mut patterns = BTreeMap::<BTreeMap<usize, i64>, Vec<&DenTerm>>::new();
    for term in &den {
        patterns.entry(term.raise.clone()).or_default().push(term);
    }
    // the lines of every pattern, its cut
    let base_powers = value
        .edges
        .iter()
        .filter(|e| !e.is_external())
        .map(|e| (e.id, e.power))
        .collect::<BTreeMap<_, _>>();
    let closing_mass = spec.auxiliary_mass_squared.clone();
    let head = S.p.call(value.externals() as i64 + 1);
    let lines_of = |raise: &BTreeMap<usize, i64>| -> Result<Vec<VacuumLine>> {
        let mut sector = value.clone();
        sector.kind = FactorizedKind::Direct;
        for edge in sector.edges.iter_mut().filter(|e| !e.is_external()) {
            for c in edge.momentum[loops..].iter_mut() {
                *c = 0;
            }
            edge.power = base_powers[&edge.id]
                .checked_add(raise.get(&edge.id).copied().unwrap_or(0))
                .ok_or_else(|| {
                    internal(
                        "raised powers",
                        format!(
                            "edge {}: power {} overflows i64 (validated)",
                            edge.id, base_powers[&edge.id]
                        ),
                    )
                })?;
            if edge.id == spec.edge {
                edge.mass_squared = closing_mass.clone();
            }
        }
        Ok(vacuum_lines(&sector))
    };
    // step 4: per pattern and block the reduced coefficient
    let base_lines = lines_of(&BTreeMap::new())?;
    let base_topology = S.topo.call(vacuum_topology(&base_lines));
    let mut memo = HashMap::<Atom, Vec<(Atom, Atom)>>::new();
    let mut tensor_index = BTreeMap::<(Atom, u32), usize>::new();
    let mut tensors = Vec::<(Atom, Atom)>::new();
    let mut tensor_weights = Vec::<u32>::new();
    let base_cut = match tadpole::closure_backend(&base_lines, loops)? {
        VacuumBackend::Closure(cut) => Some(cut),
        VacuumBackend::Scaleless => None,
        VacuumBackend::Family => {
            return Err(internal(
                "vacuum lines",
                "every line is massive (validated)",
            ));
        }
    };
    let mut tensor_seconds = 0.0;
    let mut reduce = |monomial: &Atom| -> Result<Vec<(Atom, Atom)>> {
        if let Some(found) = memo.get(monomial) {
            return Ok(found.clone());
        }
        let reducing = Instant::now();
        let input = monomial * &base_topology;
        let Some(cut) = &base_cut else {
            return Err(internal(
                "vacuum lines",
                "a scaleless base with a pattern to reduce (validated)",
            ));
        };
        let (external, inputs) = closure_inputs(vakint, settings, &input, cut)?;
        let reduced = external
            .into_iter()
            .zip(inputs)
            .map(|(tensor, (_, input))| (tensor, input.numerator))
            .collect::<Vec<_>>();
        memo.insert(monomial.clone(), reduced.clone());
        tensor_seconds += reducing.elapsed().as_secs_f64();
        Ok(reduced)
    };
    let mut boundary_patterns = Vec::new();
    let mut routing = None::<Vec<(Atom, Atom)>>;
    let mut blocks_used = BTreeSet::new();
    for (raise, terms) in &patterns {
        let lines = lines_of(raise)?;
        let cut = match tadpole::closure_backend(&lines, loops)? {
            VacuumBackend::Closure(cut) => cut,
            VacuumBackend::Scaleless => continue,
            VacuumBackend::Family => {
                return Err(internal(
                    "vacuum lines",
                    "every line is massive (validated)",
                ));
            }
        };
        if cut.line.mass_squared != closing_mass {
            return Err(internal(
                "vacuum lines",
                format!(
                    "the derived closing line {} is not the closure's",
                    cut.line.id
                ),
            ));
        }
        let to_head = |atom: &Atom| atom.replace(S.p.call(1)).with(head.clone());
        let images = cut
            .routing
            .iter()
            .map(|(k, image)| (k.clone(), to_head(image)))
            .collect::<Vec<_>>();
        match &routing {
            None => routing = Some(images),
            Some(first) if *first == images => {}
            Some(_) => {
                return Err(internal(
                    "vacuum lines",
                    "the cut routing differs between patterns",
                ));
            }
        }
        let mut pattern_terms = Vec::new();
        for (block, (structure, degree, _, units, weight)) in split.iter().enumerate() {
            let mut den_sum = Atom::Zero;
            for term in terms {
                let total = degree.saturating_add(term.degree);
                if spec.taylor.is_none() || (total <= w && orders.keeps(total)) {
                    den_sum += &term.coefficient;
                }
            }
            if !moving.is_empty() {
                // ν_e = n_e + m_e ε with the block's units m_e
                for e in &moving {
                    let m = units.get(e).copied().unwrap_or(0);
                    den_sum = den_sum
                        .replace(Atom::var(moving_power(*e)))
                        .with(Atom::num(base_powers[e]) + Atom::num(m) * &epsilon);
                }
                den_sum = den_sum.expand();
            }
            if den_sum.is_zero() {
                continue;
            }
            let small = (structure * den_sum).expand();
            let mut coefficient = Atom::Zero;
            for (monomial, _, number) in graded_split(&small, lambda, 0) {
                for (tensor, reduced) in reduce(&monomial)? {
                    // one placeholder per (tensor, analytic weight)
                    let key = (tensor, *weight);
                    let slot = match tensor_index.get(&key) {
                        Some(i) => *i,
                        None => {
                            let i = tensors.len();
                            tensors.push((placeholder(i), &key.0 * &p2));
                            tensor_weights.push(*weight);
                            tensor_index.insert(key, i);
                            i
                        }
                    };
                    coefficient += &number * reduced * &tensors[slot].0 * &prefactor;
                }
            }
            let coefficient = coefficient.expand();
            if !coefficient.is_zero() {
                blocks_used.insert(block);
                pattern_terms.push((block, coefficient));
            }
        }
        if pattern_terms.is_empty() {
            continue;
        }
        boundary_patterns.push(BoundaryPattern {
            topology: to_head(&cut.topology),
            closure_power: cut.line.power,
            terms: pattern_terms,
        });
    }
    let split_seconds = started.elapsed().as_secs_f64();
    let blocks = split
        .into_iter()
        .map(|(_, _, block, _, _)| block.replace(d.clone()).with(in_epsilon.clone()))
        .collect::<Vec<_>>();
    if boundary_patterns.is_empty() {
        return Ok(Prepared {
            boundary: None,
            tree: None,
            tensors,
            weights: tensor_weights,
            blocks: 0,
            reduced_monomials: memo.len(),
            contract_seconds,
            split_seconds,
            tensor_seconds,
            idenso_calls: 1,
            survivors: BTreeMap::new(),
        });
    }
    let boundary = injected(
        "boundary",
        injected_vakint_error,
        RemainderBoundary::new(
            value.label.clone(),
            head,
            closing_mass,
            routing.expect("one pattern"),
            blocks,
            boundary_patterns,
        ),
    )
    .map_err(|e| internal("boundary", e))?;
    Ok(Prepared {
        boundary: Some(boundary),
        tree: None,
        tensors,
        weights: tensor_weights,
        blocks: blocks_used.len(),
        reduced_monomials: memo.len(),
        contract_seconds,
        split_seconds,
        tensor_seconds,
        idenso_calls: 1,
        survivors: marker_survivors(value),
    })
}

/// Evaluate R* closure records (module documentation): every record of kind
/// [`FactorizedKind::Closure`] (validated), times `prefactors[r]` (normally
/// `records[r].prefactor.total()`), `D -> 4 - 2ε`. One boundary per record,
/// all its power patterns lowered and reduced together.
pub fn evaluate_factorized_closure(
    vakint: &Vakint,
    settings: &VakintSettings,
    records: &[FactorizedNumerator],
    prefactors: &[Atom],
) -> Result<ClosureValue> {
    closure_entry(vakint, settings, records, prefactors, Validation::Each)
}

/// [`evaluate_factorized_closure`] of records VALIDATED in this process
/// ([`super::ValidatedRecord`]): the same entry and every check of it, except
/// the records' own `validate`, which their type proves (validation is a
/// function of the record alone).
pub fn evaluate_validated_closure(
    vakint: &Vakint,
    settings: &VakintSettings,
    records: &[super::ValidatedRecord],
    prefactors: &[Atom],
) -> Result<ClosureValue> {
    closure_entry(vakint, settings, records, prefactors, Validation::Proven)
}

/// Whether the closure entry validates each record ([`evaluate_factorized_closure`])
/// or its records are validated already ([`evaluate_validated_closure`]).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Validation {
    Each,
    Proven,
}

/// The closure entry: [`evaluate_factorized_closure`]'s body for raw and for
/// validated records.
fn closure_entry<R: std::borrow::Borrow<FactorizedNumerator>>(
    vakint: &Vakint,
    settings: &VakintSettings,
    records: &[R],
    prefactors: &[Atom],
    validation: Validation,
) -> Result<ClosureValue> {
    // unknown master coefficients: strict refusal once, on this call's summed value.
    if let Some(_boundary) = crate::public_result_boundary() {
        let inner = crate::unknown_master_coefficients_carried(settings);
        let result = closure_entry(vakint, &inner, records, prefactors, validation)?;
        vakint
            .refuse_unknown_master_coefficients(settings, &result.vakint_value)
            .map_err(|error| FactorizedError::Evaluation {
                detail: error.to_string(),
            })?;
        return Ok(result);
    }
    if records.len() != prefactors.len() {
        return Err(refuse(format!(
            "{} records and {} prefactors",
            records.len(),
            prefactors.len()
        )));
    }
    let mut out = ClosureValue {
        value: Atom::Zero,
        vakint_value: Atom::Zero,
        records: Vec::with_capacity(records.len()),
    };
    for (value, prefactor) in records.iter().zip(prefactors) {
        let value: &FactorizedNumerator = std::borrow::Borrow::borrow(value);
        let FactorizedKind::Closure(spec) = &value.kind else {
            return Err(refuse(format!(
                "{}: not a closure record (kind direct: evaluate_factorized / evaluate_factorized_vacuum)",
                value.label
            )));
        };
        if validation == Validation::Each {
            value.validate()?;
        }
        // a marked value: the separately supplied prefactor gets the checks of
        // the record's prefactor fields, the settings' epsilon the caller-symbol
        // rule (no-ops for an unmarked value: the base behaviour)
        if super::is_marked(value) {
            // the settings' rule before any computing rule
            super::check_master_modes(settings)?;
        }
        super::check_marked_entry(value, prefactor, vk_symbol!(&settings.epsilon_symbol), None)?;
        super::check_entry_names(value, prefactor, settings)?;
        super::check_data_atoms_catalogue(value, vakint)?;
        let record = evaluate_validated(vakint, settings, value, spec, prefactor)?;
        super::backstop::check_result(value, prefactor, settings, &record.value, false)?;
        // each record's value in vakint's notation is returned too (the
        // record's and the sum's `vakint_value`): the same check, in vakint's
        // notation; the sums add checked values only
        super::backstop::check_result(value, prefactor, settings, &record.vakint_value, true)?;
        out.value += &record.value;
        out.vakint_value += &record.vakint_value;
        out.records.push(record);
    }
    Ok(out)
}

/// ONE closure record, VALIDATED by the caller (its `validate` and the entry
/// check passed), times `prefactor`: the evaluation below the validation
/// (the entry's per-record body; also the tests' handle on the evaluation of
/// record shapes the validation refuses, e.g. the order filters).
pub(super) fn evaluate_validated(
    vakint: &Vakint,
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    spec: &ClosureSpec,
    prefactor: &Atom,
) -> Result<ClosureRecordValue> {
    let (local, pole_order, returned_terms) = closure_settings(settings, value, spec)?;
    let _key_dump = crate::rustred_evaluation::p_integral::key_dump_context(|| {
        format!(
            "stage=reduce depth={returned_terms} raise={pole_order} terms={} label={}",
            local.number_of_terms_in_epsilon_expansion, value.label
        )
    });
    let epsilon_symbol = crate::p_integral::stages::settings_symbol(&settings.epsilon_symbol);
    let prepared = prepare(vakint, &local, value, spec, prefactor, false)?;
    evaluate_prepared(
        vakint,
        settings,
        &local,
        value,
        prepared,
        pole_order,
        returned_terms,
        epsilon_symbol,
        None,
    )
}

/// The ε order through which the closure entry RETURNS a record's value when it
/// truncates the insertion product (lane-rows2, static insertion scalars): the
/// same rule as the immediate and linear entries (`closure_settings`; the
/// truncation in `evaluate_prepared`): `Some(returned_terms − loops − 1)` when
/// the insertions carry poles and the masters are not retained, else `None`
/// (the value is the plain product). A caller that substitutes an ε-series for
/// an opaque insertion scalar after the value returns truncates at this order,
/// which reproduces the entry's truncation of the explicit product exactly.
pub fn insertion_truncation_target(settings: &VakintSettings, value: &FactorizedNumerator) -> Result<Option<i64>> {
    let FactorizedKind::Closure(spec) = &value.kind else {
        return Ok(None);
    };
    let (_, pole_order, returned_terms) = closure_settings(settings, value, spec)?;
    if pole_order == 0 || retains_masters(settings) {
        return Ok(None);
    }
    i64::try_from(value.loops())
        .ok()
        .and_then(|loops| returned_terms.checked_sub(loops))
        .and_then(|t| t.checked_sub(1))
        .map(Some)
        .ok_or_else(|| refuse(format!("the depth {returned_terms} is out of range: no truncation order for {} loops", value.loops())))
}

/// The settings a closure record is evaluated with (the entry's pinning and
/// depth rule), the insertions' pole order `n` and the requested (returned)
/// number of terms: the record's depth (else the settings'), raised by `n`.
pub(crate) fn closure_settings(
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    spec: &ClosureSpec,
) -> Result<(VakintSettings, u64, i64)> {
    // the value must not depend on the caller's tensor-reduction method or
    // notation (the record format, section 7): pinned to what the R*
    // boundary path uses (FeynKit, dot notation)
    let mut local = settings.clone();
    local.tensor_reduction_method = crate::TensorReductionMethod::FeynKit;
    local.use_dot_product_notation = true;
    // the record's depth, else the settings' number of terms, by the depth
    // rule of a marked value (no cast: a depth beyond i64 is refused)
    let requested = match spec.depth {
        Some(depth) => i128::try_from(depth).unwrap_or(i128::MAX),
        None => i128::from(settings.number_of_terms_in_epsilon_expansion),
    };
    local.number_of_terms_in_epsilon_expansion = super::marked_depth(requested).map_err(refuse)?;
    // `depth` counts the terms of the RETURNED product: insertions with
    // poles of total order n promote n more orders of the integral, which
    // is evaluated n terms deeper and the product truncated back
    let epsilon_symbol = vk_symbol!(&settings.epsilon_symbol);
    value.check_insertion_epsilon(epsilon_symbol.get_name())?;
    let pole_order = value.insertion_depth_raise(epsilon_symbol)?;
    let returned_terms = local.number_of_terms_in_epsilon_expansion;
    local.number_of_terms_in_epsilon_expansion = i64::try_from(pole_order)
        .ok()
        .and_then(|n| returned_terms.checked_add(n))
        .filter(|terms| *terms <= super::MARKED_MAX_TERMS)
        .ok_or_else(|| {
            refuse(format!(
                "the depth {returned_terms} is out of range: with the insertions' raise {pole_order} a marked value asks for at most {} ε terms",
                super::MARKED_MAX_TERMS
            ))
        })?;
    Ok((local, pole_order, returned_terms))
}

/// The immediate evaluation of a prepared record (stages c)–e) through the
/// boundary path, the tensors substituted, the insertion product truncated,
/// the caller's notation).
#[allow(clippy::too_many_arguments)]
fn evaluate_prepared(
    vakint: &Vakint,
    settings: &VakintSettings,
    local: &VakintSettings,
    value: &FactorizedNumerator,
    prepared: Prepared,
    pole_order: u64,
    returned_terms: i64,
    epsilon_symbol: Symbol,
    // the linear form (`linear.rs`): every placeholder's caller-supplied
    // coefficient C_j, substituted in the caller's notation INSTEAD of its
    // tensor T_j (the placeholders stay symbols through the truncation)
    coefficients: Option<&[(Atom, Atom)]>,
) -> Result<ClosureRecordValue> {
    let local = local.clone();
    let started = Instant::now();
    let mut counts = (0, 0, 0);
    let (mut vakint_value, lower_seconds, reduce_seconds, patterns) = match &prepared.boundary {
        // a zero-loop record (tree.rs): its value without an integral
        None => (prepared.tree.clone().unwrap_or(Atom::Zero), 0.0, 0.0, 0),
        // analytic line markers: lifted before lowering and reduced batched
        // with the integer-power patterns (the staged chain, d) and e) at the
        // capture's own depth); the tensors stay placeholders, substituted
        // below as on the boundary path
        Some(boundary) if has_line_markers(boundary) => {
            let staged_error = |error: crate::p_integral::stages::StageError| {
                FactorizedError::Evaluation {
                    detail: format!("{}: {error}", value.label),
                }
            };
            let options = crate::p_integral::stages::LowerOptions {
                inputs: crate::p_integral::stages::InputValidity::AllExact,
                ..Default::default()
            };
            let lowering = Instant::now();
            let lowered = lower_prepared_boundary(vakint, &local, boundary.clone(), &prepared.survivors, &options)
                .map_err(staged_error)?;
            let lower_seconds = lowering.elapsed().as_secs_f64();
            let reducing = Instant::now();
            let atom = match lowered.capture {
                None => Atom::Zero,
                Some(capture) => {
                    let bound = capture.exact_through_bound().unwrap_or(i64::MIN);
                    let (reduced, _) = crate::p_integral::stages::reduce(
                        vakint,
                        &local,
                        &capture,
                        &Default::default(),
                    )
                    .map_err(staged_error)?;
                    crate::p_integral::stages::finalize(
                        vakint,
                        &local,
                        &reduced,
                        &crate::p_integral::stages::FinalizeOptions::new(bound),
                    )
                    .map_err(staged_error)?
                    .0
                    .to_atom()
                }
            };
            (
                atom,
                lower_seconds,
                reducing.elapsed().as_secs_f64(),
                boundary.patterns.len(),
            )
        }
        Some(boundary) => {
            let direct = boundary.patterns.iter().all(
                |p| matches!(p.topology.as_view(), AtomView::Fun(f) if f.get_symbol() == S.topo),
            );
            if direct {
                let (atom, stats) = injected(
                    "lowering and reduction",
                    injected_vakint_error,
                    boundary.evaluate_with_stats(vakint, &local, BoundaryOptions::default()),
                )
                .map_err(|e| internal("lowering and reduction", e))?;
                let lower = stats.match_seconds
                    + stats.read_seconds
                    + stats.classify_seconds
                    + stats.slot_seconds
                    + stats.finish_seconds;
                counts = (
                    stats.key_plans,
                    stats.lowered_entries,
                    stats.distinct_monomials,
                );
                (
                    atom,
                    lower,
                    stats.reduce_finalize_seconds,
                    boundary.patterns.len(),
                )
            } else {
                // a loop-free cut (one loop): the ordinary closure per pattern
                let mut atom = Atom::Zero;
                for (closure, input) in boundary.ordinary() {
                    atom += injected(
                        "ordinary closure",
                        injected_vakint_error,
                        closure.evaluate(vakint, &local, input.as_view()),
                    )
                    .map_err(|e| internal("ordinary closure", e))?;
                }
                (atom, 0.0, 0.0, boundary.patterns.len())
            }
        }
    };
    if coefficients.is_none() {
        for (symbol, tensor) in &prepared.tensors {
            vakint_value = vakint_value.replace(symbol.clone()).with(tensor.clone());
        }
    }
    // the product truncated back to the requested depth; in Retain the masters
    // are symbols and the value is the exact product: no series
    let vakint_value = if pole_order > 0 && !retains_masters(settings) {
        let target = i64::try_from(value.loops())
            .ok()
            .and_then(|loops| returned_terms.checked_sub(loops))
            .and_then(|t| t.checked_sub(1))
            .ok_or_else(|| {
                refuse(format!(
                    "the depth {returned_terms} is out of range: no truncation order for {} loops",
                    value.loops()
                ))
            })?;
        let series = || {
            vakint_value
                .series(
                    epsilon_symbol,
                    Atom::Zero.as_view(),
                    symbolica::domains::rational::Rational::from(target),
                )
                .map(|series| series.to_atom().expand())
        };
        // the polynomial path when the expanded product is a Laurent
        // polynomial in ε with ε-free coefficients (`laurent_truncation`),
        // else the series
        let fast = if polynomial_truncation_allowed() {
            laurent_truncation(&vakint_value.expand(), epsilon_symbol, target)
        } else {
            None
        };
        let truncated = match fast {
            Some(fast) => {
                if series_compare_enabled() {
                    let slow = series();
                    let equal = matches!(&slow, Ok(slow) if *slow == fast);
                    eprintln!(
                        "VAKINT_SERIES_COMPARE what=truncation path=fast equal={equal} label={:?}",
                        value.label
                    );
                    if !equal {
                        eprintln!(
                            "VAKINT_SERIES_COMPARE_UNEQUAL label={:?}\n--- fast\n{fast}\n--- series\n{}",
                            value.label,
                            slow.as_ref()
                                .map_or_else(|e| e.to_string(), |a| a.to_string())
                        );
                    }
                }
                Ok(fast)
            }
            None => {
                if series_compare_enabled() {
                    eprintln!(
                        "VAKINT_SERIES_COMPARE what=truncation path=fallback equal=true label={:?}",
                        value.label
                    );
                }
                series()
            }
        };
        injected(
            "truncation of the insertion product",
            || symbolica::poly::series::SeriesError::NonPositiveRelativeDepth {
                depth: symbolica::poly::series::SeriesDepth::Relative(
                    symbolica::domains::rational::Rational::from(0),
                ),
            },
            truncated,
        )
        .map_err(|e| internal("truncation of the insertion product", e))?
    } else {
        vakint_value.expand()
    };
    let evaluate_seconds = started.elapsed().as_secs_f64();
    // the caller's notation; with no open slot, scalar products of the
    // external momenta still come back as spenso::dot(Q(x, mink(D)), ..):
    // the representation is taken from a placeholder slot
    let mut caller_view = opened(value)?;
    if caller_view.ports.is_empty() {
        caller_view.ports.push(function!(
            symbolica::symbol!(names::MINK),
            Atom::var(value.dimension),
            Atom::num(0)
        ));
    }
    let mut caller = vacuum::to_caller_notation_checked(&caller_view, &vakint_value)?;
    let vakint_value = match coefficients {
        None => vakint_value,
        Some(coefficients) => {
            let substitute = |atom: &Atom| {
                let mut out = atom.clone();
                for (symbol, coefficient) in coefficients {
                    out = out.replace(symbol.clone()).with(coefficient.clone());
                }
                out.expand()
            };
            caller = substitute(&caller);
            substitute(&vakint_value)
        }
    };
    Ok(ClosureRecordValue {
        value: caller,
        vakint_value,
        patterns,
        blocks: prepared.blocks,
        reduced_monomials: prepared.reduced_monomials,
        contract_seconds: prepared.contract_seconds,
        split_seconds: prepared.split_seconds,
        tensor_seconds: prepared.tensor_seconds,
        idenso_calls: prepared.idenso_calls,
        evaluate_seconds,
        lower_seconds,
        reduce_seconds,
        key_plans: counts.0,
        lowered_entries: counts.1,
        distinct_monomials: counts.2,
    })
}

/// Whether a prepared boundary carries analytic line markers (`x_e`).
fn has_line_markers(boundary: &RemainderBoundary) -> bool {
    let marked = |atom: &Atom| {
        let mut found = false;
        atom.visitor(&mut |part| {
            found |= matches!(part, AtomView::Var(v) if is_marker(v.get_symbol()));
            !found
        });
        found
    };
    boundary.blocks.iter().any(marked)
        || boundary
            .patterns
            .iter()
            .any(|p| p.terms.iter().any(|(_, c)| marked(c)))
}

/// The lowering of one prepared record boundary ([`lower_prepared_boundary`]).
struct PreparedLowering {
    capture: Option<crate::p_integral::stages::LoweredCapture>,
    stats: Option<crate::p_integral::stages::LowerStats>,
    lift_seconds: f64,
    lifted_patterns: usize,
}

/// Stage c) of a prepared record boundary whose blocks or coefficients may
/// carry analytic line markers `x_e^m` (lane-stages/ep, option (iii)): every
/// pattern term is split by its marker monomial; the marker-free part stays in
/// the boundary and is lowered by its staged twin
/// ([`RemainderBoundary::lower_staged`], a loop-free cut: `lower_batch_staged`);
/// each monomial `Π_e x_e^{m_e}` of a pattern is lowered by the direct
/// reader's body on the pattern's own cut graph in its ε-shifted RustRed family
/// (every marked line `e` at power `n_e + m_e ε`, no bubbles;
/// [`crate::p_integral::eps_family::eps_frame`]), into the context
/// `{closure, head, Some(L), 0, Σm}` (weight `ep(head, Σm)`). A marked case
/// outside the library (no node with that key: `L + Σm` above the library's
/// top loop count) is a hard error naming the graph. The captures merge;
/// nothing is reduced here. `lower.inputs` holds at most one certificate,
/// applied to every unit.
fn lower_prepared_boundary(
    vakint: &Vakint,
    local: &VakintSettings,
    mut boundary: RemainderBoundary,
    survivors: &BTreeMap<usize, usize>,
    lower: &crate::p_integral::stages::LowerOptions,
) -> std::result::Result<PreparedLowering, crate::p_integral::stages::StageError> {
    use crate::p_integral::stages::{self, InputValidity, LiftedInput, StageError};
    // the whole of stage c) of a prepared boundary is lowering time (the marker
    // split and merge included; nested reduce/finalise scopes switch back and
    // forth): no part of it may run outside vakint's stage timers
    let _timing = crate::timing::lower();
    let per_unit = |units: usize| {
        let mut options = lower.clone();
        if let InputValidity::PerInput(certificate) = &lower.inputs {
            options.inputs = InputValidity::PerInput(vec![certificate[0].clone(); units]);
        }
        options
    };
    let lifting = Instant::now();
    let direct = boundary.patterns.iter().all(
        |p| matches!(p.topology.as_view(), AtomView::Fun(f) if f.get_symbol() == S.topo),
    );
    if !direct && has_line_markers(&boundary) {
        return lower_loop_free_marked(vakint, local, boundary, &per_unit, lifting);
    }
    let mut lifted_inputs = Vec::new();
    if has_line_markers(&boundary) {
        // the marker symbols of the boundary
        let mut symbols = BTreeSet::new();
        let mut collect = |atom: &Atom| {
            atom.visitor(&mut |part| {
                if let AtomView::Var(v) = part
                    && is_marker(v.get_symbol())
                {
                    symbols.insert(v.get_symbol());
                }
                true
            });
        };
        for block in &boundary.blocks {
            collect(block);
        }
        for pattern in &boundary.patterns {
            for (_, coefficient) in &pattern.terms {
                collect(coefficient);
            }
        }
        let symbols = symbols.into_iter().collect::<Vec<_>>();
        let variables = symbols.iter().map(|s| Atom::var(*s)).collect::<Vec<_>>();
        // each block split by marker monomial once: monomial -> block index
        let mut split_blocks = BTreeMap::<usize, Vec<(Atom, usize)>>::new();
        let base_blocks = boundary.blocks.len();
        let mut blocks = boundary.blocks.clone();
        let monomials = |atom: &Atom| -> Vec<(Atom, Atom)> {
            crate::utils::coefficient_list_linear(atom.expand().as_view(), &variables)
        };
        for index in 0..base_blocks {
            let mut parts = Vec::new();
            for (monomial, part) in monomials(&boundary.blocks[index]) {
                if part.is_zero() {
                    continue;
                }
                if monomial.is_one() {
                    blocks[index] = part.clone();
                    parts.push((monomial, index));
                } else {
                    blocks.push(part);
                    parts.push((monomial, blocks.len() - 1));
                }
            }
            if !parts.iter().any(|(m, _)| m.is_one()) {
                blocks[index] = Atom::Zero;
            }
            split_blocks.insert(index, parts);
        }
        // per pattern: marker-free terms stay; the others group by monomial
        let routing = boundary.routing.clone();
        let mut lifted_patterns = Vec::new();
        for pattern in &mut boundary.patterns {
            let mut kept = Vec::new();
            let mut by_monomial = BTreeMap::<String, (Atom, Vec<(usize, Atom)>)>::new();
            for (block, coefficient) in &pattern.terms {
                for (cm, cpart) in monomials(coefficient) {
                    for (bm, bindex) in &split_blocks[block] {
                        let monomial = (&cm * bm).expand();
                        if monomial.is_one() {
                            kept.push((*bindex, cpart.clone()));
                        } else {
                            by_monomial
                                .entry(monomial.to_canonical_string())
                                .or_insert_with(|| (monomial.clone(), Vec::new()))
                                .1
                                .push((*bindex, cpart.clone()));
                        }
                    }
                }
            }
            pattern.terms = kept;
            for (_, (monomial, terms)) in by_monomial {
                lifted_patterns.push((pattern.topology.clone(), pattern.closure_power, monomial, terms));
            }
        }
        boundary.patterns.retain(|p| !p.terms.is_empty());
        boundary.blocks = blocks;
        let handle = vakint.p_library().map_err(StageError::from)?;
        for (topology, closure_power, monomial, terms) in lifted_patterns {
            let invalid = |detail: String| {
                StageError::Precondition(format!("{}: an analytic line marker: {detail}", boundary.label))
            };
            let graph = crate::p_integral::input::PGraph::parse(topology.as_view())
                .map_err(|error| invalid(format!("the marked pattern's cut graph: {error}")))?;
            let mut marks = BTreeMap::<i64, u8>::new();
            let mut total = 0i64;
            for (symbol, variable) in symbols.iter().zip(&variables) {
                let power = monomial_power(&monomial, variable);
                if power == 0 {
                    continue;
                }
                if *symbol == closing_marker() {
                    // the closing momentum is the head: radial weight only
                    total += power as i64;
                    continue;
                }
                let edge = marker_edge(*symbol).expect("a marker symbol");
                // a marked line merged into another line of its class
                let edge = if graph.lines.iter().any(|line| usize::try_from(line.id).ok() == Some(edge)) {
                    edge
                } else {
                    survivors.get(&edge).copied().unwrap_or(edge)
                };
                if !graph.lines.iter().any(|line| usize::try_from(line.id).ok() == Some(edge)) {
                    return Err(invalid(format!(
                        "the marked edge {edge} is no propagator of the cut graph {topology}"
                    )));
                }
                let units = u8::try_from(power).map_err(|_| invalid(format!("{power} ε units")))?;
                let entry = marks.entry(edge as i64).or_insert(0);
                *entry = entry.checked_add(units).ok_or_else(|| invalid(format!("{power} ε units")))?;
                total += power as i64;
            }
            let frame = match crate::p_integral::eps_family::eps_frame(&handle, &graph, &marks) {
                Ok(frame) => frame,
                // a scaleless ε-shifted cut graph (e.g. a massless tadpole of a
                // merged tagged line): the pattern is zero
                Err(reason) if reason == crate::p_integral::eps_family::SCALELESS => continue,
                Err(reason) => return Err(invalid(format!("{reason}: {topology}"))),
            };
            let numerator = Atom::add_many(terms.iter().map(|(b, c)| &boundary.blocks[*b] * c));
            let mut stats = crate::rustred_evaluation::p_lowering::DirectStats::default();
            let folded = crate::rustred_evaluation::p_lowering::lower_frame(
                local,
                &handle,
                &frame,
                &routing,
                crate::rustred_evaluation::p_lowering::NumeratorSource::Single(numerator.as_view()),
                &mut stats,
            )
            .map_err(StageError::from)?
            .map_err(|declined| invalid(format!("the direct reader declines it ({})", declined.0)))?;
            lifted_inputs.push(LiftedInput {
                closure: crate::p_integral::MassiveClosure {
                    momentum: boundary.momentum.clone(),
                    mass_squared: boundary.mass_squared.clone(),
                    power: closure_power,
                },
                head: graph.external.clone(),
                folded,
                loops: graph.loops as u32,
                radial_shift: total,
            });
        }
    }
    let lift_seconds = lifting.elapsed().as_secs_f64();
    let lifted_patterns = lifted_inputs.len();
    let mut captures = Vec::new();
    if !boundary.patterns.is_empty() {
        let direct = boundary.patterns.iter().all(
            |p| matches!(p.topology.as_view(), AtomView::Fun(f) if f.get_symbol() == S.topo),
        );
        let options = per_unit(boundary.patterns.len());
        captures.push(if direct {
            boundary.lower_staged(vakint, local, BoundaryOptions::default(), &options)?
        } else {
            let ordinary = boundary.ordinary();
            crate::p_integral::MassiveClosure::lower_batch_staged(vakint, local, &ordinary, &options)?
        });
    }
    if !lifted_inputs.is_empty() {
        let options = per_unit(lifted_inputs.len());
        captures.push(stages::lower_lifted_staged(vakint, local, lifted_inputs, &options)?);
    }
    let mut merged: Option<(stages::LoweredCapture, stages::LowerStats)> = None;
    for (capture, stats) in captures {
        merged = Some(match merged {
            None => (capture, stats),
            Some((mut sum, mut total)) => {
                sum.absorb(capture)?;
                total.propagator_requests += stats.propagator_requests;
                total.accounting.inputs += stats.accounting.inputs;
                total.accounting.leaves += stats.accounting.leaves;
                total.accounting.rows += stats.accounting.rows;
                total.accounting.remnant += stats.accounting.remnant;
                total.accounting.zero += stats.accounting.zero;
                total.accounting.via_ordinary += stats.accounting.via_ordinary;
                for (reason, count) in stats.remnant_counts {
                    *total.remnant_counts.entry(reason).or_default() += count;
                }
                total.remnant_seconds += stats.remnant_seconds;
                total.dispositions.extend(stats.dispositions);
                (sum, total)
            }
        });
    }
    let (capture, stats) = match merged {
        Some((capture, stats)) => (Some(capture), Some(stats)),
        None => (None, None),
    };
    Ok(PreparedLowering {
        capture,
        stats,
        lift_seconds,
        lifted_patterns,
    })
}

/// The radial symbol that stands for every marker of a loop-free cut graph
/// ([`lower_loop_free_marked`]).
fn head_marker() -> Symbol {
    crate::p_integral::stages::settings_symbol("vakint::fc_ep_head")
}

/// `numerator` with every marker `x_e^m` of a loop-free cut graph turned into
/// the radial weight `ep(head, Σm)`: the cut fixes every remaining line's
/// momentum to `±head`, so `(−q_e²/μ²)^(−m ε) = (−head²/μ²)^(−m ε)`, and the
/// markers of one monomial multiply into one power.
fn loop_free_markers(numerator: &Atom, head: &Atom) -> Atom {
    let y = Atom::var(head_marker());
    // one replacement per DISTINCT marker symbol: a list with one entry per
    // occurrence (thousands in a record with several tagged lines) made
    // `replace_multiple` cost occurrences × size (B L4 2501: 45 s of 57 s)
    let mut markers = BTreeSet::new();
    numerator.visitor(&mut |part| {
        if let AtomView::Var(v) = part
            && is_marker(v.get_symbol())
        {
            markers.insert(v.get_symbol());
        }
        true
    });
    let mut replacements = markers
        .iter()
        .map(|marker| {
            symbolica::id::Replacement::new(Atom::var(*marker).to_pattern(), y.to_pattern())
        })
        .collect::<Vec<_>>();
    #[cfg(test)]
    if PER_OCCURRENCE_MARKERS.with(std::cell::Cell::get) {
        // the former list (tests: the comparison and the scaling)
        replacements.clear();
        numerator.visitor(&mut |part| {
            if let AtomView::Var(v) = part
                && is_marker(v.get_symbol())
            {
                replacements.push(symbolica::id::Replacement::new(
                    part.to_owned().to_pattern(),
                    y.to_pattern(),
                ));
            }
            true
        });
    }
    let merged = numerator.replace_multiple(&replacements).expand();
    Atom::add_many(
        crate::utils::coefficient_list_linear(merged.as_view(), std::slice::from_ref(&y))
            .into_iter()
            .map(|(monomial, part)| {
                let power = monomial_power(&monomial, &y) as i64;
                if power == 0 {
                    part
                } else {
                    part * S.ep.call((head, Atom::num(power)))
                }
            }),
    )
}

#[cfg(test)]
thread_local! {
    /// Tests: [`loop_free_markers`] with one replacement per marker
    /// occurrence (the list before lane-stages/cr's fix).
    pub(crate) static PER_OCCURRENCE_MARKERS: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Stage c) of a marked boundary whose cut graphs are LOOP-FREE (a one-loop
/// remainder: after the cut nothing is left to integrate): nothing goes to a
/// RustRed family. Every marker becomes the radial weight `ep(head, Σm)`
/// ([`loop_free_markers`]) and the patterns are lowered as every loop-free
/// pattern is, by the ordinary twin ([`crate::p_integral::MassiveClosure::lower_batch_staged`]):
/// a `Local` remnant, finalised in closed form by the massive closure with the
/// radial shift (cut loop count 0) — the raised cut's own finalisation of a
/// marker on the closing momentum. A cut graph with a loop momentum in a
/// non-`topo` pattern is refused.
fn lower_loop_free_marked(
    vakint: &Vakint,
    local: &VakintSettings,
    boundary: RemainderBoundary,
    per_unit: &dyn Fn(usize) -> crate::p_integral::stages::LowerOptions,
    lifting: Instant,
) -> std::result::Result<PreparedLowering, crate::p_integral::stages::StageError> {
    use crate::p_integral::stages::StageError;
    if let Some(pattern) = boundary.patterns.iter().find(|p| {
        matches!(p.topology.as_view(), AtomView::Fun(f) if f.get_symbol() == S.topo)
            || p.topology.contains_symbol(S.k)
    }) {
        return Err(StageError::Precondition(format!(
            "{}: an analytic line marker in a boundary mixing loop-free and looped cut graphs: {}",
            boundary.label, pattern.topology
        )));
    }
    let inputs = boundary
        .ordinary()
        .into_iter()
        .map(|(closure, input)| {
            let marked = loop_free_markers(&input, &closure.momentum);
            (closure, marked)
        })
        .collect::<Vec<_>>();
    let lift_seconds = lifting.elapsed().as_secs_f64();
    let lifted_patterns = inputs.len();
    let (capture, stats) = crate::p_integral::MassiveClosure::lower_batch_staged(
        vakint,
        local,
        &inputs,
        &per_unit(inputs.len()),
    )?;
    Ok(PreparedLowering {
        capture: Some(capture),
        stats: Some(stats),
        lift_seconds,
        lifted_patterns,
    })
}

/// The power of `variable` in the monomial `monomial`.
fn monomial_power(monomial: &Atom, variable: &Atom) -> usize {
    let factors = match monomial.as_view() {
        AtomView::Mul(m) => m.iter().map(|f| f.to_owned()).collect::<Vec<_>>(),
        _ => vec![monomial.clone()],
    };
    for factor in factors {
        if factor == *variable {
            return 1;
        }
        if let AtomView::Pow(p) = factor.as_view() {
            let (base, exponent) = p.get_base_exp();
            if base == variable.as_view() {
                return i64::try_from(exponent).ok().and_then(|e| usize::try_from(e).ok()).unwrap_or(0);
            }
        }
    }
    0
}

/// Tests: the REFERENCE value of a record with analytic line markers, by the
/// older, independent route: every prepared pattern with its markers written
/// as vakint's `ep(q_e, m)` on the pattern's routed cut momentum `q_e`, each
/// pattern evaluated by the ordinary massive path (its raised cut lifts the
/// marker into G-scheme bubbles and reduces inline), the tensors substituted
/// and the insertion product truncated as the entry truncates it (vakint
/// notation).
#[cfg(test)]
pub(crate) fn raised_cut_reference(
    vakint: &Vakint,
    settings: &VakintSettings,
    value: &FactorizedNumerator,
) -> Result<Atom> {
    let FactorizedKind::Closure(spec) = &value.kind else {
        return Err(refuse("not a closure record"));
    };
    let (local, pole_order, returned_terms) = closure_settings(settings, value, spec)?;
    let prepared = prepare(vakint, &local, value, spec, &value.prefactor.total(), false)?;
    let mut total = Atom::Zero;
    if let Some(boundary) = &prepared.boundary {
        for pattern in &boundary.patterns {
            let input = boundary.direct_input(pattern);
            let mut numerator = input.routed_numerator();
            if !matches!(pattern.topology.as_view(), AtomView::Fun(f) if f.get_symbol() == S.topo) {
                // a loop-free cut: the marker as the literal power the old
                // contracting route handed over, (−head²/μ²)^(−m ε)
                let head = &boundary.momentum;
                let mu = Atom::var(crate::p_integral::stages::settings_symbol(&local.mu_r_sq_symbol));
                let epsilon = Atom::var(crate::p_integral::stages::settings_symbol(&local.epsilon_symbol));
                let base = -S.dot.call((head, head)) / &mu;
                let mut replacements = Vec::new();
                numerator.visitor(&mut |part| {
                    if let AtomView::Var(v) = part
                        && is_marker(v.get_symbol())
                    {
                        replacements.push(symbolica::id::Replacement::new(
                            part.to_owned().to_pattern(),
                            base.pow(-&epsilon).to_pattern(),
                        ));
                    }
                    true
                });
                numerator = numerator.replace_multiple(&replacements);
                let closure = boundary.closure(pattern);
                let ordinary = &pattern.topology * &numerator;
                total += closure
                    .evaluate(vakint, &local, ordinary.as_view())
                    .map_err(|e| internal("reference loop-free", e))?;
                continue;
            }
            let graph = crate::p_integral::input::PGraph::parse(pattern.topology.as_view())
                .map_err(|e| internal("reference", e))?;
            let mut replacements = Vec::new();
            for line in &graph.lines {
                let Ok(edge) = usize::try_from(line.id) else { continue };
                let x = Atom::var(line_marker(edge));
                for m in 1..=8i64 {
                    replacements.push(symbolica::id::Replacement::new(
                        x.pow(Atom::num(m)).to_pattern(),
                        S.ep.call((&line.momentum, m)).to_pattern(),
                    ));
                }
                replacements.push(symbolica::id::Replacement::new(
                    x.to_pattern(),
                    S.ep.call((&line.momentum, 1)).to_pattern(),
                ));
            }
            // a closing-line marker: vakint's ep on the closing momentum (the
            // head), which the raised cut takes as a radial shift
            let x = Atom::var(closing_marker());
            for m in 1..=8i64 {
                replacements.push(symbolica::id::Replacement::new(
                    x.pow(Atom::num(m)).to_pattern(),
                    S.ep.call((&boundary.momentum, m)).to_pattern(),
                ));
            }
            replacements.push(symbolica::id::Replacement::new(
                x.to_pattern(),
                S.ep.call((&boundary.momentum, 1)).to_pattern(),
            ));
            numerator = numerator.expand().replace_multiple(&replacements);
            let closure = boundary.closure(pattern);
            let ordinary = &pattern.topology * &numerator;
            total += closure
                .evaluate(vakint, &local, ordinary.as_view())
                .map_err(|e| internal("reference raised cut", e))?;
        }
    }
    for (symbol, tensor) in &prepared.tensors {
        total = total.replace(symbol.clone()).with(tensor.clone());
    }
    let epsilon = crate::p_integral::stages::settings_symbol(&settings.epsilon_symbol);
    Ok(if pole_order > 0 && !retains_masters(settings) {
        let target = returned_terms - value.loops() as i64 - 1;
        laurent_truncation(&total.expand(), epsilon, target).unwrap_or_else(|| {
            total
                .series(
                    epsilon,
                    Atom::Zero.as_view(),
                    symbolica::domains::rational::Rational::from(target),
                )
                .map(|series| series.to_atom().expand())
                .unwrap_or_else(|_| total.expand())
        })
    } else {
        total.expand()
    })
}

/// Tests: the cut graphs (pattern topologies) of a record's boundary, as
/// `prepare` builds them with the entry's settings.
#[cfg(test)]
pub(crate) fn record_cut_graphs(
    vakint: &Vakint,
    settings: &VakintSettings,
    value: &FactorizedNumerator,
) -> Result<Vec<Atom>> {
    let FactorizedKind::Closure(spec) = &value.kind else {
        return Err(refuse("not a closure record"));
    };
    let (local, _, _) = closure_settings(settings, value, spec)?;
    let prepared = prepare(vakint, &local, value, spec, &value.prefactor.total(), false)?;
    Ok(prepared
        .boundary
        .map(|b| b.patterns.into_iter().map(|p| p.topology).collect())
        .unwrap_or_default())
}

/// The view a record's value is mapped to the caller's notation with (its
/// open slots as ports; with no open slot a placeholder `mink(D, 0)` port
/// names the representation of the scalar products).
fn caller_view(value: &FactorizedNumerator) -> Result<FactorizedNumerator> {
    let mut caller_view = opened(value)?;
    if caller_view.ports.is_empty() {
        caller_view.ports.push(function!(
            symbolica::symbol!(names::MINK),
            Atom::var(value.dimension),
            Atom::num(0)
        ));
    }
    Ok(caller_view)
}

/// THE STAGED TWIN of [`evaluate_factorized_closure`] (stages a)–c), the
/// capture after c); merge note r3 §6): every record is checked as the
/// entry checks it, evaluated with the entry's settings (FeynKit, dot
/// notation, its depth raised by the insertions' pole order `n`), contracted
/// and tensor-reduced by [`prepare`] (stages a and b), and its boundary
/// lowered by the staged twin of the immediate evaluation
/// ([`RemainderBoundary::lower_staged`]; a loop-free cut:
/// [`crate::p_integral::MassiveClosure::lower_batch_staged`] of its ordinary
/// inputs); the record captures are merged. Each external tensor becomes a
/// content-addressed placeholder `vakint::fc_tensor_<blake3>` of its
/// caller-notation form (a pure number is substituted directly); the table
/// rides in the header and [`super::super::stages::finalize`] substitutes it
/// after stage e). `options.inputs` states the validity of each record's
/// coefficient (`PerInput`: one certificate per record, applied to every
/// pattern of its boundary); the remnant policy and every refusal are those
/// of the staged boundary twin. The value of capture → d) → e) equals the
/// SUM of the immediate values (`value`, the caller's notation), each
/// truncated as the immediate entry truncates it when finalised through
/// that order (the insertions' raise makes the capture deeper, never
/// shallower). The per-record backstop check of the immediate entry needs
/// the value and is not run here.
pub fn lower_factorized_closure_staged(
    vakint: &Vakint,
    settings: &VakintSettings,
    records: &[FactorizedNumerator],
    prefactors: &[Atom],
    options: &crate::p_integral::stages::LowerOptions,
) -> std::result::Result<
    (
        crate::p_integral::stages::LoweredCapture,
        crate::p_integral::stages::LowerStats,
    ),
    crate::p_integral::stages::StageError,
> {
    lower_staged(vakint, settings, records, prefactors, options, None, &[], None)
}

/// The content-addressed name `vakint::fc_tensor_<blake3>` of an ε-free
/// atom in the caller's notation (an external tensor, or a kinematic
/// invariant of a linear coefficient) that a capture carries as a symbol,
/// its value in the header's table ([`super::super::stages::finalize`]
/// substitutes it after e).
pub(super) fn tensor_placeholder_name(caller: &Atom) -> String {
    let digest = blake3::hash(caller.to_canonical_string().as_bytes()).to_hex();
    format!("vakint::fc_tensor_{}", &digest[..16])
}

/// The body of [`lower_factorized_closure_staged`]; with `coefficient`
/// (the linear form, `linear.rs`) every external tensor `T_j` of record `r`
/// is replaced, in the pattern coefficients before the lowering, by the
/// scalar `coefficient(r, T_j)` (caller's notation, `D -> 4 - 2ε`) instead
/// of a table placeholder.
#[allow(clippy::type_complexity)]
fn lower_staged(
    vakint: &Vakint,
    settings: &VakintSettings,
    records: &[FactorizedNumerator],
    prefactors: &[Atom],
    options: &crate::p_integral::stages::LowerOptions,
    mut coefficient: Option<&mut linear::StagedCoefficient<'_>>,
    // the linear form: edge ids of the ROOT's external legs, whose
    // invariants a C_j may carry although they are no edge of the record
    root_externals: &[usize],
    // the linear form (astra-impl-10 finding 1): an upper bound on the ε pole
    // order of every C_j the caller's callback may return, stated BEFORE
    // preparation prunes anything (`None`: unknown)
    soft_pole: Option<u32>,
) -> std::result::Result<
    (
        crate::p_integral::stages::LoweredCapture,
        crate::p_integral::stages::LowerStats,
    ),
    crate::p_integral::stages::StageError,
> {
    use crate::p_integral::stages::{
        FactorizedRecordStats, InputValidity, LowerOptions, LowerStats, LoweredCapture,
        ResourceProbe, StageError, settings_symbol,
    };
    let probe = ResourceProbe::start();
    if records.len() != prefactors.len() {
        return Err(StageError::Invalid(format!(
            "{} records and {} prefactors",
            records.len(),
            prefactors.len()
        )));
    }
    // the certificates' cardinality before any record is pruned
    // (astra-impl-9 finding 3: a zero record without its certificate passed)
    if let InputValidity::PerInput(certificates) = &options.inputs
        && certificates.len() != records.len()
    {
        return Err(StageError::Invalid(format!(
            "{} input certificates for {} records",
            certificates.len(),
            records.len()
        )));
    }
    let per_record = |r: usize| -> std::result::Result<InputValidity, StageError> {
        Ok(match &options.inputs {
            InputValidity::PerInput(certificates) => {
                if certificates.len() != records.len() {
                    return Err(StageError::Invalid(format!(
                        "{} input certificates for {} records",
                        certificates.len(),
                        records.len()
                    )));
                }
                InputValidity::PerInput(vec![certificates[r].clone()])
            }
            other => other.clone(),
        })
    };
    let epsilon_symbol = settings_symbol(&settings.epsilon_symbol);
    let mut pinned = settings.clone();
    pinned.tensor_reduction_method = crate::TensorReductionMethod::FeynKit;
    pinned.use_dot_product_notation = true;
    let mut merged: Option<LoweredCapture> = None;
    let mut total = LowerStats::default();
    for (r, (value, prefactor)) in records.iter().zip(prefactors).enumerate() {
        let record_probe = ResourceProbe::start();
        let refused = |error: FactorizedError| {
            StageError::Precondition(format!("record {r} ({}): {error}", value.label))
        };
        let FactorizedKind::Closure(spec) = &value.kind else {
            return Err(StageError::Precondition(format!(
                "record {r} ({}): not a closure record",
                value.label
            )));
        };
        value.validate().map_err(refused)?;
        if super::is_marked(value) {
            super::check_master_modes(settings).map_err(refused)?;
        }
        super::check_marked_entry(value, prefactor, epsilon_symbol, None).map_err(refused)?;
        super::check_entry_names(value, prefactor, settings).map_err(refused)?;
        super::check_data_atoms_catalogue(value, vakint).map_err(refused)?;
        let (local, pole_order, returned_terms) =
            closure_settings(settings, value, spec).map_err(refused)?;
        let prepared = prepare(vakint, &local, value, spec, prefactor, coefficient.is_some()).map_err(refused)?;
        // The external tensors: content-addressed placeholders.
        let view = caller_view(value).map_err(refused)?;
        let mut table = BTreeMap::new();
        let mut renames = Vec::new();
        // the linear form: the smallest ε power of the C_j (at most 0), or the
        // C_j that is not a rational function of ε (`Err`)
        let mut coefficient_valuation: std::result::Result<i64, String> = Ok(0);
        for ((placeholder, tensor), weight) in prepared.tensors.iter().zip(&prepared.weights) {
            let caller = vacuum::to_caller_notation_checked(&view, tensor).map_err(refused)?.expand();
            if let Some(coefficient) = coefficient.as_mut() {
                // the kinematic invariants of C_j enter the table
                let scalar = linear::staged_coefficient(
                    coefficient,
                    r,
                    value,
                    &local,
                    &caller,
                    *weight,
                    &mut table,
                    root_externals,
                )
                .map_err(refused)?;
                coefficient_valuation = linear::lowest_valuation(coefficient_valuation, &scalar, epsilon_symbol);
                renames.push((placeholder.clone(), scalar));
                continue;
            }
            if matches!(caller.as_view(), AtomView::Num(_)) {
                renames.push((placeholder.clone(), caller));
                continue;
            }
            let name = tensor_placeholder_name(&caller);
            renames.push((placeholder.clone(), Atom::var(settings_symbol(&name))));
            table.insert(name, caller);
        }
        // astra-impl-10 finding 1: preparation prunes a zero (truncated)
        // before the callback sees its tensor, so the C_j seen above need
        // not include the one that multiplies the pruned part's omitted tail.
        // A record with a truncated certificate in the linear entry therefore
        // takes the caller's soft pole bound (one number for the call, stated
        // before pruning: R*'s forest bound), never only the observed C_j; a
        // C_j beyond that bound is a false declaration; without a bound the
        // record is refused. An exact record needs none.
        if coefficient.is_some()
            && matches!(&per_record(r)?, InputValidity::PerInput(c)
                if c.iter().any(|c| !matches!(c.exact_through(), Ok(None))))
        {
            let Some(pole) = soft_pole else {
                return Err(StageError::Precondition(format!(
                    "record {r} ({}): a truncated certificate in the linear entry without a soft pole \
                     bound: the soft multiplier of a part pruned before the callback is unknown",
                    value.label
                )));
            };
            let bound = -i64::from(pole);
            if let Ok(observed) = coefficient_valuation
                && observed < bound
            {
                return Err(StageError::Invalid(format!(
                    "record {r} ({}): a C_j with an ε pole of order {} above the caller's soft pole bound {pole}",
                    value.label, -observed
                )));
            }
            coefficient_valuation = coefficient_valuation.map(|observed| observed.min(bound));
        }
        let replacements = renames
            .iter()
            .map(|(from, to)| symbolica::id::Replacement::new(from.to_pattern(), to.to_pattern()))
            .collect::<Vec<_>>();
        let mut stats = FactorizedRecordStats {
            label: value.label.clone(),
            contract_seconds: prepared.contract_seconds,
            split_seconds: (prepared.split_seconds - prepared.tensor_seconds).max(0.0),
            tensor_reduce_seconds: prepared.tensor_seconds,
            patterns: 0,
            blocks: prepared.blocks,
            reduced_monomials: prepared.reduced_monomials,
            tensors: table.len(),
            insertion_pole_order: pole_order,
            lowering_terms: local.number_of_terms_in_epsilon_expansion,
            ..FactorizedRecordStats::default()
        };
        let lowering = Instant::now();
        // one certificate (the record's), expanded per unit where it is lowered
        let record_options = |_: usize| -> std::result::Result<LowerOptions, StageError> {
            let mut lower = options.clone();
            // the C_j are exact factors of every coefficient: their poles lower
            // a truncated certificate
            lower.inputs = linear::with_coefficient_valuation(
                per_record(r)?,
                &coefficient_valuation,
                &value.label,
            )?;
            lower.origin = if options.origin.is_empty() {
                value.label.clone()
            } else {
                format!("{}/{}", options.origin, value.label)
            };
            Ok(lower)
        };
        // THE RECORD'S DECLARED BOUND (owners, 2026-11-27: "we know for each
        // insertion the epsilon-depth that is computed"; astra-impl-9 finding
        // 3): the only truncated inputs are the inserted rows, whose depth the
        // certificate states, so the record's coefficient is exact through
        // `ε^a` (the certificate, the C_j valuation included) and the integral
        // it multiplies has at most an `ε^−L` pole (L = the record's loops):
        // the record is exact through `a − L`, a static number declared on its
        // capture whatever survives the contraction, pruning or a merge; a zero
        // is a certified zero through that bound. `None` for an exact record.
        let declared = match &record_options(1)?.inputs {
            InputValidity::PerInput(certificates) => certificates[0]
                .exact_through()?
                .map(|a| a.saturating_sub(value.loops() as i64)),
            _ => None,
        };
        let lowered = match prepared.boundary {
            // a zero-loop record (tree.rs): nothing to reduce; its rational
            // block Σ_j T_j S_j (linear: Σ_j C_j S_j) is the capture's remnant
            None if value.loops() == 0 => match &prepared.tree {
                Some(tree) => {
                    let block = tree.replace_multiple(&replacements).expand();
                    if block.is_zero() {
                        None
                    } else {
                        let lower = record_options(1)?;
                        Some(tree::lower_staged(
                            vakint,
                            &local,
                            block,
                            &lower,
                            epsilon_symbol,
                            returned_terms - 1,
                        )?)
                    }
                }
                None => None,
            },
            // exactly zero (no pattern survives): nothing to capture
            None => None,
            Some(mut boundary) => {
                for pattern in &mut boundary.patterns {
                    for (_, coefficient) in &mut pattern.terms {
                        *coefficient = coefficient.replace_multiple(&replacements);
                    }
                }
                // the linear form: a term whose soft-side coefficient C_j is 0
                // contributes 0, as in the immediate linear entry (0 · S_j); it
                // is dropped here so that no zero input reaches the staged
                // lowering (which cannot place a truncated zero's tail)
                if coefficient.is_some() {
                    for pattern in &mut boundary.patterns {
                        pattern.terms.retain(|(_, c)| !c.expand().is_zero());
                    }
                    let before = boundary.patterns.len();
                    boundary.patterns.retain(|pattern| !pattern.terms.is_empty());
                    // counted per dropped pattern (the immediate linear entry
                    // lowers it: one boundary_pattern_direct more there)
                    for _ in boundary.patterns.len()..before {
                        crate::p_integral::route_census::route(
                            crate::p_integral::route_census::Site::StagedZeroCoefficientPattern,
                        );
                    }
                }
                // F21 / class P2 of the four-loop pre-flight: a loop-free
                // pattern whose input is zero, in a record with a truncated
                // certificate, adds nothing; its omitted tail is covered by the
                // record's declared bound, so it is dropped (the ordinary entry
                // would refuse a truncated Atom zero, whose integral it cannot
                // know)
                if declared.is_some() {
                    let ordinary = boundary.ordinary();
                    let zeros = boundary
                        .patterns
                        .iter()
                        .zip(&ordinary)
                        .map(|(pattern, (_, input))| {
                            crate::p_integral::MassiveClosure::is_loop_free_cut(&pattern.topology)
                                && input.expand().is_zero()
                        })
                        .collect::<Vec<_>>();
                    let mut index = 0;
                    boundary.patterns.retain(|_| {
                        index += 1;
                        !zeros[index - 1]
                    });
                    for _ in zeros.iter().filter(|zero| **zero) {
                        crate::p_integral::route_census::route(
                            crate::p_integral::route_census::Site::StagedExactZeroPattern,
                        );
                    }
                }
                stats.patterns = boundary.patterns.len();
                if boundary.patterns.is_empty() {
                    None
                } else {
                    let lower = record_options(1)?;
                    let lowered = lower_prepared_boundary(vakint, &local, boundary, &prepared.survivors, &lower)?;
                    stats.lift_seconds = lowered.lift_seconds;
                    stats.lifted_patterns = lowered.lifted_patterns;
                    lowered.capture.zip(lowered.stats)
                }
            }
        };
        // a certified record with nothing left still declares its bound
        let lowered = match (lowered, declared) {
            (None, Some(_)) => {
                let mut empty = record_options(1)?;
                empty.inputs = InputValidity::PerInput(Vec::new());
                Some(crate::p_integral::MassiveClosure::lower_batch_staged(vakint, &local, &[], &empty)?)
            }
            (lowered, _) => lowered,
        };
        stats.lower_seconds = lowering.elapsed().as_secs_f64();
        let resources = record_probe.finish();
        stats.wall_seconds = resources.wall_seconds;
        stats.peak_rss_bytes = resources.peak_rss_after_bytes;
        if let Some((mut capture, record_stats)) = lowered {
            if let Some(order) = declared {
                capture.declare_exact_through(order);
            }
            crate::rustred_evaluation::p_integral::key_dump_captured(
                || {
                    format!(
                        "stage=lower depth={returned_terms} raise={pole_order} terms={} label={}",
                        local.number_of_terms_in_epsilon_expansion, value.label
                    )
                },
                capture
                    .rows()
                    .map(|row| (row.loops, row.presentation, row.powers)),
            );
            capture.add_tensors(table)?;
            total.propagator_requests += record_stats.propagator_requests;
            total.accounting.inputs += record_stats.accounting.inputs;
            total.accounting.leaves += record_stats.accounting.leaves;
            total.accounting.rows += record_stats.accounting.rows;
            total.accounting.remnant += record_stats.accounting.remnant;
            total.accounting.zero += record_stats.accounting.zero;
            total.accounting.via_ordinary += record_stats.accounting.via_ordinary;
            for (reason, count) in record_stats.remnant_counts {
                *total.remnant_counts.entry(reason).or_default() += count;
            }
            total.remnant_seconds += record_stats.remnant_seconds;
            total.dispositions.extend(record_stats.dispositions);
            merged = Some(match merged {
                None => capture,
                Some(mut sum) => {
                    sum.absorb(capture)?;
                    sum
                }
            });
        }
        total.factorized.push(stats);
    }
    let capture = match merged {
        Some(capture) => capture,
        // every record exactly zero: an empty capture of these settings
        None => {
            // no input is lowered: no certificate is stated for it
            let mut empty = options.clone();
            if matches!(empty.inputs, InputValidity::PerInput(_)) {
                empty.inputs = InputValidity::PerInput(Vec::new());
            }
            crate::p_integral::MassiveClosure::lower_batch_staged(vakint, &pinned, &[], &empty)?.0
        }
    };
    let size = capture.size();
    total.contexts = size.contexts;
    total.channels = size.channels;
    total.bases = size.bases;
    total.rows = size.rows;
    total
        .dispositions
        .sort_by(|a, b| (a.origin.as_str(), a.path).cmp(&(b.origin.as_str(), b.path)));
    total.resources = probe.finish();
    Ok((capture, total))
}

/// THE POLYNOMIAL PATH of the truncation of the insertion product:
/// `expanded` (the product, expanded) truncated at `ε^target` inclusive, the
/// value `expanded.series(ε, 0, target).to_atom().expand()` has, when EVERY
/// term of `expanded` is `c · ε^k` with an integer `k` and `c` free of `ε`
/// (`laurent_power`): for such a Laurent polynomial the series is exact and
/// keeps exactly the terms with `k <= target` (an ABSOLUTE, inclusive bound;
/// no lower bound; the remainder dropped). `None` for anything else (`ε` in a
/// function, a denominator, a fractional or symbolic power): the caller takes
/// the series.
pub(super) fn laurent_truncation(expanded: &Atom, epsilon: Symbol, target: i64) -> Option<Atom> {
    let terms: Vec<AtomView<'_>> = match expanded.as_view() {
        AtomView::Add(add) => add.iter().collect(),
        term => vec![term],
    };
    let mut kept = Vec::with_capacity(terms.len());
    for term in terms {
        if laurent_power(term, epsilon)? <= target {
            kept.push(term);
        }
    }
    Some(Atom::add_many(kept).expand())
}

/// The power `k` of a term `c · ε^k` (an integer `k`, `c` free of `ε`), or
/// `None` when the term is not of that form.
pub(super) fn laurent_power(term: AtomView<'_>, epsilon: Symbol) -> Option<i64> {
    let factor_power = |factor: AtomView<'_>| -> Option<i64> {
        match factor {
            AtomView::Var(v) if v.get_symbol() == epsilon => Some(1),
            AtomView::Pow(pow) => {
                let (base, exponent) = pow.get_base_exp();
                match base {
                    AtomView::Var(v) if v.get_symbol() == epsilon => match exponent {
                        AtomView::Num(_) => i64::try_from(exponent).ok(),
                        _ => None,
                    },
                    _ if factor.contains_symbol(epsilon) => None,
                    _ => Some(0),
                }
            }
            _ if factor.contains_symbol(epsilon) => None,
            _ => Some(0),
        }
    };
    match term {
        AtomView::Mul(mul) => mul
            .iter()
            .try_fold(0i64, |k, factor| k.checked_add(factor_power(factor)?)),
        term => factor_power(term),
    }
}

#[cfg(test)]
thread_local! {
    /// Tests: the truncation takes the series even for a Laurent polynomial
    /// (the computation before the polynomial path).
    pub(super) static FORCE_SERIES: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

fn polynomial_truncation_allowed() -> bool {
    #[cfg(test)]
    {
        !FORCE_SERIES.with(std::cell::Cell::get)
    }
    #[cfg(not(test))]
    {
        true
    }
}

/// `VAKINT_SERIES_COMPARE=1`: the value check of the polynomial truncation
/// (and of the pole-order memo): both computations on every occurrence, one
/// `VAKINT_SERIES_COMPARE` line each (fast / fallback, equal); no line
/// otherwise.
fn series_compare_enabled() -> bool {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ENABLED.get_or_init(|| std::env::var("VAKINT_SERIES_COMPARE").is_ok_and(|v| v == "1"))
}

mod expanded;
mod linear;
mod tadpole;
mod tree;
pub use linear::{
    AnalyticWeight, evaluate_validated_closure_linear, lower_factorized_closure_staged_linear,
    lower_factorized_closure_staged_linear_with_root_externals,
};
pub use tree::ZERO_LOOP_REMNANT;

#[cfg(test)]
mod tests;

#[cfg(test)]
mod internal_failure_tests {
    use super::*;

    /// An internal failure is `Evaluation` with the stage named; a designed
    /// refusal stays `Closure`.
    #[test]
    fn internal_failures_are_evaluation_errors_and_refusals_stay_closure() {
        for stage in [
            "boundary",
            "lowering and reduction",
            "ordinary closure",
            "truncation of the insertion product",
        ] {
            match internal(stage, "inner failure") {
                FactorizedError::Evaluation { detail } => {
                    assert!(
                        detail.starts_with(&format!("closure {stage}: ")),
                        "{detail}"
                    )
                }
                other => panic!("{other:?}"),
            }
        }
        assert!(matches!(refuse("x"), FactorizedError::Closure { .. }));
    }

    /// The four internal-failure CALL SITES use `internal(..)`, not
    /// `refuse(..)` (none can be triggered from a valid record by a cheap
    /// input: the boundary, the lowering / reduction, the ordinary closure and
    /// the truncation fail only on an inconsistent internal state): a site
    /// reverted to a refusal fails this test.
    #[test]
    fn the_internal_failure_sites_return_evaluation() {
        // the whole file: the patterns below appear in this test only escaped
        let code = include_str!("closure.rs");
        for stage in [
            "internal(\"boundary\", e)",
            "internal(\"lowering and reduction\", e)",
            "internal(\"ordinary closure\", e)",
            "internal(\"truncation of the insertion product\", e)",
        ] {
            assert_eq!(code.matches(stage).count(), 1, "{stage}");
        }
        let refusal = ["map_err(|e| ", "refuse("].concat();
        assert!(
            !code.contains(&refusal),
            "an evaluation failure mapped to a refusal"
        );
    }
}

/// Tests (lane-stages/ep): the ε-family route against the older raised cut —
/// the normalisation on a bubble with numerators (ratio 1), a line carrying
/// the head alone at every power (its factor `(−1)^n` under `q·q = −1`), the
/// patterns of a real marked record, and the tagged vertex's two equal lines
/// under time limits.
#[cfg(test)]
mod ep_normalisation {
    use super::*;
    use crate::p_integral::stages;

    fn parse(text: &str) -> Atom {
        crate::utils::vakint_macros::vk_parse!(text).unwrap()
    }

    #[test]
    fn eps_family_against_raised_cut_on_a_bubble() {
        let vakint = Vakint::new().unwrap();
        let settings = VakintSettings {
            evaluation_order: crate::EvaluationOrder(vec![crate::EvaluationMethod::RustRed(
                crate::RustRedEvaluationOptions {
                    master_mode: crate::RustRedMasterMode::Symbolic,
                },
            )]),
            number_of_terms_in_epsilon_expansion: 4,
            use_dot_product_notation: true,
            n_cores: 1,
            ..Default::default()
        };
        let epsilon = stages::settings_symbol(&settings.epsilon_symbol);
        let topology = parse("topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))");
        for (lines, numerator) in [("bubble", "1"), ("k.p", "dot(k(1),p(1))"), ("k.k", "dot(k(1),k(1))"), ("(k.p)^2", "dot(k(1),p(1))^2"), ("p.p", "dot(p(1),p(1))")] {
            for m in 1..=2i64 {
                let x = Atom::var(line_marker(1));
                let boundary = RemainderBoundary::new(
                    "probe",
                    parse("p(1)"),
                    parse("1"),
                    vec![(parse("k(1)"), parse("k(1)")), (parse("p(1)"), parse("p(1)"))],
                    vec![parse(numerator) * x.pow(Atom::num(m))],
                    vec![BoundaryPattern {
                        topology: topology.clone(),
                        closure_power: 2,
                        terms: vec![(0, Atom::num(1))],
                    }],
                )
                .unwrap();
                let options = stages::LowerOptions {
                    inputs: stages::InputValidity::AllExact,
                    ..Default::default()
                };
                let lowered = lower_prepared_boundary(&vakint, &settings, boundary, &BTreeMap::new(), &options).unwrap();
                let capture = lowered.capture.unwrap();
                let bound = capture.exact_through_bound().unwrap();
                let (reduced, _) = stages::reduce(&vakint, &settings, &capture, &Default::default()).unwrap();
                let family = stages::finalize(&vakint, &settings, &reduced, &stages::FinalizeOptions::new(bound))
                    .unwrap()
                    .0
                    .to_atom();
                let closure = crate::p_integral::MassiveClosure {
                    momentum: parse("p(1)"),
                    mass_squared: parse("1"),
                    power: 2,
                };
                let raised = closure
                    .evaluate(
                        &vakint,
                        &settings,
                        (&topology * parse(numerator) * S.ep.call((parse("k(1)"), Atom::num(m)))).as_view(),
                    )
                    .unwrap()
                    .expand();
                let ratio = (&raised / &family)
                    .series(epsilon, Atom::Zero.as_view(), symbolica::domains::rational::Rational::from(3))
                    .map(|s| s.to_atom().expand());
                assert!(
                    matches!(&ratio, Ok(r) if r.is_one()),
                    "{lines} m={m}: raised/family {ratio:?} (bound {bound})"
                );
            }
        }
    }

    #[test]
    fn per_pattern_on_a_marked_record() {
        let vakint = Vakint::new().unwrap();
        let settings = VakintSettings {
            evaluation_order: crate::EvaluationOrder(vec![crate::EvaluationMethod::RustRed(
                crate::RustRedEvaluationOptions {
                    master_mode: crate::RustRedMasterMode::Symbolic,
                },
            )]),
            number_of_terms_in_epsilon_expansion: 3,
            use_dot_product_notation: true,
            n_cores: 1,
            epsilon_symbol: "gammalooprs::ε".into(),
            mu_r_sq_symbol: "gammalooprs::μᵣ²".into(),
            ..Default::default()
        };
        let mut value = FactorizedNumerator::from_text(include_str!(
            "../../p_integral/stages/fixtures/factorized/q-L2-root2-q_L2_2-id1.record.txt"
        ))
        .unwrap();
        // the marker on edge 2, m = 1, in vertex 0
        let mut q = None;
        let mut mink = None;
        value.vertices[0].factor.visitor(&mut |part| {
            if let AtomView::Fun(f) = part {
                if f.get_symbol().get_name() == names::MOMENTUM {
                    q = Some(f.get_symbol());
                }
                if f.get_symbol().get_name() == names::MINK {
                    mink = Some(f.get_symbol());
                }
            }
            true
        });
        let head = stages::settings_symbol(names::LINE_MARKER);
        let marker = function!(
            head,
            function!(q.unwrap(), Atom::num(2), function!(mink.unwrap(), Atom::var(value.dimension))),
            Atom::num(1)
        );
        value.vertices[0].factor = &value.vertices[0].factor * &marker;
        let FactorizedKind::Closure(spec) = &value.kind else { unreachable!() };
        let (local, _, _) = closure_settings(&settings, &value, spec).unwrap();
        let prepared = prepare(&vakint, &local, &value, spec, &value.prefactor.total(), false).unwrap();
        let boundary = prepared.boundary.unwrap();
        eprintln!("PATTERNS {} blocks {}", boundary.patterns.len(), boundary.blocks.len());
        for (index, pattern) in boundary.patterns.iter().enumerate() {
            let single = RemainderBoundary::new(
                "probe",
                boundary.momentum.clone(),
                boundary.mass_squared.clone(),
                boundary.routing.clone(),
                boundary.blocks.clone(),
                vec![pattern.clone()],
            )
            .unwrap();
            let options = stages::LowerOptions {
                inputs: stages::InputValidity::AllExact,
                ..Default::default()
            };
            let family = match lower_prepared_boundary(&vakint, &local, single, &prepared.survivors, &options).unwrap().capture {
                None => Atom::Zero,
                Some(capture) => {
                    let bound = capture.exact_through_bound().unwrap();
                    let (reduced, _) = stages::reduce(&vakint, &local, &capture, &Default::default()).unwrap();
                    stages::finalize(&vakint, &local, &reduced, &stages::FinalizeOptions::new(bound))
                        .unwrap()
                        .0
                        .to_atom()
                }
            };
            let input = boundary.direct_input(pattern);
            let graph = crate::p_integral::input::PGraph::parse(pattern.topology.as_view()).unwrap();
            let mut numerator = input.routed_numerator().expand();
            for line in &graph.lines {
                let x = Atom::var(line_marker(line.id as usize));
                numerator = numerator.replace(x.to_pattern()).with(S.ep.call((&line.momentum, 1)).to_pattern());
            }
            let raised = boundary
                .closure(pattern)
                .evaluate(&vakint, &local, (&pattern.topology * &numerator).as_view())
                .unwrap()
                .expand();
            let difference = (&raised - &family).expand();
            assert!(difference.is_zero(), "pattern {index} ({}): {difference}", pattern.topology);
        }
    }

    #[test]
    fn absorbed_line_probe() {
        let vakint = Vakint::new().unwrap();
        let settings = VakintSettings {
            evaluation_order: crate::EvaluationOrder(vec![crate::EvaluationMethod::RustRed(
                crate::RustRedEvaluationOptions {
                    master_mode: crate::RustRedMasterMode::Symbolic,
                },
            )]),
            number_of_terms_in_epsilon_expansion: 4,
            use_dot_product_notation: true,
            n_cores: 1,
            ..Default::default()
        };
        for power in [0i64, 1, 2, 3] {
            let topology = if power == 0 {
                parse("topo(prop(3,edge(0,1),k(1),0,1)*prop(2,edge(1,0),p(2)+k(1),0,1))")
            } else {
                parse(&format!(
                    "topo(prop(3,edge(0,1),k(1),0,1)*prop(5,edge(1,3),-p(2),0,{power})*prop(2,edge(1,0),p(2)+k(1),0,1))"
                ))
            };
            for numerator in ["1", "dot(p(2),k(1))^2", "dot(p(2),p(2))*dot(p(2),k(1))", "dot(p(2),p(2))*dot(k(1),k(1))", "dot(p(2),p(2))"] {
                for marked in [false, true] {
                    let x = if marked { Atom::var(line_marker(2)) } else { Atom::num(1) };
                    let boundary = RemainderBoundary::new(
                        "probe",
                        parse("p(2)"),
                        parse("1"),
                        vec![(parse("k(1)"), parse("k(1)")), (parse("p(2)"), parse("p(2)"))],
                        vec![parse(numerator) * &x],
                        vec![BoundaryPattern {
                            topology: topology.clone(),
                            closure_power: 2,
                            terms: vec![(0, Atom::num(1))],
                        }],
                    )
                    .unwrap();
                    let options = stages::LowerOptions {
                        inputs: stages::InputValidity::AllExact,
                        ..Default::default()
                    };
                    let staged = match lower_prepared_boundary(&vakint, &settings, boundary, &BTreeMap::new(), &options) {
                        Err(error) => {
                            eprintln!("ABSORB power {power} {numerator} marked {marked}: staged error {error}");
                            continue;
                        }
                        Ok(lowered) => match lowered.capture {
                            None => Atom::Zero,
                            Some(capture) => {
                                let bound = capture.exact_through_bound().unwrap();
                                let (reduced, _) =
                                    stages::reduce(&vakint, &settings, &capture, &Default::default()).unwrap();
                                stages::finalize(&vakint, &settings, &reduced, &stages::FinalizeOptions::new(bound))
                                    .unwrap()
                                    .0
                                    .to_atom()
                            }
                        },
                    };
                    let marker = if marked { S.ep.call((parse("p(2)+k(1)"), Atom::num(1))) } else { Atom::num(1) };
                    let closure = crate::p_integral::MassiveClosure {
                        momentum: parse("p(2)"),
                        mass_squared: parse("1"),
                        power: 2,
                    };
                    let reference = closure
                        .evaluate(&vakint, &settings, (&topology * parse(numerator) * marker).as_view())
                        .unwrap()
                        .expand();
                    let difference = (&reference - &staged).expand();
                    assert!(
                        difference.is_zero(),
                        "absorbed power {power}, {numerator}, marked {marked}: {difference}"
                    );
                }
            }
        }
    }

    /// Run `f` and report `None` when it exceeds `seconds` (the thread is
    /// left running: a hang is recorded, not waited for).
    fn timed<T: Send + 'static>(seconds: u64, f: impl FnOnce() -> T + Send + 'static) -> Option<(T, f64)> {
        let (sender, receiver) = std::sync::mpsc::channel();
        std::thread::Builder::new()
            .stack_size(64 << 20)
            .spawn(move || {
                let started = Instant::now();
                let value = f();
                let _ = sender.send((value, started.elapsed().as_secs_f64()));
            })
            .unwrap();
        receiver.recv_timeout(std::time::Duration::from_secs(seconds)).ok()
    }

    /// The tagged vertex's shape (lane-stages/ep, the qqQ idx 8729 hang): a
    /// two-point vertex splits a line into two lines of the same momentum
    /// (a degree-2 vertex) and the marker sits on one of them. The raised cut
    /// (old route) and the ε-family route, each under a time limit, on a
    /// two-loop cut graph with one such line, m = 1 and 2.
    #[test]
    fn a_tagged_vertex_between_two_equal_lines() {
        let vakint = Vakint::new().unwrap();
        let settings = VakintSettings {
            evaluation_order: crate::EvaluationOrder(vec![crate::EvaluationMethod::RustRed(
                crate::RustRedEvaluationOptions {
                    master_mode: crate::RustRedMasterMode::Symbolic,
                },
            )]),
            number_of_terms_in_epsilon_expansion: 3,
            use_dot_product_notation: true,
            n_cores: 1,
            ..Default::default()
        };
        // the two-loop sunset-type cut with line k(1) split at vertex 5
        let topology = parse(
            "topo(prop(1,edge(1,5),k(1),0,1)*prop(6,edge(5,2),k(1),0,1)*prop(2,edge(1,2),k(2),0,1)\
             *prop(3,edge(2,1),k(1)+k(2)-p(1),0,1))",
        );
        for m in 1..=2i64 {
            let (vakint_a, settings_a, topology_a) = (vakint.clone(), settings.clone(), topology.clone());
            let raised = timed(120, move || {
                let closure = crate::p_integral::MassiveClosure {
                    momentum: parse("p(1)"),
                    mass_squared: parse("1"),
                    power: 2,
                };
                closure
                    .evaluate(
                        &vakint_a,
                        &settings_a,
                        (&topology_a * S.ep.call((parse("k(1)"), Atom::num(m)))).as_view(),
                    )
                    .map(|v| v.expand().to_canonical_string())
                    .map_err(|e| e.to_string())
            });
            let (vakint_b, settings_b, topology_b) = (vakint.clone(), settings.clone(), topology.clone());
            let family = timed(120, move || {
                let boundary = RemainderBoundary::new(
                    "probe",
                    parse("p(1)"),
                    parse("1"),
                    vec![
                        (parse("k(1)"), parse("k(1)")),
                        (parse("k(2)"), parse("k(2)")),
                        (parse("p(1)"), parse("p(1)")),
                    ],
                    vec![Atom::var(line_marker(1)).pow(Atom::num(m))],
                    vec![BoundaryPattern {
                        topology: topology_b.clone(),
                        closure_power: 2,
                        terms: vec![(0, Atom::num(1))],
                    }],
                )
                .unwrap();
                let options = stages::LowerOptions {
                    inputs: stages::InputValidity::AllExact,
                    ..Default::default()
                };
                let capture = lower_prepared_boundary(&vakint_b, &settings_b, boundary, &BTreeMap::new(), &options)
                    .map_err(|e| e.to_string())?
                    .capture
                    .ok_or("no capture")?;
                let bound = capture.exact_through_bound().unwrap();
                let (reduced, _) = stages::reduce(&vakint_b, &settings_b, &capture, &Default::default())
                    .map_err(|e| e.to_string())?;
                Ok::<_, String>(
                    stages::finalize(&vakint_b, &settings_b, &reduced, &stages::FinalizeOptions::new(bound))
                        .map_err(|e| e.to_string())?
                        .0
                        .to_atom()
                        .expand()
                        .to_canonical_string(),
                )
            });
            eprintln!(
                "TAGGED m={m}: raised cut {}; eps-family {}",
                match &raised {
                    None => "EXCEEDED 120 s".to_owned(),
                    Some((value, seconds)) => format!("{seconds:.2} s {:?}", value.as_ref().map(|v| v.len())),
                },
                match &family {
                    None => "EXCEEDED 120 s".to_owned(),
                    Some((value, seconds)) => format!("{seconds:.2} s {:?}", value.as_ref().map(|v| v.len())),
                }
            );
            let family = family.expect("the ε-family route exceeded its time limit");
            match (&raised, &family.0) {
                (Some((Ok(raised), _)), Ok(family)) => {
                    assert_eq!(raised, family, "m={m}: raised cut vs ε-family")
                }
                // outside the library's scope (2 + m loops > 3 with the stock
                // library): both routes refuse
                (Some((Err(_), _)), Err(reason)) => {
                    assert!(reason.contains("no ε-shifted family"), "{reason}")
                }
                (raised, family) => panic!("m={m}: raised {raised:?}, ε-family {family:?}"),
            }
        }
    }

    /// The neighbouring case (lane-stages/ep): a marked line PINCHED by the
    /// numerator (its integer power reaches 0 or below while it carries ε
    /// units). The key sent to RustRed keeps the line at integer part <= 0 in
    /// the ε-shifted presentation (`n + mε` with `n <= 0` is no pinch);
    /// value equal to the raised cut.
    #[test]
    fn a_marked_line_pinched_by_the_numerator() {
        let vakint = Vakint::new().unwrap();
        let settings = VakintSettings {
            evaluation_order: crate::EvaluationOrder(vec![crate::EvaluationMethod::RustRed(
                crate::RustRedEvaluationOptions {
                    master_mode: crate::RustRedMasterMode::Symbolic,
                },
            )]),
            number_of_terms_in_epsilon_expansion: 3,
            use_dot_product_notation: true,
            n_cores: 1,
            ..Default::default()
        };
        let topology = parse("topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))");
        for (numerator, m) in [("dot(k(1),k(1))", 1i64), ("dot(k(1),k(1))^2", 1), ("dot(k(1),k(1))", 2)] {
            let boundary = RemainderBoundary::new(
                "pinched",
                parse("p(1)"),
                parse("1"),
                vec![(parse("k(1)"), parse("k(1)")), (parse("p(1)"), parse("p(1)"))],
                vec![parse(numerator) * Atom::var(line_marker(1)).pow(Atom::num(m))],
                vec![BoundaryPattern {
                    topology: topology.clone(),
                    closure_power: 2,
                    terms: vec![(0, Atom::num(1))],
                }],
            )
            .unwrap();
            let options = stages::LowerOptions {
                inputs: stages::InputValidity::AllExact,
                ..Default::default()
            };
            let capture = lower_prepared_boundary(&vakint, &settings, boundary, &BTreeMap::new(), &options)
                .unwrap()
                .capture
                .unwrap();
            let keys = capture
                .rows()
                .map(|row| format!("presentation {} ({}) powers {:?} value {}", row.presentation, row.family, row.powers, row.value))
                .collect::<Vec<_>>();
            let handle = vakint.p_library().unwrap();
            let eps = capture
                .rows()
                .map(|row| {
                    handle.library.presentation(rustred::propagator::PresentationId(row.presentation)).slots.iter().map(|slot| match slot {
                        rustred::propagator::presentation::Slot::Line(line) => line.eps_units as i64,
                        _ => -1,
                    }).collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            eprintln!("PINCHED {numerator} m={m}: keys {keys:?} slot eps units {eps:?}");
            let bound = capture.exact_through_bound().unwrap();
            let (reduced, _) = stages::reduce(&vakint, &settings, &capture, &Default::default()).unwrap();
            let family = stages::finalize(&vakint, &settings, &reduced, &stages::FinalizeOptions::new(bound))
                .unwrap()
                .0
                .to_atom()
                .expand();
            let closure = crate::p_integral::MassiveClosure {
                momentum: parse("p(1)"),
                mass_squared: parse("1"),
                power: 2,
            };
            let raised = closure
                .evaluate(
                    &vakint,
                    &settings,
                    (&topology * parse(numerator) * S.ep.call((parse("k(1)"), Atom::num(m)))).as_view(),
                )
                .unwrap()
                .expand();
            assert_eq!((&raised - &family).expand(), Atom::Zero, "{numerator} m={m}");
        }
    }
}
