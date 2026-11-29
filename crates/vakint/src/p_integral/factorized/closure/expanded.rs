//! A PRE-EXPANDED closure record ([`super::super::Expansion`], lane-taylor
//! DESIGN.md §1): R* has done the Taylor step and the mass rearrangement on
//! the uncontracted factors and states ONE numerator for the factors at its
//! locations, a polynomial in the scalar tags the record declares, the blocks
//! as tag monomials and the denominator patterns (raised powers, each with
//! the blocks it multiplies and their scalar coefficients). Here: the
//! numerator times the record's other factors and the projector is
//! contracted ONCE (idenso), mapped, split by the blocks' tag monomials and
//! into q-structures × loop scalars (step 2 of the module header); per
//! pattern the structures are multiplied by the pattern's coefficients and
//! tensor-reduced (step 4, memoised); all patterns form ONE
//! [`RemainderBoundary`] (step 5). No λ, no grade, no denominator series, no
//! mass substitution: the tags are the record's data.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::time::Instant;

use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

use super::super::vacuum::momentum_parts;
use super::super::{ClosureSpec, Expansion, FactorLocation, FactorizedKind, FactorizedNumerator, Result, names};
use super::{
    Prepared, VacuumBackend, VacuumLine, closure_inputs, graded_split, internal, lambda_symbol,
    map_to_vakint_vacuum, mapping_view, marked_lines, marker_survivors, mentions, monomial_power, placeholder,
    refuse, routed_factor, tadpole, vacuum_lines, vacuum_topology, weight_markers,
};
use crate::p_integral::{BoundaryPattern, RemainderBoundary};
use crate::symbols::S;
use crate::{Vakint, VakintSettings};

/// The network: the record's factors outside the expansion's locations and
/// the numerator, routed (markers replaced), times the projector.
fn network(value: &FactorizedNumerator, spec: &ClosureSpec, expansion: &Expansion) -> Result<Atom> {
    let listed = expansion.locations.iter().copied().collect::<BTreeSet<_>>();
    let mut network = match &value.projector {
        Some(projector) => routed_factor(value, &projector.tensor),
        None => Atom::num(1),
    };
    let mut put = |location: FactorLocation, factor: &Atom| -> Result<()> {
        if !listed.contains(&location) {
            let factor = marked_lines(value, factor, spec.edge)?;
            network = &network * routed_factor(value, &factor);
        }
        Ok(())
    };
    for edge in &value.edges {
        put(FactorLocation::Edge(edge.id), &edge.factor)?;
    }
    for vertex in &value.vertices {
        put(FactorLocation::Vertex(vertex.id), &vertex.factor)?;
    }
    for insertion in &value.insertions {
        let location = FactorLocation::Insertion(insertion.vertex);
        if listed.contains(&location) {
            continue;
        }
        let factor = marked_lines(value, &(&insertion.coefficient * &insertion.factor), spec.edge)?;
        let routed = routed_factor(value, &factor);
        // a counterterm insertion that vanishes once routed (its leg
        // momenta sum to zero by momentum conservation: lane-five2's B L5
        // row 9198, the QQQ bubble counterterm (Q4 + Q7)·g at a vertex whose
        // third leg is a Taylor-zeroed external): the record is an EXACT zero.
        // idenso's unexpanded contraction of the identically zero network keeps
        // non-port indices, which the vacuum mapping would refuse
        if routed.expand().is_zero() {
            return Ok(Atom::Zero);
        }
        network = &network * routed;
    }
    let numerator = marked_lines(value, &expansion.numerator, spec.edge)?;
    Ok(network * routed_factor(value, &numerator))
}

/// Steps 1-5 for a pre-expanded record (`spec.expansion`); the caller's
/// prefactor, `(p²)^p2_power`, `D` and `4 − 2ε` as in [`super::prepare`];
/// `weights`: the linear form's analytic weights (review 12 finding 6), one
/// placeholder per (tensor, weight).
#[allow(clippy::too_many_arguments)]
pub(super) fn prepare(
    vakint: &Vakint,
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    spec: &ClosureSpec,
    expansion: &Expansion,
    prefactor: &Atom,
    p2: &Atom,
    d: &Atom,
    in_epsilon: &Atom,
    weights: bool,
) -> Result<Prepared> {
    let lambda = lambda_symbol();
    let loops = value.loops();
    let started = Instant::now();
    let view = mapping_view(value)?;
    // step 1: ONE contraction of the whole network
    let network = network(value, spec, expansion)?;
    if let Ok(path) = std::env::var("VAKINT_CLOSURE_DUMP_NETWORK") {
        let _ = std::fs::write(path, network.to_canonical_string());
    }
    let network_seconds = started.elapsed().as_secs_f64();
    // a tag that every factor carries exactly with its external momenta
    // (R*'s grade tag τ: (external momenta) − (τ power) the same in every
    // term) is no coefficient of the contraction: contracted at τ = 1 and
    // restored after by the external momenta of each term, τ^(n − c)
    let external = |id: i64| usize::try_from(id).ok().and_then(|e| value.edge(e)).is_some_and(|e| e.is_external());
    let carried = expansion
        .tags
        .iter()
        .filter(|t| network.contains_symbol(**t))
        .find_map(|t| carried_degree(network.as_view(), *t, &external).map(|c| (*t, c)));
    // the grade truncation inside the contraction: the post-filter below
    // keeps no tag monomial above that tag's largest power in any block, every
    // tag enters with non-negative powers and the frontier only multiplies, so
    // idenso may drop a coefficient monomial above a ceiling at once
    // (`idenso::grade_limit`; exact, and the post-filter stays as it is)
    let ceilings = expansion
        .tags
        .iter()
        .filter(|t| network.contains_symbol(**t))
        .map(|t| {
            let a = Atom::var(*t);
            let c = expansion
                .blocks
                .iter()
                .map(|block| tag_power(block, &a))
                .max()
                .unwrap_or(0);
            (*t, u32::try_from(c.max(0)).unwrap_or(0))
        })
        .collect::<Vec<_>>();
    // a carried tag of ceiling <= 1 stays symbolic: the frontier's power of
    // it is then the grade and the cut removes ~3/4 of the frontier of such a
    // record (degree-1 children, IR-hard and quotient records); the regrade
    // below would give the same powers. A carried tag of ceiling 2 (the 5-loop
    // roots) is contracted at τ = 1 as before: little of it is above the
    // ceiling (0.7-16 % of the frontier) and the symbolic tag costs more
    // (lane-capture-profile CONTRACTION-INVESTIGATION.md §A.2)
    let symbolic = carried.filter(|(t, _)| ceilings.iter().any(|(s, c)| s == t && *c <= 1));
    let carried_route = carried.filter(|_| symbolic.is_none());
    let input = match carried_route {
        Some((t, _)) => network.replace(Atom::var(t)).with(Atom::num(1)),
        None => network.clone(),
    };
    let guard = idenso::grade_limit::install(&ceilings);
    let contracted = super::super::oracle::contract_with_idenso_unexpanded(&input, false);
    drop(guard);
    let contracted = contracted?;
    let idenso_seconds = started.elapsed().as_secs_f64() - network_seconds;
    let contracted = match carried_route {
        Some((t, c)) => regrade(&contracted, t, &external).map_err(|detail| refuse(format!("{}: {detail}", value.label)))?
            * Atom::var(t).pow(Atom::num(-c)),
        None => contracted,
    };
    // the symbolic route skips the regrade, not its refusal: every external
    // momentum of the output in a scalar product or a port vector, under an
    // integer power, and the tag nowhere else than as a factor
    if let Some((t, _)) = symbolic {
        regrade_check(&contracted, t, &external)
            .map_err(|detail| refuse(format!("{}: {detail}", value.label)))?;
    }
    if std::env::var("VAKINT_CLOSURE_PROFILE").is_ok() {
        eprintln!(
            "EXPANDED_PROFILE label=\"{}\" carried={carried:?} network_bytes={} network_s={network_seconds:.4} idenso_s={idenso_seconds:.4} contracted_terms={} contracted_bytes={}",
            value.label,
            network.as_view().get_byte_size(),
            crate::census::summands(contracted.as_view()),
            contracted.as_view().get_byte_size()
        );
    }
    let contracted = map_to_vakint_vacuum(&view, &contracted)?;
    // split by the blocks' tag monomials (the record's data)
    let used = expansion
        .patterns
        .iter()
        .flat_map(|p| p.terms.iter().map(|(b, _)| *b))
        .collect::<BTreeSet<_>>();
    let block_of = expansion
        .blocks
        .iter()
        .enumerate()
        .map(|(b, m)| (m.to_canonical_string(), b))
        .collect::<HashMap<_, _>>();
    let tags = expansion.tags.iter().map(|t| Atom::var(*t)).collect::<Vec<_>>();
    let mut scalars = BTreeMap::<usize, Atom>::new();
    let parts = if tags.is_empty() {
        vec![(Atom::num(1), contracted)]
    } else {
        crate::utils::coefficient_list_linear(contracted.as_view(), &tags)
    };
    // the truncation: R* writes the numerator as a product of factor-wise
    // graded sums, so the contraction also yields tag monomials above the
    // record's kept grades; a monomial with a tag power above every block's
    // power of that tag is beyond the truncation and dropped (any other
    // monomial that is no block is refused below)
    let tag_ceiling = tags
        .iter()
        .map(|t| {
            expansion
                .blocks
                .iter()
                .map(|block| tag_power(block, t))
                .max()
                .unwrap_or(0)
        })
        .collect::<Vec<_>>();
    for (monomial, part) in parts {
        if part.is_zero() {
            continue;
        }
        if tags.iter().zip(&tag_ceiling).any(|(t, ceiling)| tag_power(&monomial, t) > *ceiling) {
            continue;
        }
        let Some(b) = block_of.get(&monomial.to_canonical_string()) else {
            return Err(refuse(format!(
                "{}: the contracted numerator has the tag monomial {monomial}, which is no block of the record",
                value.label
            )));
        };
        if used.contains(b) {
            let slot = scalars.entry(*b).or_insert(Atom::Zero);
            *slot = &*slot + part;
        }
    }
    let contract_seconds = started.elapsed().as_secs_f64();
    let started = Instant::now();
    // the patterns' coefficients in vakint's notation
    let mut coefficients = HashMap::<(usize, usize), Atom>::new();
    for (n, pattern) in expansion.patterns.iter().enumerate() {
        for (b, c) in &pattern.terms {
            let mapped = map_to_vakint_vacuum(&view, c)?.replace(d.clone()).with(in_epsilon.clone());
            let entry = coefficients.entry((n, *b)).or_insert(Atom::Zero);
            *entry += mapped;
        }
    }
    // a zero-loop record: one pattern without a raise, no integral
    if loops == 0 {
        let mut scalar = Atom::Zero;
        for ((_, b), c) in &coefficients {
            if let Some(s) = scalars.get(b) {
                scalar += c * s;
            }
        }
        // the linear form: a marker of a zero-loop record sits on a line of
        // external momenta only; its weight is no power of the closing mass
        if weights
            && mentions(scalar.as_view(), &|name| {
                name.starts_with("vakint::fc_ep_line_") || name == "vakint::fc_ep_closing"
            })
        {
            return Err(refuse(format!(
                "{}: a line marker in a zero-loop record of the linear form (its analytic weight is not a power of \
                 the closing mass)",
                value.label
            )));
        }
        let mut prepared =
            super::tree::prepare_expanded(&scalar.expand(), lambda, prefactor, p2, d, in_epsilon, contract_seconds)?;
        prepared.idenso_calls = 1;
        return Ok(prepared);
    }
    // step 2: per block the q-structures, their loop scalars and (linear
    // form) the analytic weight: the total power of the line markers
    let mut split = Vec::<(Atom, usize, Atom, u32)>::new();
    for (b, scalar) in &scalars {
        let weighted = if weights { weight_markers(value, scalar, loops)? } else { Vec::new() };
        if weighted.is_empty() {
            for (structure, _, loop_scalar) in graded_split(scalar, lambda, 0) {
                split.push((structure, *b, loop_scalar, 0));
            }
            continue;
        }
        for (monomial, part) in crate::utils::coefficient_list_linear(scalar.as_view(), &weighted) {
            let weight = weighted.iter().map(|x| monomial_power(&monomial, x)).sum::<usize>();
            let weight = u32::try_from(weight).map_err(|_| internal("analytic weight", "overflows u32"))?;
            for (structure, _, loop_scalar) in graded_split(&part, lambda, 0) {
                split.push((structure, *b, &loop_scalar * &monomial, weight));
            }
        }
    }
    let empty = |split_seconds: f64, tensors: Vec<(Atom, Atom)>, weights: Vec<u32>, reduced: usize, tensor_seconds: f64| {
        Prepared {
            boundary: None,
            tree: None,
            tensors,
            weights,
            blocks: 0,
            reduced_monomials: reduced,
            contract_seconds,
            split_seconds,
            tensor_seconds,
            idenso_calls: 1,
            survivors: BTreeMap::new(),
        }
    };
    if split.is_empty() {
        return Ok(empty(started.elapsed().as_secs_f64(), Vec::new(), Vec::new(), 0, 0.0));
    }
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
            edge.power = base_powers[&edge.id]
                .checked_add(raise.get(&edge.id).copied().unwrap_or(0))
                .ok_or_else(|| internal("raised powers", format!("edge {}: power overflows i64", edge.id)))?;
            if edge.id == spec.edge {
                edge.mass_squared = closing_mass.clone();
            }
        }
        Ok(vacuum_lines(&sector))
    };
    // step 4: per pattern and structure the reduced coefficient
    let base_lines = lines_of(&BTreeMap::new())?;
    let base_topology = S.topo.call(vacuum_topology(&base_lines));
    let base_cut = match tadpole::closure_backend(&base_lines, loops)? {
        VacuumBackend::Closure(cut) => Some(cut),
        VacuumBackend::Scaleless => None,
        VacuumBackend::Family => return Err(internal("vacuum lines", "every line is massive (validated)")),
    };
    let mut memo = HashMap::<Atom, Vec<(Atom, Atom)>>::new();
    let mut tensor_index = BTreeMap::<(Atom, u32), usize>::new();
    let mut tensors = Vec::<(Atom, Atom)>::new();
    let mut tensor_weights = Vec::<u32>::new();
    let mut tensor_seconds = 0.0;
    let mut reduce = |monomial: &Atom| -> Result<Vec<(Atom, Atom)>> {
        if let Some(found) = memo.get(monomial) {
            return Ok(found.clone());
        }
        let reducing = Instant::now();
        let Some(cut) = &base_cut else {
            return Err(internal("vacuum lines", "a scaleless base with a pattern to reduce (validated)"));
        };
        let (external, inputs) = closure_inputs(vakint, settings, &(monomial * &base_topology), cut)?;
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
    for (n, pattern) in expansion.patterns.iter().enumerate() {
        let lines = lines_of(&pattern.raise)?;
        let cut = match tadpole::closure_backend(&lines, loops)? {
            VacuumBackend::Closure(cut) => cut,
            VacuumBackend::Scaleless => continue,
            VacuumBackend::Family => return Err(internal("vacuum lines", "every line is massive (validated)")),
        };
        if cut.line.mass_squared != closing_mass {
            return Err(internal(
                "vacuum lines",
                format!("the derived closing line {} is not the closure's", cut.line.id),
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
            Some(_) => return Err(internal("vacuum lines", "the cut routing differs between patterns")),
        }
        let mut pattern_terms = Vec::new();
        for (index, (structure, b, _, weight)) in split.iter().enumerate() {
            let Some(c) = coefficients.get(&(n, *b)) else { continue };
            let small = (structure * c).expand();
            let mut coefficient = Atom::Zero;
            for (monomial, _, number) in graded_split(&small, lambda, 0) {
                for (tensor, reduced) in reduce(&monomial)? {
                    // one placeholder per (tensor, analytic weight)
                    let key = (tensor, *weight);
                    let slot = match tensor_index.get(&key) {
                        Some(i) => *i,
                        None => {
                            let i = tensors.len();
                            tensors.push((placeholder(i), &key.0 * p2));
                            tensor_weights.push(*weight);
                            tensor_index.insert(key, i);
                            i
                        }
                    };
                    coefficient += &number * reduced * &tensors[slot].0 * prefactor;
                }
            }
            let coefficient = coefficient.expand();
            if !coefficient.is_zero() {
                blocks_used.insert(index);
                pattern_terms.push((index, coefficient));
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
    let reduced_monomials = memo.len();
    if boundary_patterns.is_empty() {
        return Ok(empty(split_seconds, tensors, tensor_weights, reduced_monomials, tensor_seconds));
    }
    let blocks = split
        .into_iter()
        .map(|(_, _, block, _)| block.replace(d.clone()).with(in_epsilon.clone()))
        .collect::<Vec<_>>();
    let boundary = RemainderBoundary::new(
        value.label.clone(),
        head,
        closing_mass,
        routing.expect("one pattern"),
        blocks,
        boundary_patterns,
    )
    .map_err(|e| internal("boundary", e))?;
    Ok(Prepared {
        boundary: Some(boundary),
        tree: None,
        tensors,
        weights: tensor_weights,
        blocks: blocks_used.len(),
        reduced_monomials,
        contract_seconds,
        split_seconds,
        tensor_seconds,
        idenso_calls: 1,
        survivors: marker_survivors(value),
    })
}

/// Whether `view` holds an external momentum (`external` edge) or the tag.
fn graded_atom(view: AtomView<'_>, tag: Symbol, external: &impl Fn(i64) -> bool) -> bool {
    let mut found = false;
    view.visitor(&mut |part| {
        found |= match part {
            AtomView::Var(v) => v.get_symbol() == tag,
            AtomView::Fun(_) => momentum_parts(part).is_some_and(|(e, _)| external(e)),
            _ => false,
        };
        !found
    });
    found
}

/// A scalar product (or metric) of two momenta: its argument views.
fn momentum_pair<'a>(view: AtomView<'a>) -> Option<[AtomView<'a>; 2]> {
    let AtomView::Fun(f) = view else { return None };
    let symbol = f.get_symbol();
    let name = symbol.get_name();
    if (name != "spenso::dot" && name != names::METRIC) || f.get_nargs() != 2 {
        return None;
    }
    let mut args = f.iter();
    Some([args.next()?, args.next()?])
}

/// `Some(c)` when every term of the expansion of `view` has (number of
/// external momenta) − (power of `tag`) = c, read WITHOUT expanding: a sum
/// needs the same degree in every summand, a product adds, an integer power
/// multiplies; an external momentum counts one (also as an argument of a
/// scalar product), the tag −1; any other function, or a power with another
/// exponent, holding a momentum or the tag: `None` (not carried).
fn carried_degree(view: AtomView<'_>, tag: Symbol, external: &impl Fn(i64) -> bool) -> Option<i64> {
    match view {
        AtomView::Num(_) => Some(0),
        AtomView::Var(v) => Some(if v.get_symbol() == tag { -1 } else { 0 }),
        AtomView::Fun(_) => {
            if let Some((e, _)) = momentum_parts(view) {
                return Some(i64::from(external(e)));
            }
            if let Some(args) = momentum_pair(view) {
                return args
                    .iter()
                    .try_fold(0, |d, a| Some(d + carried_degree(*a, tag, external)?));
            }
            (!graded_atom(view, tag, external)).then_some(0)
        }
        AtomView::Mul(m) => m.iter().try_fold(0, |d, x| Some(d + carried_degree(x, tag, external)?)),
        AtomView::Add(a) => {
            let mut degree = None;
            for term in a.iter() {
                let d = carried_degree(term, tag, external)?;
                if degree.is_some_and(|x| x != d) {
                    return None;
                }
                degree = Some(d);
            }
            Some(degree.unwrap_or(0))
        }
        AtomView::Pow(p) => {
            let (base, exponent) = p.get_base_exp();
            if !graded_atom(base, tag, external) {
                return Some(0);
            }
            let n = i64::try_from(exponent).ok()?;
            Some(n * carried_degree(base, tag, external)?)
        }
    }
}

/// The external momenta of a momentum or of a scalar product (or metric) of
/// single momenta; `None` for anything else, also a scalar product with a
/// graded argument that is no single momentum.
fn external_count(view: AtomView<'_>, tag: Symbol, external: &impl Fn(i64) -> bool) -> Option<i64> {
    if let Some((e, _)) = momentum_parts(view) {
        return Some(i64::from(external(e)));
    }
    let args = momentum_pair(view)?;
    let mut n = 0;
    for a in args {
        match momentum_parts(a) {
            Some((e, _)) => n += i64::from(external(e)),
            None if graded_atom(a, tag, external) => return None,
            None => {}
        }
    }
    Some(n)
}

/// The refusal of [`regrade`] without the regrade, for a contraction with the
/// tag kept symbolic: the same walk (a power of a graded momentum or scalar
/// product and such a function are not entered), the same failures. The tag
/// itself counts as graded (as in [`graded_atom`]): a tag inside any other
/// function would hide its power from the split by the blocks.
fn regrade_check(
    contracted: &Atom,
    tag: Symbol,
    external: &impl Fn(i64) -> bool,
) -> std::result::Result<(), String> {
    let mut failure = None::<String>;
    contracted.as_view().visitor(&mut |part| {
        if failure.is_some() {
            return false;
        }
        match part {
            AtomView::Pow(p) => {
                let (base, exponent) = p.get_base_exp();
                match external_count(base, tag, external) {
                    Some(n) if n > 0 => {
                        if i64::try_from(exponent).is_err() {
                            failure = Some(format!(
                                "an external momentum under a non-integer power: {}",
                                part.to_owned()
                            ));
                        }
                        false
                    }
                    _ => true,
                }
            }
            AtomView::Fun(_) => match external_count(part, tag, external) {
                Some(n) => n <= 0,
                None if graded_atom(part, tag, external) => {
                    failure = Some(format!(
                        "an external momentum outside a scalar product or port vector: {}",
                        part.to_owned()
                    ));
                    false
                }
                None => true,
            },
            _ => true,
        }
    });
    match failure {
        Some(detail) => Err(format!("the tag-carrying contraction: {detail}")),
        None => Ok(()),
    }
}

/// The contracted scalar of the network at tag = 1 with the tag restored:
/// every external momentum (an open-port vector, or an argument of a scalar
/// product of two momenta) gains one power of the tag, powers included. An
/// external momentum anywhere else is an error (the contraction's output is
/// dots and port vectors only).
fn regrade(contracted: &Atom, tag: Symbol, external: &impl Fn(i64) -> bool) -> std::result::Result<Atom, String> {
    let t = Atom::var(tag);
    let count = |view: AtomView<'_>| external_count(view, tag, external);
    let failure = std::cell::Cell::new(None::<String>);
    let restored = contracted.replace_map(|part, _, out| match part {
        AtomView::Pow(p) => {
            let (base, exponent) = p.get_base_exp();
            if let Some(n) = count(base)
                && n > 0
            {
                match i64::try_from(exponent) {
                    Ok(k) => **out = t.pow(Atom::num(n * k)) * part.to_owned(),
                    Err(_) => failure.set(Some(format!("an external momentum under a non-integer power: {}", part.to_owned()))),
                }
            }
        }
        AtomView::Fun(_) => match count(part) {
            Some(n) if n > 0 => **out = t.pow(Atom::num(n)) * part.to_owned(),
            Some(_) => {}
            None if graded_atom(part, tag, external) => {
                failure.set(Some(format!(
                    "an external momentum outside a scalar product or port vector: {}",
                    part.to_owned()
                )));
            }
            None => {}
        },
        _ => {}
    });
    match failure.take() {
        Some(detail) => Err(format!("the tag-free contraction: {detail}")),
        None => Ok(restored),
    }
}

/// The power of the tag `t` in a monomial of tags.
fn tag_power(monomial: &Atom, t: &Atom) -> i64 {
    let one = |v: AtomView<'_>| -> i64 {
        match v {
            _ if v == t.as_view() => 1,
            AtomView::Pow(p) => {
                let (b, e) = p.get_base_exp();
                if b == t.as_view() { i64::try_from(e).unwrap_or(0) } else { 0 }
            }
            _ => 0,
        }
    };
    match monomial.as_view() {
        AtomView::Mul(m) => m.iter().map(one).sum(),
        v => one(v),
    }
}
