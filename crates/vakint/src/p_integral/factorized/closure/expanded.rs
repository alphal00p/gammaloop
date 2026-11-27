//! A PRE-EXPANDED closure record ([`super::super::Expansion`], lane-taylor
//! DESIGN.md §1): R* has done the Taylor step and the mass rearrangement on
//! the uncontracted factors and states numerator blocks (sums of factorised
//! products) and denominator patterns (raised powers, each with the blocks it
//! multiplies and their scalar coefficients). Here: every block is contracted
//! ONCE (idenso, with the projector), mapped and split into q-structures ×
//! loop scalars (step 2 of the module header); per pattern the structures are
//! multiplied by the pattern's coefficients and tensor-reduced (step 4,
//! memoised); all patterns form ONE [`RemainderBoundary`] (step 5). No λ, no
//! grade, no denominator series, no mass substitution.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::time::Instant;

use symbolica::atom::{Atom, AtomCore};

use super::super::{ClosureSpec, Expansion, FactorLocation, FactorizedKind, FactorizedNumerator, Result};
use super::{
    Prepared, VacuumBackend, VacuumLine, closure_inputs, graded_split, internal, lambda_symbol,
    map_to_vakint_vacuum, mapping_view, marked_lines, marker_survivors, placeholder, routed_factor,
    tadpole, vacuum_lines, vacuum_topology,
};
use crate::p_integral::{BoundaryPattern, RemainderBoundary};
use crate::symbols::S;
use crate::{Vakint, VakintSettings};

/// The record's own factor at every location, routed (markers replaced).
fn base_factors(value: &FactorizedNumerator, spec: &ClosureSpec) -> Result<BTreeMap<FactorLocation, Atom>> {
    let lambda = lambda_symbol();
    let one = Atom::num(1);
    let mut out = BTreeMap::new();
    let mut put = |location: FactorLocation, factor: &Atom| -> Result<()> {
        let factor = marked_lines(value, factor, spec.edge, false)?;
        out.insert(location, routed_factor(value, &factor, &one, lambda, None));
        Ok(())
    };
    for edge in &value.edges {
        put(FactorLocation::Edge(edge.id), &edge.factor)?;
    }
    for vertex in &value.vertices {
        put(FactorLocation::Vertex(vertex.id), &vertex.factor)?;
    }
    for insertion in &value.insertions {
        put(
            FactorLocation::Insertion(insertion.vertex),
            &(&insertion.coefficient * &insertion.factor),
        )?;
    }
    Ok(out)
}

/// Steps 1-5 for a pre-expanded record (`spec.expansion`); the caller's
/// prefactor, `(p²)^p2_power`, `D` and `4 − 2ε` as in [`super::prepare`].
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
) -> Result<Prepared> {
    let lambda = lambda_symbol();
    let loops = value.loops();
    let started = Instant::now();
    let base = base_factors(value, spec)?;
    let one = Atom::num(1);
    let projector = match &value.projector {
        Some(projector) => routed_factor(value, &projector.tensor, &one, lambda, None),
        None => Atom::num(1),
    };
    let view = mapping_view(value)?;
    // step 1: every block contracted once (only the blocks a pattern uses)
    let used = expansion
        .patterns
        .iter()
        .flat_map(|p| p.terms.iter().map(|(b, _)| *b))
        .collect::<BTreeSet<_>>();
    let mut scalars = BTreeMap::<usize, Atom>::new();
    let mut contractions = 0;
    for b in &used {
        let block = &expansion.blocks[*b];
        let mut network = Atom::Zero;
        for term in &block.terms {
            let mut product = term.coefficient.clone();
            let mut pieces = term.pieces.iter().peekable();
            for (location, factor) in &base {
                match pieces.peek() {
                    Some((at, piece)) if at == location => {
                        let piece = marked_lines(value, piece, spec.edge, false)?;
                        product *= routed_factor(value, &piece, &one, lambda, None);
                        pieces.next();
                    }
                    _ => product *= factor,
                }
            }
            network += product;
        }
        if network.is_zero() {
            continue;
        }
        let network = &projector * network;
        contractions += 1;
        let contracted = super::super::oracle::contract_with_idenso_unexpanded(&network, false)?;
        let scalar = map_to_vakint_vacuum(&view, &contracted)?;
        if !scalar.is_zero() {
            scalars.insert(*b, scalar);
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
        let mut prepared =
            super::tree::prepare_expanded(&scalar.expand(), lambda, prefactor, p2, d, in_epsilon, contract_seconds)?;
        prepared.idenso_calls = contractions;
        return Ok(prepared);
    }
    // step 2: per block the q-structures and their loop scalars
    let mut split = Vec::<(Atom, usize, Atom)>::new();
    for (b, scalar) in &scalars {
        for (structure, _, loop_scalar) in graded_split(scalar, lambda, 0) {
            split.push((structure, *b, loop_scalar));
        }
    }
    // every block's contracted network vanished before a pattern was formed
    // (astra-impl-9 finding 3: no topology is known for a witness)
    if split.is_empty() {
        return Ok(Prepared {
            boundary: None,
            tree: None,
            tensors: Vec::new(),
            blocks: 0,
            reduced_monomials: 0,
            contract_seconds,
            split_seconds: started.elapsed().as_secs_f64(),
            tensor_seconds: 0.0,
            idenso_calls: contractions,
            survivors: BTreeMap::new(),
            zero_boundary: None,
            vanished: true,
        });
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
    let mut tensor_index = BTreeMap::<Atom, usize>::new();
    let mut tensors = Vec::<(Atom, Atom)>::new();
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
    // patterns with a block coefficient whose every reduced coefficient
    // vanished: one zero term each, the precision witness of a truncated
    // record (astra-impl-9 finding 3, as in super::prepare)
    let mut zero_patterns = Vec::new();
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
        let mut has_coefficient = false;
        for (index, (structure, b, _)) in split.iter().enumerate() {
            let Some(c) = coefficients.get(&(n, *b)) else { continue };
            has_coefficient |= !c.is_zero();
            let small = (structure * c).expand();
            let mut coefficient = Atom::Zero;
            for (monomial, _, number) in graded_split(&small, lambda, 0) {
                for (tensor, reduced) in reduce(&monomial)? {
                    let slot = match tensor_index.get(&tensor) {
                        Some(i) => *i,
                        None => {
                            let i = tensors.len();
                            tensor_index.insert(tensor.clone(), i);
                            tensors.push((placeholder(i), &tensor * p2));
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
            if has_coefficient {
                zero_patterns.push(BoundaryPattern {
                    topology: to_head(&cut.topology),
                    closure_power: cut.line.power,
                    terms: vec![(0, Atom::Zero)],
                });
            }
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
    let blocks = split
        .into_iter()
        .map(|(_, _, block)| block.replace(d.clone()).with(in_epsilon.clone()))
        .collect::<Vec<_>>();
    let zero_boundary = match (&routing, zero_patterns.is_empty()) {
        (Some(routing), false) => Some(
            RemainderBoundary::new(
                value.label.clone(),
                head.clone(),
                closing_mass.clone(),
                routing.clone(),
                blocks.clone(),
                zero_patterns,
            )
            .map_err(|e| internal("zero patterns", e))?,
        ),
        _ => None,
    };
    if boundary_patterns.is_empty() {
        return Ok(Prepared {
            boundary: None,
            tree: None,
            tensors,
            blocks: 0,
            reduced_monomials,
            contract_seconds,
            split_seconds,
            tensor_seconds,
            idenso_calls: contractions,
            survivors: marker_survivors(value),
            zero_boundary,
            vanished: false,
        });
    }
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
        blocks: blocks_used.len(),
        reduced_monomials,
        contract_seconds,
        split_seconds,
        tensor_seconds,
        idenso_calls: contractions,
        survivors: marker_survivors(value),
        zero_boundary,
        vanished: false,
    })
}
