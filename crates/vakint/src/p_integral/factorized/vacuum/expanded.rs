//! Taylor patterns of one numerator on the DIRECT vacuum kind: a value and an
//! [`Expansion`] (the closure kind's record of a caller-side Taylor step,
//! here in memory only).
//!
//! `expansion.numerator` (a polynomial in the scalar `tags`) replaces the
//! product of the value's factors at `expansion.locations`; the value is
//! `SUM_P SUM_{(b, c) in P.terms} c * N_b / PROD_e D_e^(power_e + P.raise_e)`,
//! `N_b` the coefficient of the tag monomial `blocks[b]` in the contracted
//! numerator. The numerator is contracted ONCE (Idenso, the options'
//! algebra), mapped to vakint's notation once and split by tag monomial; all
//! patterns go to ONE `Vakint::evaluate`. Every line of every pattern is
//! massive with the one mass (vakint's single-scale families); the massive
//! closure is not used here.
//!
//! The coefficients `c` are scalars mapped by the same step. They may hold
//! compact scalar products of the value's momenta, LOOP momenta included,
//! and are integrated with the block they multiply, as written: a Taylor
//! step of a line in an external momentum produces exactly such terms
//! (`1/((k+p)^2 - m^2) = 1/P - (2 k.p + p^2)/P^2 + ...` puts `k.p` into the
//! coefficient of the raised pattern), so they are accepted and belong to
//! the value `SUM c N_b / D`. A coefficient is a scalar of the value's
//! momenta, masses and constants (no open index).

use std::time::Instant;

use symbolica::atom::{Atom, AtomCore};

use super::super::{
    Expansion, FactorLocation, FactorizedError, FactorizedKind, FactorizedNumerator, Result,
};
use super::{
    SpectatorPolicy, VacuumBackend, VacuumOptions, VacuumValue, distributed_lorentz_monomials,
    error, map_to_vakint_vacuum_with, merge_equal_momenta, spectators, to_caller_notation,
    vacuum_backend, vacuum_lines, vacuum_topology_numbered, validate_vacuum_with,
};
use crate::symbols::S;
use crate::utils::vakint_macros::vk_symbol;
use crate::{Vakint, VakintSettings};

/// [`super::evaluate_factorized_vacuum_with`] of `value` with its Taylor
/// patterns `expansion` (module documentation). `options.streaming` is not
/// read (one contraction of the expansion's numerator).
pub fn evaluate_factorized_vacuum_expanded(
    vakint: &Vakint,
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    expansion: &Expansion,
    prefactor: &Atom,
    options: &VacuumOptions,
) -> Result<VacuumValue> {
    if value.kind != FactorizedKind::Direct {
        return Err(error(
            "an expansion on the vacuum entry needs the direct kind",
        ));
    }
    if super::super::is_marked(value) {
        super::super::check_master_modes(settings)?;
    }
    super::super::check_marked_entry(
        value,
        prefactor,
        vk_symbol!(&settings.epsilon_symbol),
        Some(settings.number_of_terms_in_epsilon_expansion),
    )?;
    super::super::check_entry_names(value, prefactor, settings)?;
    validate_vacuum_with(value, options.spectators)?;
    // the expansion's checks are the closure kind's; their refusals named for
    // this entry
    value.validate_expansion(expansion).map_err(|e| match e {
        FactorizedError::Closure { detail } => error(format!("expansion: {detail}")),
        other => other,
    })?;
    // the external vectors of the expansion's numerator and coefficients are
    // the value's too (vakint's `p(j)` are numbered from the vectors of the
    // factors): a carrier of the value with them in its first vertex factor,
    // for the notation steps only
    let mut census = expansion.numerator.clone();
    for pattern in &expansion.patterns {
        for (_, coefficient) in &pattern.terms {
            census += coefficient;
        }
    }
    let mut carrier = value.clone();
    if let Some(vertex) = carrier.vertices.first_mut() {
        vertex.factor = &vertex.factor + census;
    }
    let value_for_notation = &carrier;

    // the product with the located factors replaced by the expansion's numerator
    let located = |location: FactorLocation| expansion.locations.contains(&location);
    let mut network = Atom::num(1);
    for edge in &value.edges {
        if !located(FactorLocation::Edge(edge.id)) {
            network *= &edge.factor;
        }
    }
    for vertex in &value.vertices {
        if !located(FactorLocation::Vertex(vertex.id)) {
            network *= &vertex.factor;
        }
    }
    for insertion in &value.insertions {
        if !located(FactorLocation::Insertion(insertion.vertex)) {
            network *= &insertion.coefficient;
            network *= &insertion.factor;
        }
    }
    network *= &expansion.numerator;
    if let Some(projector) = &value.projector {
        network *= &projector.tensor;
    }
    let predicted_monomials = distributed_lorentz_monomials(network.as_view());

    // contract once, map once
    let started = Instant::now();
    let contracted = match &options.algebra {
        None => super::super::contract_with_idenso(&network, false)?,
        Some(algebra) => super::super::oracle::contract_with_idenso_settings(&network, algebra)?,
    };
    let contracted =
        spectators::embed_loop_momenta(value_for_notation, &contracted, options.algebra.as_ref())?;
    let contract_seconds = started.elapsed().as_secs_f64();
    let mapped = map_to_vakint_vacuum_with(value_for_notation, &contracted, options.spectators)?;

    // split by tag monomial
    let tags = expansion
        .tags
        .iter()
        .map(|t| Atom::var(*t))
        .collect::<Vec<_>>();
    let mut blocks = vec![Atom::Zero; expansion.blocks.len()];
    for (monomial, coefficient) in mapped.coefficient_list::<i16>(&tags) {
        if coefficient.is_zero() {
            continue;
        }
        match expansion.blocks.iter().position(|b| *b == monomial) {
            Some(b) => blocks[b] += coefficient,
            None => {
                return Err(error(format!(
                    "expansion: the contracted numerator has the tag monomial {monomial}, which is no block"
                )));
            }
        }
    }

    // every pattern on its own raised lines, all in one integrand
    let mut integrand = Atom::Zero;
    for (n, pattern) in expansion.patterns.iter().enumerate() {
        let mut raised = value.clone();
        for edge in &mut raised.edges {
            if let Some(r) = pattern.raise.get(&edge.id) {
                edge.power += r;
            }
        }
        let lines = vacuum_lines(&raised);
        if !matches!(
            vacuum_backend(&lines, value.loops())?,
            VacuumBackend::Family
        ) {
            return Err(error(format!(
                "expansion pattern {n}: not every line massive with the one mass (the patterns of the vacuum entry use vakint's families only)"
            )));
        }
        let mut numerator = Atom::Zero;
        for (b, coefficient) in &pattern.terms {
            let coefficient =
                map_to_vakint_vacuum_with(value_for_notation, coefficient, options.spectators)?;
            numerator += coefficient * &blocks[*b];
        }
        integrand += numerator
            * S.topo
                .call(vacuum_topology_numbered(&merge_equal_momenta(&lines)));
    }
    let mut shield = spectators::Shield::default();
    let integrand = match options.spectators {
        SpectatorPolicy::Refuse => integrand,
        SpectatorPolicy::Opaque => shield.apply(value_for_notation, &integrand),
    };
    let epsilon = Atom::var(vk_symbol!(&settings.epsilon_symbol));
    let input = (prefactor * integrand)
        .replace(Atom::var(value.dimension))
        .with(Atom::num(4) - Atom::num(2) * epsilon);

    let started = Instant::now();
    let vakint_value = vakint
        .evaluate(settings, input.as_view())
        .map_err(|e| error(e.to_string()))?;
    let evaluate_seconds = started.elapsed().as_secs_f64();
    let vakint_value = shield.restore(&vakint_value);
    let mut caller = to_caller_notation(value_for_notation, &vakint_value);
    if options.spectators == SpectatorPolicy::Opaque && spectators::has_open_words(&caller) {
        let algebra = options
            .algebra
            .clone()
            .unwrap_or_else(|| super::super::oracle::default_algebra(false));
        caller = spectators::finish_open_words(
            value_for_notation,
            &caller,
            vk_symbol!(&settings.epsilon_symbol),
            &algebra,
        )?;
    }
    super::super::backstop::check_result(value, prefactor, settings, &caller, true)?;
    super::super::backstop::check_result(value, prefactor, settings, &vakint_value, true)?;
    Ok(VacuumValue {
        value: caller,
        vakint_value,
        input,
        backend: VacuumBackend::Family,
        predicted_monomials,
        pieces: 0,
        contract_seconds,
        evaluate_seconds,
    })
}
