use crate::model::{ParticleIdGammaLoopExt, PropagatorIdGammaLoopExt};
use std::borrow::Borrow;
use std::collections::BTreeSet;
use std::ops::Deref;

use eyre::{Result, ensure, eyre};
use itertools::Itertools;
use linnet::half_edge::involution::{EdgeData, EdgeIndex, EdgeVec, Flow, HedgePair};
use linnet::half_edge::subgraph::{
    BaseSubgraph, InternalSubGraph, ModifySubSet, SuBitGraph, SubGraphLike, SubSetLike, SubSetOps,
};
use linnet::half_edge::{HedgeGraph, NodeIndex};

use spenso::algebra::algebraic_traits::IsZero;
use spenso::algebra::complex::Complex;
use spenso::structure::concrete_index::ExpandedIndex;
// use petgraph::Direction::Outgoing;
use symbolica::atom::{Atom, AtomCore, AtomView, Indeterminate, Symbol};
use symbolica::evaluate::{FunctionMap, InliningPolicy};
use symbolica::id::Replacement;
use symbolica::transcendental::{coth, csch, sech, tanh};
use symbolica::{function, symbol};
use three_dimensional_reps::{MediumMode, ThermalDistributionCall, ThermalDistributionFactor};
use typed_index_collections::TiVec;

use crate::cff::generation::ShiftRewrite;
use crate::cff::surface::HsurfaceID;
use crate::integrands::process::param_builder::{
    FnMapEntry, ParamBuilderGraph, SplitPolarizations,
};
use crate::model::{Model, ParticleId, UFOSymbol, VertexRuleIdGammaLoopExt};
use crate::momentum::sample::{ExternalFourMomenta, ExternalIndex, LoopMomenta};
use crate::momentum::signature::{ExternalSignature, SignatureLike};
use crate::momentum::{PolDef, SignOrZero};
use crate::numerator::graph::ReversibleEdge;
use crate::numerator::ufo::UFO;
use crate::utils::{F, FloatLike, GS, external_energy_atom_from_index, ose_atom_from_index};
use crate::uv::uv_graph::UVE;

use super::edge::PossibleParticle;
use super::{
    Edge, Graph, HedgeData, LoopMomentumBasis, Vertex, get_cff_inverse_energy_product_impl,
};

pub trait FeynmanGraph {
    fn get_emr_vec_cache<T: FloatLike>(
        &self,
        loop_moms: &LoopMomenta<F<T>>,
        external_moms: &ExternalFourMomenta<F<T>>,
        lmb: &LoopMomentumBasis,
    ) -> Vec<F<T>>;

    fn num_virtual_edges(&self, subgraph: SuBitGraph) -> usize;
    fn is_incoming_to(&self, edge: EdgeIndex, vertex: NodeIndex) -> bool;
    // fn denominator(&self, edge: EdgeIndex) -> (Atom, Atom);
    // fn get_local_edge_position(
    //     &self,
    //     node_id: NodeIndex,
    //     edge_id: EdgeIndex,
    //     skip_one: bool,
    // ) -> usize;
    fn add_signs_to_edges(&self, node_id: NodeIndex) -> Vec<isize>;
    fn get_cff_inverse_energy_product(&self) -> Atom;
    fn get_loop_number(&self) -> usize;
    fn get_real_mass_vector<T: FloatLike>(&self, model: &Model) -> EdgeVec<F<T>>;
    fn get_external_masses<T: FloatLike>(&self, model: &Model) -> TiVec<ExternalIndex, F<T>>;
    fn get_energy_cache<T: FloatLike>(
        &self,
        model: &Model,

        loop_moms: &LoopMomenta<F<T>>,
        external_moms: &ExternalFourMomenta<F<T>>,
        lmb: &LoopMomentumBasis,
    ) -> EdgeVec<F<T>>;
    fn get_esurface_canonization(&self, lmb: &LoopMomentumBasis) -> Option<ShiftRewrite>;
    fn external_in_or_out_signature(&self) -> ExternalSignature;

    fn get_external_partcles(&self) -> Vec<ParticleId>;
    fn get_external_signature(&self) -> SignatureLike<ExternalIndex>;
    fn get_energy_atoms(&self) -> Vec<Atom>;
    // fn get_external_energy_atoms(&self) -> Vec<Atom>;
    // fn explicit_ose_atom(&self, edge: EdgeIndex) -> Atom;
    // fn get_ose_replacements(&self) -> Vec<Replacement>;
    fn expected_scale(&self, e_cm: F<f64>, model: &Model) -> F<f64>;
    fn dummy_list(&self) -> Vec<EdgeIndex>;
    fn no_dummy(&self) -> SuBitGraph;
}

/// The on-shell energies of a graph's softest internal massless lines at a
/// point ([`Graph::soft_line_energies`]).
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct SoftLineEnergies<E> {
    /// The softest line with a static Matsubara mode, a boson without a
    /// chemical potential. Its occupation grows like `T/E` as the energy
    /// vanishes, which a zero-mode subtraction cancels.
    pub(crate) zero_mode: E,
    /// The softest line of any species, at most `zero_mode`.
    pub(crate) massless: E,
}

impl<T: FloatLike> SoftLineEnergies<F<T>> {
    /// The softer of each pair of energies, as over the rows of one point.
    pub(crate) fn min(self, other: Self) -> Self {
        Self {
            zero_mode: self.zero_mode.min(other.zero_mode),
            massless: self.massless.min(other.massless),
        }
    }

    /// The energies rounded to double precision.
    pub(crate) fn into_ff64(self) -> SoftLineEnergies<F<f64>> {
        SoftLineEnergies {
            zero_mode: self.zero_mode.into_ff64(),
            massless: self.massless.into_ff64(),
        }
    }
}

impl Graph {
    fn thermal_distribution_entry(
        edge: EdgeIndex,
        derivative_order: usize,
        medium_mode: MediumMode,
        contour: i64,
        body: &Atom,
    ) -> FnMapEntry {
        let orientation_sign = symbol!("orientation_sign");
        let thermal_energy = symbol!("thermal_energy");
        let lhs = ThermalDistributionCall::atom_at_energy(
            edge.0,
            derivative_order,
            Atom::num(i64::from(medium_mode.is_finite_temperature())),
            contour,
            orientation_sign,
            thermal_energy,
        );
        let AtomView::Fun(call) = lhs.as_view() else {
            unreachable!("thermal distribution builder returns a function");
        };
        // The four tags retain physical ownership; orientation and energy are arguments.
        let tags = call.iter().take(4).map(|arg| arg.to_owned()).collect();
        FnMapEntry {
            inlining: InliningPolicy::Always,
            is_alias: false,
            lhs,
            rhs: body
                .replace(symbol!("thermal_sign"))
                .with(Atom::num(contour))
                .replace(ose_atom_from_index(edge))
                .with(thermal_energy),
            args: vec![orientation_sign.into(), thermal_energy.into()],
            tags,
        }
    }

    /// Thermal functions are needed only after a process selects a medium.
    /// Replacing the mode also removes definitions from a previous generation.
    pub(crate) fn set_medium_mode(&mut self, medium_mode: MediumMode) -> eyre::Result<()> {
        if self.param_builder.medium_mode == medium_mode {
            return Ok(());
        }
        let mut entries = self.param_builder.reps.iter().filter(|entry| {
            !matches!(entry.lhs.as_view(), AtomView::Fun(f) if f.get_symbol() == GS.thermal_distribution)
        }).cloned().collect_vec();
        if medium_mode != MediumMode::Vacuum {
            let thermal_sign = symbol!("thermal_sign");
            let orientation_sign = symbol!("orientation_sign");
            let thermal_edges = self
                .iter_loop_edges()
                .map(|(_, edge, _)| edge)
                .collect_vec();
            let max_order = if medium_mode.is_finite_temperature() {
                // A common-pole cycle of n edges needs order n - 1. This graph-wide
                // bound also covers chains formed by UV contraction. Keep the
                // closed-form first two derivatives available for direct calls.
                thermal_edges.len().saturating_sub(1).max(2)
            } else {
                // Positive zero-temperature orders belong to Fermi-surface
                // extraction, including the vanishing derivatives of bosons and
                // of particles without a chemical potential.
                0
            };
            for edge in thermal_edges {
                let energy = Indeterminate::try_from(ose_atom_from_index(edge)).unwrap();
                let mut previous_body: Option<Atom> = None;
                for derivative_order in 0..=max_order {
                    let body = if derivative_order > 2 {
                        // Reuse the preceding order rather than recomputing the
                        // whole derivative chain for every registered order.
                        previous_body
                            .as_ref()
                            .expect("lower derivative orders were generated")
                            .derivative(&energy)
                            .expand()
                    } else {
                        self.explicit_thermal_distribution_atom(
                            &self.model,
                            edge,
                            derivative_order,
                            Atom::var(thermal_sign),
                            Atom::var(orientation_sign),
                            medium_mode,
                        )?
                    };
                    // The contour offset is a tag, so each body folds its vacuum
                    // weight symbolically and the s = -1 body is the bare occupation.
                    // As a runtime argument, evaluator optimization may add the
                    // constant to an exponentially small occupation before s.
                    // Keep all offsets available to direct distribution calls,
                    // including positive orders not emitted by CFF recursion.
                    for contour in [-1, 0, 1] {
                        entries.push(Self::thermal_distribution_entry(
                            edge,
                            derivative_order,
                            medium_mode,
                            contour,
                            &body,
                        ));
                    }
                    previous_body = Some(body);
                }
            }
        }
        let mut function_map = FunctionMap::new();
        for entry in &entries {
            entry
                .register(&mut function_map)
                .map_err(|error| eyre::eyre!(error))?;
        }
        self.param_builder.fn_map = function_map;
        self.param_builder.reps = entries;
        self.param_builder.medium_mode = medium_mode;
        Ok(())
    }

    /// The on-shell energies of the softest internal massless lines at the
    /// point given in this graph's loop momentum basis. `None` unless the
    /// integrand subtracts a zero mode ([`Graph::zero_mode_subtracted`]) in a
    /// finite-temperature medium, and without a line with a static Matsubara
    /// mode, a boson without a chemical potential: only the remainder of a
    /// zero-mode subtraction loses precision near such a soft line.
    pub(crate) fn soft_line_energies<T: FloatLike>(
        &self,
        loop_moms: &LoopMomenta<F<T>>,
        external_moms: &ExternalFourMomenta<F<T>>,
    ) -> Option<SoftLineEnergies<F<T>>> {
        if !self.zero_mode_subtracted || !self.param_builder.medium_mode.is_finite_temperature() {
            return None;
        }
        let energies = self
            .iter_loop_edges()
            .filter(|(_, _, edge)| !edge.data.is_massive(&self.model))
            .map(|(_, edge, data)| {
                let energy = self.loop_momentum_basis.edge_signatures[edge]
                    .compute_three_momentum_from_four(loop_moms, external_moms)
                    .norm();
                (energy, data.data.zero_mode(&self.model).is_ok())
            })
            .collect::<Vec<_>>();
        let zero_mode = energies
            .iter()
            .filter(|(_, has_zero_mode)| *has_zero_mode)
            .map(|(energy, _)| energy.clone())
            .reduce(F::min)?;
        let massless = energies
            .into_iter()
            .map(|(energy, _)| energy)
            .fold(zero_mode.clone(), F::min);
        Some(SoftLineEnergies {
            zero_mode,
            massless,
        })
    }

    /// Bind finite-temperature derivatives actually emitted by local Taylor operations.
    /// The caller includes retained scalar and numerator bodies without expanding them.
    pub(crate) fn ensure_thermal_distribution_calls<'a>(
        &mut self,
        expressions: impl IntoIterator<Item = &'a Atom>,
    ) -> Result<()> {
        let mode = self.param_builder.medium_mode;
        if !mode.is_finite_temperature() {
            // Positive zero-temperature orders belong to Fermi-surface extraction.
            return Ok(());
        }
        let edges = self
            .iter_loop_edges()
            .map(|(_, edge, _)| edge)
            .collect::<BTreeSet<_>>();
        let registered = self.param_builder.reps.iter().filter(|entry| {
            matches!(entry.lhs.as_view(), AtomView::Fun(call) if call.get_symbol() == GS.thermal_distribution)
        }).map(|entry| {
            let call = ThermalDistributionCall::try_from(entry.lhs.as_view())?;
            let contour = i64::try_from(call.thermal_sign.as_view())
                .map_err(|_| eyre!("registered thermal contour must be an integer"))?;
            Ok((call.edge, call.derivative_order, contour))
        }).collect::<Result<BTreeSet<_>>>()?;
        let mut required = BTreeSet::new();
        for expression in expressions {
            let mut error = None;
            expression.visitor(&mut |view| {
                if error.is_some() {
                    return false;
                }
                if let AtomView::Fun(call) = view
                    && call.get_symbol() == GS.thermal_distribution
                {
                    let parsed = (|| -> Result<_> {
                        let call = ThermalDistributionCall::try_from(view)?;
                        ensure!(
                            call.temperature_flag.is_one(),
                            "finite-temperature graph contains a nonthermal distribution: {view}"
                        );
                        ensure!(
                            edges.contains(&call.edge),
                            "thermal distribution refers to a non-loop edge: {view}"
                        );
                        let contour = i64::try_from(call.thermal_sign.as_view())
                            .map_err(|_| eyre!("thermal contour must be resolved in {view}"))?;
                        ensure!(
                            matches!(contour, -1..=1),
                            "invalid thermal contour in {view}"
                        );
                        Ok((call.edge, call.derivative_order, contour))
                    })();
                    match parsed {
                        Ok(key) if !registered.contains(&key) => {
                            required.insert(key);
                        }
                        Ok(_) => {}
                        Err(parse_error) => error = Some(parse_error),
                    }
                    return false;
                }
                true
            });
            if let Some(error) = error {
                return Err(error);
            }
        }
        for (edge, derivative_order, contour) in required {
            let body = self.explicit_thermal_distribution_atom(
                &self.model,
                edge,
                derivative_order,
                Atom::var(symbol!("thermal_sign")),
                Atom::var(symbol!("orientation_sign")),
                mode,
            )?;
            self.param_builder
                .add_function_entry(Self::thermal_distribution_entry(
                    edge,
                    derivative_order,
                    mode,
                    contour,
                    &body,
                ))
                .map_err(|error| eyre!(error))?;
        }
        Ok(())
    }

    /// Check the thermal domain after refreshing model parameter slots, including DOT mass overrides.
    /// Vacuum graphs do not consume temperature or chemical potentials.
    pub(crate) fn validate_medium_parameters(
        &self,
        model: &Model,
        inverse_temperature: f64,
    ) -> eyre::Result<()> {
        let parameters = &self.param_builder;
        let graph_model = &self.model;
        let mode = parameters.medium_mode;
        if mode == MediumMode::Vacuum {
            return Ok(());
        }
        if mode.is_finite_temperature()
            && (!inverse_temperature.is_finite() || inverse_temperature <= 0.0)
        {
            return Err(eyre::eyre!(
                "Thermal graph '{}' requires finite positive runtime.general.inverse_temperature; got {inverse_temperature}",
                self.name
            ));
        }
        for (_, edge_id, edge) in self.iter_loop_edges() {
            if edge.data.is_dummy {
                continue;
            }
            let chemical_potential = edge.data.chemical_potential_atom(graph_model);
            let mu_value = |potential: Option<&Atom>| -> eyre::Result<Complex<F<f64>>> {
                let mu = match potential {
                    Some(atom) => parameters
                        .pairs
                        .model_parameters
                        .params
                        .iter()
                        .zip(parameters.model_values())
                        .find_map(|(parameter, value)| (parameter == atom).then_some(*value))
                        .ok_or_else(|| {
                            eyre::eyre!(
                                "Thermal graph '{}' has no value for chemical potential {atom} on edge {edge_id}",
                                self.name
                            )
                        })?,
                    None => Complex::new_re(F(0.0)),
                };
                if !mu.im.is_zero() || !mu.re.0.is_finite() {
                    return Err(eyre::eyre!(
                        "Thermal graph '{}' requires a finite real chemical potential on edge {edge_id}; got {mu}",
                        self.name
                    ));
                }
                Ok(mu)
            };
            let mu = mu_value(chemical_potential.as_ref())?;
            // Reversing an edge conjugates its label and flips its orientation.
            // The occupation's E - sigma * mu must describe the same state.
            let particle = edge.data.particle();
            let is_self_antiparticle = particle.is_self_antiparticle(graph_model);
            let particle = particle.resolve(graph_model);
            if is_self_antiparticle {
                if !mu.re.is_zero() {
                    return Err(eyre!(
                        "Thermal graph '{}' requires zero chemical potential for self-conjugate particle '{}' on edge {edge_id}; got {mu}",
                        self.name,
                        particle.name
                    ));
                }
            } else {
                let antiparticle = PossibleParticle::from(particle.antiparticle);
                let anti_mu = mu_value(antiparticle.chemical_potential_atom(graph_model).as_ref())?;
                if anti_mu.re != -mu.re {
                    return Err(eyre!(
                        "Thermal graph '{}' requires opposite chemical potentials for particle '{}' and antiparticle '{}' on edge {edge_id}; got {mu} and {anti_mu}",
                        self.name,
                        particle.name,
                        graph_model.particle_by_id(particle.antiparticle)?.name
                    ));
                }
            }
            // Finite-temperature occupations and zero-temperature fermion steps,
            // including any Fermi surface they localize, need a real shell energy.
            let needs_real_mass = mode.is_finite_temperature() || chemical_potential.is_some();
            if edge.data.is_fermion(graph_model) && !needs_real_mass {
                continue;
            }
            let mass = match edge.data.mass_value::<f64>(model, parameters) {
                Some(mass) => mass,
                None if edge.data.mass_atom(graph_model).is_zero() => Complex::new_re(F(0.0)),
                None => {
                    return Err(eyre::eyre!(
                        "Thermal graph '{}' has no value for mass '{}' on edge {edge_id}",
                        self.name,
                        edge.data.mass_atom(graph_model)
                    ));
                }
            };
            if edge.data.is_fermion(graph_model) {
                if !mass.im.is_zero() || !mass.re.0.is_finite() {
                    return Err(eyre::eyre!(
                        "Thermal graph '{}' requires a finite real fermion mass for thermal occupations on edge {edge_id}; got {mass}",
                        self.name
                    ));
                }
                continue;
            }
            if !mass.im.is_zero() || !mass.re.0.is_finite() || mass.re.0 < 0.0 {
                return Err(eyre::eyre!(
                    "Thermal graph '{}' requires a finite nonnegative real boson mass on edge {edge_id}; got {mass}",
                    self.name
                ));
            }
            // Massless bosons at zero chemical potential retain their infrared endpoint.
            // Massive saturation would require condensate support, which is not implemented.
            if !(mass.re.is_zero() && mu.re.is_zero()) && mu.re.0.abs() >= mass.re.0 {
                return Err(eyre::eyre!(
                    "Thermal graph '{}' requires |mu| < m for bosons, except m = mu = 0; edge {edge_id} has mu = {} and m = {} (boson condensation is unsupported)",
                    self.name,
                    mu.re,
                    mass.re
                ));
            }
        }
        Ok(())
    }

    /// Reject mixed-sign denominator surfaces that vanish for every loop momentum,
    /// since they divide by zero at every sample. Generation replaces coinciding poles
    /// by derivatives only for edges sharing a mass parameter and momentum routing, so
    /// distinct mass parameters with equal values up to sign, or exceptional external
    /// momenta, leave such a surface behind. Check after refreshing model parameter slots.
    pub(crate) fn validate_denominator_hsurfaces(
        &self,
        model: &Model,
        externals: &ExternalFourMomenta<F<f64>>,
        denominators: &[HsurfaceID],
    ) -> eyre::Result<()> {
        let masses = self.new_edgevec(|edge, _, _| {
            edge.mass_value::<f64>(model, &self.param_builder)
                .or_else(|| {
                    edge.mass_atom(model)
                        .is_zero()
                        .then(|| Complex::new_re(F(0.0)))
                })
        });
        for &id in denominators {
            let surface = &self.surface_cache.hsurface_cache[id];
            if !surface.vanishes_identically(&self.loop_momentum_basis, &masses, externals)? {
                continue;
            }
            let edges = surface
                .positive_energies
                .iter()
                .chain(&surface.negative_energies)
                .map(|&edge| match masses[edge] {
                    Some(mass) => format!("{edge}: {} = {mass}", self[edge].mass_atom(model)),
                    None => format!("{edge}: {}", self[edge].mass_atom(model)),
                })
                .join(", ");
            return Err(eyre::eyre!(
                "Graph '{}' divides by the surface {} ({edges}), which vanishes for every loop momentum at the current masses and external momenta: its on-shell energies cancel between edges of equal mass and spatial momentum up to sign, and its external energy shift is zero. Generation replaces such coinciding poles by derivatives only for edges sharing a mass parameter and momentum routing; give these edges distinct squared masses or external momenta, or regenerate with a shared mass parameter.",
                self.name,
                surface.to_atom(&[])
            ));
        }
        Ok(())
    }

    /// LU uses real on-shell energies and stable-particle cuts; width metadata alone
    /// does not turn a real mass into a complex-mass-scheme propagator.
    /// Used UFO denominators must agree with the standard pole reconstructed from the mass.
    pub(crate) fn validate_real_masses(&self, model: &Model) -> eyre::Result<()> {
        // DOT mass expressions use evaluator slots, which may predate a model update.
        let mut parameters = self.param_builder.clone();
        parameters.update_model_values(model)?;
        for (pair, edge_id, edge) in self.iter_edges() {
            if let Some(mass) = edge.data.mass_value::<f64>(model, &parameters)
                && !mass.im.is_zero()
            {
                return Err(eyre::eyre!(
                    "Cross-section graph '{}' has unsupported complex mass '{}' = {} on edge {}. LU requires real masses; the complex-mass scheme and finite-width propagators are not supported.",
                    self.name,
                    edge.data.mass_atom(model),
                    mass,
                    edge_id
                ));
            }
            if matches!(pair, HedgePair::Paired { .. }) {
                let particle = edge.data.particle().resolve(model);
                // A conjugate's template is accepted as is: the standard pole is even in p.
                let Some((propagator, _)) = model.particle_propagator(particle)? else {
                    return Err(eyre::eyre!(
                        "Cross-section graph '{}' has no propagator for particle '{}' or its antiparticle on edge {}.",
                        self.name,
                        particle.name,
                        edge_id
                    ));
                };
                let propagator = propagator.resolve(model);
                let momentum = function!(UFO.momentum, 1);
                let expected = momentum.pow(2) - particle.symbolic_mass(model).pow(2);
                // Normalize only the model denominator, never the graph numerator.
                // DOT mass overrides replace the declared pole after this compatibility check.
                let difference = (propagator
                    .denominator
                    .replace(function!(UFO.momentum, function!(UFO.idx, 1, 1)))
                    .with(momentum)
                    - &expected)
                    .replace(UFOSymbol::zero().0)
                    .with(Atom::Zero);
                if !difference.expand().is_zero() {
                    return Err(eyre::eyre!(
                        "Cross-section graph '{}' has unsupported propagator denominator '{}' for particle '{}' on edge {}. LU reconstructs the standard real pole '{}'; custom denominators, including explicit finite-width terms, are not supported.",
                        self.name,
                        propagator.denominator,
                        particle.name,
                        edge_id,
                        expected
                    ));
                }
            }
        }
        Ok(())
    }
}

impl Deref for Graph {
    type Target = HedgeGraph<Edge, Vertex, HedgeData>;

    fn deref(&self) -> &Self::Target {
        &self.underlying
    }
}

impl SplitPolarizations for Graph {
    fn polarizations(&self) -> Vec<Atom> {
        self.polarizations.iter().map(|a| a.1.clone()).collect()
    }
}

impl<'a, V, E: UVE> SplitPolarizations
    for (&'a Vec<(PolDef, Atom)>, &'a HedgeGraph<E, V, HedgeData>)
{
    fn polarizations(&self) -> Vec<Atom> {
        self.0.iter().map(|a| a.1.clone()).collect()
    }
}

impl<'a, V, E: UVE> ParamBuilderGraph for (&'a Vec<(PolDef, Atom)>, &'a HedgeGraph<E, V, HedgeData>)
where
    for<'b> EdgeData<&'b E>: ReversibleEdge,
{
    fn iter_edge_ids(&self) -> impl Iterator<Item = EdgeIndex> + '_ {
        self.1.iter_edge_ids()
    }

    fn get_external_energy_atoms(&self) -> Vec<Atom> {
        self.1.get_external_energy_atoms()
    }

    fn get_ose_replacements(&self, model: &Model) -> Vec<Replacement> {
        self.1.get_ose_replacements(model)
    }

    fn explicit_ose_atom(&self, edge: EdgeIndex, model: &Model) -> Atom {
        self.1.explicit_ose_atom(edge, model)
    }

    fn explicit_thermal_distribution_atom(
        &self,
        model: &Model,
        edge: EdgeIndex,
        derivative_order: usize,
        thermal_sign: Atom,
        orientation_sign: Atom,
        limit: MediumMode,
    ) -> eyre::Result<Atom> {
        self.1.explicit_thermal_distribution_atom(
            model,
            edge,
            derivative_order,
            thermal_sign,
            orientation_sign,
            limit,
        )
    }

    fn zero_mode_distribution_laurent(
        &self,
        model: &Model,
        edge: EdgeIndex,
        derivative_order: usize,
        thermal_sign: Atom,
        energy: Symbol,
        relative_order: usize,
    ) -> Result<Atom> {
        self.1.zero_mode_distribution_laurent(
            model,
            edge,
            derivative_order,
            thermal_sign,
            energy,
            relative_order,
        )
    }

    fn loop_mom_params(&self, lmb: &LoopMomentumBasis) -> Vec<Atom> {
        lmb.loop_edges
            .iter()
            .flat_map(|edge_id| {
                vec![
                    GS.emr_mom(*edge_id, Atom::from(ExpandedIndex::from_iter([1]))),
                    GS.emr_mom(*edge_id, Atom::from(ExpandedIndex::from_iter([2]))),
                    GS.emr_mom(*edge_id, Atom::from(ExpandedIndex::from_iter([3]))),
                ]
            })
            .collect()
    }

    fn external_spatial_params(&self) -> Vec<Atom> {
        self.1.external_spatial_params()
    }
}

impl<V, E: UVE> ParamBuilderGraph for HedgeGraph<E, V, HedgeData>
where
    for<'a> EdgeData<&'a E>: ReversibleEdge,
{
    fn iter_edge_ids(&self) -> impl Iterator<Item = EdgeIndex> + '_ {
        self.iter_edges().map(|(_, e, _)| e)
    }

    fn get_external_energy_atoms(&self) -> Vec<Atom> {
        let external_filter: SuBitGraph = self.external_filter();

        external_filter
            .included_iter()
            .map(|hedge| external_energy_atom_from_index(self[&hedge]))
            .collect()
    }

    fn explicit_ose_atom(&self, edge: EdgeIndex, model: &Model) -> Atom {
        let mass = self[edge].mass_atom(model);
        let mass2 = &mass * &mass;

        // println!("{}", mass2);

        let dot = GS.emr_mom(edge, Atom::from(ExpandedIndex::from_iter([1])))
            * GS.emr_mom(edge, Atom::from(ExpandedIndex::from_iter([1])))
            + GS.emr_mom(edge, Atom::from(ExpandedIndex::from_iter([2])))
                * GS.emr_mom(edge, Atom::from(ExpandedIndex::from_iter([2])))
            + GS.emr_mom(edge, Atom::from(ExpandedIndex::from_iter([3])))
                * GS.emr_mom(edge, Atom::from(ExpandedIndex::from_iter([3])));

        (dot + mass2).sqrt()
    }

    fn explicit_thermal_distribution_atom(
        &self,
        model: &Model,
        edge: EdgeIndex,
        derivative_order: usize,
        thermal_sign: Atom,
        orientation_sign: Atom,
        limit: MediumMode,
    ) -> eyre::Result<Atom> {
        if limit == MediumMode::Vacuum {
            return Ok(ThermalDistributionFactor::vacuum_atom(
                derivative_order,
                thermal_sign,
            ));
        }
        let chemical_potential = self[edge].chemical_potential_atom(model);
        let shifted_ose = match &chemical_potential {
            Some(mu) => ose_atom_from_index(edge) - &orientation_sign * mu,
            None => ose_atom_from_index(edge),
        };
        match limit {
            MediumMode::ThermodynamicEquilibrium => {
                let beta = Atom::var(GS.inverse_temperature);
                let arg = beta.clone() * shifted_ose / Atom::num(2);
                match (self[edge].is_fermion(model), derivative_order) {
                    (is_fermion, 0) => {
                        // Order zero is (1 + s)/2 - n_F or (1 + s)/2 + n_B. Factoring
                        // exp(-(a + |a|)) out of n_F = 1/(exp(2a) + 1) and
                        // n_B = 1/(exp(2a) - 1) leaves nonpositive exponents and a
                        // remainder free of cancellation, so exponentially small
                        // occupations are not lost in s + tanh(a) once tanh(a) rounds
                        // to one. coth keeps n_B accurate in the soft limit.
                        let abs_arg = arg.abs();
                        let tail = (-(&arg + &abs_arg)).exp();
                        let occupation = if is_fermion {
                            -tail / (Atom::one() + (Atom::num(-2) * &abs_arg).exp())
                        } else {
                            tail * (&arg / &abs_arg + coth().call_args([&arg])) / Atom::num(2)
                        };
                        Ok((thermal_sign + Atom::one()) / Atom::num(2) + occupation)
                    }
                    (true, 1) => Ok(beta * sech().call_args([arg]).pow(2) / Atom::num(4)),
                    (false, 1) => Ok(-beta * csch().call_args([arg]).pow(2) / Atom::num(4)),
                    (true, 2) => Ok(-beta.pow(2)
                        * sech().call_args([&arg]).pow(2)
                        * tanh().call_args([arg])
                        / Atom::num(4)),
                    (false, 2) => Ok(beta.pow(2)
                        * csch().call_args([&arg]).pow(2)
                        * coth().call_args([arg])
                        / Atom::num(4)),
                    (_, _) => {
                        let energy = Indeterminate::try_from(ose_atom_from_index(edge)).unwrap();
                        let mut body = self.explicit_thermal_distribution_atom(
                            model,
                            edge,
                            2,
                            thermal_sign,
                            orientation_sign,
                            limit,
                        )?;
                        for _ in 2..derivative_order {
                            body = body.derivative(&energy).expand();
                        }
                        Ok(body)
                    }
                }
            }
            MediumMode::ZeroTemperatureEquilibrium => {
                match (chemical_potential, derivative_order) {
                    // The contour offset may be zero for a symmetric terminal;
                    // its physical orientation still fixes E - sigma*mu.
                    (Some(_), 0) => Ok(
                        (thermal_sign + Atom::one()) / Atom::num(2) - GS.heaviside(-shifted_ose)
                    ),
                    (None, _) => Ok(ThermalDistributionFactor::vacuum_atom(
                        derivative_order,
                        thermal_sign,
                    )),
                    // Zero-temperature derivatives are distributions, consumed by
                    // production Fermi-surface localization rather than a pointwise map.
                    _ => Err(eyre::eyre!(
                        "Thermal distribution for edge {edge}, derivative order {derivative_order}, \
                         and limit {limit:?} has no pointwise body; zero-temperature derivatives \
                         require Fermi-surface localization"
                    )),
                }
            }
            MediumMode::Vacuum => unreachable!("vacuum handled before medium parameters"),
        }
    }

    fn zero_mode_distribution_laurent(
        &self,
        model: &Model,
        edge: EdgeIndex,
        derivative_order: usize,
        thermal_sign: Atom,
        energy: Symbol,
        relative_order: usize,
    ) -> Result<Atom> {
        self[edge]
            .zero_mode(model)
            .map_err(|reason| eyre!("edge {edge} {reason}"))?;
        // Never expand the order-zero equilibrium body: its abs and exp
        // factorization is not analytic at x = 0. Keep the orders of
        // coth(beta x/2)/2 that survive d derivatives, through x^(r-d-1).
        let depth = i64::try_from(relative_order)? - 1;
        let argument = Atom::var(GS.inverse_temperature) * Atom::var(energy) / Atom::num(2);
        let half_coth = coth().call_args([argument]) / Atom::num(2);
        let mut laurent = half_coth.series(energy, Atom::Zero, depth)?.to_atom();
        // The contour offset s/2 is the x^0 term of the order-zero body and
        // the only one that does not survive a derivative.
        if derivative_order == 0 && relative_order > 0 {
            laurent += thermal_sign / Atom::num(2);
        }
        for _ in 0..derivative_order {
            laurent = laurent.derivative(energy);
        }
        Ok(laurent.expand())
    }

    fn loop_mom_params(&self, lmb: &LoopMomentumBasis) -> Vec<Atom> {
        lmb.loop_edges
            .iter()
            .flat_map(|edge_id| {
                vec![
                    GS.emr_mom(*edge_id, Atom::from(ExpandedIndex::from_iter([1]))),
                    GS.emr_mom(*edge_id, Atom::from(ExpandedIndex::from_iter([2]))),
                    GS.emr_mom(*edge_id, Atom::from(ExpandedIndex::from_iter([3]))),
                ]
            })
            .collect()
    }

    fn external_spatial_params(&self) -> Vec<Atom> {
        let external_filter: SuBitGraph = self.external_filter();

        external_filter
            .included_iter()
            .flat_map(|hedge| {
                let edge_id = self[&hedge];
                vec![
                    GS.emr_mom(edge_id, Atom::from(ExpandedIndex::from_iter([1]))),
                    GS.emr_mom(edge_id, Atom::from(ExpandedIndex::from_iter([2]))),
                    GS.emr_mom(edge_id, Atom::from(ExpandedIndex::from_iter([3]))),
                ]
            })
            .collect()
    }

    fn get_ose_replacements(&self, model: &Model) -> Vec<Replacement> {
        self.iter_edges()
            .filter(|(pair, _, _)| matches!(pair, HedgePair::Paired { .. }))
            .map(|(_, edge_id, _)| {
                let ose_atom = ose_atom_from_index(edge_id);
                let explicit = self.explicit_ose_atom(edge_id, model);
                Replacement::new(ose_atom.to_pattern(), explicit.to_pattern())
            })
            .collect()
    }
}

impl ParamBuilderGraph for Graph {
    // fn polarizations(&self) -> Vec<Atom> {
    //     self.polarizations.iter().map(|a| a.1.clone()).collect()
    // }

    fn iter_edge_ids(&self) -> impl Iterator<Item = EdgeIndex> + '_ {
        self.underlying.iter_edge_ids()
    }

    fn get_external_energy_atoms(&self) -> Vec<Atom> {
        self.external_momentum_edge_order()
            .into_iter()
            .map(external_energy_atom_from_index)
            .collect()
    }

    fn get_ose_replacements(&self, model: &Model) -> Vec<Replacement> {
        if self.initial_state_cut.nedges(&self.underlying) == 0 {
            self.underlying.get_ose_replacements(model)
        } else {
            let underlying_without_is_cut = self
                .underlying
                .full_filter()
                .subtract(&self.initial_state_cut.left)
                .subtract(&self.initial_state_cut.right);

            self.underlying
                .iter_edges_of(&underlying_without_is_cut)
                .map(|(_, edge_id, _)| {
                    let ose_atom = ose_atom_from_index(edge_id);
                    let explicit = self.underlying.explicit_ose_atom(edge_id, model);
                    Replacement::new(ose_atom.to_pattern(), explicit.to_pattern())
                })
                .collect()
        }
    }

    fn explicit_ose_atom(&self, edge: EdgeIndex, model: &Model) -> Atom {
        self.underlying.explicit_ose_atom(edge, model)
    }

    fn explicit_thermal_distribution_atom(
        &self,
        model: &Model,
        edge: EdgeIndex,
        derivative_order: usize,
        thermal_sign: Atom,
        orientation_sign: Atom,
        limit: MediumMode,
    ) -> eyre::Result<Atom> {
        self.underlying.explicit_thermal_distribution_atom(
            model,
            edge,
            derivative_order,
            thermal_sign,
            orientation_sign,
            limit,
        )
    }

    fn zero_mode_distribution_laurent(
        &self,
        model: &Model,
        edge: EdgeIndex,
        derivative_order: usize,
        thermal_sign: Atom,
        energy: Symbol,
        relative_order: usize,
    ) -> Result<Atom> {
        self.underlying.zero_mode_distribution_laurent(
            model,
            edge,
            derivative_order,
            thermal_sign,
            energy,
            relative_order,
        )
    }

    #[allow(unused_variables)]
    fn loop_mom_params(&self, lmb: &LoopMomentumBasis) -> Vec<Atom> {
        self.loop_momentum_basis
            .loop_edges
            .iter()
            .flat_map(|edge_id| {
                vec![
                    GS.emr_mom(*edge_id, Atom::from(ExpandedIndex::from_iter([1]))),
                    GS.emr_mom(*edge_id, Atom::from(ExpandedIndex::from_iter([2]))),
                    GS.emr_mom(*edge_id, Atom::from(ExpandedIndex::from_iter([3]))),
                ]
            })
            .collect()
    }

    fn external_spatial_params(&self) -> Vec<Atom> {
        self.external_momentum_edge_order()
            .into_iter()
            .flat_map(|edge_id| {
                vec![
                    GS.emr_mom(edge_id, Atom::from(ExpandedIndex::from_iter([1]))),
                    GS.emr_mom(edge_id, Atom::from(ExpandedIndex::from_iter([2]))),
                    GS.emr_mom(edge_id, Atom::from(ExpandedIndex::from_iter([3]))),
                ]
            })
            .collect()
    }
}

// impl FeynmanGraph for Graph {
//     fn add_signs_to_edges(&self, node_id: NodeIndex) -> Vec<isize> {
//         self.underlying.add_signs_to_edges(node_id)
//     }

//     fn dummy_list(&self) -> Vec<EdgeIndex> {
//         self.underlying.dummy_list()
//     }

//     fn expected_scale(&self, e_cm: F<f64>, model: &Model) -> F<f64> {
//         self.underlying.expected_scale(e_cm, model)
//     }

//     // fn explicit_ose_atom(&self, edge: EdgeIndex) -> Atom {
//     //     self.underlying.explicit_ose_atom(edge)
//     // }

//     fn external_in_or_out_signature(&self) -> ExternalSignature {
//         self.underlying.external_in_or_out_signature()
//     }

//     fn get_cff_inverse_energy_product(&self) -> Atom {
//         self.underlying.get_cff_inverse_energy_product()
//     }

//     fn get_emr_vec_cache<T: FloatLike>(
//         &self,
//         loop_moms: &LoopMomenta<F<T>>,
//         external_moms: &ExternalFourMomenta<F<T>>,
//         lmb: &LoopMomentumBasis,
//     ) -> Vec<F<T>> {
//         self.underlying
//             .get_emr_vec_cache(loop_moms, external_moms, lmb)
//     }

//     fn get_energy_atoms(&self) -> Vec<Atom> {
//         self.underlying.get_energy_atoms()
//     }

//     fn get_energy_cache<T: FloatLike>(
//         &self,
//         model: &Model,
//         paramb: &ParamBuilder,
//         loop_moms: &LoopMomenta<F<T>>,
//         external_moms: &ExternalFourMomenta<F<T>>,
//         lmb: &LoopMomentumBasis,
//     ) -> EdgeVec<F<T>> {
//         self.underlying
//             .get_energy_cache(model, paramb, loop_moms, external_moms, lmb)
//     }

//     fn get_esurface_canonization(&self, lmb: &LoopMomentumBasis) -> Option<ShiftRewrite> {
//         self.underlying.get_esurface_canonization(lmb)
//     }

//     // fn get_external_energy_atoms(&self) -> Vec<Atom> {
//     //     self.underlying.get_external_energy_atoms()
//     // }

//     fn get_external_partcles(&self) -> Vec<ParticleId> {
//         self.underlying.get_external_partcles()
//     }

//     fn get_external_signature(&self) -> SignatureLike<ExternalIndex> {
//         self.underlying.get_external_signature()
//     }

//     // fn get_local_edge_position(
//     //     &self,
//     //     node_id: NodeIndex,
//     //     edge_id: EdgeIndex,
//     //     skip_one: bool,
//     // ) -> usize {
//     //     self.underlying
//     //         .get_local_edge_position(node_id, edge_id, skip_one)
//     // }

//     fn get_loop_number(&self) -> usize {
//         self.underlying.get_loop_number()
//     }

//     fn get_real_mass_vector<T: FloatLike>(
//         &self,
//         model: &Model,
//         paramb: &ParamBuilder,
//     ) -> EdgeVec<F<T>> {
//         self.underlying.get_real_mass_vector(model, paramb)
//     }
//     fn is_incoming_to(&self, edge: EdgeIndex, vertex: NodeIndex) -> bool {
//         self.underlying.is_incoming_to(edge, vertex)
//     }

//     fn no_dummy(&self) -> SuBitGraph {
//         self.underlying.no_dummy()
//     }

//     fn num_virtual_edges(&self, subgraph: SuBitGraph) -> usize {
//         self.underlying.num_virtual_edges(subgraph)
//     }

//     fn substitute_lmb(&self, edge: EdgeIndex, atom: Atom, lmb: &LoopMomentumBasis) -> Atom {
//         self.underlying.substitute_lmb(edge, atom, lmb)
//     }
// }

impl FeynmanGraph for Graph {
    fn num_virtual_edges(&self, subgraph: SuBitGraph) -> usize {
        let internal_subgraph = InternalSubGraph::cleaned_filter_pessimist(subgraph, self);
        self.count_internal_edges(&internal_subgraph)
    }

    fn is_incoming_to(&self, edge: EdgeIndex, vertex: NodeIndex) -> bool {
        let (_, pair) = self[&edge];
        match pair {
            HedgePair::Unpaired { hedge, flow } => {
                self.node_id(hedge) == vertex && matches!(flow, Flow::Sink)
            }
            HedgePair::Paired { source: _, sink } => self.node_id(sink) == vertex,
            HedgePair::Split {
                source: _,
                sink,
                split: _,
            } => self.node_id(sink) == vertex,
        }
    }

    // fn denominator(&self, edge: EdgeIndex) -> (Atom, Atom) {
    //     let mom = parse!(&format!("Q{}", Into::<usize>::into(edge)));
    //     let mass = self[edge]
    //         .particle
    //         .0
    //         .mass
    //         .expression
    //         .clone()
    //         .unwrap_or(Atom::num(0));

    //     (mom, mass)
    // }

    // fn get_local_edge_position(
    //     &self,
    //     node_id: NodeIndex,
    //     edge_id: EdgeIndex,
    //     skip_one: bool,
    // ) -> usize {
    //     unimplemented!()
    // }

    fn add_signs_to_edges(&self, node_id: NodeIndex) -> Vec<isize> {
        let node_hairs = SuBitGraph::from_hedge_iter(self.iter_crown(node_id), self.n_hedges());

        self.iter_edges_of(&node_hairs)
            .map(|(_, edge_index, _)| {
                if !self.is_incoming_to(edge_index, node_id) {
                    -(Into::<usize>::into(edge_index) as isize)
                } else {
                    Into::<usize>::into(edge_index) as isize
                }
            })
            .collect()
    }

    /// This includes the factor 2 for each edge, inversion already performed
    fn get_cff_inverse_energy_product(&self) -> Atom {
        let full_subgraph = self.full_filter();
        get_cff_inverse_energy_product_impl(self, &full_subgraph, &[])
    }

    fn get_loop_number(&self) -> usize {
        let internal_subgraph =
            InternalSubGraph::cleaned_filter_pessimist(self.full_filter(), self);
        let n_initial = self.initial_state_cut.nedges(self);
        self.cyclotomatic_number(&internal_subgraph) - n_initial
    }

    fn get_real_mass_vector<T: FloatLike>(&self, model: &Model) -> EdgeVec<F<T>> {
        self.new_edgevec(|edge, _edge_id, _| {
            let c = edge
                .mass_value(model, &self.param_builder)
                .unwrap_or(Complex {
                    re: F::from_f64(0.0),
                    im: F::from_f64(0.0),
                });

            if c.im.is_zero() {
                c.re
            } else {
                panic!(
                    "Complex masses not yet supported in gammaLoop for {}:{}",
                    edge.mass_atom(model),
                    c
                )
            }
        })
    }

    fn get_external_masses<T: FloatLike>(&self, model: &Model) -> TiVec<ExternalIndex, F<T>> {
        let external_filter: SuBitGraph = self.external_filter();

        self.iter_edges_of(&external_filter)
            .sorted_by_key(|(pair, _, _)| match pair {
                HedgePair::Unpaired { hedge, .. } => *hedge,
                _ => unreachable!(),
            })
            .map(|(_, _, edge)| {
                let c = edge
                    .data
                    .mass_value(model, &self.param_builder)
                    .unwrap_or(Complex {
                        re: F::from_f64(0.0),
                        im: F::from_f64(0.0),
                    });

                if c.im.is_zero() {
                    c.re
                } else {
                    panic!(
                        "Complex masses not yet supported in gammaLoop for {}:{}",
                        edge.data.mass_atom(model),
                        c
                    )
                }
            })
            .collect()
    }

    fn get_energy_cache<T: FloatLike>(
        &self,
        model: &Model,
        loop_moms: &LoopMomenta<F<T>>,
        external_moms: &ExternalFourMomenta<F<T>>,
        lmb: &LoopMomentumBasis,
    ) -> EdgeVec<F<T>> {
        self.new_edgevec_from_iter(
            lmb.edge_signatures
                .borrow()
                .into_iter()
                .map(|(_, sig)| sig.compute_four_momentum_from_three(loop_moms, external_moms))
                .zip(self.iter_edges())
                .map(|(emr_mom, (p, _, edge))| {
                    if p.is_paired() {
                        emr_mom
                            .spatial
                            .on_shell_energy(edge.data.mass_value(model, &self.param_builder).map(
                                |m| {
                                    if m.im.is_non_zero() {
                                        panic!("Complex masses not yet supported in gammaLoop")
                                    }
                                    F::<T>::from_ff64(m.re)
                                },
                            ))
                            .value
                    } else {
                        emr_mom.temporal.value // a wierd way of just obtaining the energy of the external particles
                    }
                }),
        )
        .unwrap()
    }

    fn get_emr_vec_cache<T: FloatLike>(
        &self,
        loop_moms: &LoopMomenta<F<T>>,
        external_moms: &ExternalFourMomenta<F<T>>,
        lmb: &LoopMomentumBasis,
    ) -> Vec<F<T>> {
        if self.initial_state_cut.nedges(&self.underlying) == 0 {
            self.iter_edges()
                .flat_map(|(pair, edge_id, _)| {
                    if let HedgePair::Paired { .. } = pair {
                        let emr_vec = lmb.edge_signatures[edge_id]
                            .compute_three_momentum_from_four(loop_moms, external_moms);
                        vec![emr_vec.px, emr_vec.py, emr_vec.pz]
                    } else {
                        vec![]
                    }
                })
                .collect()
        } else {
            let underlying_without_is_cut = self
                .underlying
                .full_filter()
                .subtract(&self.initial_state_cut.left)
                .subtract(&self.initial_state_cut.right);

            self.underlying
                .iter_edges_of(&underlying_without_is_cut)
                .sorted_by(|a, b| a.1.cmp(&b.1))
                .flat_map(|(_pair, edge_id, _)| {
                    let emr_vec = lmb.edge_signatures[edge_id]
                        .compute_three_momentum_from_four(loop_moms, external_moms);
                    vec![emr_vec.px, emr_vec.py, emr_vec.pz]
                })
                .collect()
        }
    }

    fn get_esurface_canonization(&self, lmb: &LoopMomentumBasis) -> Option<ShiftRewrite> {
        // let external_edges: TiVec<ExternalIndex, _> =
        // self
        // .iter_edges()
        // .filter(|(pair, _, _)| matches!(pair, HedgePair::Unpaired { .. }))
        // .collect();

        // find the external leg which does not appear in it's own signature
        lmb.ext_edges
            .iter_enumerated()
            .find(|(external_index, edge_id)| {
                lmb.edge_signatures[**edge_id].external[*external_index] == SignOrZero::Zero
            })
            .map(|(_, dep_mom_edge_id)| {
                let dep_mom_signatrue = &lmb.edge_signatures[*dep_mom_edge_id].external;

                let external_shift = lmb
                    .ext_edges
                    .iter()
                    .zip(dep_mom_signatrue)
                    .filter(|(_, dep_mom_sign)| dep_mom_sign.is_sign())
                    .map(|(external_edge, dep_mom_sign)| (*external_edge, dep_mom_sign as i64))
                    .collect_vec();

                ShiftRewrite {
                    dependent_momentum: *dep_mom_edge_id,
                    dependent_momentum_expr: external_shift,
                }
            })
    }

    fn external_in_or_out_signature(&self) -> ExternalSignature {
        let external_filter: SuBitGraph = self.external_filter();

        self.iter_edges_of(&external_filter)
            .sorted_by_key(|(pair, _, _)| match pair {
                HedgePair::Unpaired { hedge, .. } => *hedge,
                _ => unreachable!(),
            })
            .map(|(pair, _, _)| match pair {
                HedgePair::Unpaired {
                    flow: Flow::Sink, ..
                } => 1i8,
                HedgePair::Unpaired {
                    flow: Flow::Source, ..
                } => -1i8,
                _ => unreachable!(),
            })
            .collect()
    }

    fn get_external_partcles(&self) -> Vec<ParticleId> {
        let external_filter: SuBitGraph = self.external_filter();

        self.iter_edges_of(&external_filter)
            .sorted_by_key(|(pair, _, _)| match pair {
                HedgePair::Unpaired { hedge, .. } => *hedge,
                _ => unreachable!(),
            })
            .map(|(_, _, data)| data.data.particle())
            .collect()
    }

    fn get_external_signature(&self) -> SignatureLike<ExternalIndex> {
        let externals: SuBitGraph = self.external_filter();

        SignatureLike::from_iter(
            self.iter_edges_of(&externals)
                .sorted_by_key(|(pair, _, _)| match pair {
                    HedgePair::Unpaired { hedge, .. } => *hedge,
                    _ => unreachable!(),
                })
                .map(|(pair, _, _)| match pair {
                    HedgePair::Unpaired {
                        flow: Flow::Source, ..
                    } => SignOrZero::Minus,
                    HedgePair::Unpaired {
                        flow: Flow::Sink, ..
                    } => SignOrZero::Plus,
                    _ => unreachable!(),
                }),
        )
    }

    fn get_energy_atoms(&self) -> Vec<Atom> {
        self.iter_edges()
            .map(|(pair, edge_id, _)| match pair {
                HedgePair::Paired { .. } => ose_atom_from_index(edge_id),
                HedgePair::Unpaired { .. } => external_energy_atom_from_index(edge_id),
                _ => unreachable!(),
            })
            .collect_vec()
    }

    fn expected_scale(&self, e_cm: F<f64>, model: &Model) -> F<f64> {
        let mut scale = Complex::new_re(F(1.0));
        for (_, _, vertex) in self.iter_nodes() {
            // include the values of all couplings
            let coupling_value = vertex
                .vertex_rule
                .map(|rule| {
                    let rule = rule.resolve(model);
                    rule.couplings
                        .iter()
                        .flat_map(|couplings| {
                            couplings.iter().map(|coupling| {
                                coupling
                                    .as_ref()
                                    .map(|coupling| {
                                        model.couplings()[coupling.index()]
                                            .value
                                            .map(|x| Complex::new(F(x.re), F(x.im)))
                                            .unwrap_or(Complex::new_re(F(1.0)))
                                    })
                                    .unwrap_or(Complex::new_re(F(1.0)))
                            })
                        })
                        .fold(Complex::new_re(F(1.0)), |product, term| product * term)
                })
                .unwrap_or(Complex::new_re(F(1.0)));

            scale *= Complex::new_re(e_cm.powi(vertex.dod.value)) * coupling_value;
        }

        for (_, _, edge_data) in self.iter_edges_of(
            &self
                .full_filter()
                .subtract(&self.external_filter::<SuBitGraph>()),
        ) {
            scale *= Complex::new_re(e_cm.powi(edge_data.data.dod.value))
        }

        scale.norm_squared().sqrt()
    }

    fn no_dummy(&self) -> SuBitGraph {
        let mut subgraph = self.full_filter();
        for (hedge_pair, _, edge) in self.iter_edges() {
            if edge.data.is_dummy {
                subgraph.sub(hedge_pair)
            }
        }
        subgraph
    }

    fn dummy_list(&self) -> Vec<EdgeIndex> {
        self.iter_edges()
            .filter_map(|(_, edge_index, edge_data)| {
                if edge_data.data.is_dummy {
                    Some(edge_index)
                } else {
                    None
                }
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::array;

    use crate::dot;
    use crate::graph::parse::from_dot::IntoGraph;
    use crate::initialisation::test_initialise;
    use crate::model::ModelGammaLoopExt;
    use crate::momentum::ThreeMomentum;
    use crate::utils::test_utils::ModelFixtureExt;
    use crate::utils::{ArbPrec, load_generic_model};
    use symbolica::evaluate::{CompileOptions, ExportSettings, FunctionMap, OptimizationSettings};
    use symbolica::symbol;

    #[test]
    fn completed_thermal_jets_bind_derivatives_from_retained_bodies() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(
            digraph thermal_jet_binding {
                node [num=1]; edge [particle="d" num=1];
                a -> b [id=0];
                b -> a [id=1];
            }
        )?;
        graph.set_medium_mode(MediumMode::ThermodynamicEquilibrium)?;
        let edge = EdgeIndex(0);
        let energy = symbol!("thermal_binding_energy");
        let shift = symbol!("thermal_binding_shift");
        let scale = symbol!("thermal_binding_scale");
        let source = ThermalDistributionCall::atom_at_energy(
            edge.0,
            2,
            1,
            -1,
            -1,
            Atom::var(energy) + Atom::var(scale) * shift,
        );
        let jet = source
            .series(scale, Atom::Zero, 2)?
            .to_atom()
            .replace(scale)
            .with(1);
        let mu = graph[edge]
            .chemical_potential_atom(&graph.model)
            .expect("d carries its chemical potential");
        let params = [
            Atom::var(energy),
            Atom::var(shift),
            Atom::var(GS.inverse_temperature),
            mu,
        ];
        assert!(
            jet.evaluator(&params)
                .function_map(graph.param_builder.fn_map.clone())
                .build()
                .is_err(),
            "the two-edge source map must not already bind the fourth derivative"
        );

        let family = symbol!("thermal_binding_retained_numerator");
        let root = family.call_args([Atom::Zero]);
        let definition = FnMapEntry {
            lhs: root.clone(),
            rhs: jet,
            args: vec![],
            tags: vec![Atom::Zero],
            inlining: InliningPolicy::Always,
            is_alias: false,
        };
        // The root contains no N call: completed shared bodies must be scanned too.
        graph.ensure_thermal_distribution_calls([&root, &definition.rhs])?;
        let count = graph.param_builder.reps.len();
        graph.ensure_thermal_distribution_calls([&root, &definition.rhs])?;
        assert_eq!(
            graph.param_builder.reps.len(),
            count,
            "registration must be idempotent"
        );
        let expected = graph.make_thermal_distributions_explicit(
            &graph.model,
            &definition.rhs,
            MediumMode::ThermodynamicEquilibrium,
            [edge],
        )?;
        graph
            .param_builder
            .add_function_entry(definition)
            .map_err(|error| eyre!(error))?;
        let [actual, expected] = [root, expected].map(|expression| {
            expression
                .evaluator(&params)
                .function_map(graph.param_builder.fn_map.clone())
                .build()
                .unwrap()
                .map_coeff(&|coefficient| coefficient.re.to_f64())
                .evaluate_single(&[2.5, 0.2, 0.8, 0.7])
        });
        assert!((actual - expected).abs() < 1e-13);
        for invalid in [
            ThermalDistributionCall::atom_at_energy(99, 4, 1, -1, -1, energy),
            ThermalDistributionCall::atom_at_energy(0, 4, 0, -1, -1, energy),
            ThermalDistributionCall::atom_at_energy(0, 4, 1, 2, -1, energy),
        ] {
            assert!(graph.ensure_thermal_distribution_calls([&invalid]).is_err());
        }
        Ok(())
    }

    #[test]
    fn zero_mode_laurent_series_follow_the_bernoulli_expansion() -> Result<()> {
        test_initialise()?;
        let graph: Graph = dot!(
            digraph zero_mode_statistics {
                node [num=1]; edge [num=1];
                A -> A [id=0 particle=g];
                A -> A [id=1 particle=ghG];
                A -> A [id=2 particle=d];
                A -> A [id=3 particle="G+"];
            }
        )?;
        let x = symbol!("zero_mode_laurent_energy");
        let temperature = Atom::var(GS.inverse_temperature).pow(-1);
        // (s + coth(x/2T))/2 = s/2 + T/x + x/(12T) - x^3/(720T^3) + x^5/(30240T^5) + O(x^7).
        let bernoulli = |sign: i64| {
            Atom::num(sign) / Atom::num(2)
                + &temperature / Atom::var(x)
                + Atom::var(x) / (Atom::num(12) * &temperature)
                - Atom::var(x).pow(3) / (Atom::num(720) * temperature.pow(3))
                + Atom::var(x).pow(5) / (Atom::num(30240) * temperature.pow(5))
        };
        // Relative order 6 keeps exactly the five terms above, through x^5,
        // and their derivatives.
        for sign in [-1, 0, 1] {
            let mut expected = bernoulli(sign);
            for derivative_order in 0..=3 {
                for edge in [EdgeIndex(0), EdgeIndex(1)] {
                    // Ghosts are periodic: spin, not Grassmann parity, fixes the statistics.
                    let actual = graph.zero_mode_distribution_laurent(
                        &graph.model,
                        edge,
                        derivative_order,
                        Atom::num(sign),
                        x,
                        6,
                    )?;
                    assert_eq!(
                        (actual - &expected).expand(),
                        Atom::Zero,
                        "edge {edge}, s={sign}, d={derivative_order}"
                    );
                }
                expected = expected.derivative(x);
            }
        }
        // Relative order zero keeps only the leading pole (-1)^d d! T/x^(d+1):
        // the contour offset s/2 is an omitted x^0 term even for d = 0.
        for derivative_order in 0..=3_usize {
            let leading = graph.zero_mode_distribution_laurent(
                &graph.model,
                EdgeIndex(0),
                derivative_order,
                Atom::num(-1),
                x,
                0,
            )?;
            let order = i64::try_from(derivative_order)?;
            let factorial = (1..=order).product::<i64>();
            let sign = if derivative_order % 2 == 0 { 1 } else { -1 };
            assert_eq!(
                (leading
                    - Atom::num(sign * factorial) * &temperature / Atom::var(x).pow(order + 1))
                .expand(),
                Atom::Zero,
                "d={derivative_order}"
            );
        }
        // h(x) = (1/2 + n_B(x))/x = T/x^2 + 1/(12T) - x^2/(720T^3) + O(x^4).
        let h = graph.zero_mode_distribution_laurent(
            &graph.model,
            EdgeIndex(0),
            0,
            Atom::Zero,
            x,
            4,
        )? / Atom::var(x);
        let expected = &temperature / Atom::var(x).pow(2)
            + Atom::one() / (Atom::num(12) * &temperature)
            - Atom::var(x).pow(2) / (Atom::num(720) * temperature.pow(3));
        assert_eq!((h - expected).expand(), Atom::Zero);
        for (edge, statistics) in [
            (EdgeIndex(2), "fermion"),
            (EdgeIndex(3), "chemical potential"),
        ] {
            let error = graph
                .zero_mode_distribution_laurent(&graph.model, edge, 0, Atom::num(-1), x, 2)
                .expect_err("only periodic bosons without chemical potential have a zero mode")
                .to_string();
            assert!(error.contains(statistics), "{error}");
        }
        Ok(())
    }

    #[test]
    fn soft_line_energies_separate_zero_modes_from_other_massless_lines() -> Result<()> {
        test_initialise()?;
        // Two bubbles on a ring of gluons carrying q: a quark bubble in p and
        // a gluon bubble in k. The quarks are massless unless `quark_mass`
        // keeps the model's d-quark mass.
        let ring = |quark_mass: &str| -> Result<Graph> {
            format!(
                "digraph soft_zero_mode_ring {{
                    node [num=1]; edge [num=1];
                    a1 -> b0 [id=0 dir=none particle=g lmb_id=0];
                    b1 -> a0 [id=1 dir=none particle=g];
                    a0 -> a1 [id=2 particle=d lmb_id=1 {quark_mass}];
                    a1 -> a0 [id=3 particle=d {quark_mass}];
                    b0 -> b1 [id=4 dir=none particle=g lmb_id=2];
                    b1 -> b0 [id=5 dir=none particle=g];
                }}"
            )
            .into_graph(&load_generic_model("sm"))
        };
        let mut graph = ring("mass=0")?;
        let externals = ExternalFourMomenta::<F<f64>>::new();
        let smallest = |graph: &Graph, momenta: [[f64; 3]; 3]| {
            let loop_moms = momenta
                .into_iter()
                .map(|[x, y, z]| ThreeMomentum::new(F(x), F(y), F(z)))
                .collect::<LoopMomenta<_>>();
            graph
                .soft_line_energies(&loop_moms, &externals)
                .map(|energies| [energies.zero_mode.0, energies.massless.0])
        };
        let norm = |vector: [f64; 3]| vector.iter().map(|c| c * c).sum::<f64>().sqrt();
        let hard = [[0.31, -0.42, 0.25], [0.7, 0.1, -0.33], [-0.21, 0.45, 0.38]];
        let [q, p, k] = hard;
        let soft = [1e-4, -2e-4, 3e-4];
        let shifted = |base: [f64; 3]| array::from_fn(|i| base[i] + soft[i]);
        graph.zero_mode_subtracted = true;
        assert_eq!(smallest(&graph, [soft, p, k]), None, "a vacuum medium");
        graph.set_medium_mode(MediumMode::ThermodynamicEquilibrium)?;
        graph.zero_mode_subtracted = false;
        assert_eq!(
            smallest(&graph, [soft, p, k]),
            None,
            "an integrand without a zero-mode subtraction"
        );
        graph.zero_mode_subtracted = true;
        let hard_minimum = norm(q)
            .min(norm(k))
            .min(norm(array::from_fn(|i| k[i] - q[i])));
        let hard_quark_minimum = norm(p).min(norm(array::from_fn(|i| p[i] - q[i])));
        for (momenta, expected, context) in [
            (
                hard,
                [hard_minimum, hard_minimum.min(hard_quark_minimum)],
                "hard point",
            ),
            ([soft, p, k], [norm(soft); 2], "soft ring gluons"),
            ([q, p, shifted(q)], [norm(soft); 2], "soft k - q gluon"),
            // The quark lines have no zero mode, but they are massless.
            (
                [q, shifted(q), k],
                [hard_minimum, norm(soft)],
                "soft p - q quark",
            ),
            ([q, soft, k], [hard_minimum, norm(soft)], "soft p quark"),
        ] {
            let energies = smallest(&graph, momenta).expect("the ring has massless gluons");
            for (energy, expected, line) in [
                (energies[0], expected[0], "zero-mode"),
                (energies[1], expected[1], "massless"),
            ] {
                assert!(
                    (energy / expected - 1.0).abs() < 1e-12,
                    "{context}, softest {line} line: {energy} vs {expected}"
                );
            }
        }
        let rows = |zero_mode: f64, massless: f64| SoftLineEnergies {
            zero_mode: F(zero_mode),
            massless: F(massless),
        };
        assert_eq!(rows(0.5, 1e-3).min(rows(0.2, 0.2)), rows(0.2, 1e-3));
        // A massive quark is never soft.
        let mut massive = ring("")?;
        massive.set_medium_mode(MediumMode::ThermodynamicEquilibrium)?;
        massive.zero_mode_subtracted = true;
        let energies = smallest(&massive, [q, soft, k]).expect("the ring has massless gluons");
        assert!(
            (energies[1] / hard_minimum - 1.0).abs() < 1e-12,
            "{energies:?}"
        );
        graph.set_medium_mode(MediumMode::ZeroTemperatureEquilibrium)?;
        assert_eq!(smallest(&graph, [soft, p, k]), None, "zero temperature");
        Ok(())
    }

    #[test]
    fn thermal_parameter_validation_tracks_modes_and_runtime_values() -> eyre::Result<()> {
        test_initialise()?;
        let mut model = load_generic_model("sm");
        let mut graph: Graph = crate::graph::Graph::unit_numerator_fixtures(
            r#"
            digraph thermal_domain {
                node [num=1]; edge [num=1];
                A -> A [id=0 particle="G+" mass=2];
                A -> A [id=1 particle="d" mass=0];
                A -> A [id=2 particle="a"];
            }
        "#,
            &model,
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1);
            graphs.remove(0)
        })?;
        // Dense fermions and massless zero-mu bosons are both supported.
        model.set_fixture_values([
            ("mud", Complex::new_re(F(3.0))),
            ("minus_mud", Complex::new_re(F(-3.0))),
        ])?;
        for mode in [
            MediumMode::Vacuum,
            MediumMode::ThermodynamicEquilibrium,
            MediumMode::ZeroTemperatureEquilibrium,
        ] {
            graph.set_medium_mode(mode)?;
            graph.param_builder.update_model_values(&model)?;
            for beta in [1.0, 0.0, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                let result = graph.validate_medium_parameters(&model, beta);
                assert_eq!(result.is_ok(), !mode.is_finite_temperature() || beta == 1.0);
                if let Err(error) = result {
                    assert!(error.to_string().contains("inverse_temperature"));
                }
            }
            for mu in [0.0, 1.0, -1.0, 2.0, -2.0, 3.0, f64::NAN, f64::INFINITY] {
                model.set_fixture_values([
                    ("muG", Complex::new_re(F(mu))),
                    ("minus_muG", Complex::new_re(F(-mu))),
                ])?;
                graph.param_builder.update_model_values(&model)?;
                let result = graph.validate_medium_parameters(&model, 1.0);
                assert_eq!(result.is_ok(), mode == MediumMode::Vacuum || mu.abs() < 2.0);
                if let Err(error) = result {
                    assert!(error.to_string().contains("thermal_domain"));
                }
            }
            model.set_fixture_values([
                ("muG", Complex::new_re(F(0.0))),
                ("minus_muG", Complex::new_re(F(0.0))),
            ])?;
        }
        Ok(())
    }

    #[test]
    fn thermal_boson_validation_uses_mass_overrides_and_rejects_complex_parameters()
    -> eyre::Result<()> {
        test_initialise()?;
        let mut model = load_generic_model("sm");
        let mass_parameter = Atom::var(UFOSymbol::from(model.get_parameter("MT").name.as_str()).0)
            .to_canonical_string();
        let mut graph: Graph = crate::graph::Graph::unit_numerator_fixtures(
            &(format!(
                r#"digraph thermal_mass {{
                node [num=1]; edge [num=1];
                A -> A [particle="G+" mass="{mass_parameter}+1"];
            }}"#
            )),
            &model,
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1);
            graphs.remove(0)
        })?;
        graph.set_medium_mode(MediumMode::ThermodynamicEquilibrium)?;
        for (mass, mu, valid) in [
            (Complex::new_re(F(2.0)), Complex::new_re(F(2.0)), true),
            (Complex::new_re(F(1.0)), Complex::new_re(F(2.0)), false),
            (Complex::new_re(F(-1.0)), Complex::new_re(F(0.0)), true),
            (Complex::new_re(F(-1.0)), Complex::new_re(F(0.1)), false),
            (Complex::new_re(F(-2.0)), Complex::new_re(F(0.0)), false),
            (Complex::new(F(2.0), F(1.0)), Complex::new_re(F(0.0)), false),
            (Complex::new_re(F(2.0)), Complex::new(F(0.0), F(1.0)), false),
        ] {
            model.set_fixture_values([("MT", mass), ("muG", mu), ("minus_muG", -mu)])?;
            graph.param_builder.update_model_values(&model)?;
            assert_eq!(
                graph.validate_medium_parameters(&model, 1.0).is_ok(),
                valid,
                "mass override MT+1 with MT={mass}, mu={mu}"
            );
        }
        Ok(())
    }

    #[test]
    fn thermal_chemical_potentials_validate_conjugation_at_runtime() -> eyre::Result<()> {
        test_initialise()?;
        let serialized =
            serde_json::from_str::<serde_json::Value>(&load_generic_model("sm").to_json()?)?;
        for anti_parameter in [Some("muB"), Some("muQ"), None, Some("ZERO")] {
            let mut input = serialized.clone();
            for particle in input["particles"].as_array_mut().unwrap() {
                match particle["name"].as_str().unwrap() {
                    "G+" => particle["chemical_potential"] = serde_json::json!("muQ"),
                    "G-" => particle["chemical_potential"] = serde_json::json!(anti_parameter),
                    _ => {}
                }
            }
            // Import remains independent of the medium. Distinct external parameters
            // are valid when their current values are opposite, without a symbolic tie.
            let mut model = Model::from_json(&input.to_string())?;
            let mut graphs = ["G+", "G-"]
                .map(|particle| {
                    crate::graph::Graph::unit_numerator_fixtures(
                        &(format!(
                            r#"digraph conjugate_mu {{
                            node [num=1]; edge [num=1];
                            A -> A [particle="{particle}" mass=4];
                        }}"#
                        )),
                        &model,
                    )
                    .map(|mut graphs| {
                        assert_eq!(graphs.len(), 1);
                        graphs.remove(0)
                    })
                })
                .into_iter()
                .collect::<eyre::Result<Vec<Graph>>>()?;
            for (mu, other) in [
                (0.0, 0.0),
                (1.0, -1.0),
                (-1.0, 1.0),
                (1.0, 1.0),
                (1.0, 0.0),
                (0.0, 1.0),
            ] {
                let mut card = model.default_param_card();
                card.insert("muQ".into(), Complex::new_re(F(mu)));
                card.insert("muB".into(), Complex::new_re(F(other)));
                model.apply_param_card(&card)?;
                let anti_mu = match anti_parameter {
                    Some("muB") => other,
                    Some("muQ") => mu,
                    _ => 0.0,
                };
                for graph in &mut graphs {
                    for mode in [
                        MediumMode::Vacuum,
                        MediumMode::ThermodynamicEquilibrium,
                        MediumMode::ZeroTemperatureEquilibrium,
                    ] {
                        graph.set_medium_mode(mode)?;
                        graph.param_builder.update_model_values(&model)?;
                        let result = graph.validate_medium_parameters(&model, 1.0);
                        assert_eq!(
                            result.is_ok(),
                            mode == MediumMode::Vacuum || anti_mu == -mu,
                            "{mode:?}, mu={mu}, anti_mu={anti_mu}, anti_parameter={anti_parameter:?}"
                        );
                        if let Err(error) = result {
                            assert!(
                                error.to_string().contains("opposite chemical potentials"),
                                "{error}"
                            );
                        }
                    }
                }
            }
            if anti_parameter == Some("muB") {
                // The unused antiparticle label must still have a finite real value.
                model.set_fixture_values([("muB", Complex::new(F(0.0), F(0.5)))])?;
                graphs[0].param_builder.update_model_values(&model)?;
                let error = graphs[0]
                    .validate_medium_parameters(&model, 1.0)
                    .unwrap_err();
                assert!(
                    error.to_string().contains("finite real chemical potential"),
                    "{error}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn thermal_self_conjugate_particles_require_zero_chemical_potential() -> eyre::Result<()> {
        test_initialise()?;
        let serialized =
            serde_json::from_str::<serde_json::Value>(&load_generic_model("sm").to_json()?)?;
        for parameter in [None, Some("ZERO"), Some("muQ")] {
            let mut input = serialized.clone();
            let particle = input["particles"]
                .as_array_mut()
                .unwrap()
                .iter_mut()
                .find(|particle| particle["name"] == "H")
                .unwrap();
            particle["chemical_potential"] = serde_json::json!(parameter);
            let mut model = Model::from_json(&input.to_string())?;
            let mut graph: Graph = crate::graph::Graph::unit_numerator_fixtures(
                r#"digraph self_conjugate_mu {
                node [num=1]; edge [num=1];
                A -> A [particle="H" mass=4];
            }"#,
                &model,
            )
            .map(|mut graphs| {
                assert_eq!(graphs.len(), 1);
                graphs.remove(0)
            })?;
            for mu in [0.0, 1.0, -1.0] {
                let mut card = model.default_param_card();
                card.insert("muQ".into(), Complex::new_re(F(mu)));
                model.apply_param_card(&card)?;
                for mode in [
                    MediumMode::Vacuum,
                    MediumMode::ThermodynamicEquilibrium,
                    MediumMode::ZeroTemperatureEquilibrium,
                ] {
                    graph.set_medium_mode(mode)?;
                    graph.param_builder.update_model_values(&model)?;
                    let result = graph.validate_medium_parameters(&model, 1.0);
                    assert_eq!(
                        result.is_ok(),
                        mode == MediumMode::Vacuum || parameter != Some("muQ") || mu == 0.0,
                        "{mode:?}, mu={mu}, parameter={parameter:?}"
                    );
                    if let Err(error) = result {
                        assert!(
                            error
                                .to_string()
                                .contains("zero chemical potential for self-conjugate"),
                            "{error}"
                        );
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn thermal_denominators_reject_poles_that_coincide_at_runtime() -> eyre::Result<()> {
        use crate::cff::surface::HybridSurfaceID;
        use crate::momentum::FourMomentum;

        test_initialise()?;
        let mut model = load_generic_model("sm");
        let [top, w] = ["MT", "MW"].map(|name| {
            Atom::var(UFOSymbol::from(model.get_parameter(name).name.as_str()).0)
                .to_canonical_string()
        });
        let thermal_denominators = |graph: &mut Graph| -> eyre::Result<Vec<HsurfaceID>> {
            let mut options = graph.denominator_only_cff_3d_expression_options();
            options.medium_mode = MediumMode::ThermodynamicEquilibrium;
            let generated =
                graph.generate_3d_expression_for_integrand(&[], &None, &options, None)?;
            let denominators = generated
                .expression
                .orientations
                .iter()
                .flat_map(|orientation| orientation.iter_denominator_nodes())
                .filter_map(|node| match node.data {
                    HybridSurfaceID::Hsurface(id) => Some(id),
                    _ => None,
                })
                .sorted()
                .dedup()
                .collect_vec();
            assert!(!denominators.is_empty());
            Ok(denominators)
        };
        let set_masses = |model: &mut Model, graph: &mut Graph, masses: [f64; 2]| {
            for (name, mass) in ["MT", "MW"].into_iter().zip(masses) {
                model.set_fixture_values([(name, Complex::new_re(F(mass)))])?;
            }
            graph.param_builder.update_model_values(model)
        };
        let degenerate = |result: eyre::Result<()>| {
            result
                .unwrap_err()
                .to_string()
                .contains("vanishes for every loop momentum")
        };

        // Distinct mass parameters keep the cycle as a divided difference, including
        // equal and opposite fermion masses with identical on-shell energies.
        let no_externals = ExternalFourMomenta::default();
        for (particle, coincident_mass) in [("G+", 2.0), ("t", -2.0)] {
            let mut cycle: Graph = crate::graph::Graph::unit_numerator_fixtures(
                &(format!(
                    r#"digraph thermal_cycle {{
                    node [num=1]; edge [num=1];
                    A -> B [particle="{particle}" mass="{top}"];
                    B -> A [particle="{particle}" mass="{w}"];
                }}"#
                )),
                &model,
            )
            .map(|mut graphs| {
                assert_eq!(graphs.len(), 1);
                graphs.remove(0)
            })?;
            cycle.set_medium_mode(MediumMode::ThermodynamicEquilibrium)?;
            let denominators = thermal_denominators(&mut cycle)?;
            set_masses(&mut model, &mut cycle, [2.0, 3.0])?;
            cycle.validate_denominator_hsurfaces(&model, &no_externals, &denominators)?;
            set_masses(&mut model, &mut cycle, [2.0, coincident_mass])?;
            cycle.validate_medium_parameters(&model, 1.0)?;
            assert!(degenerate(cycle.validate_denominator_hsurfaces(
                &model,
                &no_externals,
                &denominators
            )));
        }

        // A shared mass parameter on k and k + p degenerates only at p = 0.
        let mut bubble: Graph = crate::graph::Graph::unit_numerator_fixtures(
            &(format!(
                r#"digraph thermal_bubble {{
                node [num=1]; edge [num=1];
                incoming [style=invis]; outgoing [style=invis];
                incoming -> A [particle="H"];
                B -> outgoing [particle="H"];
                A -> B [particle="G+" mass="{top}"];
                B -> A [particle="G+" mass="{top}"];
            }}"#
            )),
            &model,
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1);
            graphs.remove(0)
        })?;
        let denominators = thermal_denominators(&mut bubble)?;
        set_masses(&mut model, &mut bubble, [2.0, 3.0])?;
        let externals = |energy: f64, pz: f64| -> ExternalFourMomenta<F<f64>> {
            let p = FourMomentum::from_args(F(energy), F(0.0), F(0.0), F(pz));
            [p, p].into_iter().collect()
        };
        for moving in [externals(0.5, 0.0), externals(0.0, 0.5)] {
            bubble.validate_denominator_hsurfaces(&model, &moving, &denominators)?;
        }
        assert!(degenerate(bubble.validate_denominator_hsurfaces(
            &model,
            &externals(0.0, 0.0),
            &denominators
        )));
        Ok(())
    }

    #[test]
    fn thermal_fermion_distributions_require_real_masses() -> eyre::Result<()> {
        test_initialise()?;
        let mut model = load_generic_model("sm");
        let mass_parameter = Atom::var(UFOSymbol::from(model.get_parameter("MT").name.as_str()).0)
            .to_canonical_string();
        let mut graph: Graph = crate::graph::Graph::unit_numerator_fixtures(
            &(format!(
                r#"digraph thermal_fermion {{
                node [num=1]; edge [num=1];
                A -> A [particle="d" mass="{mass_parameter}"];
            }}"#
            )),
            &model,
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1);
            graphs.remove(0)
        })?;
        let particle = graph[EdgeIndex(0)].particle().resolve(&graph.model);
        let particle_name = particle.name.clone();
        let named_mu = particle
            .chemical_potential
            .map(|id| graph.model.parameter_by_id(id).unwrap().name.clone());
        let definition: serde_json::Value = serde_json::from_str(&graph.model.to_json()?)?;
        for (chemical_potential, has_mu) in [
            (None, false),
            (Some("ZERO".to_owned()), false),
            (named_mu, true),
        ] {
            let mut input = definition.clone();
            for particle in input["particles"].as_array_mut().unwrap() {
                if particle["name"] == particle_name {
                    particle["chemical_potential"] = serde_json::json!(chemical_potential);
                }
            }
            graph.model = std::sync::Arc::new(Model::from_json(&input.to_string())?);
            for (mass, valid) in [
                (Complex::new_re(F(-2.0)), true),
                (Complex::new_re(F(0.0)), true),
                (Complex::new_re(F(2.0)), true),
                (Complex::new(F(2.0), F(0.5)), false),
                (Complex::new_re(F(f64::NAN)), false),
                (Complex::new_re(F(f64::INFINITY)), false),
            ] {
                model.set_fixture_values([("MT", mass)])?;
                for mode in [
                    MediumMode::Vacuum,
                    MediumMode::ThermodynamicEquilibrium,
                    MediumMode::ZeroTemperatureEquilibrium,
                ] {
                    graph.set_medium_mode(mode)?;
                    graph.param_builder.update_model_values(&model)?;
                    let result = graph.validate_medium_parameters(&model, 1.0);
                    // Vacuum has no thermal occupations; absent and literal-zero
                    // potentials have no zero-temperature occupation step.
                    assert_eq!(
                        result.is_ok(),
                        valid
                            || mode == MediumMode::Vacuum
                            || (mode == MediumMode::ZeroTemperatureEquilibrium && !has_mu),
                        "{mode:?}, MT={mass}, chemical_potential={chemical_potential:?}"
                    );
                    if let Err(error) = result {
                        assert!(error.to_string().contains("real fermion mass"), "{error}");
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn cross_section_real_masses_accept_zero_real_and_width_metadata() -> eyre::Result<()> {
        test_initialise()?;
        let model = load_generic_model("sm");
        assert!(!model.get_parameter("WT").value.unwrap().re.is_zero());
        let graph: Graph = Graph::unit_numerator_fixtures(
            r#"
            digraph real_masses {
                node [num=1];
                edge [num=1];
                A -> B [particle=H id=0 mass=0];
                A -> B [particle=H id=1 mass=2];
                A -> B [id=2 particle="t"];
            }
        "#,
            &model,
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1);
            graphs.remove(0)
        })?;
        graph.validate_real_masses(&model)
    }

    #[test]
    fn cross_section_standard_denominators_accept_wrapping_and_factorization() -> eyre::Result<()> {
        test_initialise()?;
        let mut model = load_generic_model("sm");
        for name in ["g", "t"] {
            let mass = model.particle(name)?.symbolic_mass(&model);
            for momentum in [
                function!(UFO.momentum, 1),
                function!(UFO.momentum, function!(UFO.idx, 1, 1)),
            ] {
                // The factored form certifies denominator-only normalization.
                let mut definition = serde_json::to_value(&model)?;
                let propagator = definition["propagators"]
                    .as_array_mut()
                    .unwrap()
                    .iter_mut()
                    .find(|propagator| propagator["particle"] == name)
                    .unwrap();
                propagator["denominator"] = serde_json::to_value(
                    ((&momentum - &mass) * (&momentum + &mass)).to_canonical_string(),
                )?;
                model = serde_json::from_value(definition)?;
                let graph: Graph = Graph::unit_numerator_fixtures(
                    &(format!(
                        r#"digraph standard_denominator {{
                        node [num=1]; edge [num=1];
                        A -> B [particle="{name}"];
                    }}"#
                    )),
                    &model,
                )
                .map(|mut graphs| {
                    assert_eq!(graphs.len(), 1);
                    graphs.remove(0)
                })?;
                graph.validate_real_masses(&model)?;
            }
        }
        Ok(())
    }

    #[test]
    fn cross_section_custom_denominators_reject_used_lines_only() -> eyre::Result<()> {
        test_initialise()?;
        let mut model = load_generic_model("sm");
        let mut definition = serde_json::to_value(&model)?;
        let propagator = definition["propagators"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find(|propagator| propagator["particle"] == "H")
            .unwrap();
        let width_term = Atom::i()
            * Atom::from(crate::model::UFOSymbol::from("MH"))
            * Atom::from(crate::model::UFOSymbol::from("WH"));
        propagator["denominator"] = serde_json::to_value(
            (model
                .propagator(propagator["name"].as_str().unwrap())?
                .denominator
                .clone()
                + width_term)
                .to_canonical_string(),
        )?;
        model = serde_json::from_value(definition)?;
        let unused: Graph = Graph::unit_numerator_fixtures(
            r#"digraph unused_width {
            node [num=1]; edge [num=1];
            A -> B [particle="g"];
        }"#,
            &model,
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1);
            graphs.remove(0)
        })?;
        unused.validate_real_masses(&model)?;
        let amputated: Graph = Graph::unit_numerator_fixtures(
            r#"digraph amputated_width {
            ext [style=invis]; vertex [num=1]; edge [num=1];
            ext -> vertex [particle="H"];
        }"#,
            &model,
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1);
            graphs.remove(0)
        })?;
        assert!(amputated.iter_edges().all(|(pair, _, _)| !pair.is_paired()));
        amputated.validate_real_masses(&model)?;
        let used: Graph = Graph::unit_numerator_fixtures(
            r#"digraph explicit_width {
            node [num=1]; edge [num=1];
            A -> B [particle="H"];
        }"#,
            &model,
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1);
            graphs.remove(0)
        })?;
        let error = used.validate_real_masses(&model).unwrap_err().to_string();
        assert!(error.contains("explicit_width"));
        assert!(error.contains("unsupported propagator denominator"));
        assert!(error.contains("finite-width"));
        Ok(())
    }

    #[test]
    fn cross_section_denominator_validation_uses_the_current_model() -> eyre::Result<()> {
        test_initialise()?;
        let mut model = load_generic_model("sm");
        let mass = Atom::from(crate::model::UFOSymbol::from("MT")).to_canonical_string();
        let graph: Graph = Graph::unit_numerator_fixtures(
            &(format!(
                r#"digraph updated_denominator {{
                node [num=1]; edge [num=1];
                A -> B [particle="t" mass="{mass}+1"];
            }}"#
            )),
            &model,
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1);
            graphs.remove(0)
        })?;
        graph.validate_real_masses(&model)?;
        let mut definition = serde_json::to_value(&model)?;
        let propagator = definition["propagators"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find(|propagator| propagator["particle"] == "t")
            .unwrap();
        // A loaded graph must not keep validating its old propagator declaration.
        // The same owner runs again at direct integrand warm-up.
        propagator["denominator"] = serde_json::to_value(
            (model
                .propagator(propagator["name"].as_str().unwrap())?
                .denominator
                .clone()
                + Atom::one())
            .to_canonical_string(),
        )?;
        model = serde_json::from_value(definition)?;
        let error = graph.validate_real_masses(&model).unwrap_err().to_string();
        assert!(error.contains("updated_denominator"));
        assert!(error.contains("unsupported propagator denominator"));
        Ok(())
    }

    #[test]
    fn cross_section_denominators_follow_conjugate_propagator_fallbacks() -> eyre::Result<()> {
        test_initialise()?;
        let sm = load_generic_model("sm");
        let edit = |dropped: &[&str], widened: Option<&str>| -> eyre::Result<Model> {
            let mut definition = serde_json::to_value(&sm)?;
            let propagators = definition["propagators"].as_array_mut().unwrap();
            propagators.retain(|propagator| {
                !dropped
                    .iter()
                    .any(|particle| propagator["particle"] == *particle)
            });
            if let Some(particle) = widened {
                let propagator = propagators
                    .iter_mut()
                    .find(|propagator| propagator["particle"] == particle)
                    .unwrap();
                let width_term = Atom::i()
                    * Atom::from(crate::model::UFOSymbol::from("MT"))
                    * Atom::from(crate::model::UFOSymbol::from("WT"));
                let denominator = sm
                    .propagator(propagator["name"].as_str().unwrap())?
                    .denominator
                    .clone();
                propagator["denominator"] =
                    serde_json::to_value((denominator + width_term).to_canonical_string())?;
            }
            Ok(serde_json::from_value(definition)?)
        };
        let graph = |model: &Model, particle: &str| -> eyre::Result<Graph> {
            Graph::unit_numerator_fixtures(
                &(format!(
                    r#"digraph conjugate_fallback {{
                    node [num=1]; edge [num=1];
                    A -> B [particle="{particle}"];
                }}"#
                )),
                model,
            )
            .map(|mut graphs| {
                assert_eq!(graphs.len(), 1);
                graphs.remove(0)
            })
        };

        // Covariant-cut quartet members and a plain fermion use their conjugate's template.
        let model = edit(&["W-", "ghWm", "t~"], None)?;
        assert!(model.covariant_cut_multiplets().contains_key(&-24));
        for particle in ["W-", "ghWm", "t~", "W+", "ghWm~", "t"] {
            graph(&model, particle)?.validate_real_masses(&model)?;
        }

        let model = edit(&["t", "t~"], None)?;
        let error = graph(&model, "t")?
            .validate_real_masses(&model)
            .unwrap_err()
            .to_string();
        assert!(error.contains("conjugate_fallback"), "{error}");
        assert!(error.contains("no propagator"), "{error}");

        let model = edit(&["t~"], Some("t"))?;
        let error = graph(&model, "t~")?
            .validate_real_masses(&model)
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("unsupported propagator denominator"),
            "{error}"
        );
        assert!(error.contains("finite-width"), "{error}");
        Ok(())
    }

    #[test]
    fn cross_section_complex_mass_is_rejected_at_generation() -> eyre::Result<()> {
        test_initialise()?;
        let model = load_generic_model("sm");
        let graph: Graph = Graph::unit_numerator_fixtures(
            r#"
            digraph complex_mass {
                node [num=1];
                edge [num=1];
                A -> B [particle=H id=0 mass="1+1𝑖"];
                A -> B [particle=H id=1 mass=0];
            }
        "#,
            &model,
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1);
            graphs.remove(0)
        })?;
        let error = graph.validate_real_masses(&model).unwrap_err().to_string();
        assert!(error.contains("complex_mass"));
        assert!(error.contains("unsupported complex mass"));
        assert!(error.contains("edge e0"));
        assert!(error.contains("complex-mass scheme"));
        Ok(())
    }

    #[test]
    fn cross_section_mass_validation_refreshes_runtime_model_values() -> eyre::Result<()> {
        test_initialise()?;
        for offset in ["", "+1"] {
            let mut model = load_generic_model("sm");
            let mass = Atom::from(crate::model::UFOSymbol::from("MT")).to_canonical_string();
            let graph: Graph = Graph::unit_numerator_fixtures(
                &(format!(
                    r#"digraph runtime_mass {{
                    node [num=1];
                    edge [num=1];
                    A -> B [particle=H id=0 mass="{mass}{offset}"];
                    A -> B [particle=H id=1 mass=0];
                }}"#
                )),
                &model,
            )
            .map(|mut graphs| {
                assert_eq!(graphs.len(), 1);
                graphs.remove(0)
            })?;
            graph.validate_real_masses(&model)?;

            model.set_fixture_values([("MT", Complex::new(F(2.0), F(0.5)))])?;
            // The DOT evaluator may still hold the old real value until its
            // slots refresh; validation must use the current model value.
            let error = graph.validate_real_masses(&model).unwrap_err().to_string();
            assert!(error.contains("runtime_mass"));
            assert!(error.contains("unsupported complex mass"));

            model.set_fixture_values([("MT", Complex::new_re(F(3.0)))])?;
            graph.validate_real_masses(&model)?;
        }
        Ok(())
    }

    #[test]
    fn zero_temperature_treats_literal_zero_chemical_potential_as_absent() {
        test_initialise().unwrap();
        let mut graph: Graph = crate::graph::Graph::unit_numerator_fixtures(
            stringify!(digraph thermal {
                node [num=1]; edge [num=1 particle="d"];
                A -> B; B -> A;
            }),
            &crate::utils::load_generic_model("sm"),
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1);
            graphs.remove(0)
        })
        .unwrap();
        let edge = EdgeIndex(0);
        let particle = graph[edge].particle().resolve(&graph.model);
        let particle_name = particle.name.clone();
        let named_mu = particle
            .chemical_potential
            .map(|id| graph.model.parameter_by_id(id).unwrap().name.clone());
        let definition: serde_json::Value =
            serde_json::from_str(&graph.model.to_json().unwrap()).unwrap();
        for (chemical_potential, has_mu) in [
            (None, false),
            (Some("ZERO".to_owned()), false),
            (named_mu, true),
        ] {
            let mut input = definition.clone();
            for particle in input["particles"].as_array_mut().unwrap() {
                if particle["name"] == particle_name {
                    particle["chemical_potential"] = serde_json::json!(chemical_potential);
                }
            }
            graph.model = std::sync::Arc::new(Model::from_json(&input.to_string()).unwrap());
            assert_eq!(
                graph[edge].chemical_potential_atom(&graph.model).is_some(),
                has_mu
            );
            for thermal_sign in [-1, 0, 1] {
                for order in 0..=3 {
                    let vacuum = graph
                        .explicit_thermal_distribution_atom(
                            &graph.model,
                            edge,
                            order,
                            Atom::num(thermal_sign),
                            GS.sign(edge),
                            MediumMode::Vacuum,
                        )
                        .unwrap();
                    assert_eq!(
                        vacuum,
                        if order == 0 {
                            Atom::num(1 + thermal_sign) / Atom::num(2)
                        } else {
                            Atom::Zero
                        }
                    );
                    let zero_temperature = graph.explicit_thermal_distribution_atom(
                        &graph.model,
                        edge,
                        order,
                        Atom::num(thermal_sign),
                        GS.sign(edge),
                        MediumMode::ZeroTemperatureEquilibrium,
                    );
                    if !has_mu {
                        assert_eq!(zero_temperature.unwrap(), vacuum);
                    } else {
                        assert_eq!(zero_temperature.is_ok(), order == 0);
                        if order == 0 {
                            assert!(zero_temperature.unwrap().contains_symbol(GS.heaviside));
                        } else {
                            let error = zero_temperature.unwrap_err().to_string();
                            assert!(error.contains(&format!("edge {edge}")));
                            assert!(error.contains(&format!("derivative order {order}")));
                            assert!(error.contains("ZeroTemperatureEquilibrium"));
                            assert!(error.contains("has no pointwise body"));
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn symmetric_thermal_distributions_keep_the_chemical_potential_orientation() {
        test_initialise().unwrap();
        let graph: Graph = crate::graph::Graph::unit_numerator_fixtures(
            stringify!(digraph symmetric_thermal {
                node [num=1]
                edge [num=1]
                A -> A [particle="d"]
                A -> A [particle="G+"]
            }),
            &crate::utils::load_generic_model("sm"),
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1);
            graphs.remove(0)
        })
        .unwrap();
        for edge in graph.iter_edge_ids() {
            let mu = graph[edge].chemical_potential_atom(&graph.model).unwrap();
            assert!(!mu.is_zero());
            for orientation in [-1, 1] {
                let energy = Atom::num(orientation) * &mu + symbol!("shifted_thermal_energy");
                for limit in [
                    MediumMode::ThermodynamicEquilibrium,
                    MediumMode::ZeroTemperatureEquilibrium,
                ] {
                    let bodies = [-1, 0, 1].map(|contour| {
                        graph
                            .explicit_thermal_distribution_atom(
                                &graph.model,
                                edge,
                                0,
                                Atom::num(contour),
                                Atom::num(orientation),
                                limit,
                            )
                            .unwrap()
                    });
                    assert!(
                        ((&bodies[0] + &bodies[2]) / Atom::num(2) - &bodies[1])
                            .expand()
                            .is_zero()
                    );
                    // With E = sigma*mu + x, the body depends only on x = E - sigma*mu.
                    let shifted = bodies[1]
                        .replace(ose_atom_from_index(edge))
                        .with(energy.clone());
                    assert!(!shifted.contains(&mu), "{limit:?}: {shifted}");
                    for order in 1..=3 {
                        let derivatives = [-1, 0, 1].map(|contour| {
                            graph
                                .explicit_thermal_distribution_atom(
                                    &graph.model,
                                    edge,
                                    order,
                                    Atom::num(contour),
                                    Atom::num(orientation),
                                    limit,
                                )
                                .map_err(|error| error.to_string())
                        });
                        assert_eq!(derivatives[0], derivatives[1]);
                        assert_eq!(derivatives[1], derivatives[2]);
                        assert_eq!(derivatives[1].is_ok(), limit.is_finite_temperature());
                    }
                }
            }
        }
    }

    #[test]
    fn thermal_distribution_bodies_are_energy_derivatives() {
        test_initialise().unwrap();
        let graph: Graph = crate::graph::Graph::unit_numerator_fixtures(
            stringify!(digraph thermal {
                node [num=1]
                edge [num=1]
                A -> B [particle="d"]
                B -> A [particle="d"]
                A -> B [particle="g"]
            }),
            &crate::utils::load_generic_model("sm"),
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1);
            graphs.remove(0)
        })
        .unwrap();
        let energy = symbol!("thermal_derivative_energy");
        let thermal_sign = symbol!("thermal_derivative_sign").to_atom();
        for fermion in [true, false] {
            let edge = graph
                .iter_edge_ids()
                .find(|&edge| graph[edge].is_fermion(&graph.model) == fermion)
                .unwrap();
            let mut bodies = [0, 1, 2, 3, 4, 5, 6].map(|order| {
                graph
                    .explicit_thermal_distribution_atom(
                        &graph.model,
                        edge,
                        order,
                        thermal_sign.clone(),
                        GS.sign(edge),
                        MediumMode::ThermodynamicEquilibrium,
                    )
                    .unwrap()
                    .replace(ose_atom_from_index(edge))
                    .with(energy)
            });
            // Order zero selects its decaying exponential through |E - sigma*mu|, which
            // has no symbolic derivative. Start from its hyperbolic form instead;
            // native_thermal_distributions checks that the two agree numerically.
            let shifted_energy = match graph[edge].chemical_potential_atom(&graph.model) {
                Some(mu) => Atom::var(energy) - GS.sign(edge) * mu,
                None => Atom::var(energy),
            };
            let argument = Atom::var(GS.inverse_temperature) * shifted_energy / Atom::num(2);
            let hyperbolic = if fermion { tanh() } else { coth() };
            bodies[0] = (&thermal_sign + hyperbolic.call_args([argument])) / Atom::num(2);
            // Temperature, chemical potential, and orientation stay symbolic and fixed.
            for (order, pair) in bodies.windows(2).enumerate() {
                assert!(
                    (pair[0].derivative(energy) - &pair[1]).expand().is_zero(),
                    "energy derivative of thermal distribution order {order} on edge {edge}"
                );
            }
        }
    }

    #[test]
    fn native_thermal_distributions() {
        test_initialise().unwrap();
        let graph: Graph = crate::graph::Graph::unit_numerator_fixtures(
            stringify!(digraph thermal {
                node [num=1]
                edge [num=1]
                A -> B [particle="d"]
                B -> A [particle="d"]
                A -> B [particle="g"]
            }),
            &crate::utils::load_generic_model("sm"),
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1);
            graphs.remove(0)
        })
        .unwrap();
        let directory =
            std::env::temp_dir().join(format!("gammaloop-native-thermal-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let energy = symbol!("thermal_test_energy").to_atom();
        let mu = symbol!("thermal_test_mu").to_atom();
        let orientation = symbol!("thermal_test_orientation").to_atom();
        let thermal_sign = symbol!("thermal_test_sign").to_atom();
        for fermion in [true, false] {
            let edge = graph
                .iter_edge_ids()
                .find(|&edge| graph[edge].is_fermion(&graph.model) == fermion)
                .unwrap();
            let chemical_potential = graph[edge].chemical_potential_atom(&graph.model);
            let has_mu = chemical_potential.is_some();
            assert_eq!(has_mu, fermion);
            for order in 0..=4 {
                let mut expression = graph
                    .explicit_thermal_distribution_atom(
                        &graph.model,
                        edge,
                        order,
                        thermal_sign.clone(),
                        orientation.clone(),
                        MediumMode::ThermodynamicEquilibrium,
                    )
                    .unwrap()
                    .replace(ose_atom_from_index(edge))
                    .with(energy.clone())
                    .replace(GS.inverse_temperature)
                    .with(Atom::num(2));
                if has_mu {
                    expression = expression
                        .replace(chemical_potential.clone().unwrap())
                        .with(mu.clone());
                }
                let evaluator = expression
                    .as_view()
                    .to_evaluation_tree(
                        &FunctionMap::new(),
                        &[
                            energy.clone(),
                            mu.clone(),
                            orientation.clone(),
                            thermal_sign.clone(),
                        ],
                    )
                    .unwrap()
                    .linearize(&OptimizationSettings::default());
                let mut double = evaluator.clone().map_coeff(&|c| F::<f64>::from(&c.re));
                let mut precise = evaluator.clone().map_coeff(&|c| F::<ArbPrec>::from(&c.re));
                let path = directory.join(format!("thermal_{}_{}", edge.0, order));
                let mut compiled = evaluator
                    .export_cpp::<f64>(path.with_extension("cpp"), "thermal", ExportSettings::new())
                    .unwrap()
                    .compile(path.with_extension("so"), CompileOptions::default())
                    .unwrap()
                    .load()
                    .unwrap();
                for x in [
                    -1000.0_f64,
                    -40.0,
                    -1.0,
                    -2.0_f64.powi(-26),
                    0.0,
                    2.0_f64.powi(-26),
                    1.0,
                    40.0,
                    1000.0,
                ] {
                    if !fermion && x == 0.0 {
                        continue; // The Bose distribution has a pole at zero.
                    }
                    let q = (-2.0 * x.abs()).exp();
                    let denominator = if fermion {
                        1.0 + q
                    } else {
                        -(-2.0 * x.abs()).exp_m1()
                    };
                    let hyperbolic = x.signum()
                        * if fermion {
                            -(-2.0 * x.abs()).exp_m1() / denominator
                        } else {
                            (1.0 + q) / denominator
                        };
                    let squared = 4.0 * q / denominator.powi(2);
                    // n_F = 1/(exp(2x) + 1) and n_B = 1/(exp(2x) - 1) without cancellation.
                    let occupation = match (fermion, x > 0.0) {
                        (_, true) => q,
                        (true, false) => 1.0,
                        (false, false) => -1.0,
                    } / denominator;
                    let signed_occupation = if fermion { -occupation } else { occupation };
                    for sign in [-1.0, 1.0] {
                        for chemical_potential in [0.0, 0.5] {
                            let energy_value = x + if has_mu {
                                sign * chemical_potential
                            } else {
                                0.0
                            };
                            let expected = match order {
                                0 => (sign + 1.0) / 2.0 + signed_occupation,
                                1 => {
                                    if fermion {
                                        squared / 2.0
                                    } else {
                                        -squared / 2.0
                                    }
                                }
                                2 => {
                                    if fermion {
                                        -squared * hyperbolic
                                    } else {
                                        squared * hyperbolic
                                    }
                                }
                                3 => {
                                    if fermion {
                                        2.0 * squared * hyperbolic.powi(2) - squared.powi(2)
                                    } else {
                                        -2.0 * squared * hyperbolic.powi(2) - squared.powi(2)
                                    }
                                }
                                4 => {
                                    if fermion {
                                        -4.0 * squared * hyperbolic.powi(3)
                                            + 8.0 * squared.powi(2) * hyperbolic
                                    } else {
                                        4.0 * squared * hyperbolic.powi(3)
                                            + 8.0 * squared.powi(2) * hyperbolic
                                    }
                                }
                                _ => unreachable!(),
                            };
                            let input = [energy_value, chemical_potential, sign, sign];
                            let mut output = [0.0];
                            compiled.evaluate(&input, &mut output);
                            // Preserve the computed binary64 inputs across backends.
                            let precise_input = input.map(|v| F(ArbPrec::from_f64_exact_binary(v)));
                            let results = [
                                double.evaluate_single(&input.map(F)).0,
                                precise.evaluate_single(&precise_input).into_ff64().0,
                                output[0],
                            ];
                            for result in results {
                                // For s = -1 the scale is the occupation itself, so its
                                // exponential tail is tested relatively.
                                let tolerance = if order == 0 {
                                    2e-15 * ((sign + 1.0) / 2.0 + occupation.abs()) + 1e-300
                                } else {
                                    2e-13 * expected.abs() + 1e-300
                                };
                                assert!(
                                    (result - expected).abs() <= tolerance,
                                    "fermion={fermion}, order={order}, x={x}, mu={chemical_potential}, sign={sign}: {result} != {expected}"
                                );
                            }
                        }
                    }
                }
            }
        }
        std::fs::remove_dir_all(directory).unwrap();
    }

    #[test]
    fn zero_temperature_steps_are_exact_outside_the_fermi_sea() {
        use symbolica::domains::float::Complex as SymComplex;

        test_initialise().unwrap();
        let mut graph: Graph = crate::graph::Graph::unit_numerator_fixtures(
            stringify!(digraph zero_temperature_step {
                node [num=1]
                edge [num=1]
                A -> B [particle="d"]
                B -> A [particle="d"]
            }),
            &crate::utils::load_generic_model("sm"),
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1);
            graphs.remove(0)
        })
        .unwrap();
        graph
            .set_medium_mode(MediumMode::ZeroTemperatureEquilibrium)
            .unwrap();
        let edge = EdgeIndex(0);
        let chemical_potential = graph[edge].chemical_potential_atom(&graph.model).unwrap();
        let energy = symbol!("zero_temperature_test_energy").to_atom();
        let mu = symbol!("zero_temperature_test_mu").to_atom();
        let mu_value = 0.5;
        let directory = std::env::temp_dir().join(format!(
            "gammaloop-zero-temperature-step-{}",
            std::process::id()
        ));
        std::fs::create_dir_all(&directory).unwrap();
        // Vacuum subtraction relies on exact vacuum weights outside the Fermi sea.
        // For about a fifth of these full-mantissa energies y*inv(y) != 1 in each
        // backend, so a step written as theta(E - sigma*mu) would leave one-ulp
        // residues that survive the subtraction as noise times the vacuum integrand.
        let shifted_energies =
            (1..=64).map(|k| 1.0 + 997.0 * (f64::from(k) * 0.618_033_988_749_894_9).fract());
        for orientation in [-1, 1] {
            for thermal_sign in [-1, 0, 1] {
                let expression = graph
                    .explicit_thermal_distribution_atom(
                        &graph.model,
                        edge,
                        0,
                        Atom::num(thermal_sign),
                        Atom::num(orientation),
                        MediumMode::ZeroTemperatureEquilibrium,
                    )
                    .unwrap()
                    .replace(ose_atom_from_index(edge))
                    .with(energy.clone())
                    .replace(chemical_potential.clone())
                    .with(mu.clone());
                let evaluator = expression
                    .as_view()
                    .to_evaluation_tree(&graph.param_builder.fn_map, &[energy.clone(), mu.clone()])
                    .unwrap()
                    .linearize(&OptimizationSettings::default());
                let mut double = evaluator.clone().map_coeff(&|c| F::<f64>::from(&c.re));
                let mut complex = evaluator
                    .clone()
                    .map_coeff(&|c| SymComplex::new(c.re.to_f64(), c.im.to_f64()));
                let mut precise = evaluator.clone().map_coeff(&|c| F::<ArbPrec>::from(&c.re));
                let path = directory.join(format!("step_{}_{}", orientation + 1, thermal_sign + 1));
                let mut compiled = evaluator
                    .export_cpp::<f64>(path.with_extension("cpp"), "step", ExportSettings::new())
                    .unwrap()
                    .compile(path.with_extension("so"), CompileOptions::default())
                    .unwrap()
                    .load()
                    .unwrap();
                let vacuum = f64::from(1 + thermal_sign) / 2.0;
                for x in shifted_energies.clone() {
                    let input = [x + f64::from(orientation) * mu_value, mu_value];
                    let context = format!("x={x}, orientation={orientation}, s={thermal_sign}");
                    assert_eq!(double.evaluate_single(&input.map(F)).0, vacuum, "{context}");
                    let complex_result =
                        complex.evaluate_single(&input.map(|value| SymComplex::new(value, 0.0)));
                    assert_eq!(complex_result.re, vacuum, "complex {context}");
                    assert_eq!(complex_result.im, 0.0, "complex {context}");
                    let mut output = [0.0];
                    compiled.evaluate(&input, &mut output);
                    assert_eq!(output[0], vacuum, "compiled {context}");
                    // Compare in Arb itself: rounding to f64 would hide a 2^-1000 residue.
                    let precise_input = input.map(|value| F(ArbPrec::from_f64_exact_binary(value)));
                    assert!(
                        precise.evaluate_single(&precise_input)
                            == F(ArbPrec::from_f64_exact_binary(vacuum)),
                        "Arb {context}"
                    );
                }
                // Keep E positive for both orientations while probing inside
                // and exactly on the Fermi surface E = sigma*mu.
                for x in [-0.25, 0.0] {
                    let input = [x + mu_value, f64::from(orientation) * mu_value];
                    let context = format!("x={x}, orientation={orientation}, s={thermal_sign}");
                    let complex_result =
                        complex.evaluate_single(&input.map(|value| SymComplex::new(value, 0.0)));
                    let mut output = [0.0];
                    compiled.evaluate(&input, &mut output);
                    let precise_input = input.map(|value| F(ArbPrec::from_f64_exact_binary(value)));
                    let results = [
                        ("double", double.evaluate_single(&input.map(F)).0),
                        ("Arb", precise.evaluate_single(&precise_input).into_ff64().0),
                        ("compiled", output[0]),
                    ];
                    if x == 0.0 {
                        // The registered theta has no finite boundary value.
                        for (backend, result) in results {
                            assert!(result.is_nan(), "{backend} {context}: {result}");
                        }
                        assert!(
                            complex_result.re.is_nan() || complex_result.im.is_nan(),
                            "complex {context}: {complex_result}"
                        );
                    } else {
                        let expected = vacuum - 1.0;
                        for (backend, result) in results {
                            assert!(
                                (result - expected).abs() <= 2.0 * f64::EPSILON,
                                "{backend} {context}: {result} != {expected}"
                            );
                        }
                        assert!(
                            (complex_result.re - expected).abs() <= 2.0 * f64::EPSILON,
                            "complex {context}: {complex_result} != {expected}"
                        );
                        assert_eq!(complex_result.im, 0.0, "complex {context}");
                    }
                }
            }
        }
        std::fs::remove_dir_all(directory).unwrap();
    }
}
