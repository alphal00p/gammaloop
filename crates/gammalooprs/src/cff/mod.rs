#[cfg(test)]
use crate::model::ModelGammaLoopExt;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Display;
use std::hash::{Hash, Hasher};
use std::sync::Arc;
use std::time::{Duration, Instant};

use bincode_trait_derive::{Decode, Encode};
use linnet::half_edge::involution::{EdgeIndex, Hedge};
use linnet::half_edge::subgraph::{SubGraphLike, SubSetLike, SubSetOps};
use serde::{Deserialize, Serialize};
use symbolica::atom::{Atom, AtomCore, FunctionBuilder};
use symbolica::symbol;

use crate::cff::expression::{
    GammaLoopOrientationExpression, OrientationExpression, OrientationSelector,
    normalize_cut_edge_support_with_raised_edge_groups,
    normalize_three_d_expression_cut_support_with_raised_edge_groups, select_indexed_cff_residues,
};
use crate::cff::generation::{ExactCffPreparationKey, PreparationKey, PreparationValue};
use crate::cff::orientations::GraphOrientation;
use crate::cff::surface::{GammaLoopSurfaceCache, LinearEnergyExpr};
use crate::graph::cuts::CutSet;
use crate::graph::three_d_source::{ExactSourceEnergyMapper, ExactSourceMappingContext};
use crate::graph::{
    DeferredSourceOwners, ExactUvSubLmbFrame, FeynmanGraph, FourDDenominator, Graph,
    GraphThreeDSource, LoopMomentumBasis, get_cff_inverse_energy_product_impl,
};
use crate::numerator::energy_degree::{
    EnergyPowerAnalyzer, EnergyPowerAssignmentPlan, PlannedEnergyExpression,
};
use crate::settings::global::OrientationPattern;
use crate::utils::GS;
use crate::uv::Integrands;
use crate::uv::approx::local_4d::CanonicalUvDenominatorClass;
use crate::uv::approx::projected_4d::Local4dProjectionContext;
use color_eyre::Result;
use three_dimensional_reps::thermal::VACUUM_SUBTRACTION;
use three_dimensional_reps::{
    CffEnergyFactorOwnership, CffGlobalPrefactorSign, Generate3DExpressionOptions,
    GeneratedThreeDExpression,
};

pub mod orientations;
mod phase_quench;
pub(crate) use phase_quench::PhaseQuenchedDifference;
//pub mod cut_expression;
pub mod esurface;
pub mod expression;
pub mod generation;
pub mod hsurface;
pub mod surface;
pub mod tree;
mod vertex_set;
pub(crate) use vertex_set::VertexSet;

pub(crate) struct CFFOrientationTerm {
    pub(crate) expression: Atom,
    pub(crate) orientation: OrientationExpression,
    pub(crate) production_orientation_id: Option<OrientationID>,
}

pub struct CFFTerm {
    // Ordinary CFF maps retain production identity for direct-3D localization;
    // exact 4D maps instead remain source-local and share their parent mapper.
    pub(crate) orientations: Vec<CFFOrientationTerm>,
    exact_source_numerator: Option<Arc<PlannedExactSourceNumerator>>,
}

#[derive(PartialEq, Eq, Hash)]
struct ExactNumeratorTemplateBinding {
    context: ExactSourceMappingContext,
    assignment: Arc<EnergyPowerAssignmentPlan>,
}

/// Hash the complete binding once. Equality still checks the exact structure;
/// neither a hash collision nor a cache eviction changes the chosen assignment.
#[derive(Clone)]
pub(crate) struct ExactNumeratorTemplateKey {
    binding: Arc<ExactNumeratorTemplateBinding>,
    hash: u64,
}

impl PartialEq for ExactNumeratorTemplateKey {
    fn eq(&self, other: &Self) -> bool {
        self.hash == other.hash && self.binding == other.binding
    }
}

impl Eq for ExactNumeratorTemplateKey {}

impl Hash for ExactNumeratorTemplateKey {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.hash.hash(state);
    }
}

/// A small allocation binds memo rows to one immutable prepared template.
/// Keeping it alive prevents address reuse without retaining an evicted AST.
#[derive(Clone)]
struct ExactNumeratorTemplateIdentity(Arc<()>);

impl PartialEq for ExactNumeratorTemplateIdentity {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.0, &other.0)
    }
}

impl Eq for ExactNumeratorTemplateIdentity {}

impl Hash for ExactNumeratorTemplateIdentity {
    fn hash<H: Hasher>(&self, state: &mut H) {
        Arc::as_ptr(&self.0).hash(state);
    }
}

#[derive(Clone, PartialEq, Eq, Hash)]
pub(crate) struct ExactNumeratorRowKey {
    template: ExactNumeratorTemplateIdentity,
    node: usize,
    samples: Vec<Atom>,
}

pub(crate) struct PlannedExactSourceNumerator {
    mapper: Arc<ExactSourceEnergyMapper>,
    binding: ExactNumeratorTemplateKey,
    identity: ExactNumeratorTemplateIdentity,
    template: PlannedEnergyExpression,
    parameters: Vec<Atom>,
    dependencies: Vec<Vec<usize>>,
    node_ends: Vec<usize>,
    constants: Vec<Option<Atom>>,
}

impl PlannedExactSourceNumerator {
    /// Localization can merge simple LTD factors into a raised pole. Bound the
    /// immutable assigned template only then, including fixed affine carriers
    /// which depend directly on source-loop energies rather than occurrences.
    fn residue_energy_degree_bounds(
        &self,
        loop_count: usize,
        edge_count: usize,
    ) -> Result<Vec<(usize, usize)>> {
        if self.parameters.len() < loop_count || self.parameters.len() - loop_count > edge_count {
            return Err(eyre::eyre!(
                "exact numerator template samples do not fit the residue energy maps"
            ));
        }
        let analyzer =
            EnergyPowerAnalyzer::for_scalar_parameters(self.parameters.iter().enumerate().map(
                |(index, parameter)| {
                    // Laurent selection appends loop slots after the unchanged
                    // occurrence namespace. Template preparation uses loops first.
                    let slot = if index < loop_count {
                        edge_count + index
                    } else {
                        index - loop_count
                    };
                    (parameter.clone(), EdgeIndex(slot))
                },
            ));
        let numerator = self
            .template
            .map(&mut |_, factor, _| Ok::<_, std::convert::Infallible>(factor.clone()))
            .unwrap();
        Ok(analyzer.analyze_atom(&numerator)?.into_generation_bounds())
    }

    /// Keep the certified ordinary numerator once and describe every residue
    /// through scalar coefficients of its full affine energy maps. In
    /// particular, sampling nodes multiply M rather than replacing it, and
    /// repeated denominator occurrences retain independent coefficient slots.
    fn prepare_parametric(
        &self,
        orientations: &[CFFOrientationTerm],
        scope: &Atom,
    ) -> Result<(Atom, Vec<Atom>, Vec<Vec<Atom>>)> {
        let coefficient = symbol!("gammalooprs::uv::numerator_coefficient"; Scalar);
        let mut captured = false;
        let _ = self.template.map(&mut |_, factor, _| {
            let _ = factor.replace_map(|view, _, _| {
                if let symbolica::atom::AtomView::Fun(function) = view
                    && function.get_symbol() == coefficient
                    && function.get_nargs() == 2
                    && function.get(0) == scope.as_view()
                {
                    captured = true;
                }
            });
            Ok::<_, std::convert::Infallible>(Atom::one())
        });
        if captured {
            return Err(eyre::eyre!(
                "exact numerator coefficient scope {scope} is already in use"
            ));
        }
        let required = &self.dependencies[0];
        let Some(first) = orientations.first() else {
            return Err(eyre::eyre!("exact numerator family has no residue rows"));
        };
        let loop_count = first.orientation.loop_energy_map.len();
        let edge_count = first.orientation.edge_energy_map.len();
        let mut support = BTreeMap::new();
        for (row, orientation) in orientations.iter().enumerate() {
            let orientation = &orientation.orientation;
            if orientation.loop_energy_map.len() != loop_count
                || orientation.edge_energy_map.len() != edge_count
            {
                return Err(eyre::eyre!(
                    "exact numerator family has inconsistent affine map lengths"
                ));
            }
            // Validate the source's exact coordinate and occurrence bindings
            // before preparing even an identically zero sample row.
            self.mapper.sample_energies(
                &orientation.loop_energy_map,
                &orientation.edge_energy_map,
                required,
            )?;
            for &slot in required {
                let energy = if slot < loop_count {
                    &orientation.loop_energy_map[slot]
                } else {
                    &orientation.edge_energy_map[slot - loop_count]
                }
                .clone()
                .canonical();
                let coefficients = energy
                    .internal_terms
                    .iter()
                    .map(|(edge, value)| (0, usize::from(*edge), value))
                    .chain(
                        energy
                            .external_terms
                            .iter()
                            .map(|(edge, value)| (1, usize::from(*edge), value)),
                    )
                    .chain([
                        (2, 0, &energy.uniform_scale_coeff),
                        (3, 0, &energy.constant),
                    ]);
                for (kind, edge, value) in coefficients {
                    let value = Atom::num(value.clone());
                    if !value.is_zero() {
                        support
                            .entry((slot, kind, edge))
                            .or_insert_with(|| vec![Atom::Zero; orientations.len()])[row] = value;
                    }
                }
            }
        }
        let mut parameters = Vec::with_capacity(support.len());
        let mut rows = vec![Vec::with_capacity(support.len()); orientations.len()];
        let mut samples = required
            .iter()
            .copied()
            .map(|slot| (slot, Atom::Zero))
            .collect::<BTreeMap<_, _>>();
        for ((slot, kind, edge), values) in support {
            let mut unit = LinearEnergyExpr::zero();
            match kind {
                0 => unit.internal_terms.push((EdgeIndex(edge), 1.into())),
                1 => unit.external_terms.push((EdgeIndex(edge), 1.into())),
                2 => unit.uniform_scale_coeff = 1.into(),
                3 => unit.constant = 1.into(),
                _ => unreachable!(),
            }
            // The existing source mapper remains the only authority for exact
            // OSE aliases and affine external shifts, including UV class IDs.
            let basis = self.mapper.source_energy_atom(&unit);
            // A loop coordinate which every residue translates by the same
            // external energy must cancel that translation in the body. As an
            // argument it would leave a spurious rank in the external contour.
            if kind == 1 && values.windows(2).all(|pair| pair[0] == pair[1]) {
                *samples.get_mut(&slot).unwrap() += &values[0] * basis;
                continue;
            }
            // The scope is part of the formal itself, so expression-local
            // persistence retains it even after this family is recomposed.
            let parameter = coefficient.call_args([scope.clone(), Atom::num(parameters.len())]);
            *samples.get_mut(&slot).unwrap() += &parameter * basis;
            parameters.push(parameter);
            for (arguments, value) in rows.iter_mut().zip(values) {
                arguments.push(value);
            }
        }
        let mapped = self.map_template(&self.template, &samples, &mut 0, &mut None);
        Ok((
            self.mapper.set_inactive_loop_energies_to_zero(mapped),
            parameters,
            rows,
        ))
    }

    /// Return the certified template and its separate build/cache costs so
    /// candidate selection can charge discarded preparation without duplication.
    fn prepare(
        mapper: Arc<ExactSourceEnergyMapper>,
        assignment: Arc<EnergyPowerAssignmentPlan>,
        context: Option<&mut Local4dProjectionContext>,
    ) -> Result<(Arc<Self>, Duration, Duration)> {
        let started = Instant::now();
        let binding = ExactNumeratorTemplateBinding {
            context: mapper.mapping_context()?,
            assignment,
        };
        let mut hash = std::hash::DefaultHasher::new();
        binding.hash(&mut hash);
        let key = ExactNumeratorTemplateKey {
            binding: Arc::new(binding),
            hash: hash.finish(),
        };
        let cache_key = PreparationKey::Numerator(key.clone());
        let mut context = context;
        if let Some(context) = context.as_deref_mut()
            && let Some(PreparationValue::Numerator(template)) =
                context.preparations.get(&cache_key)
        {
            let template = Arc::clone(template);
            drop(cache_key);
            drop(key);
            let cache_time = started.elapsed();
            context.preparations.cache_time += cache_time;
            crate::debug_tags!(#generation, #uv, #local, #four_d, #profile;
                stage = "numerator_template",
                cache_hit = true,
                elapsed_ms = cache_time.as_secs_f64() * 1000.0,
                cache_work_ms = cache_time.as_secs_f64() * 1000.0,
                template_build_ms = 0.0,
                "Reused immutable exact-source numerator template"
            );
            return Ok((template, Duration::ZERO, cache_time));
        }
        let build_started = Instant::now();
        let (template, parameters) = mapper.prepare_numerator(&key.binding.assignment)?;
        let mut prepared = Self {
            mapper,
            binding: key.clone(),
            identity: ExactNumeratorTemplateIdentity(Arc::new(())),
            template,
            parameters,
            dependencies: Vec::new(),
            node_ends: Vec::new(),
            constants: Vec::new(),
        };
        Self::parameter_dependencies(
            &prepared.template,
            &prepared.parameters,
            &mut prepared.dependencies,
            &mut prepared.node_ends,
            &mut prepared.constants,
        );
        let build_time = build_started.elapsed();
        let bytes = prepared.accounted_bytes()?;
        let prepared = Arc::new(prepared);
        if let Some(context) = context.as_deref_mut() {
            context.numerator_template_builds += 1;
            context.preparations.insert(
                cache_key,
                PreparationValue::Numerator(Arc::clone(&prepared)),
                bytes,
            );
        }
        let elapsed = started.elapsed();
        let cache_time = elapsed.saturating_sub(build_time);
        if let Some(context) = context {
            context.preparations.cache_time += cache_time;
        }
        crate::debug_tags!(#generation, #uv, #local, #four_d, #profile;
            stage = "numerator_template",
            cache_hit = false,
            template_nodes = prepared.dependencies.len(),
            parameters = prepared.parameters.len(),
            accounted_bytes = bytes,
            elapsed_ms = elapsed.as_secs_f64() * 1000.0,
            cache_work_ms = cache_time.as_secs_f64() * 1000.0,
            template_build_ms = build_time.as_secs_f64() * 1000.0,
            "Prepared immutable exact-source numerator template"
        );
        Ok((prepared, build_time, cache_time))
    }

    fn parameter_dependencies(
        expression: &PlannedEnergyExpression,
        parameters: &[Atom],
        nodes: &mut Vec<Vec<usize>>,
        node_ends: &mut Vec<usize>,
        constants: &mut Vec<Option<Atom>>,
    ) -> usize {
        let node = nodes.len();
        nodes.push(Vec::new());
        node_ends.push(0);
        constants.push(None);
        let (dependencies, constant) = match expression {
            PlannedEnergyExpression::Factor { expression, .. } => {
                let mut used = BTreeSet::new();
                let _ = expression.replace_map(|view, _, _| {
                    if let Some(index) = parameters
                        .iter()
                        .position(|parameter| parameter.as_view() == view)
                    {
                        used.insert(index);
                    }
                });
                let constant = used.is_empty().then(|| expression.clone());
                (used, constant)
            }
            PlannedEnergyExpression::Add(children)
            | PlannedEnergyExpression::Mul(children)
            | PlannedEnergyExpression::MultilinearFunction {
                arguments: children,
                ..
            } => {
                let children = children
                    .iter()
                    .map(|child| {
                        Self::parameter_dependencies(child, parameters, nodes, node_ends, constants)
                    })
                    .collect::<Vec<_>>();
                let dependencies = children
                    .iter()
                    .flat_map(|child| nodes[*child].iter().copied())
                    .collect::<BTreeSet<_>>();
                let constant = dependencies.is_empty().then(|| match expression {
                    PlannedEnergyExpression::Add(_) => {
                        children.iter().fold(Atom::Zero, |sum, child| {
                            sum + constants[*child].as_ref().unwrap()
                        })
                    }
                    PlannedEnergyExpression::Mul(_) => {
                        children.iter().fold(Atom::one(), |product, child| {
                            product * constants[*child].as_ref().unwrap()
                        })
                    }
                    PlannedEnergyExpression::MultilinearFunction { symbol, .. } => {
                        let mut builder = FunctionBuilder::new(*symbol);
                        for child in &children {
                            builder =
                                builder.add_arg(constants[*child].as_ref().unwrap().as_view());
                        }
                        builder.finish()
                    }
                    _ => unreachable!(),
                });
                (dependencies, constant)
            }
            PlannedEnergyExpression::Repeat { base, exponent } => {
                let child =
                    Self::parameter_dependencies(base, parameters, nodes, node_ends, constants);
                (
                    nodes[child].iter().copied().collect(),
                    constants[child]
                        .as_ref()
                        .map(|constant| constant.pow(*exponent as u64)),
                )
            }
        };
        nodes[node] = dependencies.iter().copied().collect();
        node_ends[node] = nodes.len();
        constants[node] = constant;
        node
    }

    fn accounted_bytes(&self) -> Result<usize> {
        // The binding and the owned mapper both retain source coordinates and
        // replacements. Arc key copies share the binding payload.
        Ok(std::mem::size_of::<Self>()
            + 128
            + 2 * std::mem::size_of::<PreparationKey>()
            + std::mem::size_of::<PreparationValue>()
            + self.binding.binding.context.accounted_bytes()
            + self.mapper.accounted_bytes()?
            + self.binding.binding.assignment.accounted_bytes()
            + self.template.accounted_bytes()
            + self.parameters.capacity() * std::mem::size_of::<Atom>()
            + self
                .parameters
                .iter()
                .map(|atom| atom.as_view().get_byte_size())
                .sum::<usize>()
            + self.dependencies.capacity() * std::mem::size_of::<Vec<usize>>()
            + self
                .dependencies
                .iter()
                .map(|indices| indices.capacity() * std::mem::size_of::<usize>())
                .sum::<usize>()
            + self.node_ends.capacity() * std::mem::size_of::<usize>()
            + self.constants.capacity() * std::mem::size_of::<Option<Atom>>()
            + self
                .constants
                .iter()
                .flatten()
                .map(|atom| atom.as_view().get_byte_size())
                .sum::<usize>())
    }

    fn sample(
        &self,
        orientation: &OrientationExpression,
        context: Option<&mut Local4dProjectionContext>,
    ) -> Result<Atom> {
        let started = Instant::now();
        let required = &self.dependencies[0];
        let values = self.mapper.sample_energies(
            &orientation.loop_energy_map,
            &orientation.edge_energy_map,
            required,
        )?;
        let samples = required
            .iter()
            .copied()
            .zip(values)
            .collect::<BTreeMap<_, _>>();
        let mut cache = context.map(|context| &mut context.numerator_rows);
        let mapped = self.map_template(&self.template, &samples, &mut 0, &mut cache);
        let mapped = self.mapper.set_inactive_loop_energies_to_zero(mapped);
        crate::debug_tags!(#generation, #uv, #local, #four_d, #profile;
            stage = "numerator_row_mapping",
            required_energies = required.len(),
            elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
            "Mapped one exact-source residue sample"
        );
        Ok(mapped)
    }

    fn map_template(
        &self,
        expression: &PlannedEnergyExpression,
        samples: &BTreeMap<usize, Atom>,
        next_node: &mut usize,
        cache: &mut Option<&mut generation::GenerationCache<ExactNumeratorRowKey, Atom>>,
    ) -> Atom {
        let node = *next_node;
        *next_node += 1;
        if let Some(constant) = &self.constants[node] {
            *next_node = self.node_ends[node];
            return constant.clone();
        }
        let lookup_started = cache.as_ref().map(|_| Instant::now());
        let key = cache.as_ref().map(|_| ExactNumeratorRowKey {
            template: self.identity.clone(),
            node,
            samples: self.dependencies[node]
                .iter()
                .map(|index| samples[index].clone())
                .collect(),
        });
        if let Some(cache) = cache.as_deref_mut() {
            let value = cache.get(key.as_ref().unwrap()).cloned();
            if let Some(value) = value {
                *next_node = self.node_ends[node];
                drop(key);
                cache.cache_time += lookup_started.unwrap().elapsed();
                return value;
            }
            cache.cache_time += lookup_started.unwrap().elapsed();
        }
        let mapped = match expression {
            PlannedEnergyExpression::Factor { expression, .. } => {
                let dependencies = &self.dependencies[node];
                if dependencies.is_empty() {
                    return expression.clone();
                }
                expression.replace_map(|view, _, output| {
                    for index in dependencies {
                        if self.parameters[*index].as_view() == view {
                            **output = samples[index].clone();
                            return;
                        }
                    }
                })
            }
            PlannedEnergyExpression::Add(children) => {
                children.iter().fold(Atom::Zero, |sum, child| {
                    sum + self.map_template(child, samples, next_node, cache)
                })
            }
            PlannedEnergyExpression::Mul(children) => {
                children.iter().fold(Atom::one(), |product, child| {
                    product * self.map_template(child, samples, next_node, cache)
                })
            }
            PlannedEnergyExpression::MultilinearFunction { symbol, arguments } => {
                let mut builder = FunctionBuilder::new(*symbol);
                for child in arguments {
                    builder = builder.add_arg(self.map_template(child, samples, next_node, cache));
                }
                builder.finish()
            }
            PlannedEnergyExpression::Repeat { base, exponent } => self
                .map_template(base, samples, next_node, cache)
                .pow(*exponent as u64),
        };
        if let Some(cache) = cache.as_deref_mut() {
            let insertion_started = Instant::now();
            let key = key.unwrap();
            let bytes = 2
                * (std::mem::size_of::<ExactNumeratorRowKey>()
                    + key.samples.capacity() * std::mem::size_of::<Atom>()
                    + key
                        .samples
                        .iter()
                        .map(|atom| atom.as_view().get_byte_size())
                        .sum::<usize>())
                + std::mem::size_of::<Atom>()
                + mapped.as_view().get_byte_size()
                + 96;
            if cache.can_retain(bytes) {
                cache.insert(key, mapped.clone(), bytes);
            } else {
                drop(key);
            }
            cache.cache_time += insertion_started.elapsed();
        }
        mapped
    }
}

impl CFFTerm {
    /// Original propagator sources admit physical occurrence maps only when
    /// those maps reconstruct the complete numerator plan exactly. In
    /// particular, equal-momentum raised occurrences cannot be identified.
    pub(crate) fn certified_original_source_energy_rows(
        &self,
        numerator: &Atom,
        edge_count: usize,
    ) -> Result<Vec<Vec<Atom>>> {
        let planned = self.exact_source_numerator.as_ref().ok_or_else(|| {
            eyre::eyre!("an original component source requires its exact numerator plan")
        })?;
        self.orientations.iter().map(|orientation| {
            let source = &orientation.orientation;
            let sampled = planned.mapper.map_numerator(
                &source.loop_energy_map, &source.edge_energy_map, numerator,
            )?;
            if sampled != planned.sample(source, None)? {
                return Err(eyre::eyre!(
                    "original component occurrence maps do not reconstruct the factorized source numerator"
                ));
            }
            (0..edge_count).map(|edge| {
                planned.mapper.map_numerator(
                    &source.loop_energy_map, &source.edge_energy_map,
                    &GS.emr_mom(EdgeIndex(edge), GS.cind(0)),
                )
            }).collect()
        }).collect()
    }

    pub(crate) fn prepare_exact_source_numerator(
        &self,
        scope: &Atom,
    ) -> Result<(Atom, Vec<Atom>, Vec<Vec<Atom>>)> {
        self.exact_source_numerator
            .as_ref()
            .ok_or_else(|| eyre::eyre!("ordinary CFF term has no exact-source numerator plan"))?
            .prepare_parametric(&self.orientations, scope)
    }

    #[cfg(test)]
    pub(crate) fn map_exact_source_atom(
        &self,
        orientation: &OrientationExpression,
        atom: &Atom,
    ) -> Result<Atom> {
        let planned = self
            .exact_source_numerator
            .as_ref()
            .ok_or_else(|| eyre::eyre!("ordinary CFF term has no exact-source numerator map"))?;
        planned.mapper.map_numerator(
            &orientation.loop_energy_map,
            &orientation.edge_energy_map,
            atom,
        )
    }

    #[cfg(test)]
    pub(crate) fn map_exact_source_physical_loop_lift_energies(
        &self,
        orientation: &OrientationExpression,
        physical_edges: impl IntoIterator<Item = EdgeIndex>,
    ) -> Result<Vec<(EdgeIndex, Atom)>> {
        let planned = self
            .exact_source_numerator
            .as_ref()
            .ok_or_else(|| eyre::eyre!("ordinary CFF term has no exact-source numerator map"))?;
        planned.mapper.map_physical_owner_loop_lift_energies(
            &orientation.loop_energy_map,
            &orientation.edge_energy_map,
            physical_edges,
        )
    }

    #[cfg(test)]
    pub(crate) fn map_exact_source_numerator(
        &self,
        orientation: &OrientationExpression,
        context: Option<&mut Local4dProjectionContext>,
    ) -> Result<Atom> {
        let planned = self
            .exact_source_numerator
            .as_ref()
            .ok_or_else(|| eyre::eyre!("ordinary CFF term has no exact-source numerator plan"))?;
        planned.sample(orientation, context)
    }

    pub fn expression_with_selectors(&self) -> Atom {
        self.orientations
            .iter()
            .map(|term| {
                let selector = term.production_orientation_id.map_or_else(
                    || term.orientation.data.orientation.orientation_thetas(),
                    OrientationID::atom,
                );
                term.expression.clone() * selector
            })
            .reduce(|left, right| left + right)
            .unwrap_or(Atom::Zero)
    }
}

#[derive(
    Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug, Hash, Encode, Decode, Serialize, Deserialize,
)]
// This describes the combinations of residues that are selected.
pub struct CutCFFIndex {
    pub left_threshold_order: Option<usize>,
    pub right_threshold_order: Option<usize>,
    pub lu_cut_order: Option<usize>,
}

impl CutCFFIndex {
    pub fn new_all_none() -> Self {
        Self {
            left_threshold_order: None,
            right_threshold_order: None,
            lu_cut_order: None,
        }
    }
}

impl Display for CutCFFIndex {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let mut parts = vec![];
        if let Some(order) = self.lu_cut_order {
            parts.push(format!("lu_cut_{}", order));
        }

        if let Some(order) = self.left_threshold_order {
            parts.push(format!("left_th_{}", order));
        }

        if let Some(order) = self.right_threshold_order {
            parts.push(format!("right_th_{}", order));
        }

        if parts.is_empty() {
            write!(f, "")
        } else {
            write!(f, "{}", parts.join("_"))
        }
    }
}

/// Namespace used by the energy-degree bounds supplied to a CFF source.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum CffEnergyBoundSourceKind {
    /// Source IDs are physical graph-edge IDs.
    PhysicalGraph,
    /// Source IDs are exact four-dimensional denominator-occurrence IDs.
    ExactFourD,
}

/// Transient diagnostic record for one CFF generation source.
///
/// Exact four-dimensional Taylor terms can contain several denominator
/// occurrences owned by one physical edge. The CFF generator must receive the
/// selected certified assignment in that occurrence namespace, while the physical-parent
/// bounds remain useful for checking the numerator analysis. Keeping both
/// explicitly prevents occurrence IDs from being mistaken for physical edges.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct CffEnergyDegreeBoundReport {
    pub source_kind: CffEnergyBoundSourceKind,
    pub physical_parent_bounds: Vec<(usize, usize)>,
    pub assigned_cff_source_bounds: Vec<(usize, usize)>,
}

pub struct CutCFF {
    pub terms: BTreeMap<CutCFFIndex, CFFTerm>,
    pub(crate) energy_degree_bound_report: CffEnergyDegreeBoundReport,
    // Terms retain the shared-core contour convention for exact-CFF users and
    // normalization oracles. GammaLoop production consumes this typed bridge
    // only when localizing either the direct-3D or exact-4D route.
    production_prefactor_bridge: CffGlobalPrefactorSign,
}

impl CutCFF {
    /// Transform each completed thermal weight before UV Taylor operations.
    /// This consumes a freshly converted CFF: the phase-quenched difference
    /// must act once, and also annihilates the vacuum contribution.
    pub(crate) fn with_medium_projection(
        mut self,
        vacuum_subtraction: bool,
        phase_quenched_difference: Option<&PhaseQuenchedDifference>,
    ) -> Result<Self> {
        for term in self.terms.values_mut() {
            for orientation in &mut term.orientations {
                if let Some(projection) = phase_quenched_difference {
                    orientation.expression = projection.apply(&orientation.expression)?;
                } else if vacuum_subtraction {
                    orientation.expression = orientation
                        .expression
                        .replace_multiple(&*VACUUM_SUBTRACTION);
                }
            }
        }
        Ok(self)
    }

    /// Convert a generated CFF into GammaLoop's scalar-denominator convention.
    ///
    /// Together with the energy factors below this yields the signed
    /// `dq0/(2*pi*i)` contour. Physical amplitudes restore `dq0/(2*pi)`
    /// through a separate `i` per integrated loop energy.
    ///
    /// `three-dimensional-reps` writes every source with positive local
    /// `1/(2E_i)` factors. For an ordinary CFF, surface conversion removes
    /// those factors and `Graph::cff` restores the historical global
    /// `1/prod(-2E_i)` product. Its `(-1)^N` is therefore already explicit in
    /// the converted expression. A generalized CFF must retain its factors on
    /// each variant because contact terms need not have the same half-edge
    /// support; in that case the same `(-1)^N` conversion is supplied here.
    ///
    /// Each component supplies its numerator-bound-independent source frame,
    /// `(-1)^(r-1)` for surviving denominator rank `r`. Generalized core signs
    /// are already encoded in the raw Laurent functional, so unused numerator-rank
    /// allowances cannot change this conversion. Energy-factor ownership controls
    /// only the explicit `(-1)^N` conversion above.
    fn gamma_loop_prefactor_conversion<E, H>(
        generated: &GeneratedThreeDExpression<E, H>,
    ) -> CffGlobalPrefactorSign {
        // LTD already carries the signed dq0/(2*pi*i) contour, including its
        // basis-local positive energy factors. Only CFF needs the source-frame
        // bridge below; the physical i-per-loop normalization is shared.
        if generated.representation == three_dimensional_reps::RepresentationMode::Ltd {
            return CffGlobalPrefactorSign::default();
        }
        let retained_positive_energy_factors =
            generated.energy_factor_ownership == CffEnergyFactorOwnership::VariantLocal;
        generated.energy_factor_components.iter().fold(
            CffGlobalPrefactorSign::default(),
            |conversion, component| {
                conversion
                    .product(CffGlobalPrefactorSign::from_exponent(
                        component.internal_edge_ids.len()
                            * usize::from(retained_positive_energy_factors),
                    ))
                    .product(component.source_frame)
            },
        )
    }

    pub(crate) const fn production_prefactor_factor(&self) -> i64 {
        self.production_prefactor_bridge.factor()
    }

    pub fn expression_with_selectors(&self) -> Integrands {
        let production_prefactor = Atom::num(self.production_prefactor_factor());
        self.terms
            .iter()
            .map(|(index, term)| {
                (
                    *index,
                    term.expression_with_selectors() * &production_prefactor,
                )
            })
            .collect()
    }
}

impl Graph {
    pub(crate) fn cff_from_production_expression(
        &self,
        production: &GeneratedThreeDExpression<esurface::Esurface, hsurface::Hsurface>,
        cutset: &CutSet,
        orientation_pattern: &OrientationPattern,
    ) -> Result<CutCFF> {
        let production_prefactor_bridge = CutCFF::gamma_loop_prefactor_conversion(production);
        let contract_subgraph = self.tree_edges.subtract(&self.initial_state_cut);
        let contract_edges = self
            .iter_edges_of(&contract_subgraph)
            .filter_map(|(pair, edge_id, _)| pair.is_paired().then_some(edge_id))
            .collect::<Vec<_>>();
        let mut cff = production.expression.clone();
        normalize_three_d_expression_cut_support_with_raised_edge_groups(
            &mut cff,
            &self.get_raised_edge_groups(),
        );
        let residues = select_indexed_cff_residues(
            cff,
            cutset,
            production.representation,
            &self.get_raised_edge_groups(),
            || {
                if !production.source_energy_degree_bounds.is_empty() {
                    return Ok(production.source_energy_degree_bounds.clone());
                }
                // Simple LTD generation needs no degree information. Localizing
                // several physical surfaces can merge its remaining factors into
                // a raised pole, whose numerator jet needs bounds only now.
                let numerator = self.production_numerator_atom_for_full_3d_expression();
                Ok(self
                    .automatic_numerator_energy_degree_bounds_in_atoms_excluding_with_min_degree(
                        [&numerator],
                        self.iter_external_energy_edges(),
                        1,
                    )?)
            },
        )?;
        let graph_without_is_cut = self
            .underlying
            .full_filter()
            .subtract(&self.initial_state_cut.left)
            .subtract(&self.initial_state_cut.right);
        let cff_loop_number = self
            .get_loop_number()
            .saturating_sub(self.cyclotomatic_number(&contract_subgraph));
        let cff_phase = Atom::i().pow(cff_loop_number as i64);
        let cff_normalization = cff_phase / (Atom::var(GS.pi) * 2).pow(3 * cff_loop_number as i64);
        let cff_energy_factor = match production.energy_factor_ownership {
            CffEnergyFactorOwnership::GlobalSourceProduct => {
                get_cff_inverse_energy_product_impl(self, &graph_without_is_cut, &contract_edges)
            }
            CffEnergyFactorOwnership::VariantLocal => Atom::num(1),
        };

        let mut terms = BTreeMap::new();
        for (cut_cff_index, expr) in residues {
            let replacement_rules = if cutset.canonicalize_external_shifts {
                expr.surfaces
                    .get_all_replacements_gs_in_lmb(&[], &self.loop_momentum_basis)
            } else {
                expr.surfaces.get_all_replacements_gs(&[])
            };
            let mut cff_term = CFFTerm {
                orientations: Vec::new(),
                exact_source_numerator: None,
            };
            for (orientation_index, orientation) in expr.orientations.into_iter().enumerate() {
                if !orientation_pattern.filter_orientation(&orientation.data.orientation) {
                    continue;
                }
                let expression = orientation
                    .to_atom_gs()
                    .replace_multiple(&replacement_rules)
                    * &cff_energy_factor
                    * &cff_normalization;
                cff_term.orientations.push(CFFOrientationTerm {
                    expression,
                    orientation,
                    production_orientation_id: (production.representation
                        == three_dimensional_reps::RepresentationMode::Cff)
                        .then_some(OrientationID(orientation_index)),
                });
            }
            terms.insert(cut_cff_index, cff_term);
        }

        Ok(CutCFF {
            terms,
            energy_degree_bound_report: CffEnergyDegreeBoundReport {
                source_kind: CffEnergyBoundSourceKind::PhysicalGraph,
                physical_parent_bounds: production.source_energy_degree_bounds.clone(),
                assigned_cff_source_bounds: production.source_energy_degree_bounds.clone(),
            },
            production_prefactor_bridge,
        })
    }

    #[cfg(test)]
    pub(crate) fn cff_from_4d_denominators(
        &mut self,
        denominators: &[FourDDenominator],
        cutset: &CutSet,
        options: &Generate3DExpressionOptions,
        analysis_numerator: &Atom,
    ) -> Result<(CutCFF, linnet::half_edge::subgraph::SuBitGraph)> {
        self.cff_from_4d_denominators_in_uv_edges(
            denominators,
            [],
            cutset,
            options,
            analysis_numerator,
            None,
        )
    }

    #[cfg(test)]
    pub(crate) fn cff_from_4d_denominators_in_uv_edges(
        &mut self,
        denominators: &[FourDDenominator],
        uv_edges: impl IntoIterator<Item = EdgeIndex>,
        cutset: &CutSet,
        options: &Generate3DExpressionOptions,
        analysis_numerator: &Atom,
        context: Option<&mut Local4dProjectionContext>,
    ) -> Result<(CutCFF, linnet::half_edge::subgraph::SuBitGraph)> {
        self.cff_from_4d_denominators_in_uv_edges_and_boundaries(
            denominators,
            uv_edges,
            [],
            cutset,
            options,
            analysis_numerator,
            context,
        )
    }

    /// Generate an exact CFF while retaining the crown of a non-vacuum UV
    /// source. Vacuum Taylor terms use the boundary-free wrapper above.
    #[cfg(test)]
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn cff_from_4d_denominators_in_uv_edges_and_boundaries(
        &mut self,
        denominators: &[FourDDenominator],
        uv_edges: impl IntoIterator<Item = EdgeIndex>,
        uv_boundary_hedges: impl IntoIterator<Item = Hedge>,
        cutset: &CutSet,
        options: &Generate3DExpressionOptions,
        analysis_numerator: &Atom,
        context: Option<&mut Local4dProjectionContext>,
    ) -> Result<(CutCFF, linnet::half_edge::subgraph::SuBitGraph)> {
        self.cff_from_4d_denominators_in_uv_coordinates(
            denominators,
            uv_edges,
            uv_boundary_hedges,
            None,
            cutset,
            options,
            analysis_numerator,
            context,
            &[],
            &BTreeMap::new(),
            &DeferredSourceOwners::default(),
        )
    }

    /// Generate a proper-subgraph exact CFF in its sub-LMB coordinates. Crown
    /// momenta are external in this source and remain available to the later
    /// outer CFF instead of being treated as inactive child loop energies.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn cff_from_4d_denominators_in_uv_sub_lmb(
        &mut self,
        denominators: &[FourDDenominator],
        uv_edges: impl IntoIterator<Item = EdgeIndex>,
        uv_boundary_hedges: impl IntoIterator<Item = Hedge>,
        sub_lmb: &LoopMomentumBasis,
        frame: ExactUvSubLmbFrame,
        cutset: &CutSet,
        options: &Generate3DExpressionOptions,
        analysis_numerator: &Atom,
        context: Option<&mut Local4dProjectionContext>,
        classes: &[CanonicalUvDenominatorClass],
        fixed_external_momenta: &BTreeMap<EdgeIndex, Atom>,
    ) -> Result<(CutCFF, linnet::half_edge::subgraph::SuBitGraph)> {
        self.cff_from_4d_denominators_in_uv_coordinates(
            denominators,
            uv_edges,
            uv_boundary_hedges,
            Some((sub_lmb, frame)),
            cutset,
            options,
            analysis_numerator,
            context,
            classes,
            fixed_external_momenta,
            &DeferredSourceOwners::default(),
        )
    }

    /// Generate the exact CFF of an enclosing component before the components it
    /// contains. Payloads of `deferred` owners stay factorized coefficients, and
    /// their loop coordinates remain external momenta of this source.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn cff_from_4d_denominators_before_deferred_owners(
        &mut self,
        denominators: &[FourDDenominator],
        uv_edges: impl IntoIterator<Item = EdgeIndex>,
        uv_boundary_hedges: impl IntoIterator<Item = Hedge>,
        sub_lmb: &LoopMomentumBasis,
        frame: ExactUvSubLmbFrame,
        cutset: &CutSet,
        options: &Generate3DExpressionOptions,
        analysis_numerator: &Atom,
        context: Option<&mut Local4dProjectionContext>,
        classes: &[CanonicalUvDenominatorClass],
        fixed_external_momenta: &BTreeMap<EdgeIndex, Atom>,
        deferred: &DeferredSourceOwners,
    ) -> Result<(CutCFF, linnet::half_edge::subgraph::SuBitGraph)> {
        self.cff_from_4d_denominators_in_uv_coordinates(
            denominators,
            uv_edges,
            uv_boundary_hedges,
            Some((sub_lmb, frame)),
            cutset,
            options,
            analysis_numerator,
            context,
            classes,
            fixed_external_momenta,
            deferred,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn cff_from_4d_denominators_in_uv_coordinates(
        &mut self,
        denominators: &[FourDDenominator],
        uv_edges: impl IntoIterator<Item = EdgeIndex>,
        uv_boundary_hedges: impl IntoIterator<Item = Hedge>,
        coordinates: Option<(&LoopMomentumBasis, ExactUvSubLmbFrame)>,
        cutset: &CutSet,
        options: &Generate3DExpressionOptions,
        analysis_numerator: &Atom,
        context: Option<&mut Local4dProjectionContext>,
        classes: &[CanonicalUvDenominatorClass],
        fixed_external_momenta: &BTreeMap<EdgeIndex, Atom>,
        deferred: &DeferredSourceOwners,
    ) -> Result<(CutCFF, linnet::half_edge::subgraph::SuBitGraph)> {
        let (
            generated,
            physical_surfaces,
            physical_energy_edges,
            physical_ose_coordinates,
            exact_source_numerator,
            inverse_energy_product,
            cff_loop_number,
            contract_subgraph,
            energy_degree_bound_report,
            physical_cut_support_edges,
            production_prefactor_bridge,
        ) = {
            let mut context = context;
            let source_started = Instant::now();
            let key = Arc::new(ExactCffPreparationKey {
                denominators: denominators.to_vec(),
                uv_edges: uv_edges
                    .into_iter()
                    .collect::<BTreeSet<_>>()
                    .into_iter()
                    .collect(),
                boundary_hedges: uv_boundary_hedges
                    .into_iter()
                    .collect::<BTreeSet<_>>()
                    .into_iter()
                    .collect(),
                coordinates: coordinates.map(|(lmb, frame)| (lmb.clone(), frame)),
                fixed_external_momenta: fixed_external_momenta.clone(),
                deferred_owners: deferred.clone(),
                classes: classes.to_vec(),
                numerator: analysis_numerator.clone(),
                options: options.clone(),
            });
            let cache_key = PreparationKey::Source(Arc::clone(&key));
            let cached = context
                .as_deref_mut()
                .and_then(|context| context.preparations.get(&cache_key))
                .map(|entry| match entry {
                    PreparationValue::Source(preparation) => Arc::clone(preparation),
                    _ => unreachable!("preparation key and value kinds agree"),
                });
            let cache_hit = cached.is_some();
            #[cfg(test)]
            if let Some(context) = context.as_deref_mut()
                && context.certify_denominator_reconstruction
            {
                eyre::ensure!(
                    context.denominator_reconstruction_certificates
                        == context.source_preparation_builds,
                    "an opted-in context contains an uncertified source preparation"
                );
            }
            let mut source_build_time = Duration::ZERO;
            let mut analysis_preparation_time = Duration::ZERO;
            let preparation = if let Some(preparation) = cached {
                drop(cache_key);
                drop(key);
                preparation
            } else {
                let reconstruction_started = Instant::now();
                let source = if let Some((sub_lmb, frame)) = &key.coordinates {
                    GraphThreeDSource::from_exact_denominators_in_uv_sub_lmb(
                        self,
                        &key.denominators,
                        key.uv_edges.iter().copied(),
                        key.boundary_hedges.iter().copied(),
                        sub_lmb,
                        *frame,
                    )?
                } else {
                    GraphThreeDSource::from_exact_denominators_in_uv_edges_and_boundaries(
                        self,
                        &key.denominators,
                        key.uv_edges.iter().copied(),
                        key.boundary_hedges.iter().copied(),
                    )?
                }
                .with_fixed_external_momenta(&key.fixed_external_momenta)?
                .with_deferred_owners(&key.deferred_owners);
                #[cfg(test)]
                if let Some(context) = context.as_deref_mut()
                    && context.certify_denominator_reconstruction
                {
                    source.certify_denominator_reconstruction(classes)?;
                    context.denominator_reconstruction_certificates += 1;
                }
                source_build_time = reconstruction_started.elapsed();
                if let Some(context) = context.as_deref_mut() {
                    context.shared_preparation_time += source_build_time;
                }
                // Capacity analysis and certified assignment planning below
                // depend on the requested representation and keep its timing.
                let preparation_started = Instant::now();
                let preparation = Arc::new(self.prepare_3d_expression_for_4d_term(
                    &source,
                    options,
                    analysis_numerator,
                    classes,
                )?);
                analysis_preparation_time = preparation_started.elapsed();
                if let Some(context) = context.as_deref_mut() {
                    let bytes = key.accounted_bytes()
                        + preparation.accounted_bytes()?
                        + 2 * std::mem::size_of::<PreparationKey>()
                        + std::mem::size_of::<PreparationValue>()
                        + 128;
                    context.source_preparation_builds += 1;
                    context.preparations.insert(
                        cache_key,
                        PreparationValue::Source(Arc::clone(&preparation)),
                        bytes,
                    );
                }
                drop(source);
                drop(key);
                preparation
            };
            let request_time = source_started.elapsed();
            let cache_time =
                request_time.saturating_sub(source_build_time + analysis_preparation_time);
            if let Some(context) = context.as_deref_mut() {
                context.preparations.cache_time += cache_time;
            }
            crate::debug_tags!(#generation, #uv, #local, #four_d, #profile;
                stage = "source_reconstruction",
                graph = %self.name,
                denominator_occurrences = denominators.len(),
                classes = classes.len(),
                cache_hit,
                elapsed_ms = source_build_time.as_secs_f64() * 1000.0,
                analysis_preparation_ms = analysis_preparation_time.as_secs_f64() * 1000.0,
                request_elapsed_ms = request_time.as_secs_f64() * 1000.0,
                cache_work_ms = cache_time.as_secs_f64() * 1000.0,
                "Prepared certified exact denominator source incidence and numerator analysis"
            );
            let (generated, exact_source_numerator, _, energy_degree_bound_report) =
                self.generate_3d_expression_for_4d_term(&preparation, context)?;
            let physical_surfaces = generated
                .expression
                .surfaces
                .linear_surface_cache
                .iter()
                .map(|surface| {
                    surface
                        .expression
                        .internal_terms
                        .iter()
                        .all(|(edge, _)| {
                            preparation
                                .physical_surface_edges
                                .contains(&usize::from(*edge))
                        })
                        .then(|| {
                            let mut surface = surface.clone();
                            surface.expression = surface.expression.remap_energy_edges(
                                &preparation.physical_energy_edges.internal,
                                &BTreeMap::new(),
                            );
                            surface
                        })
                })
                .collect::<Vec<_>>();
            let physical_energy_edges = preparation.physical_energy_edges.clone();
            let physical_ose_coordinates =
                if options.representation == three_dimensional_reps::RepresentationMode::Ltd {
                    physical_energy_edges
                        .internal
                        .iter()
                        .filter(|(occurrence, _)| {
                            preparation.physical_surface_edges.contains(occurrence)
                        })
                        .map(|(&occurrence, &physical)| (occurrence, physical))
                        .collect::<BTreeMap<_, _>>()
                } else {
                    BTreeMap::new()
                };
            let production_prefactor_bridge = CutCFF::gamma_loop_prefactor_conversion(&generated);
            (
                generated,
                physical_surfaces,
                physical_energy_edges,
                physical_ose_coordinates,
                exact_source_numerator,
                preparation.inverse_energy_product.clone(),
                preparation.active_loop_count,
                preparation.contract_subgraph.clone(),
                energy_degree_bound_report,
                preparation.physical_cut_support_edges.clone(),
                production_prefactor_bridge,
            )
        };
        let (generated, surface_ownership) =
            self.convert_4d_expression_surfaces(generated, &physical_surfaces)?;
        let energy_factor_ownership = generated.energy_factor_ownership;
        // Component metadata records the precise typed convention consumed by
        // the conversion above; no incidence or momentum-sign reconstruction
        // is performed after generation.
        crate::debug_tags!(#generation, #cff, #inspect;
            denominator_count = denominators.len(),
            production_prefactor_bridge = ?production_prefactor_bridge,
            aggregate_ownership = ?energy_factor_ownership,
            components = ?generated.energy_factor_components,
            physical_energy_edges = ?physical_energy_edges,
            surface_ownership = ?surface_ownership,
            "Exact CFF energy-factor component metadata: context={:?}, bridge={}, ownership={:?}, components={:?}, physical_energy_edges={:?}",
            options.cff_generation_context,
            production_prefactor_bridge.factor(),
            energy_factor_ownership,
            generated.energy_factor_components,
            physical_energy_edges,
        );
        let mut cff = generated.expression;
        if options.representation == three_dimensional_reps::RepresentationMode::Ltd {
            // The Laurent chart uses physical OSEs. Carry precisely the
            // certified physical occurrence coordinates into every value it
            // differentiates, retaining independent numerator argument slots
            // and nonphysical UV energies in their exact-source namespace.
            for orientation in &mut cff.orientations {
                orientation.remap_on_shell_energy_values(&physical_ose_coordinates);
            }
            for surface in &mut cff.surfaces.linear_surface_cache {
                surface.expression =
                    std::mem::replace(&mut surface.expression, LinearEnergyExpr::zero())
                        .remap_internal_edges(&physical_ose_coordinates);
            }
        }
        // Residue support belongs to physical Cutkosky alternatives. Its
        // provenance projection is separate from energy-coordinate transport:
        // numerator argument slots remain occurrence-local in both modes.
        let physical_edges = |edge: linnet::half_edge::involution::EdgeIndex| {
            let edge_id = usize::from(edge);
            if edge_id < physical_energy_edges.orientation_edge_count {
                return Ok(vec![edge]);
            }
            physical_cut_support_edges
                .get(&edge_id)
                .cloned()
                .ok_or_else(|| {
                    eyre::eyre!("exact CFF cut support contains unmapped occurrence edge {edge_id}")
                })
        };
        let raised_edge_groups = self.get_raised_edge_groups();
        let retain_physical_support_with_raised_representatives = |support: &mut Vec<
            linnet::half_edge::involution::EdgeIndex,
        >| {
            let representatives =
                normalize_cut_edge_support_with_raised_edge_groups(support, &raised_edge_groups);
            support.extend(representatives);
            support.sort_unstable();
            support.dedup();
        };
        for orientation in cff.orientations.iter_mut() {
            for variant in &mut orientation.variants {
                let mut denominator_edges = variant
                    .denominator_edges
                    .iter()
                    .copied()
                    .map(&physical_edges)
                    .collect::<Result<Vec<_>>>()?
                    .into_iter()
                    .flatten()
                    .collect::<Vec<_>>();
                retain_physical_support_with_raised_representatives(&mut denominator_edges);
                variant.denominator_edges = denominator_edges;
                variant.denominator_edge_support_signs =
                    std::mem::take(&mut variant.denominator_edge_support_signs)
                        .into_iter()
                        .try_fold(BTreeMap::new(), |mut mapped, (support, sign)| {
                            let mut support = support
                                .into_iter()
                                .map(&physical_edges)
                                .collect::<Result<Vec<_>>>()?
                                .into_iter()
                                .flatten()
                                .collect::<Vec<_>>();
                            retain_physical_support_with_raised_representatives(&mut support);
                            *mapped.entry(support).or_insert(1) *= sign;
                            Ok::<_, color_eyre::Report>(mapped)
                        })?;
            }
        }
        let (loop_count, edge_count) = cff
            .orientations
            .first()
            .map(|orientation| {
                (
                    orientation.loop_energy_map.len(),
                    orientation.edge_energy_map.len(),
                )
            })
            .unwrap_or_default();
        let residues = select_indexed_cff_residues(
            cff,
            cutset,
            options.representation,
            &self.get_raised_edge_groups(),
            || exact_source_numerator.residue_energy_degree_bounds(loop_count, edge_count),
        )?;
        let cff_phase = Atom::i().pow(cff_loop_number as i64);
        let cff_normalization = cff_phase / (Atom::var(GS.pi) * 2).pow(3 * cff_loop_number as i64);
        let mut terms = BTreeMap::new();
        for (cut_cff_index, expr) in residues {
            let cff_energy_factor = match energy_factor_ownership {
                CffEnergyFactorOwnership::GlobalSourceProduct => inverse_energy_product.clone(),
                CffEnergyFactorOwnership::VariantLocal => Atom::num(1),
            };
            crate::debug_tags!(#generation, #cff, #inspect;
                cut_index = ?cut_cff_index,
                log.cff_energy_factor = cff_energy_factor,
                "Exact CFF component-local energy-factor bridge"
            );
            let replacement_rules = if cutset.canonicalize_external_shifts {
                expr.surfaces
                    .get_all_replacements_gs_in_lmb(&[], &self.loop_momentum_basis)
            } else {
                expr.surfaces.get_all_replacements_gs(&[])
            };
            let mut cff_term = CFFTerm {
                orientations: Vec::new(),
                exact_source_numerator: Some(exact_source_numerator.clone()),
            };
            for orientation in expr.orientations {
                let source_expression = orientation
                    .to_atom_gs()
                    .replace_multiple(&replacement_rules)
                    .replace_multiple(exact_source_numerator.mapper.exact_ose_replacements())
                    * &cff_energy_factor
                    * &cff_normalization;
                let expression = exact_source_numerator
                    .mapper
                    .bind_source_externals(&source_expression);
                // Distinct exact factors remain in `expression`. The
                // orientation is deliberately source-local: its affine map
                // evaluates the complete parent numerator directly, rather
                // than being remapped to a production OrientationID.
                cff_term.orientations.push(CFFOrientationTerm {
                    expression,
                    orientation,
                    production_orientation_id: None,
                });
            }
            terms.insert(cut_cff_index, cff_term);
        }
        Ok((
            CutCFF {
                terms,
                energy_degree_bound_report,
                production_prefactor_bridge,
            },
            contract_subgraph,
        ))
    }

    pub fn cff<S: SubGraphLike + SubSetLike>(
        &mut self,
        contract_subgraph: &S,
        cutset: &CutSet,
        orientation_pattern: &OrientationPattern,
        options: &Generate3DExpressionOptions,
        analysis_numerator: Option<&Atom>,
    ) -> Result<CutCFF> {
        let mut contract_edges = vec![];

        for (p, eid, _) in self.iter_edges_of(contract_subgraph) {
            if p.is_paired() {
                contract_edges.push(eid);
            }
        }
        contract_edges.sort_unstable();
        contract_edges.dedup();

        let canonize_esurface = self.get_esurface_canonization(&self.loop_momentum_basis);

        // Reduced UV graphs use the production representation while retaining
        // their own affine numerator maps and independent residue sums.
        let generated = self.generate_3d_expression_for_integrand(
            &contract_edges,
            &canonize_esurface,
            options,
            analysis_numerator,
        )?;
        self.cff_from_generated_expression(
            generated,
            contract_subgraph,
            cutset,
            orientation_pattern,
            options,
            analysis_numerator,
        )
    }

    pub(crate) fn cff_from_generated_expression<S: SubGraphLike + SubSetLike>(
        &self,
        generated: GeneratedThreeDExpression<esurface::Esurface, hsurface::Hsurface>,
        contract_subgraph: &S,
        cutset: &CutSet,
        orientation_pattern: &OrientationPattern,
        options: &Generate3DExpressionOptions,
        analysis_numerator: Option<&Atom>,
    ) -> Result<CutCFF> {
        let mut contract_edges = self
            .iter_edges_of(contract_subgraph)
            .filter_map(|(pair, edge, _)| pair.is_paired().then_some(edge))
            .collect::<Vec<_>>();
        contract_edges.sort_unstable();
        contract_edges.dedup();
        let energy_factor_ownership = generated.energy_factor_ownership;
        let source_energy_degree_bounds = generated.source_energy_degree_bounds.clone();
        let production_prefactor_bridge = CutCFF::gamma_loop_prefactor_conversion(&generated);
        let mut cff = generated.expression;
        normalize_three_d_expression_cut_support_with_raised_edge_groups(
            &mut cff,
            &self.get_raised_edge_groups(),
        );

        let residues = select_indexed_cff_residues(
            cff,
            cutset,
            options.representation,
            &self.get_raised_edge_groups(),
            || {
                // Generated source bounds take precedence. A builder that
                // leaves them empty, such as direct LTD generation, has not
                // certified energy independence, so explicit caller bounds
                // still define the numerator jet degree.
                if !source_energy_degree_bounds.is_empty() {
                    return Ok(source_energy_degree_bounds.clone());
                }
                if let Some(bounds) = &options.energy_degree_bounds {
                    return Ok(bounds.clone());
                }
                let numerator = analysis_numerator.ok_or(
                three_dimensional_reps::generation::GenerationError::LtdResidueRequiresEnergyBounds,
            )?;
                Ok(self
                    .automatic_numerator_energy_degree_bounds_in_atoms_excluding_with_min_degree(
                        [numerator],
                        self.iter_external_energy_edges(),
                        1,
                    )?)
            },
        )?;

        let graph_without_is_cut = self
            .underlying
            .full_filter()
            .subtract(&self.initial_state_cut.left)
            .subtract(&self.initial_state_cut.right);
        // The CFF carries the measure normalization for the loop variables that remain after
        // contracting a UV subgraph. Fully contracted integrated CTs therefore get no extra CFF
        // measure factor, while ordinary root terms get the full graph-loop factor.
        let cff_loop_number = self
            .get_loop_number()
            .saturating_sub(self.cyclotomatic_number(contract_subgraph));
        let cff_phase = Atom::i().pow(cff_loop_number as i64);
        let cff_normalization = cff_phase / (Atom::var(GS.pi) * 2).pow(3 * cff_loop_number as i64);
        let cff_energy_factor = match energy_factor_ownership {
            CffEnergyFactorOwnership::GlobalSourceProduct => {
                get_cff_inverse_energy_product_impl(self, &graph_without_is_cut, &contract_edges)
            }
            CffEnergyFactorOwnership::VariantLocal => Atom::num(1),
        };
        crate::debug_tags!(#cff, #trace;
            stage = "graph_cff_normalization",
            graph = %self.name,
            cff_loop_number = cff_loop_number,
            production_prefactor_bridge = ?production_prefactor_bridge,
            log.cff_normalization = cff_normalization,
            "Graph CFF normalization: graph={}, context={:?}, loops={}, bridge={}",
            self.name,
            options.cff_generation_context,
            cff_loop_number,
            production_prefactor_bridge.factor(),
        );

        let mut terms = BTreeMap::new();

        for (cut_cff_index, expr) in residues {
            let replacement_rules = if cutset.canonicalize_external_shifts {
                expr.surfaces
                    .get_all_replacements_gs_in_lmb(&[], &self.loop_momentum_basis)
            } else {
                expr.surfaces.get_all_replacements_gs(&[])
            };
            let mut cff_term = CFFTerm {
                orientations: vec![],
                exact_source_numerator: None,
            };
            for orientation in expr.orientations.iter().filter(|orientation| {
                orientation_pattern.filter_orientation(&orientation.data.orientation)
            }) {
                let eta_expr = orientation.to_atom_gs();
                let mut ose_expr = eta_expr.replace_multiple(&replacement_rules);
                ose_expr *= &cff_energy_factor;
                ose_expr *= cff_normalization.clone();

                crate::debug_tags!(#cff, #trace;
                    stage = "graph_cff_term_expr",
                    graph = %self.name,
                    cut_index = ?cut_cff_index,
                    log.expr = ose_expr,
                    "Graph CFF term expression"
                );
                // println!("ose expr :{}", ose_expr);
                cff_term.orientations.push(CFFOrientationTerm {
                    expression: ose_expr,
                    orientation: orientation.clone(),
                    production_orientation_id: None,
                });
            }
            terms.insert(cut_cff_index, cff_term);
        }

        let cut_cff = CutCFF {
            terms,
            energy_degree_bound_report: CffEnergyDegreeBoundReport {
                source_kind: CffEnergyBoundSourceKind::PhysicalGraph,
                physical_parent_bounds: source_energy_degree_bounds.clone(),
                assigned_cff_source_bounds: source_energy_degree_bounds,
            },
            production_prefactor_bridge,
        };
        Ok(cut_cff)
    }
}

pub use esurface::{
    Esurface, EsurfaceID, RaisedEsurfaceData, RaisedEsurfaceGroup, RaisedEsurfaceId,
};
pub use expression::{OrientationData, OrientationID};
pub use surface::HybridSurfaceID;

#[cfg(test)]
mod tests {
    use std::collections::BTreeSet;
    use std::fmt::Write;

    use super::expression::{CutCffResidueAxis, ThreeDExpression};
    use super::*;
    use crate::dot;
    use crate::graph::LMBext;
    use crate::graph::parse::IntoGraph;
    use crate::initialisation::test_initialise;
    use crate::integrands::evaluation::EvaluationMetaData;
    use crate::integrands::process::GenericEvaluatorFloat;
    use crate::integrands::process::evaluators::{EvaluatorStack, SingleOrAllOrientations};
    use crate::momentum::ThreeMomentum;
    use crate::momentum::sample::{
        BareMomentumSample, ExternalFourMomenta, LoopMomenta, MomentumSample,
    };
    use crate::processes::EvaluatorSettings;
    use crate::settings::RuntimeSettings;
    use crate::utils::{ArbPrec, F, FloatLike, W_, cut_energy};
    use crate::uv::UltravioletGraph;
    use crate::uv::approx::OrientationProjection;
    use crate::uv::approx::local_3d::Localizer;
    use crate::uv::approx::local_4d::Full4dCts;
    use itertools::Itertools;
    use linnet::half_edge::involution::{EdgeIndex, EdgeVec, Orientation};
    use linnet::half_edge::subgraph::subset::SubSet;
    use linnet::half_edge::subgraph::{
        InternalSubGraph, ModifySubSet, SuBitGraph, SubSetLike, SubSetOps,
    };
    use spenso::algebra::algebraic_traits::IsZero;
    use spenso::algebra::complex::Complex;
    use symbolica::atom::FunctionBuilder;
    use symbolica::domains::float::{Complex as SymComplex, Real};
    use symbolica::domains::integer::IntegerRing;
    use symbolica::domains::rational::{Fraction, Rational};
    use symbolica::evaluate::ExpressionEvaluator;
    use symbolica::function;
    use symbolica::id::Replacement;
    use three_dimensional_reps::{
        OrientationData, OrientationID, ThreeDGraphSource, repeated_groups,
    };
    use typed_index_collections::TiVec;

    #[test]
    fn exact_numerator_templates_and_subtrees_are_retention_invariant() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph exact_template_retention {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]
            a -> b [particle=H id=0 lmb_id=0]
            a -> b [particle=H id=1]
        })?;
        let denominators = [EdgeIndex(0), EdgeIndex(1)].map(|source_edge| FourDDenominator {
            source_edge,
            momentum: FunctionBuilder::new(GS.emr_mom)
                .add_arg(usize::from(source_edge))
                .finish(),
            mass_squared: Atom::one(),
            full_expr: Atom::one(),
        });
        // A vertex-local polynomial exercises products, sums, and unequal
        // subtree dependencies. This tests mapping, not a UV locality claim.
        let q0 = GS.emr_mom(EdgeIndex(0), GS.cind(0));
        let q1 = GS.emr_mom(EdgeIndex(1), GS.cind(0));
        let numerator = (&q0 + Atom::num(3)) * (&q1 + Atom::num(2));
        let cutset = CutSet::empty(graph.n_hedges());
        let options = graph.denominator_only_cff_3d_expression_options();
        let mut context = Local4dProjectionContext::default();
        let (cff, _) = graph.cff_from_4d_denominators_in_uv_edges(
            &denominators,
            [],
            &cutset,
            &options,
            &numerator,
            Some(&mut context),
        )?;
        let term = cff.terms.values().next().unwrap();
        let prepared = term.exact_source_numerator.as_ref().unwrap();
        assert!(!term.orientations.is_empty());
        let direct = term
            .orientations
            .iter()
            .map(|orientation| {
                prepared
                    .mapper
                    .map_planned_numerator(
                        &orientation.orientation.loop_energy_map,
                        &orientation.orientation.edge_energy_map,
                        &prepared.binding.binding.assignment,
                    )
                    .map(|atom| atom.collect_factors())
            })
            .collect::<Result<Vec<_>>>()?;

        for phase in ["cold", "warm", "disabled", "evicted"] {
            if phase == "disabled" {
                context.preparations = generation::GenerationCache::new(0, 0);
                context.numerator_rows = generation::GenerationCache::new(0, 0);
            } else if phase == "evicted" {
                context.preparations = generation::GenerationCache::new(48 * 1024 * 1024, 1);
                context.numerator_rows = generation::GenerationCache::new(16 * 1024 * 1024, 1);
            }
            let (template, _, _) = PlannedExactSourceNumerator::prepare(
                prepared.mapper.clone(),
                prepared.binding.binding.assignment.clone(),
                Some(&mut context),
            )?;
            if phase == "evicted" {
                // A distinct complete binding displaces the first template;
                // its live row samples must remain tied to their original AST.
                let other = graph.cff_from_4d_denominators_in_uv_edges(
                    &denominators,
                    [],
                    &cutset,
                    &options,
                    &(&q0 + Atom::one()),
                    None,
                )?;
                assert!(!other.0.terms.is_empty());
                let other = other
                    .0
                    .terms
                    .values()
                    .next()
                    .unwrap()
                    .exact_source_numerator
                    .as_ref()
                    .unwrap();
                PlannedExactSourceNumerator::prepare(
                    Arc::clone(&other.mapper),
                    Arc::clone(&other.binding.binding.assignment),
                    Some(&mut context),
                )?;
            }
            for (orientation, expected) in term.orientations.iter().zip(&direct) {
                let mapped = template.sample(&orientation.orientation, Some(&mut context))?;
                assert_eq!(mapped.collect_factors(), *expected, "{phase}");
            }
        }
        Ok(())
    }

    #[test]
    fn exact_source_parametric_family_retains_affine_sampling_rows() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph exact_parametric_rows {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]
            a -> b [particle=H id=0 lmb_id=0]
            a -> b [particle=H id=1]
        })?;
        let denominators = [EdgeIndex(0), EdgeIndex(1)].map(|source_edge| FourDDenominator {
            source_edge,
            momentum: FunctionBuilder::new(GS.emr_mom)
                .add_arg(usize::from(source_edge))
                .finish(),
            mass_squared: Atom::one(),
            full_expr: Atom::one(),
        });
        let numerator = (GS.emr_mom(EdgeIndex(0), GS.cind(0)).pow(2) + Atom::one())
            * (GS.emr_mom(EdgeIndex(1), GS.cind(0)) + Atom::num(2)).pow(2);
        let cutset = CutSet::empty(graph.n_hedges());
        let options = graph.denominator_only_cff_3d_expression_options();
        let (cff, _) =
            graph.cff_from_4d_denominators(&denominators, &cutset, &options, &numerator)?;
        let term = cff.terms.values().next().unwrap();
        let scope = crate::uv::approx::direct_3d::DirectResidueBranches::numerator_scope().1;
        let (body, parameters, rows) = term.prepare_exact_source_numerator(&scope)?;
        assert_eq!(rows.len(), term.orientations.len());
        assert!(!parameters.is_empty());
        for (orientation, arguments) in term.orientations.iter().zip(&rows) {
            assert!(
                arguments
                    .iter()
                    .all(|value| matches!(value.as_view(), symbolica::atom::AtomView::Num(_)))
            );
            let bound =
                body.replace_multiple(parameters.iter().zip(arguments).map(
                    |(parameter, value)| Replacement::new(parameter.to_pattern(), value.clone()),
                ));
            assert_eq!(
                bound,
                term.map_exact_source_numerator(&orientation.orientation, None)?
            );
        }

        // Mapping itself must retain full affine rows and explicit zeros even
        // when those algebraic samples are not a physical contour catalogue.
        // Distinct occurrence slots deliberately receive different integer M
        // nodes, so one global sampling coefficient cannot pass this check.
        let mut synthetic = CFFTerm {
            orientations: Vec::new(),
            exact_source_numerator: term.exact_source_numerator.clone(),
        };
        for row in 0..3 {
            let mut orientation = term.orientations[0].orientation.clone();
            for (slot, energy) in orientation
                .loop_energy_map
                .iter_mut()
                .chain(&mut orientation.edge_energy_map)
                .enumerate()
            {
                *energy = if row == 0 {
                    LinearEnergyExpr::zero()
                } else {
                    LinearEnergyExpr {
                        internal_terms: vec![
                            (EdgeIndex(0), (row as i64).into()),
                            (EdgeIndex(1), (-2).into()),
                        ],
                        external_terms: vec![(EdgeIndex(17), (3, 2).into())],
                        uniform_scale_coeff: ((slot + row) as i64).into(),
                        constant: 7.into(),
                    }
                };
            }
            synthetic.orientations.push(CFFOrientationTerm {
                expression: Atom::one(),
                orientation,
                production_orientation_id: Some(crate::cff::expression::OrientationID(0)),
            });
        }
        let scope = crate::uv::approx::direct_3d::DirectResidueBranches::numerator_scope().1;
        let (body, parameters, rows) = synthetic.prepare_exact_source_numerator(&scope)?;
        assert_eq!(
            rows.len(),
            3,
            "distinct full maps on one host must retain independent rows"
        );
        assert!(body.contains_symbol(GS.numerator_sampling_scale));
        assert!(rows[0].iter().all(Atom::is_zero));
        assert_ne!(rows[1], rows[2]);
        for (orientation, arguments) in synthetic.orientations.iter().zip(rows) {
            let bound = body.replace_multiple(
                parameters
                    .iter()
                    .zip(arguments)
                    .map(|(parameter, value)| Replacement::new(parameter.to_pattern(), value)),
            );
            assert_eq!(
                bound,
                synthetic.map_exact_source_numerator(&orientation.orientation, None)?
            );
        }
        Ok(())
    }

    #[test]
    fn owned_source_preparation_preserves_assignment_and_coefficient() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph owned_source_retention {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]
            a -> b [particle=H id=0 lmb_id=0]
            a -> b [particle=H id=1]
        })?;
        let denominators = [EdgeIndex(0), EdgeIndex(1)].map(|source_edge| FourDDenominator {
            source_edge,
            momentum: FunctionBuilder::new(GS.emr_mom)
                .add_arg(usize::from(source_edge))
                .finish(),
            mass_squared: Atom::one(),
            full_expr: Atom::one(),
        });
        let energy = GS.emr_mom(EdgeIndex(0), GS.cind(0));
        let numerators = [energy.pow(2) + Atom::one(), energy + Atom::num(2)];
        let cutset = CutSet::empty(graph.n_hedges());
        let options = graph.denominator_only_cff_3d_expression_options();
        let mut context = Local4dProjectionContext::default();
        let mut expected = Vec::new();
        for phase in ["cold", "warm", "disabled", "evicted"] {
            if phase == "disabled" {
                context.preparations = generation::GenerationCache::new(0, 0);
            } else if phase == "evicted" {
                context.preparations = generation::GenerationCache::new(48 * 1024 * 1024, 1);
            }
            for (index, numerator) in numerators.iter().enumerate() {
                let (cff, _) = graph.cff_from_4d_denominators_in_uv_edges(
                    &denominators,
                    [],
                    &cutset,
                    &options,
                    numerator,
                    Some(&mut context),
                )?;
                let prefactor = Atom::num(cff.production_prefactor_factor());
                let mut coefficient = Atom::Zero;
                for term in cff.terms.values() {
                    for orientation in &term.orientations {
                        coefficient += &prefactor
                            * &orientation.expression
                            * term.map_exact_source_numerator(
                                &orientation.orientation,
                                Some(&mut context),
                            )?;
                    }
                }
                let observed = coefficient.collect_factors();
                if phase == "cold" {
                    expected.push(observed);
                } else {
                    assert_eq!(observed, expected[index], "{phase}, numerator {index}");
                }
            }
        }
        Ok(())
    }

    #[test]
    fn cff_term_selects_duplicate_physical_orientations_by_production_map_key() {
        let orientation = || OrientationExpression {
            data: OrientationData::new(EdgeVec::from_iter([Orientation::Default])),
            loop_energy_map: Vec::new(),
            edge_energy_map: Vec::new(),
            variants: Vec::new(),
        };
        let keyed = CFFTerm {
            orientations: vec![
                CFFOrientationTerm {
                    expression: Atom::num(2),
                    orientation: orientation(),
                    production_orientation_id: Some(OrientationID(0)),
                },
                CFFOrientationTerm {
                    expression: Atom::num(3),
                    orientation: orientation(),
                    production_orientation_id: Some(OrientationID(1)),
                },
            ],
            exact_source_numerator: None,
        }
        .expression_with_selectors();

        assert_eq!(OrientationID(0).select(&keyed).expand(), Atom::num(2));
        assert_eq!(OrientationID(1).select(&keyed).expand(), Atom::num(3));
        assert_eq!(
            keyed
                .replace(function!(OrientationID::symbol(), W_.a_))
                .with(Atom::one())
                .expand(),
            Atom::num(5),
            "explicit summation must retain every distinct map key even when their physical directions coincide",
        );

        let source_local = CFFTerm {
            orientations: vec![CFFOrientationTerm {
                expression: Atom::num(7),
                orientation: orientation(),
                production_orientation_id: None,
            }],
            exact_source_numerator: None,
        }
        .expression_with_selectors();
        assert_eq!(
            source_local,
            Atom::num(7) * GS.sign_theta(GS.sign(EdgeIndex(0))),
            "a source-local term without a production map key must retain its physical selector",
        );
    }

    #[test]
    fn lu_residue_selection_rejects_missing_physical_cut_support() {
        let mut cutset = CutSet::empty(0);
        cutset.residue_selector.lu = Some(crate::graph::cuts::LuCutSelection {
            raised_group: crate::cff::esurface::RaisedEsurfaceGroup {
                esurface_ids: Vec::new(),
                max_occurence: 1,
            },
            cut_edge_alternatives: Vec::new(),
        });

        assert!(
            select_indexed_cff_residues(
                ThreeDExpression::new_empty(),
                &cutset,
                three_dimensional_reps::RepresentationMode::Cff,
                &[],
                || Ok(Vec::new()),
            )
            .is_err()
        );

        let mut expression = ThreeDExpression::new_empty();
        expression.surfaces.esurface_cache.push(esurface::Esurface {
            energies: vec![EdgeIndex(0)],
            external_shift: Vec::new(),
            vertex_set: VertexSet::dummy(),
        });
        for (esurface_ids, max_occurence) in [
            (Vec::new(), 1),
            (vec![esurface::EsurfaceID(0)], 0),
            (vec![esurface::EsurfaceID(1)], 1),
        ] {
            let group = esurface::RaisedEsurfaceGroup {
                esurface_ids,
                max_occurence,
            };
            for axis in [
                CutCffResidueAxis::RightThreshold,
                CutCffResidueAxis::LeftThreshold,
                CutCffResidueAxis::LuCut,
            ] {
                let mut cutset = CutSet::empty(0);
                match axis {
                    CutCffResidueAxis::RightThreshold => {
                        cutset.residue_selector.right_th_cut = Some(group.clone())
                    }
                    CutCffResidueAxis::LeftThreshold => {
                        cutset.residue_selector.left_th_cut = Some(group.clone())
                    }
                    CutCffResidueAxis::LuCut => {
                        cutset.residue_selector.lu = Some(crate::graph::cuts::LuCutSelection {
                            raised_group: group.clone(),
                            cut_edge_alternatives: vec![vec![EdgeIndex(0)]],
                        })
                    }
                }
                assert!(
                    select_indexed_cff_residues(
                        expression.clone(),
                        &cutset,
                        three_dimensional_reps::RepresentationMode::Cff,
                        &[],
                        || Ok(Vec::new()),
                    )
                    .is_err(),
                    "malformed residue group must return an error for {axis:?}"
                );
            }
        }
    }

    #[test]
    fn exact_child_sub_lmb_retains_parent_loop_crown_shift() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph exact_child_sub_lmb {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]
            incoming [style=invis]
            outgoing [style=invis]

            incoming -> v3 [particle=H id=0]
            v0 -> v1 [particle=H id=1 lmb_id=0]
            v0 -> v1 [particle=H id=2]
            v3 -> v0 [particle=H id=3 lmb_id=1]
            v1 -> v2 [particle=H id=4]
            v2 -> v3 [particle=H id=5]
            v2 -> outgoing [particle=H id=6]
        })?;
        let uv_edges = [EdgeIndex(1), EdgeIndex(2)];
        let uv_filter = graph
            .get_edge_subgraph(uv_edges[0])
            .union(&graph.get_edge_subgraph(uv_edges[1]));
        let uv_subgraph = InternalSubGraph::cleaned_filter_optimist(uv_filter, graph.as_ref());
        let crown = graph.dummy_stripped_external_flows_of(&uv_subgraph);
        let boundary_hedges = crown.included_iter().collect::<Vec<_>>();
        let sub_lmb =
            graph.try_compatible_sub_lmb(&uv_subgraph, crown, &graph.loop_momentum_basis)?;
        assert_eq!(sub_lmb.loop_edges.len(), 1);
        assert!(sub_lmb.ext_edges.contains(&EdgeIndex(4)));

        let denominators = uv_edges.map(|edge| FourDDenominator {
            source_edge: edge,
            momentum: FunctionBuilder::new(GS.emr_mom)
                .add_arg(usize::from(edge))
                .finish(),
            mass_squared: graph.underlying[edge]
                .particle
                .mass_atom(&graph.model)
                .pow(2),
            full_expr: Atom::one(),
        });
        assert!(
            GraphThreeDSource::from_exact_denominators_in_uv_sub_lmb(
                &graph,
                &denominators,
                uv_edges,
                boundary_hedges.iter().copied().take(1),
                &sub_lmb,
                ExactUvSubLmbFrame::RetainedPhysicalCrown,
            )
            .is_err(),
            "a proper child source must not omit part of its non-dummy crown",
        );
        {
            let source = GraphThreeDSource::from_exact_denominators_in_uv_sub_lmb(
                &graph,
                &denominators,
                uv_edges,
                boundary_hedges.iter().copied(),
                &sub_lmb,
                ExactUvSubLmbFrame::RetainedPhysicalCrown,
            )?;
            let parsed = source.to_three_d_parsed_graph()?;
            assert_eq!(parsed.loop_names.len(), 1);
            let local_to_occurrence = source
                .energy_edge_index_map(&parsed)
                .expect("the exact child source exposes occurrence energies")
                .internal;
            let occurrence_to_owner = source
                .physical_energy_edge_index_map()
                .expect("the exact child source exposes physical owners")
                .internal;
            let shifted_local_edge = local_to_occurrence
                .iter()
                .find_map(|(local, occurrence)| {
                    (occurrence_to_owner.get(occurrence) == Some(&usize::from(uv_edges[1])))
                        .then_some(*local)
                })
                .expect("the second child denominator retains its source occurrence");
            let shifted_signature = &parsed.internal_edges[shifted_local_edge].signature;
            assert!(
                shifted_signature
                    .external_signature
                    .iter()
                    .any(|coefficient| *coefficient != 0),
                "D2 must retain the parent-loop crown momentum as a child external shift",
            );
        }

        let options = graph.denominator_only_cff_3d_expression_options();
        let cutset = CutSet::empty(graph.n_hedges());
        let (exact, _) = graph.cff_from_4d_denominators_in_uv_sub_lmb(
            &denominators,
            uv_edges,
            boundary_hedges,
            &sub_lmb,
            ExactUvSubLmbFrame::RetainedPhysicalCrown,
            &cutset,
            &options,
            &Atom::one(),
            None,
            &[],
            &BTreeMap::new(),
        )?;
        let exact_term = exact
            .terms
            .get(&CutCFFIndex::new_all_none())
            .expect("the exact child has one uncut sector");
        let exact_sum = exact_term.orientations.iter().try_fold(
            Atom::Zero,
            |sum, orientation| -> Result<Atom> {
                Ok(sum
                    + &orientation.expression
                        * exact_term.map_exact_source_numerator(&orientation.orientation, None)?)
            },
        )? * Atom::num(exact.production_prefactor_factor());

        let mut child: Graph = dot!(digraph ordinary_child {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]
            incoming [style=invis]
            outgoing [style=invis]

            incoming -> a [particle=H id=2]
            a -> b [particle=H id=0 lmb_id=0]
            a -> b [particle=H id=1]
            b -> outgoing [particle=H id=3]
        })?;
        let child_options = child.denominator_only_cff_3d_expression_options();
        let child_cutset = CutSet::empty(child.n_hedges());
        let child_contract = child.empty_subgraph::<SuBitGraph>();
        let ordinary = child.cff(
            &child_contract,
            &child_cutset,
            &OrientationPattern::default(),
            &child_options,
            None,
        )?;
        let ordinary_term = ordinary
            .terms
            .get(&CutCFFIndex::new_all_none())
            .expect("the standalone child has one uncut sector");
        let mut ordinary_sum = ordinary_term
            .orientations
            .iter()
            .fold(Atom::Zero, |sum, orientation| sum + &orientation.expression)
            * Atom::num(ordinary.production_prefactor_factor());
        ordinary_sum = ordinary_sum.replace_multiple(
            [(0, 1), (1, 2), (2, 3), (3, 4)]
                .into_iter()
                .flat_map(|(child_edge, parent_edge)| {
                    [
                        Replacement::new(
                            function!(GS.ose, child_edge, W_.x___).to_pattern(),
                            function!(GS.ose, parent_edge, W_.x___).to_pattern(),
                        ),
                        Replacement::new(
                            function!(GS.emr_mom, child_edge, W_.x___).to_pattern(),
                            function!(GS.emr_mom, parent_edge, W_.x___).to_pattern(),
                        ),
                    ]
                })
                .collect::<Vec<_>>(),
        );
        assert_eq!(
            exact_sum, ordinary_sum,
            "the parent-source child CFF must equal its standalone ordinary representation"
        );
        Ok(())
    }

    #[test]
    fn exact_child_sub_lmb_keeps_remote_cut_and_crown_emrs_factorized() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(
            digraph exact_child_lu_aliases {
                graph [projector="1"]
                num = 1
                edge [particle="scalar_1" num=1]
                node [num=1]

                v2 -> v3 [id=0 is_cut=0]
                v0 -> v1 [id=1 lmb_id=0]
                v0 -> v1 [id=2]
                v3 -> v0 [id=3 lmb_id=1]
                v1 -> v2 [id=4]
                v2 -> v3 [id=5]
            },
            "scalars"
        )?;
        let uv_edges = [EdgeIndex(1), EdgeIndex(2)];
        let uv_filter = graph
            .get_edge_subgraph(uv_edges[0])
            .union(&graph.get_edge_subgraph(uv_edges[1]));
        let uv_subgraph = InternalSubGraph::cleaned_filter_optimist(uv_filter, graph.as_ref());
        let crown = graph.dummy_stripped_external_flows_of(&uv_subgraph);
        let boundary_hedges = crown.included_iter().collect::<Vec<_>>();
        assert!(
            boundary_hedges
                .iter()
                .all(|hedge| graph.underlying[hedge] != EdgeIndex(0)),
            "the remote Cutkosky carrier is not part of the physical child crown",
        );
        let sub_lmb =
            graph.try_compatible_sub_lmb(&uv_subgraph, crown, &graph.loop_momentum_basis)?;
        assert!(
            sub_lmb.edge_signatures[EdgeIndex(0)]
                .external
                .iter()
                .all(|coefficient| *coefficient == crate::momentum::SignOrZero::Zero),
            "the remote cut must have no child external coordinate",
        );
        let denominators = uv_edges.map(|edge| FourDDenominator {
            source_edge: edge,
            momentum: FunctionBuilder::new(GS.emr_mom)
                .add_arg(usize::from(edge))
                .finish(),
            mass_squared: graph.underlying[edge]
                .particle
                .mass_atom(&graph.model)
                .pow(2),
            full_expr: Atom::one(),
        });
        {
            let source = GraphThreeDSource::from_exact_denominators_in_uv_sub_lmb(
                &graph,
                &denominators,
                uv_edges,
                boundary_hedges.iter().copied(),
                &sub_lmb,
                ExactUvSubLmbFrame::RetainedPhysicalCrown,
            )?;
            let parsed = source.to_three_d_parsed_graph()?;
            assert_eq!(parsed.loop_names.len(), 1);
            assert!(
                parsed.initial_state_cut_edges.is_empty(),
                "a factorized UV child must not import its parent's Cutkosky carrier",
            );

            let options = graph.denominator_only_cff_3d_expression_options();
            let shell_energy = GS.emr_mom(EdgeIndex(1), GS.cind(0));
            let crown_energy = GS.emr_mom(EdgeIndex(3), GS.cind(0));
            let analysis_numerator = &shell_energy * &crown_energy;
            let preparation = graph.prepare_3d_expression_for_4d_term(
                &source,
                &options,
                &analysis_numerator,
                &[],
            )?;
            let (generated, mapper, plan, report) =
                graph.generate_3d_expression_for_4d_term(&preparation, None)?;
            let mapper = &mapper.mapper;
            assert_eq!(report.physical_parent_bounds, vec![(1, 1)]);
            assert_eq!(
                report.assigned_cff_source_bounds,
                plan.energy_degree_bounds()
            );
            assert!(!generated.expression.orientations.is_empty());
            for orientation in &generated.expression.orientations {
                let mapped_shell = mapper.map_numerator(
                    &orientation.loop_energy_map,
                    &orientation.edge_energy_map,
                    &shell_energy,
                )?;
                assert_ne!(mapped_shell, shell_energy);
                assert_eq!(
                    mapper.map_numerator(
                        &orientation.loop_energy_map,
                        &orientation.edge_energy_map,
                        &analysis_numerator,
                    )?,
                    mapped_shell * &crown_energy,
                    "the shell energy is CFF-mapped while the crown energy stays factorized",
                );
                let factorized_parent =
                    GS.emr_mom(EdgeIndex(0), GS.cind(0)) + GS.emr_mom(EdgeIndex(3), GS.cind(0));
                assert_eq!(
                    mapper.map_numerator(
                        &orientation.loop_energy_map,
                        &orientation.edge_energy_map,
                        &factorized_parent,
                    )?,
                    factorized_parent,
                    "remote cut and crown EMRs must remain T-inert for the outer graph",
                );
            }
        }

        let options = graph.denominator_only_cff_3d_expression_options();
        let cutset = CutSet::empty(graph.n_hedges());
        graph.cff_from_4d_denominators_in_uv_sub_lmb(
            &denominators,
            uv_edges,
            boundary_hedges,
            &sub_lmb,
            ExactUvSubLmbFrame::RetainedPhysicalCrown,
            &cutset,
            &options,
            &Atom::one(),
            None,
            &[],
            &BTreeMap::new(),
        )?;
        Ok(())
    }

    #[test]
    fn exact_child_signed_maps_keep_owner_invariant_production_hosts() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph exact_child_orientation_projection {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]
            incoming [style=invis]
            outgoing [style=invis]

            incoming -> v3 [particle=H id=0]
            v0 -> v1 [particle=H id=1 lmb_id=0]
            v0 -> v1 [particle=H id=2]
            v3 -> v0 [particle=H id=3 lmb_id=1]
            v1 -> v2 [particle=H id=4]
            v2 -> v3 [particle=H id=5]
            v2 -> outgoing [particle=H id=6]
        })?;
        let uv_edges = [EdgeIndex(1), EdgeIndex(2)];
        let uv_filter = graph
            .get_edge_subgraph(uv_edges[0])
            .union(&graph.get_edge_subgraph(uv_edges[1]));
        let uv_subgraph = InternalSubGraph::cleaned_filter_optimist(uv_filter, graph.as_ref());
        let crown = graph.dummy_stripped_external_flows_of(&uv_subgraph);
        let boundary_hedges = crown.included_iter().collect::<Vec<_>>();
        let sub_lmb =
            graph.try_compatible_sub_lmb(&uv_subgraph, crown, &graph.loop_momentum_basis)?;
        let options = graph.denominator_only_cff_3d_expression_options();
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let production =
            graph.generate_3d_expression_for_integrand(&[], &canonization, &options, None)?;
        let pattern = OrientationPattern::default();
        let cutset = CutSet::empty(graph.n_hedges());
        let localizer = Localizer::new(
            &cutset,
            OrientationProjection::exact_expression(&production, &options, &pattern, true),
        );
        let source_denominator = |edge| FourDDenominator {
            source_edge: edge,
            momentum: FunctionBuilder::new(GS.emr_mom)
                .add_arg(usize::from(edge))
                .finish(),
            mass_squared: graph.underlying[edge]
                .particle
                .mass_atom(&graph.model)
                .pow(2),
            full_expr: Atom::one(),
        };
        let denominators = uv_edges.map(source_denominator);
        let mut opposite_denominators = denominators.clone();
        opposite_denominators[0].momentum = -opposite_denominators[0].momentum.clone();
        let physical_host_classes =
            |denominators: &[FourDDenominator]| -> Result<BTreeSet<Vec<OrientationID>>> {
                let source = GraphThreeDSource::from_exact_denominators_in_uv_sub_lmb(
                    &graph,
                    denominators,
                    uv_edges,
                    boundary_hedges.iter().copied(),
                    &sub_lmb,
                    ExactUvSubLmbFrame::RetainedPhysicalCrown,
                )?;
                let preparation = graph.prepare_3d_expression_for_4d_term(
                    &source,
                    &options,
                    &Atom::one(),
                    &[],
                )?;
                let (child, _, _, _) =
                    graph.generate_3d_expression_for_4d_term(&preparation, None)?;
                child
                        .expression
                        .orientations
                        .iter()
                        .map(|child_orientation| {
                            let candidates = localizer.source_selector_representatives(
                                &graph,
                                child_orientation,
                                &source.contract_subgraph(),
                            )?;
                            assert!(
                                !candidates.is_empty(),
                                "every exact child residue must extend to a production map using only its physical graph-edge prefix; denominators={denominators:?}, child={:?}",
                                child_orientation.data,
                            );
                            Ok(candidates)
                        })
                        .collect()
            };

        let ordinary_hosts = physical_host_classes(&denominators)?;
        assert_eq!(
            physical_host_classes(&opposite_denominators)?,
            ordinary_hosts,
            "D(Q) and D(-Q) must induce identical physical orientation constraints",
        );
        Ok(())
    }

    #[test]
    fn exact_unexpanded_cff_matches_ordinary_for_cross_loop_factorized_energy() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(
            digraph exact_unexpanded_cross_loop_factorized_energy {
                graph [projector="1"]
                num = 1
                edge [particle="scalar_1" num=1]
                node [num=1]

                v2 -> v3 [id=0 is_cut=0]
                v0 -> v1 [id=1 lmb_id=0]
                v0 -> v1 [id=2]
                v3 -> v0 [id=3 lmb_id=1]
                v1 -> v2 [id=4]
                v2 -> v3 [id=5]
            },
            "scalars"
        )?;
        let numerator = GS.emr_mom(EdgeIndex(1), GS.cind(0))
            * GS.emr_mom(EdgeIndex(3), GS.cind(0)).pow(2)
            * GS.emr_mom(EdgeIndex(4), GS.cind(0))
            * GS.emr_mom(EdgeIndex(5), GS.cind(0));
        let options = graph.denominator_only_cff_3d_expression_options();
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let production = graph.generate_3d_expression_for_integrand(
            &[],
            &canonization,
            &options,
            Some(&numerator),
        )?;
        let cutset = CutSet::empty(graph.n_hedges());
        let ordinary = graph.cff_from_production_expression(
            &production,
            &cutset,
            &OrientationPattern::default(),
        )?;
        let cograph = graph.full_filter().subtract(&graph.initial_state_cut);
        let denominators = Full4dCts::from_coefficient(&Atom::one(), &graph, &cograph)
            .terms()?
            .into_iter()
            .next()
            .expect("the unexpanded graph has one exact denominator term")
            .denominators;
        let (exact, _) =
            graph.cff_from_4d_denominators(&denominators, &cutset, &options, &numerator)?;

        assert_eq!(
            ordinary.energy_degree_bound_report.physical_parent_bounds,
            exact.energy_degree_bound_report.physical_parent_bounds
        );
        assert_eq!(
            ordinary
                .energy_degree_bound_report
                .assigned_cff_source_bounds,
            exact.energy_degree_bound_report.assigned_cff_source_bounds,
            "a one-occurrence exact source must preserve physical energy IDs"
        );
        let index = CutCFFIndex::new_all_none();
        let ordinary_term = ordinary
            .terms
            .get(&index)
            .expect("the ordinary uncut sector exists");
        let exact_term = exact
            .terms
            .get(&index)
            .expect("the exact uncut sector exists");
        let ordinary_sum = ordinary_term
            .orientations
            .iter()
            .map(|orientation| {
                orientation.expression.clone()
                    * numerator
                        .replace_multiple(orientation.orientation.energy_replacements_gs(&graph))
            })
            .fold(Atom::Zero, |sum, term| sum + term)
            * Atom::num(ordinary.production_prefactor_factor());
        let exact_sum = exact_term
            .orientations
            .iter()
            .map(|orientation| {
                Ok(orientation.expression.clone()
                    * exact_term.map_exact_source_numerator(&orientation.orientation, None)?)
            })
            .collect::<Result<Vec<_>>>()?
            .into_iter()
            .fold(Atom::Zero, |sum, term| sum + term)
            * Atom::num(exact.production_prefactor_factor());

        let mass_squared = Atom::num(Rational::from((4, 9)));
        let external_energy = Atom::num(Rational::from((5, 2)));
        let external_edges = graph
            .external_momentum_edge_order()
            .into_iter()
            .collect::<BTreeSet<_>>();
        let evaluate_arb = |mut expression: Atom| -> Result<Complex<F<ArbPrec>>> {
            expression = expression
                .replace(Atom::var(GS.numerator_sampling_scale))
                .with(Atom::num(Rational::from((13, 10))))
                .replace(function!(GS.tree_denom_wrapper, W_.x_))
                .with(W_.x_)
                .replace(GS.den(W_.a_, W_.b_, W_.c_, W_.d_))
                .with(W_.d_);
            for edge in 0..graph.underlying.n_edges() {
                let edge = EdgeIndex(edge);
                expression = expression
                    .replace(graph.underlying[edge].particle.mass_atom(&graph.model))
                    .with(mass_squared.clone().sqrt());
                if external_edges.contains(&edge) {
                    expression = expression
                        .replace(GS.emr_mom(edge, GS.cind(0)))
                        .with(external_energy.clone());
                    for spatial_index in 1..=3 {
                        expression = expression
                            .replace(GS.emr_mom(edge, GS.cind(spatial_index)))
                            .with(Atom::Zero)
                            .replace(GS.emr_vec(edge, GS.cind(spatial_index)))
                            .with(Atom::Zero);
                    }
                } else {
                    let spatial = match usize::from(edge) {
                        1 => Atom::num(Rational::from((4, 3))),
                        2 => Atom::num(Rational::from((-7, 12))),
                        3..=5 => Atom::num(Rational::from((3, 4))),
                        _ => Atom::Zero,
                    };
                    let on_shell_energy = (mass_squared.clone() + spatial.clone().pow(2)).sqrt();
                    expression = expression
                        .replace(GS.emr_mom(edge, GS.cind(1)))
                        .with(spatial.clone())
                        .replace(GS.emr_vec(edge, GS.cind(1)))
                        .with(spatial)
                        .replace(GS.ose(edge))
                        .with(on_shell_energy.clone())
                        .replace(cut_energy(edge))
                        .with(on_shell_energy);
                    for spatial_index in 2..=3 {
                        expression = expression
                            .replace(GS.emr_mom(edge, GS.cind(spatial_index)))
                            .with(Atom::Zero)
                            .replace(GS.emr_vec(edge, GS.cind(spatial_index)))
                            .with(Atom::Zero);
                    }
                }
            }
            let parameters = [Atom::var(GS.pi)];
            let rational: ExpressionEvaluator<SymComplex<Fraction<IntegerRing>>> =
                expression.evaluator(&parameters).build().map_err(|error| {
                    eyre::eyre!("failed to build source-identity evaluator: {error}")
                })?;
            let mut arb: ExpressionEvaluator<Complex<F<ArbPrec>>> =
                rational.map_coeff(&|coefficient| {
                    Complex::new(F::from(&coefficient.re), F::from(&coefficient.im))
                });
            let zero = F(ArbPrec::default());
            Ok(arb.evaluate_single(&[Complex::new(zero.clone().pi(), zero)]))
        };
        let ordinary_value = evaluate_arb(ordinary_sum)?;
        let exact_value = evaluate_arb(exact_sum)?;
        let distance = (ordinary_value.clone() - exact_value.clone()).norm().re;
        let ordinary_norm = ordinary_value.clone().norm().re;
        let exact_norm = exact_value.clone().norm().re;
        let scale = if ordinary_norm > exact_norm {
            ordinary_norm
        } else {
            exact_norm
        };
        let relative_distance = if scale.is_zero() {
            distance
        } else {
            distance / scale
        };
        // The two independently assembled contour sums can lose precision through
        // different, highly asymmetric cancellations, so keep a generous precision-scaled gate.
        let tolerance = F(ArbPrec::default().epsilon()).sqrt().sqrt().sqrt();
        assert!(
            relative_distance <= tolerance,
            "source-preserving exact CFF differs from ordinary CFF: ordinary={ordinary_value:e}, exact={exact_value:e}, relative delta={relative_distance:e}, tolerance={tolerance:e}"
        );
        Ok(())
    }

    #[test]
    fn triangle_affine_energy_identity_survives_production_mapping() -> Result<()> {
        test_initialise()?;
        let graph: Graph = dot!(
            digraph diagnostic_triangle_affine_energy_identity {
                graph [projector="1"]
                num = 1
                edge [particle="scalar_1" num=1]
                node [num=1]

                ext [style=invis]
                v0;
                v1;
                v2;
                ext -> v0 [id=0]
                ext -> v1 [id=1]
                v2 -> ext [id=2]
                v0 -> v2 [id=3 lmb_id=0]
                v1 -> v0 [id=4]
                v2 -> v1 [id=5]
            },
            "scalars"
        )?;
        let q = GS.emr_mom(EdgeIndex(3), GS.cind(0));
        let shifted = GS.emr_mom(EdgeIndex(4), GS.cind(0));
        let external = GS.emr_mom(EdgeIndex(0), GS.cind(0));
        let squared = q.clone().pow(2);
        let affine = q * (shifted + external);
        let build_sum = |numerator: &Atom| -> Result<Atom> {
            let mut graph = graph.clone();
            let options = graph.denominator_only_cff_3d_expression_options();
            let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
            let production = graph.generate_3d_expression_for_integrand(
                &[],
                &canonization,
                &options,
                Some(numerator),
            )?;
            let cff = graph.cff_from_production_expression(
                &production,
                &CutSet::empty(graph.n_hedges()),
                &OrientationPattern::default(),
            )?;
            let term = cff
                .terms
                .get(&CutCFFIndex::new_all_none())
                .expect("the triangle has one uncut CFF sector");
            Ok(term
                .orientations
                .iter()
                .map(|orientation| {
                    orientation.expression.clone()
                        * numerator.replace_multiple(
                            orientation.orientation.energy_replacements_gs(&graph),
                        )
                })
                .fold(Atom::Zero, |sum, term| sum + term)
                * Atom::num(cff.production_prefactor_factor()))
        };
        let evaluate_arb = |mut expression: Atom| -> Result<Complex<F<ArbPrec>>> {
            expression = expression
                .replace(function!(GS.tree_denom_wrapper, W_.x_))
                .with(W_.x_)
                .replace(GS.den(W_.a_, W_.b_, W_.c_, W_.d_))
                .with(W_.d_);
            for (edge, energy) in [
                (EdgeIndex(0), Atom::num(Rational::from((7, 10)))),
                (EdgeIndex(1), Atom::num(Rational::from((-23, 100)))),
                (EdgeIndex(2), Atom::num(Rational::from((47, 100)))),
            ] {
                expression = expression
                    .replace(GS.emr_mom(edge, GS.cind(0)))
                    .with(energy);
            }
            let mass_squared = Atom::num(1);
            for (edge, spatial) in [
                (EdgeIndex(3), [(31, 100), (-47, 100), (83, 100)]),
                (EdgeIndex(4), [(20, 100), (-39, 100), (78, 100)]),
                (EdgeIndex(5), [(24, 100), (-46, 100), (87, 100)]),
            ] {
                let energy = spatial
                    .into_iter()
                    .fold(mass_squared.clone(), |sum, value| {
                        sum + Atom::num(Rational::from(value)).pow(2)
                    })
                    .sqrt();
                expression = expression
                    .replace(GS.ose(edge))
                    .with(energy.clone())
                    .replace(cut_energy(edge))
                    .with(energy);
            }
            let parameters = [Atom::var(GS.pi)];
            let rational: ExpressionEvaluator<SymComplex<Fraction<IntegerRing>>> = expression
                .evaluator(&parameters)
                .build()
                .map_err(|error| eyre::eyre!("failed to build triangle evaluator: {error}"))?;
            let mut arb: ExpressionEvaluator<Complex<F<ArbPrec>>> =
                rational.map_coeff(&|coefficient| {
                    Complex::new(F::from(&coefficient.re), F::from(&coefficient.im))
                });
            let zero = F(ArbPrec::default());
            let pi = zero.clone().pi();
            Ok(arb.evaluate_single(&[Complex::new(pi, zero)]))
        };
        let squared_sum = build_sum(&squared)?;
        let affine_sum = build_sum(&affine)?;
        let squared_value = evaluate_arb(squared_sum.clone())?;
        let affine_value = evaluate_arb(affine_sum.clone())?;
        let distance = (squared_value.clone() - affine_value.clone()).norm().re;
        let scale = {
            let squared_norm = squared_value.clone().norm().re;
            let affine_norm = affine_value.clone().norm().re;
            if squared_norm > affine_norm {
                squared_norm
            } else {
                affine_norm
            }
        };
        let relative_distance = if scale.is_zero() {
            distance
        } else {
            distance / scale
        };
        let tolerance = F(ArbPrec::default().epsilon()).sqrt().sqrt().sqrt();
        assert!(
            relative_distance <= tolerance,
            "GammaLoop's mapped triangle CFF violates Q3^0=Q4^0+Q0^0: squared={squared_value:e}, affine={affine_value:e}, relative delta={relative_distance:e}, tolerance={tolerance:e}"
        );

        let rational = |numerator: i64, denominator: i64| {
            F::<ArbPrec>::from(&Rational::from((numerator, denominator)))
        };
        let loop_moms: LoopMomenta<F<ArbPrec>> = [ThreeMomentum::new(
            rational(31, 100),
            rational(-47, 100),
            rational(83, 100),
        )]
        .into_iter()
        .collect();
        let external_moms: ExternalFourMomenta<F<ArbPrec>> = [
            [
                rational(7, 10),
                rational(11, 100),
                rational(-8, 100),
                rational(5, 100),
            ]
            .into(),
            [
                rational(-23, 100),
                rational(-4, 100),
                rational(7, 100),
                rational(-9, 100),
            ]
            .into(),
            [
                rational(47, 100),
                rational(7, 100),
                rational(-1, 100),
                rational(-4, 100),
            ]
            .into(),
        ]
        .into_iter()
        .collect();
        let sample = MomentumSample {
            sample: BareMomentumSample {
                loop_moms,
                dual_loop_moms: None,
                loop_mom_cache_id: 0,
                loop_mom_base_cache_id: 0,
                external_moms,
                external_mom_cache_id: 0,
                external_mom_base_cache_id: 0,
                external_rotations: Vec::new(),
                jacobian: rational(1, 1),
                orientation: None,
                parameterization_branch: None,
            },
        };
        let orientations = TiVec::<OrientationID, EdgeVec<Orientation>>::new();
        let orientation_filter = SubSet::full(orientations.len());
        let runtime_settings = RuntimeSettings::default();
        let evaluate_stack = |expression: &Atom| -> Result<Complex<F<ArbPrec>>> {
            let mut param_builder = graph.param_builder.clone();
            let (mut evaluator, _) = EvaluatorStack::new_explicit_sum_with_timings(
                std::slice::from_ref(expression),
                &param_builder,
                &[],
                None,
                &EvaluatorSettings::default(),
            )?;
            let input = <ArbPrec as GenericEvaluatorFloat>::get_parameters(
                &mut param_builder,
                (false, false),
                &graph,
                &sample,
                &[],
                &[],
                None,
                None,
                None,
            );
            Ok(evaluator
                .evaluate(
                    input,
                    SingleOrAllOrientations::All {
                        all: &orientations,
                        filter: &orientation_filter,
                    },
                    &runtime_settings,
                    &mut EvaluationMetaData::new_empty(),
                )?
                .pop()
                .expect("the triangle evaluator should return one value")
                .unwrap_real())
        };
        let squared_stack_value = evaluate_stack(&squared_sum)?;
        let affine_stack_value = evaluate_stack(&affine_sum)?;

        for (comparison, left, right) in [
            (
                "squared direct vs production stack",
                &squared_value,
                &squared_stack_value,
            ),
            (
                "affine direct vs production stack",
                &affine_value,
                &affine_stack_value,
            ),
            (
                "squared vs affine production stack",
                &squared_stack_value,
                &affine_stack_value,
            ),
        ] {
            let distance = (left.clone() - right.clone()).norm().re;
            let left_norm = left.clone().norm().re;
            let right_norm = right.clone().norm().re;
            let scale = if left_norm > right_norm {
                left_norm
            } else {
                right_norm
            };
            let relative_distance = if scale.is_zero() {
                distance
            } else {
                distance / scale
            };
            assert!(
                relative_distance <= tolerance,
                "{comparison} failed: left={left:e}, right={right:e}, relative delta={relative_distance:e}, tolerance={tolerance:e}"
            );
        }
        Ok(())
    }

    #[test]
    fn cff_raised_coefficients_retain_formal_energy_routing_dependence() -> Result<()> {
        test_initialise()?;
        let graph: Graph = dot!(digraph ltd_dotted_connected_threshold {
            graph [projector=1]
                edge [particle="scalar_1" num=1]
                node [num=1]
                incoming [style=invis]
                outgoing [style=invis]
                incoming -> v1 [id=0 sink="{ufo_order:0}"]
                v1 -> v2 [id=1 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:0}"]
                v1 -> v3 [id=2 source="{ufo_order:2}" sink="{ufo_order:0}"]
                v2 -> v3 [id=3 source="{ufo_order:1}" sink="{ufo_order:1}"]
                v2 -> v4 [id=4 source="{ufo_order:2}" sink="{ufo_order:0}"]
                v4 -> v5 [id=5 source="{ufo_order:1}" sink="{ufo_order:0}"]
                v3 -> v5 [id=6 lmb_id=1 source="{ufo_order:2}" sink="{ufo_order:1}"]
                v5 -> outgoing [id=7 source="{ufo_order:2}"]
            }, "scalars")?;

        let q4 = GS.emr_mom(EdgeIndex(4), GS.cind(0));
        let q6 = GS.emr_mom(EdgeIndex(6), GS.cind(0));
        let p = crate::utils::external_energy_atom_from_index(EdgeIndex(0));
        let sum = q4 + q6;
        let zero = &sum - &p;
        let mut coefficients = BTreeMap::new();
        for (name, numerator, analysis) in [
            ("routing_zero_auto", &zero, &zero),
            ("sum_auto", &sum, &sum),
            ("external_auto", &p, &p),
            ("external_shared_bounds", &p, &sum),
        ] {
            let mut graph = graph.clone();
            let options = graph.denominator_only_cff_3d_expression_options();
            let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
            let production = graph.generate_3d_expression_for_integrand(
                &[],
                &canonization,
                &options,
                Some(analysis),
            )?;
            let mut cutset = CutSet::empty(graph.n_hedges());
            let full = graph.cff_from_production_expression(
                &production,
                &cutset,
                &OrientationPattern::default(),
            )?;
            let mapped_value = |cff: &CutCFF, term: &CFFTerm| {
                term.orientations.iter().fold(Atom::Zero, |value, term| {
                    value
                        + &term.expression
                            * numerator
                                .replace_multiple(term.orientation.energy_replacements_gs(&graph))
                }) * Atom::num(cff.production_prefactor_factor())
            };
            if name == "routing_zero_auto" {
                let value = full
                    .terms
                    .values()
                    .fold(Atom::Zero, |value, term| value + mapped_value(&full, term))
                    .together();
                assert!(value.is_zero(), "full routing-zero CFF = {value}");
            }
            for (pair, order, threshold) in [([1, 2], 1, true), ([4, 6], 2, false)] {
                let energies = pair.map(EdgeIndex).to_vec();
                let ids = production
                    .expression
                    .surfaces
                    .esurface_cache
                    .iter_enumerated()
                    .filter_map(|(id, surface)| {
                        let normalized = Graph::normalize_esurface_with_raised_edge_groups(
                            surface,
                            &graph.get_raised_edge_groups(),
                        );
                        (normalized.energies == energies
                            && normalized
                                .external_shift
                                .first()
                                .is_some_and(|(_, sign)| *sign < 0))
                        .then_some(id)
                    })
                    .collect::<Vec<_>>();
                assert!(!ids.is_empty());
                let group = esurface::RaisedEsurfaceGroup {
                    esurface_ids: ids,
                    max_occurence: order,
                };
                if threshold {
                    cutset.residue_selector.right_th_cut = Some(group);
                } else {
                    cutset.residue_selector.lu = Some(crate::graph::cuts::LuCutSelection {
                        raised_group: group,
                        cut_edge_alternatives: vec![energies],
                    });
                }
            }
            let cff = graph.cff_from_production_expression(
                &production,
                &cutset,
                &OrientationPattern::default(),
            )?;
            let mut orders = BTreeMap::new();
            for (index, term) in &cff.terms {
                let coefficient = mapped_value(&cff, term)
                    .replace(GS.ose(EdgeIndex(5)))
                    .with(GS.ose(EdgeIndex(4)))
                    .replace(GS.ose(EdgeIndex(1)))
                    .with(&p - GS.ose(EdgeIndex(2)))
                    .together();
                crate::debug_tags!(#generation, #subtraction, #cut, #dump;
                    stage = "cff_signed_routing_coefficient",
                    source = name,
                    bounds = ?production.source_energy_degree_bounds,
                    cut_index = ?index,
                    log.coefficient = coefficient,
                    "CFF coefficient of a physically signed numerator source"
                );
                orders.insert(index.lu_cut_order.unwrap(), coefficient);
            }
            assert_eq!(orders.keys().copied().collect::<Vec<_>>(), [1, 2]);
            coefficients.insert(name, orders);
        }

        // The signed routing gives Q4 + Q6 = p, but CFF retains the formal
        // numerator's off-shell extension in separate raised-pole coefficients.
        // Their complete residue still vanishes: the simple-pole coefficient
        // cancels the derivative of the double-pole coefficient exactly.
        let e4 = GS.ose(EdgeIndex(4));
        let e6 = GS.ose(EdgeIndex(6));
        let at_lu_cut =
            |coefficient: &Atom| coefficient.replace(p.clone()).with(&e4 + &e6).together();
        let routing_zero = &coefficients["routing_zero_auto"];
        let lower = at_lu_cut(&routing_zero[&1]);
        assert!(!lower.is_zero());
        assert!(at_lu_cut(&routing_zero[&2]).is_zero());
        let coordinate = symbolica::symbol!("cff_test::lu_energy");
        let derivative = routing_zero[&2]
            .replace(e6.clone())
            .with(Atom::var(coordinate))
            .derivative(coordinate)
            .replace(Atom::var(coordinate))
            .with(e6.clone());
        assert!((lower + at_lu_cut(&derivative)).together().is_zero());

        for order in [1, 2] {
            // Extra interpolation capacity alone does not change this split.
            assert!(
                (&coefficients["external_auto"][&order]
                    - &coefficients["external_shared_bounds"][&order])
                    .together()
                    .is_zero()
            );
            assert!(
                (&coefficients["sum_auto"][&order]
                    - &coefficients["external_auto"][&order]
                    - &routing_zero[&order])
                    .together()
                    .is_zero()
            );
        }
        Ok(())
    }

    #[test]
    fn ltd_dotted_connected_threshold_residue_matches_cff() -> Result<()> {
        test_initialise()?;
        let graph: Graph = dot!(digraph ltd_dotted_connected_threshold {
            graph [projector=1]
                edge [particle="scalar_1" num=1]
                node [num=1]
                incoming [style=invis]
                outgoing [style=invis]
                incoming -> v1 [id=0 sink="{ufo_order:0}"]
                v1 -> v2 [id=1 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:0}"]
                v1 -> v3 [id=2 source="{ufo_order:2}" sink="{ufo_order:0}"]
                v2 -> v3 [id=3 source="{ufo_order:1}" sink="{ufo_order:1}"]
                v2 -> v4 [id=4 source="{ufo_order:2}" sink="{ufo_order:0}"]
                v4 -> v5 [id=5 source="{ufo_order:1}" sink="{ufo_order:0}"]
                v3 -> v5 [id=6 lmb_id=1 source="{ufo_order:2}" sink="{ufo_order:1}"]
                v5 -> outgoing [id=7 source="{ufo_order:2}"]
            }, "scalars")?;
        let q1 = GS.emr_mom(EdgeIndex(1), GS.cind(0));
        let q4 = GS.emr_mom(EdgeIndex(4), GS.cind(0));
        let q6 = GS.emr_mom(EdgeIndex(6), GS.cind(0));
        let p = crate::utils::external_energy_atom_from_index(EdgeIndex(0));
        let a = symbolica::symbol!("ltd_cut_test::threshold_surface");
        let b = symbolica::symbol!("ltd_cut_test::lu_surface");
        for numerator in [
            Atom::one(),
            q1.clone().pow(2),
            q6.clone().pow(2),
            q1 * &q6,
            &q4 * &q6,
            q4 + q6 - &p,
        ] {
            let mut values = Vec::new();
            for (representation, excluded_support) in [
                (three_dimensional_reps::RepresentationMode::Cff, false),
                (three_dimensional_reps::RepresentationMode::Ltd, false),
                (three_dimensional_reps::RepresentationMode::Ltd, true),
            ] {
                let mut graph = graph.clone();
                let mut options = graph.denominator_only_cff_3d_expression_options();
                options.representation = representation;
                let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
                let mut production = graph.generate_3d_expression_for_integrand(
                    &[],
                    &canonization,
                    &options,
                    Some(&numerator),
                )?;
                if excluded_support {
                    // Coincident affine surfaces do not establish Cutkosky support.
                    // These rows have identical pole formulas but belong to a
                    // source without either requested LU cut propagator.
                    let mut excluded = production.expression.orientations.clone();
                    for orientation in &mut excluded {
                        for variant in &mut orientation.variants {
                            variant.prefactor *= Rational::from(7);
                            variant.denominator_edges =
                                vec![EdgeIndex(1), EdgeIndex(2), EdgeIndex(3)];
                            variant.denominator_edge_support_signs.clear();
                        }
                    }
                    production.expression.orientations.extend(excluded);
                }
                let raised_edges = graph.get_raised_edge_groups();
                let mut cutset = CutSet::empty(graph.n_hedges());
                for (pair, order, threshold) in [([1, 2], 1, true), ([4, 6], 2, false)] {
                    let energies = pair.map(EdgeIndex).to_vec();
                    let ids = production
                        .expression
                        .surfaces
                        .esurface_cache
                        .iter_enumerated()
                        .filter_map(|(id, surface)| {
                            let normalized = Graph::normalize_esurface_with_raised_edge_groups(
                                surface,
                                &raised_edges,
                            );
                            (normalized.energies == energies
                                && normalized
                                    .external_shift
                                    .first()
                                    .is_some_and(|(_, sign)| *sign < 0))
                            .then_some(id)
                        })
                        .collect::<Vec<_>>();
                    assert!(
                        !ids.is_empty(),
                        "missing physical surface {pair:?} in {representation:?}"
                    );
                    let group = crate::cff::esurface::RaisedEsurfaceGroup {
                        esurface_ids: ids,
                        max_occurence: order,
                    };
                    if threshold {
                        cutset.residue_selector.right_th_cut = Some(group);
                    } else {
                        cutset.residue_selector.lu = Some(crate::graph::cuts::LuCutSelection {
                            raised_group: group,
                            cut_edge_alternatives: vec![energies],
                        });
                    }
                }
                let cff = graph.cff_from_production_expression(
                    &production,
                    &cutset,
                    &OrientationPattern::default(),
                )?;
                assert!(!cff.terms.is_empty());
                let mut residues = [Atom::Zero, Atom::Zero];
                for (index, term) in &cff.terms {
                    assert_eq!(index.right_threshold_order, Some(1));
                    assert_eq!(index.left_threshold_order, None);
                    let coefficient = term.orientations.iter().fold(Atom::Zero, |sum, term| {
                        sum + &term.expression
                            * numerator
                                .replace_multiple(term.orientation.energy_replacements_gs(&graph))
                    }) * Atom::num(cff.production_prefactor_factor());
                    crate::debug_tags!(#cff, #trace;
                        stage = "dotted_connected_threshold_coefficient",
                        representation = ?representation,
                        log.numerator = numerator,
                        cut_index = ?index,
                        log.coefficient = coefficient,
                        "Connected raised scalar threshold coefficient"
                    );
                    let coefficient = coefficient
                        .replace(GS.ose(EdgeIndex(5)))
                        .with(GS.ose(EdgeIndex(4)))
                        .replace(p.clone())
                        .with(GS.ose(EdgeIndex(4)) + GS.ose(EdgeIndex(6)) - Atom::var(b))
                        .replace(GS.ose(EdgeIndex(1)))
                        .with(
                            GS.ose(EdgeIndex(4)) + GS.ose(EdgeIndex(6)) - GS.ose(EdgeIndex(2))
                                + Atom::var(a)
                                - Atom::var(b),
                        )
                        .together();
                    // The two probes are observable factors for this ONE
                    // physical residue. Raised-order partial weights may move
                    // between representations, but their differentiated sum
                    // must agree for each probe independently.
                    for (residue, observable) in residues
                        .iter_mut()
                        .zip([Atom::one(), Atom::one() + Atom::var(b)])
                    {
                        let mut contribution = &coefficient * observable;
                        for order in 1..index.lu_cut_order.unwrap() {
                            contribution = contribution.derivative(b) / Atom::num(order);
                        }
                        *residue += contribution
                            .together()
                            .replace(Atom::var(a))
                            .with(Atom::Zero)
                            .together()
                            .replace(Atom::var(b))
                            .with(Atom::Zero)
                            .together();
                    }
                }
                values.push(residues);
            }
            for (route, residues) in values.iter().enumerate().skip(1) {
                for (observable, (cff, ltd)) in values[0].iter().zip(residues).enumerate() {
                    let difference = (cff - ltd).together();
                    assert!(
                        difference.is_zero(),
                        "numerator {numerator}, route {route}, observable {observable}: CFF={cff}; LTD={ltd}; difference={difference}"
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn ltd_physical_bubble_cut_matches_cff_with_energy_numerator() -> Result<()> {
        test_initialise()?;
        let graph: Graph = dot!(digraph ltd_physical_bubble_cut {
            graph [projector=1]
                edge [particle="scalar_1" num=1]
                node [num=1]
                incoming [style=invis]
                outgoing [style=invis]
                incoming -> a [id=0 sink="{ufo_order:0}"]
                a -> b [id=1 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:0}"]
                a -> b [id=2 particle="scalar_2" source="{ufo_order:2}" sink="{ufo_order:1}"]
                b -> outgoing [id=3 source="{ufo_order:2}"]
            }, "scalars")?;
        for numerator in [Atom::one(), GS.emr_mom(EdgeIndex(1), GS.cind(0)).pow(2)] {
            let mut generated = Vec::new();
            for representation in [
                three_dimensional_reps::RepresentationMode::Cff,
                three_dimensional_reps::RepresentationMode::Ltd,
            ] {
                let mut graph = graph.clone();
                let mut options = graph.denominator_only_cff_3d_expression_options();
                options.representation = representation;
                let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
                generated.push(graph.generate_3d_expression_for_integrand(
                    &[],
                    &canonization,
                    &options,
                    Some(&numerator),
                )?);
            }
            assert!(!generated[0].expression.surfaces.esurface_cache.is_empty());
            let mut compared_poles = 0;
            for (physical_id, physical) in generated[0]
                .expression
                .surfaces
                .esurface_cache
                .iter_enumerated()
            {
                if physical.external_shift.is_empty()
                    || !generated[0]
                        .expression
                        .orientations
                        .iter()
                        .any(|orientation| {
                            orientation.max_effective_denominator_value_count_on_branch(
                                &surface::HybridSurfaceID::Esurface(physical_id),
                            ) > 0
                        })
                {
                    continue;
                }
                compared_poles += 1;
                let mut values = Vec::new();
                for production in &generated {
                    let surface = production
                            .expression
                            .surfaces
                            .esurface_cache
                            .iter_enumerated()
                            .find_map(|(id, candidate)| (candidate == physical).then_some(id))
                            .unwrap_or_else(|| panic!("{:?} is missing physical CFF pole {physical:?} for numerator {numerator}; generated E surfaces: {:?}", production.representation, production.expression.surfaces.esurface_cache));
                    for lu_cut in [false, true] {
                        let mut cutset = CutSet::empty(graph.n_hedges());
                        let group = crate::cff::esurface::RaisedEsurfaceGroup {
                            esurface_ids: vec![surface],
                            max_occurence: 1,
                        };
                        if lu_cut {
                            cutset.residue_selector.lu = Some(crate::graph::cuts::LuCutSelection {
                                raised_group: group,
                                cut_edge_alternatives: vec![physical.energies.clone()],
                            });
                        } else {
                            cutset.residue_selector.right_th_cut = Some(group);
                        }
                        let cff = graph.cff_from_production_expression(
                            production,
                            &cutset,
                            &OrientationPattern::default(),
                        )?;
                        let mut value =
                            cff.terms.values().flat_map(|term| &term.orientations).fold(
                                Atom::Zero,
                                |sum, term| {
                                    sum + &term.expression
                                        * numerator.replace_multiple(
                                            term.orientation.energy_replacements_gs(&graph),
                                        )
                                },
                            ) * Atom::num(cff.production_prefactor_factor());
                        let (external, sign) = physical.external_shift[0];
                        let remaining = physical
                            .energies
                            .iter()
                            .map(|edge| GS.ose(*edge))
                            .chain(physical.external_shift.iter().skip(1).map(|(edge, sign)| {
                                Atom::num(*sign)
                                    * crate::utils::external_energy_atom_from_index(*edge)
                            }))
                            .fold(Atom::Zero, |sum, term| sum + term);
                        value = value
                            .replace(crate::utils::external_energy_atom_from_index(external))
                            .with(-remaining / Atom::num(sign));
                        values.push(value);
                    }
                }
                assert!(!values[0].together().is_zero());
                for value in &values[1..] {
                    assert!(
                        (value - &values[0]).together().is_zero(),
                        "physical surface {physical:?}, numerator {numerator}: {} != {value}",
                        values[0]
                    );
                }
            }
            assert_eq!(
                compared_poles, 2,
                "a bubble has both signed two-particle poles"
            );
        }
        Ok(())
    }

    /// A raised LTD residue may differentiate along the initial-state energy.
    /// That edge carries external data excluded from the energy-degree bounds,
    /// so its numerator momentum must not follow the sampled stencil shifts.
    #[test]
    fn ltd_raised_lu_cut_keeps_initial_state_numerator_energy_external() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph ltd_raised_forward_scattering {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]

            v3 -> v1 [particle=H id=0 is_cut=0]
            v1 -> v2 [particle=H id=1 lmb_id=0]
            v2 -> v3 [particle=H id=2]
            v1 -> v3 [particle=H id=3]
        })?;
        let initial_edge = graph
            .get_edges_in_initial_state_cut()
            .into_iter()
            .exactly_one()
            .expect("the forward-scattering graph has one initial-state edge");
        // Edge 3 carries the initial-state energy, so it sets the stencil degree.
        let numerator =
            GS.emr_mom(initial_edge, GS.cind(0)).pow(2) * GS.emr_mom(EdgeIndex(3), GS.cind(0));
        let mut options = graph.denominator_only_cff_3d_expression_options();
        options.energy_degree_bounds = Some(
            graph.automatic_numerator_energy_degree_bounds_in_atoms_excluding_with_min_degree(
                [&numerator],
                graph.iter_external_energy_edges(),
                1,
            )?,
        );
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let production = graph.generate_3d_expression_for_integrand(
            &[],
            &canonization,
            &options,
            Some(&numerator),
        )?;
        let lu_cut = graph
            .determine_raised_esurfaces_from_expression(&production.expression)
            .raised_groups
            .into_iter()
            .find(|group| {
                group.max_occurence > 1
                    && group.esurface_ids.iter().any(|esurface_id| {
                        !production.expression.surfaces.esurface_cache[*esurface_id]
                            .external_shift
                            .is_empty()
                    })
            })
            .expect("the forward-scattering CFF contains a raised physical LU surface");
        let physical =
            production.expression.surfaces.esurface_cache[lu_cut.esurface_ids[0]].clone();
        let mut cutset = CutSet::empty(graph.n_hedges());
        cutset.residue_selector.lu = Some(crate::graph::cuts::LuCutSelection {
            raised_group: lu_cut.clone(),
            cut_edge_alternatives: lu_cut
                .esurface_ids
                .iter()
                .map(|esurface_id| {
                    production.expression.surfaces.esurface_cache[*esurface_id]
                        .energies
                        .clone()
                })
                .collect(),
        });

        // Evaluate each Laurent coefficient on the selected surface, where the
        // two equal-momentum edges of the raised chain share one on-shell energy.
        let (external, sign) = physical.external_shift[0];
        let on_surface_external = -physical
            .energies
            .iter()
            .map(|edge| GS.ose(*edge))
            .chain(physical.external_shift.iter().skip(1).map(|(edge, sign)| {
                Atom::num(*sign) * crate::utils::external_energy_atom_from_index(*edge)
            }))
            .fold(Atom::Zero, |sum, term| sum + term)
            / Atom::num(sign);
        let on_surface = |value: Atom| {
            value
                .replace(crate::utils::external_energy_atom_from_index(external))
                .with(on_surface_external.clone())
                .replace(GS.ose(EdgeIndex(2)))
                .with(GS.ose(EdgeIndex(1)))
        };
        let contract: SuBitGraph = graph.empty_subgraph();
        let mut coefficients = Vec::new();
        for representation in [
            three_dimensional_reps::RepresentationMode::Cff,
            three_dimensional_reps::RepresentationMode::Ltd,
        ] {
            let options = Generate3DExpressionOptions {
                representation,
                ..options.clone()
            };
            let cff = graph.cff(
                &contract,
                &cutset,
                &OrientationPattern::default(),
                &options,
                Some(&numerator),
            )?;
            coefficients.push(
                cff.terms
                    .iter()
                    .map(|(index, term)| {
                        let value = term.orientations.iter().fold(Atom::Zero, |sum, term| {
                            sum + &term.expression
                                * numerator.replace_multiple(
                                    term.orientation.energy_replacements_gs(&graph),
                                )
                        }) * Atom::num(cff.production_prefactor_factor());
                        (*index, on_surface(value))
                    })
                    .collect::<BTreeMap<_, _>>(),
            );
        }
        let [cff, ltd] = <[_; 2]>::try_from(coefficients).expect("two representations");
        assert_eq!(
            cff.keys().collect::<Vec<_>>(),
            ltd.keys().collect::<Vec<_>>()
        );
        assert!(
            ltd.keys().any(|index| index.lu_cut_order == Some(2)),
            "the LU cut must be a raised pole"
        );
        let scale = Atom::var(GS.numerator_sampling_scale);
        for (index, ltd_value) in &ltd {
            let unit_scale = ltd_value.replace(scale.clone()).with(Atom::num(1));
            let large_scale = ltd_value.replace(scale.clone()).with(Atom::num(10));
            assert!(
                (&large_scale - &unit_scale).together().is_zero(),
                "LTD residue {index:?} depends on the numerator sampling scale: {}",
                (large_scale - &unit_scale).together()
            );
            assert!(
                (&unit_scale - &cff[index]).together().is_zero(),
                "LTD and CFF residues differ at {index:?}: {}",
                (unit_scale - &cff[index]).together()
            );
        }
        Ok(())
    }

    /// Empty generated source bounds do not certify energy independence. Raised
    /// LTD residues must then use the caller's explicit bounds.
    #[test]
    fn raised_ltd_residue_uses_explicit_bounds_without_source_bounds() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph raised_ltd_explicit_bounds {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]
            incoming [style=invis]
            outgoing [style=invis]

            incoming -> v1 [particle=H id=0]
            v1 -> v2 [particle=H id=1 lmb_id=0]
            v2 -> v3 [particle=H id=2]
            v1 -> v3 [particle=H id=3]
            v3 -> outgoing [particle=H id=4]
        })?;
        // Edge 3 carries the external energy along which the LU residue is sampled.
        let numerator = GS.emr_mom(EdgeIndex(3), GS.cind(0)).pow(2);
        let options = Generate3DExpressionOptions {
            representation: three_dimensional_reps::RepresentationMode::Ltd,
            energy_degree_bounds: Some(vec![(3, 2)]),
            ..graph.denominator_only_cff_3d_expression_options()
        };
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let generated = graph.generate_3d_expression_for_integrand(
            &[],
            &canonization,
            &options,
            Some(&numerator),
        )?;
        assert_eq!(generated.source_energy_degree_bounds, vec![(3, 2)]);
        let lu_cut = graph
            .determine_raised_esurfaces_from_expression(&generated.expression)
            .raised_groups
            .into_iter()
            .find(|group| {
                group.max_occurence > 1
                    && group.esurface_ids.iter().any(|esurface_id| {
                        !generated.expression.surfaces.esurface_cache[*esurface_id]
                            .external_shift
                            .is_empty()
                    })
            })
            .expect("the LTD expression contains a raised physical LU surface");
        let mut cutset = CutSet::empty(graph.n_hedges());
        cutset.residue_selector.lu = Some(crate::graph::cuts::LuCutSelection {
            raised_group: lu_cut.clone(),
            cut_edge_alternatives: lu_cut
                .esurface_ids
                .iter()
                .map(|esurface_id| {
                    generated.expression.surfaces.esurface_cache[*esurface_id]
                        .energies
                        .clone()
                })
                .collect(),
        });
        // Direct LTD generation returns no source bounds of its own.
        let mut unbounded_source = generated.clone();
        unbounded_source.source_energy_degree_bounds.clear();
        let contract: SuBitGraph = graph.empty_subgraph();
        let residues = [generated, unbounded_source]
            .map(|generated| {
                // Without an analysis numerator, the residue can only use the
                // source or explicit bounds.
                let cff = graph.cff_from_generated_expression(
                    generated,
                    &contract,
                    &cutset,
                    &OrientationPattern::default(),
                    &options,
                    None,
                )?;
                Ok(cff
                    .terms
                    .iter()
                    .map(|(index, term)| {
                        let value = term.orientations.iter().fold(Atom::Zero, |sum, term| {
                            sum + &term.expression
                                * numerator.replace_multiple(
                                    term.orientation.energy_replacements_gs(&graph),
                                )
                        }) * Atom::num(cff.production_prefactor_factor());
                        (*index, value)
                    })
                    .collect::<BTreeMap<_, _>>())
            })
            .into_iter()
            .collect::<Result<Vec<_>>>()?;
        assert!(
            residues[0]
                .keys()
                .any(|index| index.lu_cut_order == Some(2)),
            "the LU cut must be a raised pole"
        );
        assert_eq!(
            residues[0].keys().collect::<Vec<_>>(),
            residues[1].keys().collect::<Vec<_>>()
        );
        for (index, reference) in &residues[0] {
            assert!(
                (reference - &residues[1][index]).together().is_zero(),
                "explicit bounds must define the numerator jet at {index:?}"
            );
        }
        Ok(())
    }

    #[test]
    fn ltd_nested_physical_threshold_and_lu_cuts_match_cff() -> Result<()> {
        test_initialise()?;
        let graph: Graph = dot!(digraph ltd_nested_physical_cuts {
            graph [projector=1]
                edge [particle="scalar_1" num=1]
                node [num=1]
                incoming [style=invis]
                outgoing [style=invis]
                incoming -> a [id=0 sink="{ufo_order:0}"]
                a -> b [id=1 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:0}"]
                a -> b [id=2 particle="scalar_2" source="{ufo_order:2}" sink="{ufo_order:1}"]
                b -> c [id=3 lmb_id=1 source="{ufo_order:2}" sink="{ufo_order:0}"]
                b -> c [id=4 particle="scalar_2" source="{ufo_order:3}" sink="{ufo_order:1}"]
                c -> d [id=5 lmb_id=2 source="{ufo_order:2}" sink="{ufo_order:0}"]
                c -> d [id=6 particle="scalar_2" source="{ufo_order:3}" sink="{ufo_order:1}"]
                d -> outgoing [id=7 source="{ufo_order:2}"]
            }, "scalars")?;
        let numerator = [1, 3, 5].into_iter().fold(Atom::one(), |sum, edge| {
            sum + GS.emr_mom(EdgeIndex(edge), GS.cind(0)).pow(2)
        });
        let mut values = Vec::new();
        for (representation, exact_source) in [
            (three_dimensional_reps::RepresentationMode::Cff, false),
            (three_dimensional_reps::RepresentationMode::Ltd, false),
            (three_dimensional_reps::RepresentationMode::Cff, true),
            (three_dimensional_reps::RepresentationMode::Ltd, true),
        ] {
            let mut graph = graph.clone();
            let mut options = graph.denominator_only_cff_3d_expression_options();
            options.representation = representation;
            let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
            let production = graph.generate_3d_expression_for_integrand(
                &[],
                &canonization,
                &options,
                Some(&numerator),
            )?;
            let mut cutset = CutSet::empty(graph.n_hedges());
            let mut physical_axes = Vec::new();
            for (index, pair) in [[1, 2], [3, 4], [5, 6]].into_iter().enumerate() {
                let energies = pair.map(EdgeIndex).to_vec();
                let (id, physical) = production
                    .expression
                    .surfaces
                    .esurface_cache
                    .iter_enumerated()
                    .find(|(_, surface)| {
                        surface.energies == energies
                            && surface
                                .external_shift
                                .first()
                                .is_some_and(|(_, sign)| *sign < 0)
                    })
                    .expect("both representations retain each bubble's physical energy surface");
                physical_axes.push(physical.clone());
                let group = crate::cff::esurface::RaisedEsurfaceGroup {
                    esurface_ids: vec![id],
                    max_occurence: 1,
                };
                match index {
                    0 => cutset.residue_selector.right_th_cut = Some(group),
                    1 => cutset.residue_selector.left_th_cut = Some(group),
                    _ => {
                        cutset.residue_selector.lu = Some(crate::graph::cuts::LuCutSelection {
                            raised_group: group,
                            cut_edge_alternatives: vec![energies],
                        })
                    }
                }
            }
            let cff = if exact_source {
                let denominators = (1..=6)
                    .map(|edge| {
                        let edge = EdgeIndex(edge);
                        FourDDenominator {
                            source_edge: edge,
                            momentum: FunctionBuilder::new(GS.emr_mom)
                                .add_arg(usize::from(edge))
                                .finish(),
                            mass_squared: graph.underlying[edge]
                                .particle
                                .mass_atom(&graph.model)
                                .pow(2),
                            full_expr: Atom::one(),
                        }
                    })
                    .collect::<Vec<_>>();
                graph
                    .cff_from_4d_denominators(&denominators, &cutset, &options, &numerator)?
                    .0
            } else {
                graph.cff_from_production_expression(
                    &production,
                    &cutset,
                    &OrientationPattern::default(),
                )?
            };
            assert!(cff.terms.keys().all(|index| *index
                == CutCFFIndex {
                    left_threshold_order: Some(1),
                    right_threshold_order: Some(1),
                    lu_cut_order: Some(1)
                }));
            let mut value = Atom::Zero;
            for term in cff.terms.values() {
                for orientation in &term.orientations {
                    if exact_source
                        && representation == three_dimensional_reps::RepresentationMode::Ltd
                    {
                        // All six exact denominators are physical here. Their
                        // argument slots stay source-local, but the Laurent
                        // chart must already see physical OSE coordinates,
                        // before the final atom replacements below.
                        assert!(orientation.orientation.edge_energy_map.len() >= 8);
                        assert!(
                            orientation
                                .orientation
                                .edge_energy_map
                                .iter()
                                .chain(&orientation.orientation.loop_energy_map)
                                .flat_map(|energy| &energy.internal_terms)
                                .all(|(edge, _)| edge.0 < 8)
                        );
                        assert!(
                            orientation
                                .orientation
                                .variants
                                .iter()
                                .flat_map(|variant| &variant.half_edges)
                                .all(|edge| edge.0 < 8)
                        );
                    }
                    let mapped = if exact_source {
                        term.map_exact_source_numerator(&orientation.orientation, None)?
                    } else {
                        numerator.replace_multiple(
                            orientation.orientation.energy_replacements_gs(&graph),
                        )
                    };
                    value += &orientation.expression * mapped;
                }
            }
            value *= Atom::num(cff.production_prefactor_factor());
            for physical in physical_axes {
                let remaining = physical.energies[..1]
                    .iter()
                    .map(|edge| GS.ose(*edge))
                    .chain(physical.external_shift.iter().map(|(edge, sign)| {
                        Atom::num(*sign) * crate::utils::external_energy_atom_from_index(*edge)
                    }))
                    .fold(Atom::Zero, |sum, term| sum + term);
                value = value.replace(GS.ose(physical.energies[1])).with(-remaining);
            }
            values.push(value);
        }
        assert!(!values[0].together().is_zero());
        for (route, value) in values.iter().enumerate().skip(1) {
            assert!(
                (&values[0] - value).together().is_zero(),
                "nested physical cut mismatch for route {route}: {} != {value}",
                values[0],
            );
        }
        Ok(())
    }

    #[test]
    fn ltd_overlapping_physical_cuts_cancel_merged_hsurface_poles() -> Result<()> {
        test_initialise()?;
        let graph: Graph = dot!(digraph ltd_overlapping_physical_cuts {
            graph [projector=1]
                edge [particle="scalar_1" num=1]
                node [num=1]
                incoming [style=invis]
                outgoing [style=invis]
                incoming -> a [id=0 sink="{ufo_order:0}"]
                a -> b [id=1 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:0}"]
                a -> b [id=2 particle="scalar_2" source="{ufo_order:2}" sink="{ufo_order:1}"]
                b -> c [id=3 source="{ufo_order:2}" sink="{ufo_order:0}"]
                a -> c [id=4 lmb_id=1 particle="scalar_2" source="{ufo_order:3}" sink="{ufo_order:1}"]
                c -> outgoing [id=5 source="{ufo_order:2}"]
            }, "scalars")?;
        let numerator = Atom::one()
            + GS.emr_mom(EdgeIndex(1), GS.cind(0)).pow(2)
            + GS.emr_mom(EdgeIndex(3), GS.cind(0)).pow(2);
        let mut values = Vec::new();
        let mut residue_orders = Vec::new();
        for representation in [
            three_dimensional_reps::RepresentationMode::Cff,
            three_dimensional_reps::RepresentationMode::Ltd,
        ] {
            let mut graph = graph.clone();
            let mut options = graph.denominator_only_cff_3d_expression_options();
            options.representation = representation;
            let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
            let production = graph.generate_3d_expression_for_integrand(
                &[],
                &canonization,
                &options,
                Some(&numerator),
            )?;
            let mut cutset = CutSet::empty(graph.n_hedges());
            let mut physical_axes = Vec::new();
            for (index, energies) in [vec![1, 2, 4], vec![3, 4]].into_iter().enumerate() {
                let energies = energies.into_iter().map(EdgeIndex).collect::<Vec<_>>();
                let (id, physical) = production
                    .expression
                    .surfaces
                    .esurface_cache
                    .iter_enumerated()
                    .find(|(_, surface)| {
                        surface.energies == energies
                            && surface
                                .external_shift
                                .first()
                                .is_some_and(|(_, sign)| *sign < 0)
                    })
                    .expect("both representations retain the nested physical cuts");
                physical_axes.push(physical.clone());
                let group = esurface::RaisedEsurfaceGroup {
                    esurface_ids: vec![id],
                    max_occurence: 1,
                };
                if index == 0 {
                    cutset.residue_selector.right_th_cut = Some(group);
                } else {
                    cutset.residue_selector.lu = Some(crate::graph::cuts::LuCutSelection {
                        raised_group: group,
                        cut_edge_alternatives: vec![energies],
                    });
                }
            }
            let cff = graph.cff_from_production_expression(
                &production,
                &cutset,
                &OrientationPattern::default(),
            )?;
            residue_orders.push(cff.terms.keys().copied().collect::<Vec<_>>());
            let mut simple_value = Atom::Zero;
            for (index, term) in &cff.terms {
                let mut value = term.orientations.iter().fold(Atom::Zero, |sum, term| {
                    sum + &term.expression
                        * numerator
                            .replace_multiple(term.orientation.energy_replacements_gs(&graph))
                }) * Atom::num(cff.production_prefactor_factor());
                // B=E3+E4-p and A-B=E1+E2-E3. The common internal
                // edge makes H denominators coalesce under the first cut.
                let (external, sign) = physical_axes[1].external_shift[0];
                value = value
                    .replace(crate::utils::external_energy_atom_from_index(external))
                    .with(-(GS.ose(EdgeIndex(3)) + GS.ose(EdgeIndex(4))) / Atom::num(sign))
                    .replace(GS.ose(EdgeIndex(3)))
                    .with(GS.ose(EdgeIndex(1)) + GS.ose(EdgeIndex(2)))
                    .together();
                if index.right_threshold_order == Some(1) && index.lu_cut_order == Some(1) {
                    simple_value += value;
                } else {
                    assert!(
                        value.is_zero(),
                        "unphysical raised residue {index}: {value}"
                    );
                }
            }
            values.push(simple_value);
        }
        assert_eq!(
            residue_orders[0], residue_orders[1],
            "cancelled H-surface poles must not introduce threshold occurrences"
        );
        assert!(!values[0].together().is_zero());
        assert!(
            (&values[0] - &values[1]).together().is_zero(),
            "overlapping physical cuts differ: {} != {}",
            values[0],
            values[1]
        );
        Ok(())
    }

    #[test]
    fn ltd_raised_surface_aliases_preserve_numerator_slots_and_energy_multiplicities() -> Result<()>
    {
        test_initialise()?;
        let mut source = ThreeDExpression::new_empty();
        for edge in [1, 2] {
            source.surfaces.esurface_cache.push(esurface::Esurface {
                energies: vec![EdgeIndex(edge), EdgeIndex(3)],
                external_shift: vec![(EdgeIndex(0), -1)],
                vertex_set: VertexSet::dummy(),
            });
        }
        let pole = surface::HybridSurfaceID::Esurface(esurface::EsurfaceID(0));
        let mut denominator = tree::Tree::from_root(pole);
        denominator.insert_node(tree::NodeId(0), pole);
        source.orientations.push(OrientationExpression {
            data: OrientationData::new(EdgeVec::from_iter([Orientation::Default; 4])),
            edge_energy_map: vec![
                LinearEnergyExpr::zero(),
                LinearEnergyExpr::ose(EdgeIndex(1), 1),
                LinearEnergyExpr::ose(EdgeIndex(2), -1),
                LinearEnergyExpr::ose(EdgeIndex(3), 1) + LinearEnergyExpr::ose(EdgeIndex(100), 1),
            ],
            loop_energy_map: vec![LinearEnergyExpr::ose(EdgeIndex(2), 1)],
            variants: vec![expression::CFFVariant {
                thermal_weight: Default::default(),
                origin: None,
                prefactor: Rational::one(),
                half_edges: vec![EdgeIndex(2), EdgeIndex(2), EdgeIndex(3)],
                denominator_edges: vec![EdgeIndex(1), EdgeIndex(2), EdgeIndex(3)],
                denominator_surface_signs: BTreeMap::new(),
                denominator_edge_support_signs: BTreeMap::new(),
                uniform_scale_power: 0,
                numerator_surfaces: Vec::new(),
                denominator,
            }],
        });
        // A numerator pole cancels one of the three denominator occurrences.
        // Effective source order must still be two on every retained branch.
        let mut canceled = source.orientations[OrientationID(0)].variants[0].clone();
        canceled.denominator.insert_node(tree::NodeId(1), pole);
        canceled.numerator_surfaces.push(pole);
        source.orientations[OrientationID(0)]
            .variants
            .push(canceled);
        let mut values = Vec::new();
        for (ids, parent_maximum) in [[0, 1], [1, 0]].into_iter().cartesian_product([1, 2]) {
            let group = esurface::RaisedEsurfaceGroup {
                esurface_ids: ids.map(esurface::EsurfaceID).to_vec(),
                max_occurence: parent_maximum,
            };
            let mut cutset = CutSet::empty(4);
            cutset.residue_selector.lu = Some(crate::graph::cuts::LuCutSelection {
                raised_group: group.clone(),
                cut_edge_alternatives: vec![vec![EdgeIndex(2), EdgeIndex(3)]],
            });
            let residues = select_indexed_cff_residues(
                source.clone(),
                &cutset,
                three_dimensional_reps::RepresentationMode::Ltd,
                &[vec![EdgeIndex(1), EdgeIndex(2)]],
                || panic!("this residue has no numerator derivatives"),
            )?;
            assert_eq!(
                residues.len(),
                2,
                "the exact source overrides an underestimated parent maximum"
            );
            let (_, coefficient) = residues
                .iter()
                .find(|(index, _)| index.lu_cut_order == Some(2))
                .unwrap();
            assert!(!coefficient.orientations.is_empty());
            let mut value = Atom::Zero;
            for orientation in &coefficient.orientations {
                assert_eq!(orientation.edge_energy_map.len(), 4);
                assert_eq!(
                    orientation.edge_energy_map[1],
                    LinearEnergyExpr::ose(EdgeIndex(1), 1)
                );
                assert_eq!(
                    orientation.edge_energy_map[2],
                    LinearEnergyExpr::ose(EdgeIndex(1), -1)
                );
                assert_eq!(
                    orientation.edge_energy_map[3],
                    LinearEnergyExpr::ose(EdgeIndex(3), 1)
                        + LinearEnergyExpr::ose(EdgeIndex(100), 1),
                    "an unrelated UV OSE retains its source coordinate"
                );
                assert_eq!(
                    orientation.loop_energy_map,
                    vec![LinearEnergyExpr::ose(EdgeIndex(1), 1)]
                );
                assert!(orientation.variants.iter().all(
                    |variant| variant.half_edges == [EdgeIndex(1), EdgeIndex(1), EdgeIndex(3)]
                ));
                value += orientation.to_atom_gs();
            }
            let mut reference_group = group;
            reference_group.max_occurence = 2;
            let cff = source.clone().select_esurface_residue(
                &reference_group,
                three_dimensional_reps::RepresentationMode::Cff,
            );
            let reference = cff[1].orientations[OrientationID(0)]
                .to_atom_gs()
                .replace(GS.ose(EdgeIndex(2)))
                .with(GS.ose(EdgeIndex(1)));
            assert!((&value - reference).together().is_zero());
            values.push(value);
        }
        assert!(values.iter().all(|value| *value == values[0]));
        Ok(())
    }

    #[test]
    fn indexed_residue_selection_tracks_axes_independent_of_raised_order() -> Result<()> {
        let raised_group = crate::cff::esurface::RaisedEsurfaceGroup {
            esurface_ids: vec![crate::cff::esurface::EsurfaceID::from(0)],
            max_occurence: 2,
        };
        for selected_axis_count in 0usize..=3 {
            let mut cutset = CutSet::empty(1);
            if selected_axis_count >= 1 {
                cutset.residue_selector.right_th_cut = Some(raised_group.clone());
            }
            if selected_axis_count >= 2 {
                cutset.residue_selector.left_th_cut = Some(raised_group.clone());
            }
            if selected_axis_count >= 3 {
                cutset.residue_selector.lu = Some(crate::graph::cuts::LuCutSelection {
                    raised_group: raised_group.clone(),
                    cut_edge_alternatives: vec![vec![EdgeIndex(0)]],
                });
            }

            let mut expression = ThreeDExpression::new_empty();
            expression.surfaces.esurface_cache.push(esurface::Esurface {
                energies: vec![EdgeIndex(0)],
                external_shift: Vec::new(),
                vertex_set: VertexSet::dummy(),
            });
            let residues = select_indexed_cff_residues(
                expression,
                &cutset,
                three_dimensional_reps::RepresentationMode::Cff,
                &[],
                || Ok(Vec::new()),
            )?;
            assert_eq!(residues.len(), 1usize << selected_axis_count);
            assert!(residues.iter().all(|(index, _)| {
                let present_axes = [
                    index.right_threshold_order,
                    index.left_threshold_order,
                    index.lu_cut_order,
                ]
                .into_iter()
                .flatten()
                .count();
                present_axes == selected_axis_count
            }));
            if selected_axis_count != 0 {
                assert!(
                    residues.iter().any(|(index, _)| {
                        [
                            index.right_threshold_order,
                            index.left_threshold_order,
                            index.lu_cut_order,
                        ]
                        .into_iter()
                        .flatten()
                        .any(|order| order == 2)
                    }),
                    "raised order two must retain the same selected-axis parity"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn exact_cff_keeps_dotted_same_edge_occurrences() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph exact_dotted {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]
            incoming [style=invis]
            outgoing [style=invis]

            incoming -> a [particle=H id=2]
            a -> b [particle=H id=0 lmb_id=0]
            a -> b [particle=H id=1]
            b -> outgoing [particle=H id=3]
        })?;
        let edge = EdgeIndex::from(0);
        let momentum = FunctionBuilder::new(GS.emr_mom)
            .add_arg(usize::from(edge))
            .finish();
        let mass_squared = graph.underlying[edge]
            .particle
            .mass_atom(&graph.model)
            .pow(2);
        let denominators = [
            FourDDenominator {
                source_edge: edge,
                momentum: momentum.clone(),
                mass_squared: mass_squared.clone(),
                full_expr: Atom::var(symbolica::symbol!("exact_cff_test::first")),
            },
            FourDDenominator {
                source_edge: edge,
                momentum,
                mass_squared: mass_squared.clone(),
                full_expr: Atom::var(symbolica::symbol!("exact_cff_test::second")),
            },
        ];
        let options = graph.denominator_only_cff_3d_expression_options();
        let cutset = CutSet::empty(graph.n_hedges());

        let (cff, _) =
            graph.cff_from_4d_denominators(&denominators, &cutset, &options, &Atom::one())?;
        assert_eq!(cff.terms.len(), 1);
        let on_shell_energy = (1..=3)
            .fold(mass_squared, |norm_squared, spatial_index| {
                norm_squared + GS.emr_mom(edge, GS.cind(spatial_index)).pow(2)
            })
            .sqrt();
        // Ordinary CFF distributes the double-pole residue across orientations,
        // so the complete explicit sum and its typed source-frame bridge are
        // needed to obtain the physical contour normalization.
        let expected_orientation_sum =
            Atom::i() / (Atom::num(32) * Atom::var(GS.pi).pow(3) * on_shell_energy.pow(3));
        let terms = &cff
            .terms
            .values()
            .next()
            .expect("the empty cutset has one CFF term")
            .orientations;
        let orientation_sum = terms
            .iter()
            .fold(Atom::zero(), |sum, term| sum + &term.expression)
            .replace(GS.ose(edge))
            .with(on_shell_energy);
        assert!(
            (orientation_sum * Atom::num(cff.production_prefactor_factor())
                - expected_orientation_sum)
                .together()
                .is_zero()
        );
        Ok(())
    }

    #[test]
    fn exact_cff_uncancelled_powered_denominator_matches_lower_source() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph exact_powered_identity {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]

            a -> b [particle=H id=0 lmb_id=0]
            a -> b [particle=H id=1]
        })?;
        let edge = EdgeIndex(0);
        let momentum = FunctionBuilder::new(GS.emr_mom)
            .add_arg(usize::from(edge))
            .finish();
        let mass_squared = graph.underlying[edge]
            .particle
            .mass_atom(&graph.model)
            .pow(2);
        let full_expr = GS.emr_mom(edge, GS.cind(0)).pow(2)
            - (1..=3).fold(mass_squared.clone(), |norm_squared, spatial_index| {
                norm_squared + GS.emr_mom(edge, GS.cind(spatial_index)).pow(2)
            });
        let denominator = FourDDenominator {
            source_edge: edge,
            momentum: momentum.clone(),
            mass_squared: mass_squared.clone(),
            full_expr: full_expr.clone(),
        };
        let spectator_edge = EdgeIndex(1);
        let spectator_momentum = FunctionBuilder::new(GS.emr_mom)
            .add_arg(usize::from(spectator_edge))
            .finish();
        let spectator_mass_squared = graph.underlying[spectator_edge]
            .particle
            .mass_atom(&graph.model)
            .pow(2);
        let spectator = FourDDenominator {
            source_edge: spectator_edge,
            momentum: spectator_momentum,
            mass_squared: spectator_mass_squared.clone(),
            full_expr: GS.emr_mom(spectator_edge, GS.cind(0)).pow(2)
                - (1..=3).fold(spectator_mass_squared, |norm_squared, spatial_index| {
                    norm_squared + GS.emr_mom(spectator_edge, GS.cind(spatial_index)).pow(2)
                }),
        };
        let denominators = [spectator, denominator.clone(), denominator];
        let retained_constant = Atom::var(symbolica::symbol!("exact_cff_test::retained_factor"));
        let retained_factor = GS.emr_mom(edge, GS.cind(0)) + &retained_constant;
        let numerator =
            GS.den(usize::from(edge), momentum, mass_squared, full_expr) * &retained_factor;
        let options = graph.denominator_only_cff_3d_expression_options();
        let cutset = CutSet::empty(graph.n_hedges());
        let exact_terms = |cff: &CutCFF| -> Result<Vec<Atom>> {
            let prefactor = Atom::num(cff.production_prefactor_factor());
            cff.terms
                .values()
                .flat_map(|term| {
                    term.orientations.iter().map(|orientation| {
                        Ok(orientation.expression.clone()
                            * term.map_exact_source_numerator(&orientation.orientation, None)?
                            * &prefactor)
                    })
                })
                .collect::<Result<Vec<_>>>()
        };

        let (powered, _) =
            graph.cff_from_4d_denominators(&denominators, &cutset, &options, &numerator)?;
        let powered_terms = exact_terms(&powered)?;

        // Re-spell the complete powered rational component as D(-Q). Its
        // canonical exact graph must be identical, while the physical odd
        // numerator remains Q^0+c rather than acquiring the denominator sign.
        let mut reversed_denominators = denominators.clone();
        for denominator in &mut reversed_denominators[1..] {
            denominator.momentum = -denominator.momentum.clone();
        }
        let (reversed, _) = graph.cff_from_4d_denominators(
            &reversed_denominators,
            &cutset,
            &options,
            &numerator,
        )?;
        let reversed_terms = exact_terms(&reversed)?;
        let (lower, _) = graph.cff_from_4d_denominators(
            &denominators[..2],
            &cutset,
            &options,
            &retained_factor,
        )?;
        let lower_terms = exact_terms(&lower)?;
        let denominator_only = GS.den(
            usize::from(edge),
            denominators[1].momentum.clone(),
            denominators[1].mass_squared.clone(),
            denominators[1].full_expr.clone(),
        );
        let (powered_scalar, _) =
            graph.cff_from_4d_denominators(&denominators, &cutset, &options, &denominator_only)?;
        let powered_scalar_terms = exact_terms(&powered_scalar)?;
        let (lower_scalar, _) =
            graph.cff_from_4d_denominators(&denominators[..2], &cutset, &options, &Atom::one())?;
        let lower_scalar_terms = exact_terms(&lower_scalar)?;
        let contract: SuBitGraph = graph.empty_subgraph();
        let ordinary = graph.cff(
            &contract,
            &cutset,
            &OrientationPattern::default(),
            &options,
            Some(&retained_factor),
        )?;
        let ordinary_prefactor = Atom::num(ordinary.production_prefactor_factor());
        let ordinary_terms = ordinary
            .terms
            .values()
            .flat_map(|term| {
                term.orientations.iter().map(|orientation| {
                    orientation.expression.clone()
                        * retained_factor.replace_multiple(
                            orientation.orientation.energy_replacements_gs(&graph),
                        )
                        * &ordinary_prefactor
                })
            })
            .collect::<Vec<_>>();

        // The same identity at the first nontrivial generalized-contact rank
        // exercises the exact numerator mapper rather than only the linear
        // residue handled by the ordinary repeated-pole path.
        let mut quintic_denominators = vec![denominators[0].clone()];
        quintic_denominators.extend((0..5).map(|_| denominators[1].clone()));
        let retained_quartic = retained_factor.pow(4);
        let quintic_numerator = GS.den(
            usize::from(edge),
            denominators[1].momentum.clone(),
            denominators[1].mass_squared.clone(),
            denominators[1].full_expr.clone(),
        ) * &retained_quartic;
        let (quintic, _) = graph.cff_from_4d_denominators(
            &quintic_denominators,
            &cutset,
            &options,
            &quintic_numerator,
        )?;
        let quintic_terms = exact_terms(&quintic)?;
        let mut reversed_quintic_denominators = quintic_denominators.clone();
        for denominator in &mut reversed_quintic_denominators[1..] {
            denominator.momentum = -denominator.momentum.clone();
        }
        let (reversed_quintic, _) = graph.cff_from_4d_denominators(
            &reversed_quintic_denominators,
            &cutset,
            &options,
            &quintic_numerator,
        )?;
        let reversed_quintic_terms = exact_terms(&reversed_quintic)?;
        let (quartic, _) = graph.cff_from_4d_denominators(
            &quintic_denominators[..5],
            &cutset,
            &options,
            &retained_quartic,
        )?;
        let quartic_terms = exact_terms(&quartic)?;

        let fixed_point = |mut expression: Atom, spatial: &Atom, energy: &Atom, constant: &Atom| {
            for source_edge in [edge, spectator_edge] {
                expression = expression
                    .replace(GS.emr_mom(source_edge, GS.cind(1)))
                    .with(spatial.clone())
                    .replace(GS.ose(source_edge))
                    .with(energy.clone());
                for spatial_index in 2..=3 {
                    expression = expression
                        .replace(GS.emr_mom(source_edge, GS.cind(spatial_index)))
                        .with(Atom::Zero);
                }
            }
            expression
                .replace(retained_constant.clone())
                .with(constant.clone())
        };
        let evaluate_arb = |expression: Atom| -> Result<Complex<F<ArbPrec>>> {
            let parameters = [Atom::var(GS.pi)];
            let rational: ExpressionEvaluator<SymComplex<Fraction<IntegerRing>>> = expression
                .evaluator(&parameters)
                .build()
                .map_err(|error| eyre::eyre!("failed to build odd-routing oracle: {error}"))?;
            let mut arb: ExpressionEvaluator<Complex<F<ArbPrec>>> =
                rational.map_coeff(&|coefficient| {
                    Complex::new(F::from(&coefficient.re), F::from(&coefficient.im))
                });
            Ok(arb.evaluate_single(&[Complex::new(
                F(ArbPrec::default()).pi(),
                F(ArbPrec::default()),
            )]))
        };
        // Production retains this component structure and evaluates every
        // orientation separately.  The regression does the same in Arb so it
        // also detects precision loss without first expanding the factorized
        // numerator into one prohibitively large symbolic sum.
        let evaluate_terms = |terms: &[Atom],
                              unwrap_denominator: bool,
                              spatial: &Atom,
                              energy: &Atom,
                              constant: &Atom|
         -> Result<Complex<F<ArbPrec>>> {
            let zero = F(ArbPrec::default());
            terms
                .iter()
                .try_fold(Complex::new(zero.clone(), zero), |sum, expression| {
                    let expression = if unwrap_denominator {
                        expression
                            .replace(GS.den(W_.a_, W_.b_, W_.c_, W_.d_))
                            .with(W_.d_)
                    } else {
                        expression.clone()
                    };
                    Ok(sum + evaluate_arb(fixed_point(expression, spatial, energy, constant))?)
                })
        };
        let tolerance = F(ArbPrec::default().epsilon()).sqrt().sqrt().sqrt();
        let points = [
            (Atom::Zero, Atom::one(), Atom::num(2)),
            (
                Atom::num(symbolica::domains::rational::Rational::from((3, 4))),
                Atom::num(symbolica::domains::rational::Rational::from((5, 4))),
                Atom::num(symbolica::domains::rational::Rational::from((7, 3))),
            ),
        ];
        for (spatial, energy, constant) in points {
            let powered_value = evaluate_terms(&powered_terms, true, &spatial, &energy, &constant)?;
            let reversed_value =
                evaluate_terms(&reversed_terms, true, &spatial, &energy, &constant)?;
            let lower_value = evaluate_terms(&lower_terms, false, &spatial, &energy, &constant)?;
            let powered_scalar_value =
                evaluate_terms(&powered_scalar_terms, true, &spatial, &energy, &constant)?;
            let lower_scalar_value =
                evaluate_terms(&lower_scalar_terms, false, &spatial, &energy, &constant)?;
            for (label, candidate, reference) in [
                (
                    "uncancelled D*(Q0+c)/D^3",
                    powered_value.clone(),
                    lower_value,
                ),
                (
                    "uncancelled scalar D/D^3",
                    powered_scalar_value,
                    lower_scalar_value,
                ),
            ] {
                let distance = (candidate.clone() - reference.clone()).norm().re;
                let candidate_norm = candidate.clone().norm().re;
                let reference_norm = reference.clone().norm().re;
                let scale = if candidate_norm > reference_norm {
                    candidate_norm
                } else {
                    reference_norm
                };
                let relative_distance = if scale.is_zero() {
                    distance
                } else {
                    distance / scale
                };
                assert!(
                    relative_distance <= tolerance,
                    "{label} differs from its independently generated lower source at spatial={spatial}, c={constant}: candidate={candidate:e}, lower={reference:e}, relative delta={relative_distance:e}, tolerance={tolerance:e}"
                );
            }
            let distance = (powered_value.clone() - reversed_value.clone()).norm().re;
            let powered_norm = powered_value.clone().norm().re;
            let reversed_norm = reversed_value.clone().norm().re;
            let scale = if powered_norm > reversed_norm {
                powered_norm
            } else {
                reversed_norm
            };
            let relative_distance = if scale.is_zero() {
                distance
            } else {
                distance / scale
            };
            assert!(
                relative_distance <= tolerance,
                "globally reversed D(-Q) component changes odd physical Q0+c numerator at spatial={spatial}, c={constant}: powered={powered_value:e}, reversed={reversed_value:e}, relative delta={relative_distance:e}, tolerance={tolerance:e}"
            );
            let ordinary_value =
                evaluate_terms(&ordinary_terms, false, &spatial, &energy, &constant)?;
            let lower_value = evaluate_terms(&lower_terms, false, &spatial, &energy, &constant)?;
            let normalization_distance = (lower_value.clone() - ordinary_value.clone()).norm().re;
            let lower_norm = lower_value.clone().norm().re;
            let ordinary_norm = ordinary_value.clone().norm().re;
            let normalization_scale = if lower_norm > ordinary_norm {
                lower_norm
            } else {
                ordinary_norm
            };
            let normalization_relative_distance = if normalization_scale.is_zero() {
                normalization_distance
            } else {
                normalization_distance / normalization_scale
            };
            assert!(
                normalization_relative_distance <= tolerance,
                "exact and ordinary (Q0+c)/(D7*D8) CFF sums differ at spatial={spatial}, c={constant}: exact={lower_value:e}, ordinary={ordinary_value:e}, relative delta={normalization_relative_distance:e}, tolerance={tolerance:e}"
            );

            let quintic_value = evaluate_terms(&quintic_terms, true, &spatial, &energy, &constant)?;
            let reversed_quintic_value =
                evaluate_terms(&reversed_quintic_terms, true, &spatial, &energy, &constant)?;
            let quartic_value =
                evaluate_terms(&quartic_terms, false, &spatial, &energy, &constant)?;
            for (label, candidate) in [
                ("uncancelled", quintic_value),
                ("globally reversed", reversed_quintic_value),
            ] {
                let distance = (candidate.clone() - quartic_value.clone()).norm().re;
                let candidate_norm = candidate.clone().norm().re;
                let quartic_norm = quartic_value.clone().norm().re;
                let scale = if candidate_norm > quartic_norm {
                    candidate_norm
                } else {
                    quartic_norm
                };
                let relative_distance = if scale.is_zero() {
                    distance
                } else {
                    distance / scale
                };
                assert!(
                    relative_distance <= tolerance,
                    "{label} D*(Q0+c)^4/D^5 differs from (Q0+c)^4/D^4 at spatial={spatial}, c={constant}: candidate={candidate:e}, lower={quartic_value:e}, relative delta={relative_distance:e}, tolerance={tolerance:e}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn exact_cff_uncancelled_powered_denominator_matches_lower_lu_residues() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph exact_powered_lu_identity {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]
            incoming [style=invis]
            outgoing [style=invis]

            incoming -> v1 [particle=H id=0]
            v1 -> v2 [particle=H id=1 lmb_id=0]
            v2 -> v3 [particle=H id=2]
            v1 -> v3 [particle=H id=3]
            v3 -> outgoing [particle=H id=4]
        })?;
        let edge = EdgeIndex(1);
        let momentum = FunctionBuilder::new(GS.emr_mom)
            .add_arg(usize::from(edge))
            .finish();
        let mass_squared = graph.underlying[edge]
            .particle
            .mass_atom(&graph.model)
            .pow(2);
        let full_expr = GS.emr_mom(edge, GS.cind(0)).pow(2)
            - (1..=3).fold(mass_squared.clone(), |norm_squared, spatial_index| {
                norm_squared + GS.emr_mom(edge, GS.cind(spatial_index)).pow(2)
            });
        let denominator = FourDDenominator {
            source_edge: edge,
            momentum: momentum.clone(),
            mass_squared: mass_squared.clone(),
            full_expr: full_expr.clone(),
        };
        let spectator_edge = EdgeIndex(3);
        let spectator_mass_squared = graph.underlying[spectator_edge]
            .particle
            .mass_atom(&graph.model)
            .pow(2);
        let spectator = FourDDenominator {
            source_edge: spectator_edge,
            momentum: FunctionBuilder::new(GS.emr_mom)
                .add_arg(usize::from(spectator_edge))
                .finish(),
            mass_squared: spectator_mass_squared.clone(),
            full_expr: GS.emr_mom(spectator_edge, GS.cind(0)).pow(2)
                - (1..=3).fold(spectator_mass_squared, |norm_squared, spatial_index| {
                    norm_squared + GS.emr_mom(spectator_edge, GS.cind(spatial_index)).pow(2)
                }),
        };
        let denominators = [spectator, denominator.clone(), denominator];
        let retained_constant = Atom::var(symbolica::symbol!("exact_cff_test::lu_retained_factor"));
        let retained_factor = GS.emr_mom(edge, GS.cind(0)) + &retained_constant;
        let numerator =
            GS.den(usize::from(edge), momentum, mass_squared, full_expr) * &retained_factor;
        let options = graph.denominator_only_cff_3d_expression_options();
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let production = graph.generate_3d_expression_for_integrand(
            &[EdgeIndex(2)],
            &canonization,
            &options,
            Some(&retained_factor),
        )?;
        let mut lu_cut = graph
            .determine_raised_esurfaces_from_expression(&production.expression)
            .raised_groups
            .into_iter()
            .find(|group| {
                group.esurface_ids.iter().any(|esurface_id| {
                    !production.expression.surfaces.esurface_cache[*esurface_id]
                        .external_shift
                        .is_empty()
                })
            })
            .expect("the lower production CFF contains an ordinary physical LU surface");
        lu_cut.max_occurence = 2;
        let mut cutset = CutSet::empty(graph.n_hedges());
        cutset.residue_selector.lu = Some(crate::graph::cuts::LuCutSelection {
            raised_group: lu_cut.clone(),
            cut_edge_alternatives: lu_cut
                .esurface_ids
                .iter()
                .map(|esurface_id| {
                    production.expression.surfaces.esurface_cache[*esurface_id]
                        .energies
                        .clone()
                })
                .collect(),
        });

        let (powered, _) =
            graph.cff_from_4d_denominators(&denominators, &cutset, &options, &numerator)?;
        let (lower, _) = graph.cff_from_4d_denominators(
            &denominators[..2],
            &cutset,
            &options,
            &retained_factor,
        )?;
        let mut contract: SuBitGraph = graph.empty_subgraph();
        contract.add(graph[&EdgeIndex(2)].1);
        let ordinary = graph.cff(
            &contract,
            &cutset,
            &OrientationPattern::default(),
            &options,
            Some(&retained_factor),
        )?;
        assert_eq!(
            powered.terms.keys().collect::<Vec<_>>(),
            lower.terms.keys().collect::<Vec<_>>(),
            "powered and lower exact sources must expose the same LU residues"
        );
        assert_eq!(
            lower.terms.keys().collect::<Vec<_>>(),
            ordinary.terms.keys().collect::<Vec<_>>(),
            "exact and ordinary sources must expose the same LU residues"
        );

        let points = [
            (
                Atom::Zero,
                Atom::one(),
                Atom::num(3) / 4,
                Atom::num(5) / 4,
                Atom::num(7),
                Atom::num(2),
            ),
            (
                Atom::num(3) / 4,
                Atom::num(5) / 4,
                Atom::Zero,
                Atom::one(),
                Atom::num(11),
                Atom::num(7) / 3,
            ),
        ];
        for index in lower.terms.keys() {
            let powered_term = powered.terms.get(index).expect("powered residue exists");
            let powered_sum = powered_term
                .orientations
                .iter()
                .map(|orientation| {
                    Ok(orientation.expression.clone()
                        * powered_term
                            .map_exact_source_numerator(&orientation.orientation, None)?)
                })
                .collect::<Result<Vec<_>>>()?
                .into_iter()
                .fold(Atom::Zero, |sum, term| sum + term)
                * Atom::num(powered.production_prefactor_factor());
            let powered_sum = powered_sum
                .replace(GS.den(W_.a_, W_.b_, W_.c_, W_.d_))
                .with(W_.d_);
            let lower_term = lower.terms.get(index).expect("lower residue exists");
            let lower_sum = lower_term
                .orientations
                .iter()
                .map(|orientation| {
                    Ok(orientation.expression.clone()
                        * lower_term.map_exact_source_numerator(&orientation.orientation, None)?)
                })
                .collect::<Result<Vec<_>>>()?
                .into_iter()
                .fold(Atom::Zero, |sum, term| sum + term)
                * Atom::num(lower.production_prefactor_factor());
            let ordinary_sum = ordinary
                .terms
                .get(index)
                .expect("ordinary residue exists")
                .orientations
                .iter()
                .map(|orientation| {
                    orientation.expression.clone()
                        * retained_factor.replace_multiple(
                            orientation.orientation.energy_replacements_gs(&graph),
                        )
                })
                .fold(Atom::Zero, |sum, term| sum + term)
                * Atom::num(ordinary.production_prefactor_factor());

            for (q, eq, q3, e3, external_energy, constant) in &points {
                let fixed_point = |mut expression: Atom| {
                    for (source_edge, spatial, energy) in [(edge, q, eq), (spectator_edge, q3, e3)]
                    {
                        expression = expression
                            .replace(GS.emr_mom(source_edge, GS.cind(1)))
                            .with(spatial.clone())
                            .replace(GS.ose(source_edge))
                            .with(energy.clone());
                        for spatial_index in 2..=3 {
                            expression = expression
                                .replace(GS.emr_mom(source_edge, GS.cind(spatial_index)))
                                .with(Atom::Zero);
                        }
                    }
                    for external_edge in [EdgeIndex(0), EdgeIndex(4)] {
                        expression = expression
                            .replace(GS.emr_mom(external_edge, GS.cind(0)))
                            .with(external_energy.clone());
                    }
                    expression
                        .replace(retained_constant.clone())
                        .with(constant.clone())
                };
                let powered_value = fixed_point(powered_sum.clone());
                let lower_value = fixed_point(lower_sum.clone());
                let ordinary_value = fixed_point(ordinary_sum.clone());
                let powered_difference = (powered_value - &lower_value).together();
                assert!(
                    powered_difference.is_zero(),
                    "uncancelled powered and lower exact LU residues differ for index {index}: {powered_difference}"
                );
                let ordinary_difference = (ordinary_value - &lower_value).together();
                assert!(
                    ordinary_difference.is_zero(),
                    "exact lower and ordinary LU residues differ for index {index}: {ordinary_difference}"
                );
                if index.lu_cut_order == Some(2) {
                    assert!(
                        lower_value.together().is_zero(),
                        "the artificially raised second-order LU residue must vanish for the lower source"
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn exact_cff_alias_edges_share_physical_numerator_energy() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph exact_alias_energy_identity {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]
            incoming [style=invis]
            outgoing [style=invis]

            incoming -> v1 [particle=H id=0]
            v1 -> v2 [particle=H id=1 lmb_id=0]
            v2 -> v3 [particle=H id=2]
            v1 -> v3 [particle=H id=3]
            v3 -> outgoing [particle=H id=4]
        })?;
        let alias_edges = [EdgeIndex(1), EdgeIndex(2)];
        let spectator_edge = EdgeIndex(3);
        let denominators = [spectator_edge, alias_edges[0], alias_edges[1]].map(|edge| {
            let momentum = FunctionBuilder::new(GS.emr_mom)
                .add_arg(usize::from(edge))
                .finish();
            let mass_squared = graph.underlying[edge]
                .particle
                .mass_atom(&graph.model)
                .pow(2);
            FourDDenominator {
                source_edge: edge,
                momentum,
                mass_squared: mass_squared.clone(),
                full_expr: GS.emr_mom(edge, GS.cind(0)).pow(2)
                    - (1..=3).fold(mass_squared, |norm_squared, spatial_index| {
                        norm_squared + GS.emr_mom(edge, GS.cind(spatial_index)).pow(2)
                    }),
            }
        });
        let retained_constant =
            Atom::var(symbolica::symbol!("exact_cff_test::alias_retained_factor"));
        let numerator = (GS.emr_mom(alias_edges[0], GS.cind(0)) + &retained_constant)
            * (GS.emr_mom(alias_edges[1], GS.cind(0)) + &retained_constant + 1);
        let options = graph.denominator_only_cff_3d_expression_options();
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let production = graph.generate_3d_expression_for_integrand(
            &[],
            &canonization,
            &options,
            Some(&numerator),
        )?;
        let mut lu_cut = graph
            .determine_raised_esurfaces_from_expression(&production.expression)
            .raised_groups
            .into_iter()
            .find(|group| {
                group.esurface_ids.iter().any(|esurface_id| {
                    !production.expression.surfaces.esurface_cache[*esurface_id]
                        .external_shift
                        .is_empty()
                })
            })
            .expect("the production CFF contains a physical LU surface");
        lu_cut.max_occurence = 2;
        let mut cutset = CutSet::empty(graph.n_hedges());
        cutset.residue_selector.lu = Some(crate::graph::cuts::LuCutSelection {
            raised_group: lu_cut.clone(),
            cut_edge_alternatives: lu_cut
                .esurface_ids
                .iter()
                .map(|esurface_id| {
                    production.expression.surfaces.esurface_cache[*esurface_id]
                        .energies
                        .clone()
                })
                .collect(),
        });

        let (exact, _) =
            graph.cff_from_4d_denominators(&denominators, &cutset, &options, &numerator)?;
        let contract: SuBitGraph = graph.empty_subgraph();
        let ordinary = graph.cff(
            &contract,
            &cutset,
            &OrientationPattern::default(),
            &options,
            Some(&numerator),
        )?;
        assert_eq!(
            exact.terms.keys().collect::<Vec<_>>(),
            ordinary.terms.keys().collect::<Vec<_>>(),
            "exact and ordinary alias sources must expose the same LU residues"
        );

        let points = [
            (
                Atom::Zero,
                Atom::one(),
                Atom::num(3) / 4,
                Atom::num(5) / 4,
                Atom::num(7),
                Atom::num(2),
            ),
            (
                Atom::num(3) / 4,
                Atom::num(5) / 4,
                Atom::Zero,
                Atom::one(),
                Atom::num(11),
                Atom::num(7) / 3,
            ),
        ];
        for index in ordinary.terms.keys() {
            let exact_term = exact.terms.get(index).expect("exact residue exists");
            let exact_sum = exact_term
                .orientations
                .iter()
                .map(|orientation| {
                    Ok(orientation.expression.clone()
                        * exact_term.map_exact_source_numerator(&orientation.orientation, None)?)
                })
                .collect::<Result<Vec<_>>>()?
                .into_iter()
                .fold(Atom::Zero, |sum, term| sum + term)
                * Atom::num(exact.production_prefactor_factor());
            let ordinary_sum = ordinary
                .terms
                .get(index)
                .expect("ordinary residue exists")
                .orientations
                .iter()
                .map(|orientation| {
                    orientation.expression.clone()
                        * numerator.replace_multiple(
                            orientation.orientation.energy_replacements_gs(&graph),
                        )
                })
                .fold(Atom::Zero, |sum, term| sum + term)
                * Atom::num(ordinary.production_prefactor_factor());

            for (alias_spatial, alias_energy, spectator_spatial, spectator_energy, external, c) in
                &points
            {
                let fixed_point = |mut expression: Atom| {
                    for edge in alias_edges {
                        expression = expression
                            .replace(GS.emr_mom(edge, GS.cind(1)))
                            .with(alias_spatial.clone())
                            .replace(GS.ose(edge))
                            .with(alias_energy.clone());
                    }
                    expression = expression
                        .replace(GS.emr_mom(spectator_edge, GS.cind(1)))
                        .with(spectator_spatial.clone())
                        .replace(GS.ose(spectator_edge))
                        .with(spectator_energy.clone());
                    for edge in [alias_edges[0], alias_edges[1], spectator_edge] {
                        for spatial_index in 2..=3 {
                            expression = expression
                                .replace(GS.emr_mom(edge, GS.cind(spatial_index)))
                                .with(Atom::Zero);
                        }
                    }
                    for external_edge in [EdgeIndex(0), EdgeIndex(4)] {
                        expression = expression
                            .replace(GS.emr_mom(external_edge, GS.cind(0)))
                            .with(external.clone());
                    }
                    expression
                        .replace(retained_constant.clone())
                        .with(c.clone())
                };
                let difference =
                    (fixed_point(exact_sum.clone()) - fixed_point(ordinary_sum.clone())).together();
                assert!(
                    difference.is_zero(),
                    "exact alias-edge and ordinary LU residues differ for index {index}: {difference}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn exact_cff_cubic_uv_rewrite_matches_production_convention() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph exact_cubic_uv_rewrite {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]
            incoming [style=invis]
            outgoing [style=invis]

            incoming -> v5 [particle=H id=0]
            v0 -> v2 [particle=H id=1 lmb_id=0]
            v3 -> v0 [particle=H id=2]
            v0 -> v5 [particle=H id=3]
            v2 -> v1 [particle=H id=4]
            v1 -> v3 [particle=H id=5 lmb_id=1]
            v1 -> v4 [particle=H id=6]
            v2 -> v3 [particle=H id=7]
            v4 -> outgoing [particle=H id=8]
        })?;
        let owner_edges = [EdgeIndex(4), EdgeIndex(5), EdgeIndex(7)];
        assert_eq!(
            owner_edges
                .iter()
                .map(|edge| &graph.loop_momentum_basis.edge_signatures[*edge])
                .collect::<BTreeSet<_>>()
                .len(),
            owner_edges.len(),
            "the exact UV owners must have genuinely different physical routings"
        );

        let carrier = EdgeIndex(5);
        let momentum = FunctionBuilder::new(GS.emr_mom)
            .add_arg(usize::from(carrier))
            .finish();
        let mass_squared = Atom::var(GS.m_uv_expansion).pow(2);
        let full_expr = GS.emr_mom(carrier, GS.cind(0)).pow(2)
            - (1..=3).fold(mass_squared.clone(), |norm_squared, spatial_index| {
                norm_squared + GS.emr_mom(carrier, GS.cind(spatial_index)).pow(2)
            });
        let denominator_records = owner_edges
            .into_iter()
            .zip([1, 1, -1])
            .map(|(source_edge, routing_sign)| FourDDenominator {
                source_edge,
                momentum: Atom::num(routing_sign) * &momentum,
                mass_squared: mass_squared.clone(),
                full_expr: full_expr.clone(),
            })
            .collect::<Vec<_>>();
        let mut reference_orientation_sum: Option<Atom> = None;
        let mut reference_scaled_quadratic_sum: Option<Atom> = None;
        for denominators in denominator_records.iter().cloned().permutations(3) {
            let source = GraphThreeDSource::from_exact_denominators_in_uv_edges(
                &graph,
                &denominators,
                owner_edges,
            )?;
            let parsed = source.to_three_d_parsed_graph()?;
            let validation = three_dimensional_reps::validate_parsed_graph(&parsed);
            assert!(
                validation.ok,
                "the cubic UV source must remain momentum-balanced: {validation:?}"
            );
            let nodes = parsed
                .internal_edges
                .iter()
                .flat_map(|edge| [edge.tail, edge.head])
                .collect::<BTreeSet<_>>();
            assert_eq!(
                parsed.internal_edges.len() + 1 - nodes.len(),
                1,
                "the cubic UV source must retain one topological loop"
            );
            assert_eq!(parsed.loop_names.len(), 1);
            assert!(
                parsed.external_edges.is_empty(),
                "zero-denominator cograph components must not create causal surfaces"
            );

            let options = graph.denominator_only_cff_3d_expression_options();
            let cutset = CutSet::empty(graph.n_hedges());
            let (cff, _) = graph.cff_from_4d_denominators_in_uv_edges(
                &denominators,
                owner_edges,
                &cutset,
                &options,
                &Atom::one(),
                None,
            )?;
            assert_eq!(cff.terms.len(), 1);
            let term = cff
                .terms
                .values()
                .next()
                .expect("the empty cutset has one exact CFF term");
            let orientation_sum = term
                .orientations
                .iter()
                .fold(Atom::Zero, |sum, orientation| sum + &orientation.expression)
                * Atom::num(cff.production_prefactor_factor());
            let energy = (1..=3)
                .fold(mass_squared.clone(), |norm_squared, spatial_index| {
                    norm_squared + GS.emr_mom(carrier, GS.cind(spatial_index)).pow(2)
                })
                .sqrt();
            // The raw mathematical q0 contour of (q0²-E²)^-3 is
            // -3i/(128π³E⁵), including the spatial (2π)^-3 normalization.
            // The ordinary 1/prod(-2E) factors and typed source-frame bridge
            // together recover the signed dq0/(2πi) contour. Multiplication
            // by i, rather than the historical -i, restores the physical
            // dq0/(2π) measure independently of the denominator count.
            let production_contour = -Atom::num(3) * Atom::i()
                / (Atom::num(128) * Atom::var(GS.pi).pow(3) * energy.pow(5));
            let difference = (&orientation_sum - &production_contour).together();
            assert!(
                difference.is_zero(),
                "the cubic exact UV CFF differs from the production convention: {difference}"
            );
            if let Some(reference) = &reference_orientation_sum {
                let provenance_difference = (&orientation_sum - reference).together();
                assert!(
                    provenance_difference.is_zero(),
                    "the bare cubic exact UV CFF depends on denominator-factor order: {provenance_difference}"
                );
            } else {
                reference_orientation_sum = Some(orientation_sum.clone());
            }

            // Clear the common E^5 denominator on scalar CFF kernels before
            // inserting any numerator. This also aligns lower-sector E^-3
            // terms while retaining every mapped numerator factor.
            let common_energy_denominator = energy.pow(5);
            let scaled_orientation_sum = (&orientation_sum * &common_energy_denominator).together();
            let quadratic_numerator = GS.emr_mom(carrier, GS.cind(0)).pow(2);
            let (quadratic_cff, _) = graph.cff_from_4d_denominators_in_uv_edges(
                &denominators,
                owner_edges,
                &cutset,
                &options,
                &quadratic_numerator,
                None,
            )?;
            let scaled_quadratic_sum = quadratic_cff
                .terms
                .values()
                .flat_map(|term| {
                    term.orientations.iter().map(|orientation| {
                        let scaled_kernel =
                            (&orientation.expression * &common_energy_denominator).together();
                        Ok(scaled_kernel
                            * term.map_exact_source_numerator(&orientation.orientation, None)?)
                    })
                })
                .collect::<Result<Vec<_>>>()?
                .into_iter()
                .fold(Atom::Zero, |sum, term| sum + term)
                * Atom::num(quadratic_cff.production_prefactor_factor());
            let fixed_hard_energy = |owner: EdgeIndex| {
                FunctionBuilder::new(GS.emr_mom)
                    .add_arg(GS.uv_momentum_provenance_tag(
                        Atom::num(usize::from(owner) as i64).as_view(),
                        false,
                        momentum.as_view(),
                    ))
                    .add_arg(GS.cind(0))
                    .finish()
            };
            let tagged_quadratic_numerator =
                fixed_hard_energy(owner_edges[0]) * fixed_hard_energy(owner_edges[1]);
            let (tagged_quadratic_cff, _) = graph.cff_from_4d_denominators_in_uv_edges(
                &denominators,
                owner_edges,
                &cutset,
                &options,
                &tagged_quadratic_numerator,
                None,
            )?;
            let scaled_tagged_quadratic_sum = tagged_quadratic_cff
                .terms
                .values()
                .flat_map(|term| {
                    term.orientations.iter().map(|orientation| {
                        let scaled_kernel =
                            (&orientation.expression * &common_energy_denominator).together();
                        Ok(scaled_kernel
                            * term.map_exact_source_numerator(&orientation.orientation, None)?)
                    })
                })
                .collect::<Result<Vec<_>>>()?
                .into_iter()
                .fold(Atom::Zero, |sum, term| sum + term)
                * Atom::num(tagged_quadratic_cff.production_prefactor_factor());
            // Normalize each factorized numerator route before subtraction;
            // rational-polynomial normalization would expand its mapped factors.
            let tagged_difference = (scaled_tagged_quadratic_sum.collect_factors()
                - scaled_quadratic_sum.collect_factors())
            .collect_factors();
            assert!(
                tagged_difference.is_zero(),
                "two fixed provenance factors carrying the same hard Q must reproduce Q0^2: {tagged_difference}",
            );
            // The generalized CFF owns the lower-sector/contact realization of
            // the powered pole. Keep this test on production invariants:
            // tagged and untagged forms agree above, and permuting provenance
            // owners cannot change the resulting Laurent functional below.
            if let Some(reference) = &reference_scaled_quadratic_sum {
                let provenance_difference = (scaled_quadratic_sum.collect_factors()
                    - reference.collect_factors())
                .collect_factors();
                assert!(
                    provenance_difference.is_zero(),
                    "the q0^2 cubic exact UV CFF depends on denominator-factor order: {provenance_difference}"
                );
            } else {
                reference_scaled_quadratic_sum = Some(scaled_quadratic_sum.clone());
            }

            let spatial_norm = (1..=3).fold(Atom::Zero, |norm_squared, spatial_index| {
                norm_squared + GS.emr_mom(carrier, GS.cind(spatial_index)).pow(2)
            });
            let momentum_squared_numerator = &quadratic_numerator - &spatial_norm;
            let (momentum_squared_cff, _) = graph.cff_from_4d_denominators_in_uv_edges(
                &denominators,
                owner_edges,
                &cutset,
                &options,
                &momentum_squared_numerator,
                None,
            )?;
            let scaled_momentum_squared_sum = momentum_squared_cff
                .terms
                .values()
                .flat_map(|term| {
                    term.orientations.iter().map(|orientation| {
                        let scaled_kernel =
                            (&orientation.expression * &common_energy_denominator).together();
                        Ok(scaled_kernel
                            * term.map_exact_source_numerator(&orientation.orientation, None)?)
                    })
                })
                .collect::<Result<Vec<_>>>()?
                .into_iter()
                .fold(Atom::Zero, |sum, term| sum + term)
                * Atom::num(momentum_squared_cff.production_prefactor_factor());
            let momentum_squared_reference =
                &scaled_quadratic_sum - &spatial_norm * &scaled_orientation_sum;
            // Normalize numeric signs within the local sums, including the
            // common coefficients exposed by collection, without distributing
            // products of retained numerator factors.
            let momentum_squared_difference =
                (scaled_momentum_squared_sum.expand_num().collect_factors()
                    - momentum_squared_reference.expand_num().collect_factors())
                .collect_factors()
                .expand_num();
            assert!(
                momentum_squared_difference.is_zero(),
                "the full momentum-square numerator must preserve CFF linearity between its temporal and spatial factors: {momentum_squared_difference}"
            );
        }
        Ok(())
    }

    #[test]
    fn exact_theta_equal_channel_temporal_numerators_are_owner_invariant() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph exact_theta_equal_channel_numerator {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]

            a -> b [particle=H id=0 lmb_id=0]
            a -> c [particle=H id=1 lmb_id=1]
            a -> d [particle=H id=2]
            b -> c [particle=H id=3]
            b -> d [particle=H id=4]
        })?;
        let q0 = FunctionBuilder::new(GS.emr_mom).add_arg(0).finish();
        let q1 = FunctionBuilder::new(GS.emr_mom).add_arg(1).finish();
        let momenta = [q0.clone(), q1.clone(), -&q0 - &q1, -&q1, &q0 + &q1];
        let denominators = momenta
            .into_iter()
            .enumerate()
            .map(|(owner, momentum)| FourDDenominator {
                source_edge: EdgeIndex(owner),
                momentum,
                mass_squared: Atom::one(),
                full_expr: Atom::one(),
            })
            .collect::<Vec<_>>();
        let tagged_temporal = |owner: usize, hard: &Atom| {
            FunctionBuilder::new(GS.emr_mom)
                .add_arg(GS.uv_momentum_provenance_tag(
                    Atom::num(owner as i64).as_view(),
                    false,
                    hard.as_view(),
                ))
                .add_arg(GS.cind(0))
                .finish()
        };
        let options = graph.denominator_only_cff_3d_expression_options();
        let cutset = CutSet::empty(graph.n_hedges());
        let exact_cff = |graph: &mut Graph, numerator: &Atom| -> Result<CutCFF> {
            Ok(graph
                .cff_from_4d_denominators(&denominators, &cutset, &options, numerator)?
                .0)
        };
        let exact_sum = |cff: &CutCFF| -> Result<Atom> {
            Ok(cff
                .terms
                .values()
                .flat_map(|term| {
                    term.orientations.iter().map(|orientation| {
                        Ok(orientation.expression.clone()
                            * term.map_exact_source_numerator(&orientation.orientation, None)?)
                    })
                })
                .collect::<Result<Vec<_>>>()?
                .into_iter()
                .fold(Atom::Zero, |sum, term| sum + term)
                * Atom::num(cff.production_prefactor_factor()))
        };
        let exact_unit_cff = exact_cff(&mut graph, &Atom::one())?;
        let exact_unit = exact_sum(&exact_unit_cff)?;
        let q1_squared = tagged_temporal(1, &q1).pow(2);
        let q3_squared = tagged_temporal(3, &(-q1)).pow(2);
        let q1_cff = exact_cff(&mut graph, &q1_squared)?;
        let q3_cff = exact_cff(&mut graph, &q3_squared)?;
        // Equal physical energies may have different independent CFF maps.
        // Each original factor must still use its own retained base occurrence.
        for (cff, owner, numerator) in [
            (&q1_cff, EdgeIndex(1), &q1_squared),
            (&q3_cff, EdgeIndex(3), &q3_squared),
        ] {
            assert_eq!(
                cff.energy_degree_bound_report.physical_parent_bounds,
                vec![(usize::from(owner), 2)],
            );
            for term in cff.terms.values() {
                let planned = term.exact_source_numerator.as_ref().unwrap();
                for orientation in &term.orientations {
                    assert_eq!(
                        term.map_exact_source_numerator(&orientation.orientation, None)?,
                        planned.mapper.map_numerator(
                            &orientation.orientation.loop_energy_map,
                            &orientation.orientation.edge_energy_map,
                            numerator,
                        )?,
                        "the original quadratic factor must use its own base sample",
                    );
                }
            }
        }
        let empty: linnet::half_edge::subgraph::SuBitGraph = graph.empty_subgraph();
        let ordinary = graph.cff(
            &empty,
            &cutset,
            &OrientationPattern::default(),
            &options,
            Some(&Atom::one()),
        )?;
        let ordinary_unit = ordinary
            .terms
            .values()
            .flat_map(|term| &term.orientations)
            .fold(Atom::Zero, |sum, orientation| sum + &orientation.expression)
            * Atom::num(ordinary.production_prefactor_factor());
        let mut fixed_unit_difference = &exact_unit - &ordinary_unit;
        for (edge, x, energy) in [
            (
                EdgeIndex(0),
                Atom::num(2) / Atom::num(3),
                (Atom::num(13) / Atom::num(9)).sqrt(),
            ),
            (
                EdgeIndex(1),
                Atom::num(3) / Atom::num(4),
                Atom::num(5) / Atom::num(4),
            ),
        ] {
            fixed_unit_difference = fixed_unit_difference
                .replace(GS.emr_mom(edge, GS.cind(1)))
                .with(x)
                .replace(GS.emr_mom(edge, GS.cind(2)))
                .with(Atom::Zero)
                .replace(GS.emr_mom(edge, GS.cind(3)))
                .with(Atom::Zero)
                .replace(GS.ose(edge))
                .with(energy);
        }
        let combined_energy = (Atom::num(433) / Atom::num(144)).sqrt();
        fixed_unit_difference = fixed_unit_difference
            .replace(GS.ose(EdgeIndex(2)))
            .with(combined_energy.clone())
            .replace(GS.ose(EdgeIndex(3)))
            .with(Atom::num(5) / Atom::num(4))
            .replace(GS.ose(EdgeIndex(4)))
            .with(combined_energy);
        assert!(
            fixed_unit_difference.together().is_zero(),
            "the reconstructed and ordinary unit-numerator theta CFFs must agree: {fixed_unit_difference}",
        );
        for [q0x, q1x] in [
            [Atom::num(2) / Atom::num(3), Atom::num(3) / Atom::num(4)],
            [Atom::num(4) / Atom::num(5), Atom::num(5) / Atom::num(6)],
        ] {
            let q0_energy = (Atom::one() + q0x.clone().pow(2)).sqrt();
            let q1_energy = (Atom::one() + q1x.clone().pow(2)).sqrt();
            let fix = |mut expression: Atom| {
                for (edge, x, energy) in [
                    (EdgeIndex(0), q0x.clone(), q0_energy.clone()),
                    (EdgeIndex(1), q1x.clone(), q1_energy.clone()),
                ] {
                    expression = expression
                        .replace(GS.emr_mom(edge, GS.cind(1)))
                        .with(x)
                        .replace(GS.emr_mom(edge, GS.cind(2)))
                        .with(Atom::Zero)
                        .replace(GS.emr_mom(edge, GS.cind(3)))
                        .with(Atom::Zero)
                        .replace(GS.ose(edge))
                        .with(energy);
                }
                expression
            };
            let mut sums = Vec::new();
            for cff in [&q1_cff, &q3_cff] {
                let mut sum = Atom::Zero;
                for term in cff.terms.values() {
                    for orientation in &term.orientations {
                        let carrier = fix(orientation.expression.clone()).together();
                        let numerator =
                            fix(term.map_exact_source_numerator(&orientation.orientation, None)?)
                                .together();
                        // Preserve the production factorization at the symbolic oracle boundary.
                        // Multiplying before applying the shell point can leave equivalent positive
                        // radicals in the distinct forms `sqrt(x) / x` and `1 / sqrt(x)`, which
                        // `together()` deliberately does not identify through a branch assumption.
                        sum += carrier * numerator;
                    }
                }
                sums.push(sum * Atom::num(cff.production_prefactor_factor()));
            }
            assert!(
                !sums[0].together().is_zero(),
                "the temporal theta contour must exercise a nonzero numerator contribution",
            );
            let difference = (&sums[0] - &sums[1]).together();
            assert!(
                difference.is_zero(),
                "equal physical temporal numerators must agree after their complete independent residue sums: {difference}",
            );
        }
        Ok(())
    }

    #[test]
    fn exact_lu_cut_matches_ordinary_cff_per_residue() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph exact_lu_cut_identity {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]
            incoming [style=invis]
            outgoing [style=invis]

            incoming -> v1 [particle=H id=0]
            v1 -> v2 [particle=H id=1 lmb_id=0]
            v1 -> v2 [particle=H id=2]
            v2 -> outgoing [particle=H id=3]
        })?;
        let options = graph.denominator_only_cff_3d_expression_options();
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let denominators = [1, 2].map(|edge| {
            let edge = EdgeIndex(edge);
            FourDDenominator {
                source_edge: edge,
                momentum: FunctionBuilder::new(GS.emr_mom)
                    .add_arg(usize::from(edge))
                    .finish(),
                mass_squared: graph.underlying[edge]
                    .particle
                    .mass_atom(&graph.model)
                    .pow(2),
                full_expr: Atom::one(),
            }
        });
        let contract: SuBitGraph = graph.empty_subgraph();

        for (expected_order, numerator) in [
            (1, Atom::one()),
            (1, GS.emr_mom(EdgeIndex(1), GS.cind(0)).pow(4)),
        ] {
            let production = graph.generate_3d_expression_for_integrand(
                &[],
                &canonization,
                &options,
                Some(&numerator),
            )?;
            let raised_groups = graph
                .determine_raised_esurfaces_from_expression(&production.expression)
                .raised_groups;
            let lu_cut = raised_groups
                .into_iter()
                .find(|group| {
                    group.max_occurence == expected_order
                        && group.esurface_ids.iter().any(|esurface_id| {
                            !production.expression.surfaces.esurface_cache[*esurface_id]
                                .external_shift
                                .is_empty()
                        })
                })
                .expect("the production CFF contains the requested physical LU surface");
            let mut cutset = CutSet::empty(graph.n_hedges());
            cutset.residue_selector.lu = Some(crate::graph::cuts::LuCutSelection {
                raised_group: lu_cut.clone(),
                cut_edge_alternatives: lu_cut
                    .esurface_ids
                    .iter()
                    .map(|esurface_id| {
                        production.expression.surfaces.esurface_cache[*esurface_id]
                            .energies
                            .clone()
                    })
                    .collect(),
            });
            let ordinary = graph.cff(
                &contract,
                &cutset,
                &OrientationPattern::default(),
                &options,
                Some(&numerator),
            )?;
            let (exact, _) =
                graph.cff_from_4d_denominators(&denominators, &cutset, &options, &numerator)?;
            assert_eq!(
                exact.terms.keys().collect::<Vec<_>>(),
                ordinary.terms.keys().collect::<Vec<_>>()
            );
            for (index, ordinary_term) in &ordinary.terms {
                let mut ordinary_sum = ordinary_term
                    .orientations
                    .iter()
                    .map(|orientation| {
                        orientation.expression.clone()
                            * numerator.replace_multiple(
                                orientation.orientation.energy_replacements_gs(&graph),
                            )
                    })
                    .fold(Atom::Zero, |sum, term| sum + term)
                    * Atom::num(ordinary.production_prefactor_factor());
                for edge in [EdgeIndex(1), EdgeIndex(2)] {
                    let on_shell_energy = (1..=3)
                        .fold(
                            graph.underlying[edge]
                                .particle
                                .mass_atom(&graph.model)
                                .pow(2),
                            |norm_squared, spatial_index| {
                                norm_squared + GS.emr_mom(edge, GS.cind(spatial_index)).pow(2)
                            },
                        )
                        .sqrt();
                    ordinary_sum = ordinary_sum.replace(GS.ose(edge)).with(on_shell_energy);
                }
                let exact_term = exact
                    .terms
                    .get(index)
                    .expect("exact and ordinary residue keys agree");
                let mut exact_sum = exact_term
                    .orientations
                    .iter()
                    .map(|orientation| {
                        Ok(orientation.expression.clone()
                            * exact_term
                                .map_exact_source_numerator(&orientation.orientation, None)?)
                    })
                    .collect::<Result<Vec<_>>>()?
                    .into_iter()
                    .fold(Atom::Zero, |sum, term| sum + term)
                    * Atom::num(exact.production_prefactor_factor());
                for edge in [EdgeIndex(1), EdgeIndex(2)] {
                    let on_shell_energy = (1..=3)
                        .fold(
                            graph.underlying[edge]
                                .particle
                                .mass_atom(&graph.model)
                                .pow(2),
                            |norm_squared, spatial_index| {
                                norm_squared + GS.emr_mom(edge, GS.cind(spatial_index)).pow(2)
                            },
                        )
                        .sqrt();
                    exact_sum = exact_sum.replace(GS.ose(edge)).with(on_shell_energy);
                }
                let difference = (exact_sum.collect_factors() - ordinary_sum.collect_factors())
                    .collect_factors();
                assert!(
                    difference.is_zero(),
                    "exact and ordinary LU residues differ for maximum order {expected_order}, index {index}: {difference}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn exact_uncut_cubic_one_loop_source_matches_ordinary_cff() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph exact_uncut_cubic_one_loop {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]

            a -> b [particle=H id=0 lmb_id=0]
            b -> c [particle=H id=1]
            c -> a [particle=H id=2]
        })?;
        let options = graph.denominator_only_cff_3d_expression_options();
        let numerator = GS.emr_mom(EdgeIndex(0), GS.cind(0)).pow(2);
        let cutset = CutSet::empty(graph.n_hedges());
        let contract: SuBitGraph = graph.empty_subgraph();
        let ordinary = graph.cff(
            &contract,
            &cutset,
            &OrientationPattern::default(),
            &options,
            Some(&numerator),
        )?;
        let source_momentum = FunctionBuilder::new(GS.emr_mom)
            .add_arg(usize::from(EdgeIndex(0)))
            .finish();
        let denominators = [(EdgeIndex(0), 1), (EdgeIndex(1), -1), (EdgeIndex(2), -1)].map(
            |(source_edge, sign)| FourDDenominator {
                source_edge,
                momentum: Atom::num(sign) * &source_momentum,
                mass_squared: graph.underlying[source_edge]
                    .particle
                    .mass_atom(&graph.model)
                    .pow(2),
                full_expr: Atom::one(),
            },
        );
        let (exact, _) =
            graph.cff_from_4d_denominators(&denominators, &cutset, &options, &numerator)?;
        assert_eq!(
            exact.terms.keys().collect::<Vec<_>>(),
            ordinary.terms.keys().collect::<Vec<_>>()
        );

        let index = CutCFFIndex::new_all_none();
        let ordinary_sum = ordinary
            .terms
            .get(&index)
            .expect("the ordinary uncut source exists")
            .orientations
            .iter()
            .map(|orientation| {
                orientation.expression.clone()
                    * numerator
                        .replace_multiple(orientation.orientation.energy_replacements_gs(&graph))
            })
            .fold(Atom::Zero, |sum, term| sum + term)
            * Atom::num(ordinary.production_prefactor_factor());
        let exact_term = exact
            .terms
            .get(&index)
            .expect("the exact uncut source exists");
        let exact_sum = exact_term
            .orientations
            .iter()
            .map(|orientation| {
                Ok(orientation.expression.clone()
                    * exact_term.map_exact_source_numerator(&orientation.orientation, None)?)
            })
            .collect::<Result<Vec<_>>>()?
            .into_iter()
            .fold(Atom::Zero, |sum, term| sum + term)
            * Atom::num(exact.production_prefactor_factor());

        let evaluate_arb = |mut expression: Atom| -> Result<Complex<F<ArbPrec>>> {
            for edge in 0..3 {
                let edge = EdgeIndex(edge);
                expression = expression
                    .replace(GS.emr_mom(edge, GS.cind(1)))
                    .with(Atom::num(Rational::from((3, 4))))
                    .replace(GS.emr_mom(edge, GS.cind(2)))
                    .with(Atom::Zero)
                    .replace(GS.emr_mom(edge, GS.cind(3)))
                    .with(Atom::Zero)
                    .replace(GS.ose(edge))
                    .with(Atom::num(Rational::from((5, 4))));
            }
            let parameters = [Atom::var(GS.pi)];
            let rational: ExpressionEvaluator<SymComplex<Fraction<IntegerRing>>> =
                expression.evaluator(&parameters).build().map_err(|error| {
                    eyre::eyre!("failed to build cubic one-loop evaluator: {error}")
                })?;
            let mut arb: ExpressionEvaluator<Complex<F<ArbPrec>>> =
                rational.map_coeff(&|coefficient| {
                    Complex::new(F::from(&coefficient.re), F::from(&coefficient.im))
                });
            Ok(arb.evaluate_single(&[Complex::new(
                F(ArbPrec::default()).pi(),
                F(ArbPrec::default()),
            )]))
        };
        let ordinary_value = evaluate_arb(ordinary_sum)?;
        let exact_value = evaluate_arb(exact_sum)?;
        let distance = (exact_value.clone() - ordinary_value.clone()).norm().re;
        let exact_norm = exact_value.clone().norm().re;
        let ordinary_norm = ordinary_value.clone().norm().re;
        let scale = if exact_norm > ordinary_norm {
            exact_norm
        } else {
            ordinary_norm
        };
        let relative_distance = if scale.is_zero() {
            distance
        } else {
            distance / scale
        };
        let tolerance = F(ArbPrec::default().epsilon()).sqrt().sqrt().sqrt();
        assert!(
            relative_distance <= tolerance,
            "energy-convergent D(Q)D(-Q)^2 source differs from ordinary CFF: exact={exact_value:e}, ordinary={ordinary_value:e}, relative delta={relative_distance:e}, tolerance={tolerance:e}"
        );
        Ok(())
    }

    #[test]
    fn exact_raised_lu_cut_matches_ordinary_cff_per_residue() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph exact_raised_lu_cut_identity {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]
            incoming [style=invis]
            outgoing [style=invis]

            incoming -> v1 [particle=H id=0]
            v1 -> v2 [particle=H id=1 lmb_id=0]
            v2 -> v3 [particle=H id=2]
            v1 -> v3 [particle=H id=3]
            v3 -> outgoing [particle=H id=4]
        })?;
        let options = graph.denominator_only_cff_3d_expression_options();
        let numerator = GS.emr_mom(EdgeIndex(1), GS.cind(0)).pow(2);
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let production = graph.generate_3d_expression_for_integrand(
            &[],
            &canonization,
            &options,
            Some(&numerator),
        )?;
        let lu_cut = graph
            .determine_raised_esurfaces_from_expression(&production.expression)
            .raised_groups
            .into_iter()
            .find(|group| {
                group.max_occurence > 1
                    && group.esurface_ids.iter().any(|esurface_id| {
                        !production.expression.surfaces.esurface_cache[*esurface_id]
                            .external_shift
                            .is_empty()
                    })
            })
            .expect("the production CFF contains a physical raised LU surface");
        let mut cutset = CutSet::empty(graph.n_hedges());
        cutset.residue_selector.lu = Some(crate::graph::cuts::LuCutSelection {
            raised_group: lu_cut.clone(),
            cut_edge_alternatives: lu_cut
                .esurface_ids
                .iter()
                .map(|esurface_id| {
                    production.expression.surfaces.esurface_cache[*esurface_id]
                        .energies
                        .clone()
                })
                .collect(),
        });
        let contract: SuBitGraph = graph.empty_subgraph();
        let ordinary = graph.cff(
            &contract,
            &cutset,
            &OrientationPattern::default(),
            &options,
            Some(&numerator),
        )?;
        let denominators = [1, 2, 3].map(|edge| {
            let edge = EdgeIndex(edge);
            FourDDenominator {
                source_edge: edge,
                momentum: FunctionBuilder::new(GS.emr_mom)
                    .add_arg(usize::from(edge))
                    .finish(),
                mass_squared: graph.underlying[edge]
                    .particle
                    .mass_atom(&graph.model)
                    .pow(2),
                full_expr: Atom::one(),
            }
        });
        let (exact, _) =
            graph.cff_from_4d_denominators(&denominators, &cutset, &options, &numerator)?;
        assert_eq!(
            exact.terms.keys().collect::<Vec<_>>(),
            ordinary.terms.keys().collect::<Vec<_>>()
        );
        for (index, ordinary_term) in &ordinary.terms {
            let mut ordinary_sum = ordinary_term
                .orientations
                .iter()
                .map(|orientation| {
                    orientation.expression.clone()
                        * numerator.replace_multiple(
                            orientation.orientation.energy_replacements_gs(&graph),
                        )
                })
                .fold(Atom::Zero, |sum, term| sum + term)
                * Atom::num(ordinary.production_prefactor_factor());
            for edge in [EdgeIndex(1), EdgeIndex(2), EdgeIndex(3)] {
                let on_shell_energy = (1..=3)
                    .fold(
                        graph.underlying[edge]
                            .particle
                            .mass_atom(&graph.model)
                            .pow(2),
                        |norm_squared, spatial_index| {
                            norm_squared + GS.emr_mom(edge, GS.cind(spatial_index)).pow(2)
                        },
                    )
                    .sqrt();
                ordinary_sum = ordinary_sum.replace(GS.ose(edge)).with(on_shell_energy);
            }
            let exact_term = exact
                .terms
                .get(index)
                .expect("exact and ordinary residue keys agree");
            let exact_sum = exact_term
                .orientations
                .iter()
                .map(|orientation| {
                    Ok(orientation.expression.clone()
                        * exact_term.map_exact_source_numerator(&orientation.orientation, None)?)
                })
                .collect::<Result<Vec<_>>>()?
                .into_iter()
                .fold(Atom::Zero, |sum, term| sum + term)
                * Atom::num(exact.production_prefactor_factor());
            let mut difference = exact_sum - ordinary_sum;
            for edge in (0..graph.underlying.n_edges()).map(EdgeIndex) {
                for spatial_index in 1..=3 {
                    difference = difference
                        .replace(GS.emr_mom(edge, GS.cind(spatial_index)))
                        .with(Atom::Zero);
                }
                difference = difference.replace(GS.ose(edge)).with(Atom::one());
            }
            for external_edge in [EdgeIndex(0), EdgeIndex(4)] {
                difference = difference
                    .replace(GS.emr_mom(external_edge, GS.cind(0)))
                    .with(Atom::num(7));
            }
            let difference = difference.together();
            assert!(
                difference.is_zero(),
                "exact and ordinary raised LU residues differ for index {index}: {difference}"
            );
        }
        Ok(())
    }

    #[test]
    fn exact_cff_keeps_opposite_source_routing_without_a_sign_bridge() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph exact_opposite_routing {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]

            a -> b [particle=H id=0 lmb_id=0]
            a -> b [particle=H id=1]
        })?;
        let momentum = FunctionBuilder::new(GS.emr_mom).add_arg(0).finish();
        let mass_squared = Atom::var(GS.m_uv_expansion).pow(2);
        let denominators = [
            FourDDenominator {
                source_edge: EdgeIndex(0),
                momentum: momentum.clone(),
                mass_squared: mass_squared.clone(),
                full_expr: Atom::var(symbolica::symbol!("exact_cff_test::positive_routing")),
            },
            FourDDenominator {
                source_edge: EdgeIndex(1),
                momentum: -momentum,
                mass_squared: mass_squared.clone(),
                full_expr: Atom::var(symbolica::symbol!("exact_cff_test::negative_routing")),
            },
        ];
        let options = graph.denominator_only_cff_3d_expression_options();
        let cutset = CutSet::empty(graph.n_hedges());

        let (cff, _) =
            graph.cff_from_4d_denominators(&denominators, &cutset, &options, &Atom::one())?;
        assert_eq!(cff.terms.len(), 1);
        let on_shell_energy = (1..=3)
            .fold(mass_squared, |norm_squared, spatial_index| {
                norm_squared + GS.emr_mom(EdgeIndex(0), GS.cind(spatial_index)).pow(2)
            })
            .sqrt();
        let expected_orientation_sum =
            Atom::i() / (Atom::num(32) * Atom::var(GS.pi).pow(3) * on_shell_energy.pow(3));
        let terms = &cff
            .terms
            .values()
            .next()
            .expect("the empty cutset has one CFF term")
            .orientations;

        let orientation_sum = terms
            .iter()
            .fold(Atom::zero(), |sum, term| sum + &term.expression)
            .replace(GS.ose(EdgeIndex(0)))
            .with(on_shell_energy.clone());
        assert!(
            (orientation_sum * Atom::num(cff.production_prefactor_factor())
                - expected_orientation_sum)
                .together()
                .is_zero()
        );

        Ok(())
    }

    #[test]
    fn exact_cff_separates_uv_topology_from_the_cograph() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph exact_uv_cograph {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]

            a -> b [particle=H id=0 lmb_id=0]
            a -> b [particle=H id=1]
            b -> c [particle=H id=4]
            c -> d [particle=H id=2 lmb_id=1]
            c -> d [particle=H id=3]
        })?;
        let mut denominators = Vec::new();
        for edge in [EdgeIndex::from(0), EdgeIndex::from(1)] {
            denominators.push(FourDDenominator {
                source_edge: edge,
                momentum: FunctionBuilder::new(GS.emr_mom)
                    .add_arg(usize::from(edge))
                    .finish(),
                mass_squared: Atom::var(GS.m_uv_expansion).pow(2),
                full_expr: Atom::var(symbolica::symbol!("exact_cff_test::uv_full")),
            });
        }
        for edge in [EdgeIndex::from(2), EdgeIndex::from(3)] {
            denominators.push(FourDDenominator {
                source_edge: edge,
                momentum: FunctionBuilder::new(GS.emr_mom)
                    .add_arg(usize::from(edge))
                    .finish(),
                mass_squared: graph.underlying[edge]
                    .particle
                    .mass_atom(&graph.model)
                    .pow(2),
                full_expr: Atom::var(symbolica::symbol!("exact_cff_test::cograph_full")),
            });
        }
        let options = graph.denominator_only_cff_3d_expression_options();
        let cutset = CutSet::empty(graph.n_hedges());

        let (cff, _) =
            graph.cff_from_4d_denominators(&denominators, &cutset, &options, &Atom::one())?;
        assert!(cff.terms.values().any(|term| !term.orientations.is_empty()));
        Ok(())
    }

    #[test]
    fn exact_cff_lu_residue_factorizes_from_quadratic_cubic_spectator() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph exact_lu_cubic_product {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]

            a -> b [particle=H id=0 lmb_id=0]
            a -> b [particle=H id=1]
            b -> c [particle=H id=4]
            c -> d [particle=H id=2 lmb_id=1]
            c -> d [particle=H id=3]
        })?;
        let options = graph.denominator_only_cff_3d_expression_options();
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let production = graph.generate_3d_expression_for_integrand(
            &[EdgeIndex(4)],
            &canonization,
            &options,
            Some(&Atom::one()),
        )?;
        let lu_surface = graph
            .determine_raised_esurfaces_from_expression(&production.expression)
            .raised_groups
            .into_iter()
            .find(|group| {
                group.esurface_ids.iter().any(|surface_id| {
                    production.expression.surfaces.esurface_cache[*surface_id]
                        .energies
                        .iter()
                        .copied()
                        .collect::<BTreeSet<_>>()
                        == BTreeSet::from([EdgeIndex(0), EdgeIndex(1)])
                })
            })
            .expect("the cograph bubble supplies an LU residue surface");
        let mut lu_cutset = CutSet::empty(graph.n_hedges());
        lu_cutset.residue_selector.lu = Some(crate::graph::cuts::LuCutSelection {
            raised_group: lu_surface,
            cut_edge_alternatives: vec![vec![EdgeIndex(0), EdgeIndex(1)]],
        });

        let cograph_denominators = [EdgeIndex(0), EdgeIndex(1)].map(|edge| FourDDenominator {
            source_edge: edge,
            momentum: FunctionBuilder::new(GS.emr_mom)
                .add_arg(usize::from(edge))
                .finish(),
            mass_squared: graph.underlying[edge]
                .particle
                .mass_atom(&graph.model)
                .pow(2),
            full_expr: Atom::one(),
        });
        let uv_edge = EdgeIndex(2);
        let uv_momentum = FunctionBuilder::new(GS.emr_mom)
            .add_arg(usize::from(uv_edge))
            .finish();
        let uv_mass_squared = Atom::var(GS.m_uv_expansion).pow(2);
        let uv_full_expr = GS.emr_mom(uv_edge, GS.cind(0)).pow(2)
            - (1..=3).fold(uv_mass_squared.clone(), |norm_squared, spatial_index| {
                norm_squared + GS.emr_mom(uv_edge, GS.cind(spatial_index)).pow(2)
            });
        let uv_denominators = [1, 1, -1].map(|sign| FourDDenominator {
            source_edge: uv_edge,
            momentum: Atom::num(sign) * &uv_momentum,
            mass_squared: uv_mass_squared.clone(),
            full_expr: uv_full_expr.clone(),
        });
        let quadratic_numerator = GS.emr_mom(uv_edge, GS.cind(0)).pow(2);
        let combined_denominators = cograph_denominators
            .iter()
            .cloned()
            .chain(uv_denominators.iter().cloned())
            .collect::<Vec<_>>();

        let combined_source =
            GraphThreeDSource::from_exact_denominators(&graph, &combined_denominators)?;
        let cograph_source =
            GraphThreeDSource::from_exact_denominators(&graph, &cograph_denominators)?;
        let uv_source = GraphThreeDSource::from_exact_denominators(&graph, &uv_denominators)?;
        assert_eq!(
            combined_source.active_loop_count(),
            cograph_source.active_loop_count() + uv_source.active_loop_count(),
            "the source phase must factor between the independent loop components",
        );
        let (combined, _) = graph.cff_from_4d_denominators(
            &combined_denominators,
            &lu_cutset,
            &options,
            &quadratic_numerator,
        )?;
        let (cograph, _) = graph.cff_from_4d_denominators(
            &cograph_denominators,
            &lu_cutset,
            &options,
            &Atom::one(),
        )?;
        let (uv, _) = graph.cff_from_4d_denominators(
            &uv_denominators,
            &CutSet::empty(graph.n_hedges()),
            &options,
            &quadratic_numerator,
        )?;
        let cff_sum = |cff: &CutCFF| -> Result<Atom> {
            let term = cff
                .terms
                .values()
                .next()
                .expect("the exact source retains its requested residue sector");
            Ok(term
                .orientations
                .iter()
                .map(|orientation| {
                    Ok(orientation.expression.clone()
                        * term.map_exact_source_numerator(&orientation.orientation, None)?)
                })
                .collect::<Result<Vec<_>>>()?
                .into_iter()
                .fold(Atom::Zero, |sum, term| sum + term)
                * Atom::num(cff.production_prefactor_factor()))
        };
        let combined_sum = cff_sum(&combined)?;
        let cograph_sum = cff_sum(&cograph)?;
        let uv_sum = cff_sum(&uv)?;

        let empty_cutset = CutSet::empty(graph.n_hedges());
        let (combined_uncut, _) = graph.cff_from_4d_denominators(
            &combined_denominators,
            &empty_cutset,
            &options,
            &quadratic_numerator,
        )?;
        let (cograph_uncut, _) = graph.cff_from_4d_denominators(
            &cograph_denominators,
            &empty_cutset,
            &options,
            &Atom::one(),
        )?;
        let combined_uncut_sum = cff_sum(&combined_uncut)?;
        let cograph_uncut_sum = cff_sum(&cograph_uncut)?;
        // Keep the spectator numerator factorized in both complete routes.
        let uncut_difference = (combined_uncut_sum.collect_factors()
            - (&cograph_uncut_sum * &uv_sum).collect_factors())
        .collect_factors();
        assert!(
            uncut_difference.is_zero(),
            "an uncut exact source must factorize between its independent rational components: difference={uncut_difference}, combined={combined_uncut_sum} (bridge={}), cograph={cograph_uncut_sum} (bridge={}), spectator={uv_sum} (bridge={})",
            combined_uncut.production_prefactor_factor(),
            cograph_uncut.production_prefactor_factor(),
            uv.production_prefactor_factor(),
        );
        let difference = (combined_sum.collect_factors()
            - (cograph_sum * uv_sum).collect_factors())
        .collect_factors();
        assert!(
            difference.is_zero(),
            "an LU residue in one exact component must factorize from a quadratic cubic spectator: {difference}"
        );
        Ok(())
    }

    #[test]
    fn selected_highest_pole_commutes_with_factorized_cubic_numerator() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph selected_cubic_repeated_channel {
            graph [projector="1"]
            num = 1
            edge [particle="scalar_1" num=1]
            node [num=1]

            v2 -> v3 [id=0 is_cut=0]
            v0 -> v1 [id=1 lmb_id=0]
            v0 -> v1 [id=2]
            v3 -> v0 [id=3 lmb_id=1]
            v1 -> v2 [id=4]
            v2 -> v3 [id=5]
        }, "scalars")?;
        let options = graph.denominator_only_cff_3d_expression_options();
        // Keep the three temporal factors separate. Edges 3 and 4 are the
        // repeated outer channel, so this supplies aggregate degree three
        // without expanding the numerator.
        let numerator =
            GS.emr_mom(EdgeIndex(3), GS.cind(0)).pow(2) * GS.emr_mom(EdgeIndex(4), GS.cind(0));
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let production = graph.generate_3d_expression_for_integrand(
            &[],
            &canonization,
            &options,
            Some(&numerator),
        )?;
        let raised_group = graph
            .determine_raised_esurfaces_from_expression(&production.expression)
            .raised_groups
            .into_iter()
            .find(|group| {
                group.max_occurence == 2
                    && group.esurface_ids.iter().any(|surface_id| {
                        !production.expression.surfaces.esurface_cache[*surface_id]
                            .external_shift
                            .is_empty()
                    })
            })
            .expect("the repeated outer channel supplies a second-order LU surface");
        let mut cutset = CutSet::empty(graph.n_hedges());
        cutset.residue_selector.lu = Some(crate::graph::cuts::LuCutSelection {
            cut_edge_alternatives: raised_group
                .esurface_ids
                .iter()
                .map(|surface_id| {
                    production.expression.surfaces.esurface_cache[*surface_id]
                        .energies
                        .clone()
                })
                .collect(),
            raised_group,
        });
        let contracted = graph
            .get_edge_subgraph(EdgeIndex(1))
            .union(&graph.get_edge_subgraph(EdgeIndex(2)));
        let contract_subgraph = contracted
            .union(&graph.tree_edges)
            .subtract(&graph.initial_state_cut);
        let pattern = OrientationPattern::default();
        let generalized = graph.cff(
            &contract_subgraph,
            &cutset,
            &pattern,
            &options,
            Some(&numerator),
        )?;
        let ordinary = graph.cff(
            &contract_subgraph,
            &cutset,
            &pattern,
            &options,
            Some(&Atom::one()),
        )?;
        let highest_pole = |cff: &CutCFF| {
            let term = cff
                .terms
                .iter()
                .find(|(index, _)| index.lu_cut_order == Some(2))
                .expect("the selected CFF retains its maximum LU order")
                .1;
            term.orientations
                .iter()
                .map(|orientation| {
                    &orientation.expression
                        * numerator.replace_multiple(
                            orientation.orientation.energy_replacements_gs(&graph),
                        )
                })
                .fold(Atom::Zero, |sum, term| sum + term)
                * Atom::num(cff.production_prefactor_factor())
        };
        let difference = (highest_pole(&generalized).collect_factors()
            - highest_pole(&ordinary).collect_factors())
        .collect_factors();
        assert!(
            difference.is_zero(),
            "the maximum-order LU residue must commute with its factorized cubic numerator: {difference}",
        );
        Ok(())
    }

    #[test]
    fn selected_lower_pole_obeys_repeated_channel_polynomial_division() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph selected_cubic_repeated_channel_contact {
            graph [projector="1"]
            num = 1
            edge [particle="scalar_1" num=1]
            node [num=1]

            v2 -> v3 [id=0 is_cut=0]
            v0 -> v1 [id=1 lmb_id=0]
            v0 -> v1 [id=2]
            v3 -> v0 [id=3 lmb_id=1]
            v1 -> v2 [id=4]
            v2 -> v3 [id=5]
        }, "scalars")?;
        let options = graph.denominator_only_cff_3d_expression_options();
        let repeated_energy = GS.emr_mom(EdgeIndex(3), GS.cind(0));
        let alias_energy = GS.emr_mom(EdgeIndex(4), GS.cind(0));
        let numerator = repeated_energy.pow(2) * &alias_energy;
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let production = graph.generate_3d_expression_for_integrand(
            &[],
            &canonization,
            &options,
            Some(&numerator),
        )?;
        let raised_group = graph
            .determine_raised_esurfaces_from_expression(&production.expression)
            .raised_groups
            .into_iter()
            .find(|group| {
                group.max_occurence == 2
                    && group.esurface_ids.iter().any(|surface_id| {
                        !production.expression.surfaces.esurface_cache[*surface_id]
                            .external_shift
                            .is_empty()
                    })
            })
            .expect("the repeated outer channel supplies a second-order LU surface");
        let mut cutset = CutSet::empty(graph.n_hedges());
        cutset.residue_selector.lu = Some(crate::graph::cuts::LuCutSelection {
            cut_edge_alternatives: raised_group
                .esurface_ids
                .iter()
                .map(|surface_id| {
                    production.expression.surfaces.esurface_cache[*surface_id]
                        .energies
                        .clone()
                })
                .collect(),
            raised_group,
        });
        let contracted = graph
            .get_edge_subgraph(EdgeIndex(1))
            .union(&graph.get_edge_subgraph(EdgeIndex(2)));
        let contract_subgraph = contracted
            .union(&graph.tree_edges)
            .subtract(&graph.initial_state_cut);
        let pattern = OrientationPattern::default();
        let generalized = graph.cff(
            &contract_subgraph,
            &cutset,
            &pattern,
            &options,
            Some(&numerator),
        )?;

        // For the repeated channel D_3=D_4=D(q), polynomial division gives
        //
        //   q0^2 q0 / (D_3 D_4) = q0 / D_4 + E_q^2 q0 / (D_3 D_4).
        //
        // This test-only spelling is an exact lower-pole oracle. Production
        // keeps the original three numerator factors untouched and relies on
        // the generalized CFF to construct the same quotient and remainder.
        let remainder_numerator = GS.ose(EdgeIndex(3)).pow(2) * &alias_energy;
        let remainder = graph.cff(
            &contract_subgraph,
            &cutset,
            &pattern,
            &options,
            Some(&remainder_numerator),
        )?;
        let mut contact_contract = contract_subgraph.clone();
        contact_contract.add(graph[&EdgeIndex(3)].1);
        let contact = graph.cff(
            &contact_contract,
            &cutset,
            &pattern,
            &options,
            Some(&alias_energy),
        )?;
        let selected_lu1 = |cff: &CutCFF, mapped_numerator: &Atom| {
            cff.terms
                .iter()
                .filter(|(index, _)| index.lu_cut_order == Some(1))
                .flat_map(|(_, term)| {
                    term.orientations.iter().map(|orientation| {
                        &orientation.expression
                            * mapped_numerator.replace_multiple(
                                orientation.orientation.energy_replacements_gs(&graph),
                            )
                    })
                })
                .fold(Atom::Zero, |sum, term| sum + term)
                * Atom::num(cff.production_prefactor_factor())
        };
        let difference = (selected_lu1(&generalized, &numerator).collect_factors()
            - (selected_lu1(&remainder, &remainder_numerator)
                + selected_lu1(&contact, &alias_energy))
            .collect_factors())
        .replace(GS.ose(EdgeIndex(4)))
        .with(GS.ose(EdgeIndex(3)))
        .collect_factors();
        assert!(
            difference.is_zero(),
            "the first-order LU residue must preserve exact polynomial division on a repeated channel: {difference}",
        );
        Ok(())
    }

    #[test]
    fn exact_raised_lu_residue_factorizes_from_quadratic_cubic_spectator() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph exact_raised_lu_cubic_product {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]

            incoming [style=invis]
            outgoing [style=invis]

            incoming -> v1 [particle=H id=0]
            v1 -> v2 [particle=H id=1 lmb_id=0]
            v2 -> v3 [particle=H id=2]
            v1 -> v3 [particle=H id=3]
            v1 -> u [particle=H id=5 lmb_id=1]
            u -> v1 [particle=H id=6]
            v3 -> outgoing [particle=H id=4]
        })?;
        let options = graph.denominator_only_cff_3d_expression_options();
        let cograph_edge = EdgeIndex(1);
        let cograph_numerator = GS.emr_mom(cograph_edge, GS.cind(0)).pow(2);
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let production = graph.generate_3d_expression_for_integrand(
            &[EdgeIndex(5), EdgeIndex(6)],
            &canonization,
            &options,
            Some(&cograph_numerator),
        )?;
        let lu_surface = graph
            .determine_raised_esurfaces_from_expression(&production.expression)
            .raised_groups
            .into_iter()
            .find(|group| {
                group.max_occurence == 2
                    && group.esurface_ids.iter().any(|surface_id| {
                        production.expression.surfaces.esurface_cache[*surface_id]
                            .energies
                            .iter()
                            .copied()
                            .collect::<BTreeSet<_>>()
                            .is_subset(&BTreeSet::from([EdgeIndex(1), EdgeIndex(2), EdgeIndex(3)]))
                    })
            })
            .expect("the quadratic cograph supplies a second-order LU surface");
        let mut lu_cutset = CutSet::empty(graph.n_hedges());
        let physical_cut_support = production.expression.surfaces.esurface_cache
            [lu_surface.esurface_ids[0]]
            .energies
            .clone();
        lu_cutset.residue_selector.lu = Some(crate::graph::cuts::LuCutSelection {
            // A raised physical Cutkosky cut has one cut support even when its
            // two residue orders originate from distinct exact E-surfaces.
            cut_edge_alternatives: vec![physical_cut_support; lu_surface.esurface_ids.len()],
            raised_group: lu_surface,
        });

        let cograph_denominators =
            [EdgeIndex(1), EdgeIndex(2), EdgeIndex(3)].map(|edge| FourDDenominator {
                source_edge: edge,
                momentum: FunctionBuilder::new(GS.emr_mom)
                    .add_arg(usize::from(edge))
                    .finish(),
                mass_squared: graph.underlying[edge]
                    .particle
                    .mass_atom(&graph.model)
                    .pow(2),
                full_expr: Atom::one(),
            });
        let uv_edge = EdgeIndex(5);
        let uv_momentum = FunctionBuilder::new(GS.emr_mom)
            .add_arg(usize::from(uv_edge))
            .finish();
        let uv_mass_squared = Atom::var(GS.m_uv_expansion).pow(2);
        let uv_full_expr = GS.emr_mom(uv_edge, GS.cind(0)).pow(2)
            - (1..=3).fold(uv_mass_squared.clone(), |norm_squared, spatial_index| {
                norm_squared + GS.emr_mom(uv_edge, GS.cind(spatial_index)).pow(2)
            });
        // Match the UV-expanded self-energy provenance pattern D_2 D_3^2.
        // The owner IDs retain cut support only; all three occurrences carry
        // the same even rational denominator D(Q)=D(-Q).
        let uv_denominators = [(EdgeIndex(5), 1), (EdgeIndex(6), -1), (EdgeIndex(6), -1)].map(
            |(source_edge, sign)| FourDDenominator {
                source_edge,
                momentum: Atom::num(sign) * &uv_momentum,
                mass_squared: uv_mass_squared.clone(),
                full_expr: uv_full_expr.clone(),
            },
        );
        let uv_numerator = GS.emr_mom(uv_edge, GS.cind(0)).pow(2);
        let combined_numerator = &cograph_numerator * &uv_numerator;
        let combined_denominators = cograph_denominators
            .iter()
            .cloned()
            .chain(uv_denominators.iter().cloned())
            .collect::<Vec<_>>();
        let uv_edges = [EdgeIndex(5), EdgeIndex(6)];

        let (combined, _) = graph.cff_from_4d_denominators_in_uv_edges(
            &combined_denominators,
            uv_edges,
            &lu_cutset,
            &options,
            &combined_numerator,
            None,
        )?;
        let (cograph, _) = graph.cff_from_4d_denominators(
            &cograph_denominators,
            &lu_cutset,
            &options,
            &cograph_numerator,
        )?;
        let (uv, _) = graph.cff_from_4d_denominators_in_uv_edges(
            &uv_denominators,
            uv_edges,
            &CutSet::empty(graph.n_hedges()),
            &options,
            &uv_numerator,
            None,
        )?;
        assert_eq!(
            combined.terms.keys().collect::<BTreeSet<_>>(),
            cograph.terms.keys().collect::<BTreeSet<_>>(),
            "tensoring an uncut UV spectator must preserve every raised cograph residue order"
        );
        assert_eq!(
            combined
                .terms
                .keys()
                .map(|index| index.lu_cut_order)
                .collect::<BTreeSet<_>>(),
            BTreeSet::from([Some(1), Some(2)])
        );

        let exact_sum = |cff: &CutCFF, index: &CutCFFIndex| -> Result<Atom> {
            let term = cff
                .terms
                .get(index)
                .expect("the requested exact-CFF residue sector exists");
            Ok(term
                .orientations
                .iter()
                .map(|orientation| {
                    Ok(orientation.expression.clone()
                        * term.map_exact_source_numerator(&orientation.orientation, None)?)
                })
                .collect::<Result<Vec<_>>>()?
                .into_iter()
                .fold(Atom::Zero, |sum, term| sum + term)
                * Atom::num(cff.production_prefactor_factor()))
        };
        let ordinary_sum = |graph: &Graph, cff: &CutCFF, index: &CutCFFIndex, numerator: &Atom| {
            cff.terms
                .get(index)
                .expect("the requested ordinary-CFF residue sector exists")
                .orientations
                .iter()
                .map(|orientation| {
                    orientation.expression.clone()
                        * numerator
                            .replace_multiple(orientation.orientation.energy_replacements_gs(graph))
                })
                .fold(Atom::Zero, |sum, term| sum + term)
                * Atom::num(cff.production_prefactor_factor())
        };
        let uv_index = CutCFFIndex::new_all_none();
        let uv_sum = exact_sum(&uv, &uv_index)?;
        let graph_mass_squared = (0..graph.underlying.n_edges())
            .map(|edge| {
                graph.underlying[EdgeIndex(edge)]
                    .particle
                    .mass_atom(&graph.model)
                    .pow(2)
            })
            .collect::<Vec<_>>();
        let external_edges = graph
            .external_momentum_edge_order()
            .into_iter()
            .collect::<BTreeSet<_>>();
        let representative_esurface_id = lu_cutset
            .residue_selector
            .lu
            .as_ref()
            .expect("the raised LU selector exists")
            .raised_group
            .esurface_ids[0];
        let representative_esurface =
            &production.expression.surfaces.esurface_cache[representative_esurface_id];
        let rescale_star = Atom::one();
        let cograph_spatial_momentum = Atom::num(Rational::from((3, 4)));
        let uv_spatial_momentum = Atom::num(Rational::from((4, 3)));
        let base_spatial_momentum = |edge: EdgeIndex| {
            if uv_edges.contains(&edge) {
                uv_spatial_momentum.clone()
            } else {
                cograph_spatial_momentum.clone()
            }
        };
        let scaled_on_shell_energy = |edge: EdgeIndex, rescale: Atom| {
            (graph_mass_squared[usize::from(edge)].clone()
                + (base_spatial_momentum(edge) * rescale).pow(2))
            .sqrt()
        };
        let root_energy_sum = representative_esurface
            .energies
            .iter()
            .map(|edge| scaled_on_shell_energy(*edge, rescale_star.clone()))
            .fold(Atom::Zero, |sum, energy| sum + energy);
        let external_shift_coefficient = representative_esurface
            .external_shift
            .iter()
            .map(|(_, coefficient)| *coefficient)
            .sum::<i64>();
        assert_ne!(
            external_shift_coefficient, 0,
            "the raised LU surface must have a nonzero external shift"
        );
        let external_energy = -root_energy_sum / Atom::num(external_shift_coefficient);
        let rescale_expression = |mut expression: Atom| {
            let rescale = Atom::var(GS.rescale);
            expression = expression
                .replace(Atom::var(GS.m_uv_expansion))
                .with(Atom::one());
            for edge in 0..graph_mass_squared.len() {
                let edge = EdgeIndex(edge);
                if external_edges.contains(&edge) {
                    expression = expression
                        .replace(GS.emr_mom(edge, GS.cind(0)))
                        .with(external_energy.clone());
                    for spatial_index in 1..=3 {
                        expression = expression
                            .replace(GS.emr_mom(edge, GS.cind(spatial_index)))
                            .with(Atom::Zero);
                    }
                } else {
                    let on_shell_energy = scaled_on_shell_energy(edge, rescale.clone());
                    expression = expression
                        .replace(GS.emr_mom(edge, GS.cind(1)))
                        .with(base_spatial_momentum(edge) * &rescale)
                        .replace(GS.ose(edge))
                        .with(on_shell_energy.clone())
                        .replace(cut_energy(edge))
                        .with(on_shell_energy);
                    for spatial_index in 2..=3 {
                        expression = expression
                            .replace(GS.emr_mom(edge, GS.cind(spatial_index)))
                            .with(Atom::Zero);
                    }
                }
            }
            expression
        };
        let eta = rescale_expression(representative_esurface.to_atom(&[]));
        assert!(
            eta.replace(GS.rescale)
                .with(rescale_star.clone())
                .expand()
                .is_zero(),
            "the raised-LU spectator oracle must be evaluated at its selected radial root"
        );
        let value_and_t_derivative = |expression: Atom| -> Result<[Atom; 2]> {
            let jet = rescale_expression(expression)
                .series(GS.rescale, rescale_star.clone(), 1)
                .map_err(|error| eyre::eyre!("failed to build raised-LU t jet: {error}"))?
                .to_atom();
            Ok([
                jet.replace(GS.rescale).with(rescale_star.clone()),
                jet.derivative(GS.rescale)
                    .replace(GS.rescale)
                    .with(rescale_star.clone()),
            ])
        };
        let evaluate_arb = |expression: Atom| -> Result<Complex<F<ArbPrec>>> {
            let parameters = [Atom::var(GS.pi)];
            let rational: ExpressionEvaluator<SymComplex<Fraction<IntegerRing>>> =
                expression.evaluator(&parameters).build().map_err(|error| {
                    eyre::eyre!("failed to build raised-LU spectator evaluator: {error}")
                })?;
            let mut arb: ExpressionEvaluator<Complex<F<ArbPrec>>> =
                rational.map_coeff(&|coefficient| {
                    Complex::new(F::from(&coefficient.re), F::from(&coefficient.im))
                });
            Ok(arb.evaluate_single(&[Complex::new(
                F::<ArbPrec>::from(&Rational::from(0)).pi(),
                F::<ArbPrec>::from(&Rational::from(0)),
            )]))
        };
        // One eighth of ArbPrec's requested precision allows substantial and
        // construction-dependent bit loss while still scaling with precision.
        let tolerance = F(ArbPrec::default().epsilon()).sqrt().sqrt().sqrt();
        let mut failures = Vec::new();
        for index in cograph.terms.keys() {
            let combined_jet = value_and_t_derivative(exact_sum(&combined, index)?)?;
            let factorized_jet = value_and_t_derivative(exact_sum(&cograph, index)? * &uv_sum)?;
            for (jet_component, combined_expression, factorized_expression) in
                ["value", "first t derivative"]
                    .into_iter()
                    .zip(combined_jet)
                    .zip(factorized_jet)
                    .map(|((component, combined), factorized)| (component, combined, factorized))
            {
                let combined_value = evaluate_arb(combined_expression)?;
                let factorized_value = evaluate_arb(factorized_expression)?;
                let distance = (combined_value.clone() - factorized_value.clone())
                    .norm()
                    .re;
                let combined_norm = combined_value.clone().norm().re;
                let factorized_norm = factorized_value.clone().norm().re;
                let scale = if combined_norm > factorized_norm {
                    combined_norm
                } else {
                    factorized_norm
                };
                let relative_distance = if scale.is_zero() {
                    distance
                } else {
                    distance / scale
                };
                if !([
                    &combined_value.re,
                    &combined_value.im,
                    &factorized_value.re,
                    &factorized_value.im,
                ]
                .into_iter()
                .all(symbolica::domains::float::SingleFloat::is_finite)
                    && symbolica::domains::float::SingleFloat::is_finite(&relative_distance)
                    && relative_distance <= tolerance)
                {
                    failures.push(format!(
                            "raised LU residue {index} {jet_component} does not factorize from its quadratic cubic UV spectator: combined={combined_value:e}, factorized={factorized_value:e}, relative delta={relative_distance:e}, tolerance={tolerance:e}"
                        ));
                }
            }
        }
        assert!(
            failures.is_empty(),
            "raised-LU cubic spectator factorization failures:\n{}",
            failures.join("\n")
        );

        // The self-energy Taylor source contains a cubic dotted term. Isolate
        // its numerator-denominator pinch without cancelling D(Q) before CFF
        // generation: the retained factor raises one aliased outer energy by
        // two and leaves the other two outer energies at rank one, matching
        // the GL0 assignment induced by Q_UV slash (Q_UV dot Q_outer).
        assert_eq!(
            graph.loop_momentum_basis.edge_signatures[EdgeIndex(1)],
            graph.loop_momentum_basis.edge_signatures[EdgeIndex(2)],
            "the outer cograph must contain two owner-distinct edges with the same k routing"
        );
        let outer_numerator = [EdgeIndex(1), EdgeIndex(2), EdgeIndex(3)]
            .into_iter()
            .map(|edge| GS.emr_mom(edge, GS.cind(0)) + Atom::one())
            .fold(Atom::one(), |product, factor| product * factor);
        let retained_dotted_factor =
            Atom::num(2) * GS.emr_mom(cograph_edge, GS.cind(0)) * &outer_numerator;
        let (exact_outer, _) = graph.cff_from_4d_denominators(
            &cograph_denominators,
            &lu_cutset,
            &options,
            &retained_dotted_factor,
        )?;
        let mut uv_contract: SuBitGraph = graph.empty_subgraph();
        for edge in uv_edges {
            uv_contract.add(graph[&edge].1);
        }
        let ordinary_outer = graph.cff(
            &uv_contract,
            &lu_cutset,
            &OrientationPattern::default(),
            &options,
            Some(&retained_dotted_factor),
        )?;
        assert_eq!(
            exact_outer.terms.keys().collect::<BTreeSet<_>>(),
            ordinary_outer.terms.keys().collect::<BTreeSet<_>>(),
            "exact and ordinary alias cographs must expose both raised LU orders"
        );
        failures.clear();
        for index in ordinary_outer.terms.keys() {
            let exact_jet = value_and_t_derivative(exact_sum(&exact_outer, index)?)?;
            let ordinary_term = ordinary_outer
                .terms
                .get(index)
                .expect("the ordinary alias-cograph residue exists");
            let ordinary_sum = ordinary_term
                .orientations
                .iter()
                .map(|orientation| {
                    orientation.expression.clone()
                        * retained_dotted_factor.replace_multiple(
                            orientation.orientation.energy_replacements_gs(&graph),
                        )
                })
                .fold(Atom::Zero, |sum, term| sum + term)
                * Atom::num(ordinary_outer.production_prefactor_factor());
            let ordinary_jet = value_and_t_derivative(ordinary_sum)?;
            for (jet_component, exact_expression, ordinary_expression) in
                ["value", "first t derivative"]
                    .into_iter()
                    .zip(exact_jet)
                    .zip(ordinary_jet)
                    .map(|((component, exact), ordinary)| (component, exact, ordinary))
            {
                let exact_value = evaluate_arb(exact_expression)?;
                let ordinary_value = evaluate_arb(ordinary_expression)?;
                let distance = (exact_value.clone() - ordinary_value.clone()).norm().re;
                let exact_norm = exact_value.clone().norm().re;
                let ordinary_norm = ordinary_value.clone().norm().re;
                let scale = if exact_norm > ordinary_norm {
                    exact_norm
                } else {
                    ordinary_norm
                };
                let relative_distance = if scale.is_zero() {
                    distance
                } else {
                    distance / scale
                };
                if !([
                    &exact_value.re,
                    &exact_value.im,
                    &ordinary_value.re,
                    &ordinary_value.im,
                ]
                .into_iter()
                .all(symbolica::domains::float::SingleFloat::is_finite)
                    && symbolica::domains::float::SingleFloat::is_finite(&relative_distance)
                    && relative_distance <= tolerance)
                {
                    failures.push(format!(
                            "raised alias residue {index} {jet_component} differs between exact and ordinary cograph CFF: exact={exact_value:e}, ordinary={ordinary_value:e}, relative delta={relative_distance:e}, tolerance={tolerance:e}"
                        ));
                }
            }
        }
        assert!(
            failures.is_empty(),
            "raised-alias exact-vs-ordinary failures:\n{}",
            failures.join("\n")
        );

        let denominator_atom = GS.den(
            usize::from(uv_edge),
            uv_momentum.clone(),
            uv_mass_squared.clone(),
            uv_full_expr.clone(),
        );
        let dotted_numerator = &denominator_atom * &retained_dotted_factor;
        // Keep the same component order as the UV-expanded GL0 sources: the
        // UV component precedes the three-denominator outer cograph.
        let lower_denominators = uv_denominators[..2]
            .iter()
            .cloned()
            .chain(cograph_denominators.iter().cloned())
            .collect::<Vec<_>>();
        let dotted_denominators = uv_denominators
            .iter()
            .cloned()
            .chain(cograph_denominators.iter().cloned())
            .collect::<Vec<_>>();

        // The linear self-energy source is odd in the UV loop momentum. Its
        // temporal residue cancels between the two UV energy poles, whereas a
        // spatial component survives the energy residue pointwise. Test both
        // against the factorized exact source and the ordinary production CFF
        // so that neither a shared exact-source continuation defect nor a
        // spuriously vanishing temporal reference can hide a parity error.
        let mut cograph_contract: SuBitGraph = graph.empty_subgraph();
        for edge in [EdgeIndex(1), EdgeIndex(2), EdgeIndex(3)] {
            cograph_contract.add(graph[&edge].1);
        }
        failures.clear();
        for (uv_component, odd_uv_numerator) in [
            ("temporal", GS.emr_mom(uv_edge, GS.cind(0))),
            ("spatial", GS.emr_mom(uv_edge, GS.cind(1))),
        ] {
            let odd_combined_numerator = &retained_dotted_factor * &odd_uv_numerator;
            let (odd_uv_source, _) = graph.cff_from_4d_denominators_in_uv_edges(
                &uv_denominators[..2],
                uv_edges,
                &CutSet::empty(graph.n_hedges()),
                &options,
                &odd_uv_numerator,
                None,
            )?;
            let (odd_combined_source, _) = graph.cff_from_4d_denominators_in_uv_edges(
                &lower_denominators,
                uv_edges,
                &lu_cutset,
                &options,
                &odd_combined_numerator,
                None,
            )?;
            let ordinary_uv = graph.cff(
                &cograph_contract,
                &CutSet::empty(graph.n_hedges()),
                &OrientationPattern::default(),
                &options,
                Some(&odd_uv_numerator),
            )?;
            let exact_uv_sum = exact_sum(&odd_uv_source, &uv_index)?;
            let ordinary_uv_sum = ordinary_sum(&graph, &ordinary_uv, &uv_index, &odd_uv_numerator);
            for index in exact_outer.terms.keys() {
                let combined_jet = value_and_t_derivative(exact_sum(&odd_combined_source, index)?)?;
                let exact_factorized_jet =
                    value_and_t_derivative(exact_sum(&exact_outer, index)? * &exact_uv_sum)?;
                let ordinary_factorized_jet = value_and_t_derivative(
                    ordinary_sum(&graph, &ordinary_outer, index, &retained_dotted_factor)
                        * &ordinary_uv_sum,
                )?;
                for (jet_component, combined_expression, exact_expression, ordinary_expression) in
                    ["value", "first t derivative"]
                        .into_iter()
                        .zip(combined_jet)
                        .zip(exact_factorized_jet)
                        .zip(ordinary_factorized_jet)
                        .map(|(((component, combined), exact), ordinary)| {
                            (component, combined, exact, ordinary)
                        })
                {
                    let combined_value = evaluate_arb(combined_expression)?;
                    for (reference, reference_expression) in [
                        ("factorized exact", exact_expression),
                        ("factorized ordinary", ordinary_expression),
                    ] {
                        let reference_value = evaluate_arb(reference_expression)?;
                        let distance = (combined_value.clone() - reference_value.clone()).norm().re;
                        let combined_norm = combined_value.clone().norm().re;
                        let reference_norm = reference_value.clone().norm().re;
                        let scale = if combined_norm > reference_norm {
                            combined_norm
                        } else {
                            reference_norm
                        };
                        let relative_distance = if scale.is_zero() {
                            distance
                        } else {
                            distance / scale
                        };
                        if !([
                            &combined_value.re,
                            &combined_value.im,
                            &reference_value.re,
                            &reference_value.im,
                        ]
                        .into_iter()
                        .all(symbolica::domains::float::SingleFloat::is_finite)
                            && symbolica::domains::float::SingleFloat::is_finite(
                                &relative_distance,
                            )
                            && relative_distance <= tolerance)
                        {
                            failures.push(format!(
                                    "raised LU residue {index} {jet_component} differs from its {reference} odd-UV-{uv_component} source: combined={combined_value:e}, reference={reference_value:e}, relative delta={relative_distance:e}, tolerance={tolerance:e}"
                                ));
                        }
                    }
                }
            }
        }
        assert!(
            failures.is_empty(),
            "raised-LU odd-UV-momentum factorization failures:\n{}",
            failures.join("\n")
        );

        let (retained_source, _) = graph.cff_from_4d_denominators_in_uv_edges(
            &lower_denominators,
            uv_edges,
            &lu_cutset,
            &options,
            &retained_dotted_factor,
            None,
        )?;
        let (dotted_source, _) = graph.cff_from_4d_denominators_in_uv_edges(
            &dotted_denominators,
            uv_edges,
            &lu_cutset,
            &options,
            &dotted_numerator,
            None,
        )?;
        assert_eq!(
            retained_source.terms.keys().collect::<BTreeSet<_>>(),
            dotted_source.terms.keys().collect::<BTreeSet<_>>(),
            "powered and lower exact sources must expose the same raised LU orders"
        );
        failures.clear();
        for index in retained_source.terms.keys() {
            let dotted_sum = exact_sum(&dotted_source, index)?
                .replace(GS.den(W_.a_, W_.b_, W_.c_, W_.d_))
                .with(W_.d_);
            let retained_sum = exact_sum(&retained_source, index)?;
            let dotted_jet = value_and_t_derivative(dotted_sum)?;
            let retained_jet = value_and_t_derivative(retained_sum)?;
            for (jet_component, dotted_expression, retained_expression) in
                ["value", "first t derivative"]
                    .into_iter()
                    .zip(dotted_jet)
                    .zip(retained_jet)
                    .map(|((component, dotted), retained)| (component, dotted, retained))
            {
                let dotted_value = evaluate_arb(dotted_expression)?;
                let retained_value = evaluate_arb(retained_expression)?;
                let distance = (dotted_value.clone() - retained_value.clone()).norm().re;
                let dotted_norm = dotted_value.clone().norm().re;
                let retained_norm = retained_value.clone().norm().re;
                let scale = if dotted_norm > retained_norm {
                    dotted_norm
                } else {
                    retained_norm
                };
                let relative_distance = if scale.is_zero() {
                    distance
                } else {
                    distance / scale
                };
                if !([
                    &dotted_value.re,
                    &dotted_value.im,
                    &retained_value.re,
                    &retained_value.im,
                ]
                .into_iter()
                .all(symbolica::domains::float::SingleFloat::is_finite)
                    && symbolica::domains::float::SingleFloat::is_finite(&relative_distance)
                    && relative_distance <= tolerance)
                {
                    failures.push(format!(
                            "raised LU residue {index} {jet_component} differs between D_UV*F/D_UV^3 and F/D_UV^2: dotted={dotted_value:e}, lower={retained_value:e}, relative delta={relative_distance:e}, tolerance={tolerance:e}"
                        ));
                }
            }
        }
        assert!(
            failures.is_empty(),
            "raised-LU powered-alias identity failures:\n{}",
            failures.join("\n")
        );

        // Finally retain the genuinely cross-component numerator of the GL0
        // cubic source. Its temporal and one spatial Minkowski component must
        // equal the corresponding sum of factorized cograph and UV residues;
        // testing the t jet makes the order-two Cutkosky derivative part of
        // the oracle rather than checking only its value at the cut.
        let cograph_temporal_numerator = GS.emr_mom(cograph_edge, GS.cind(0)) * &outer_numerator;
        let cograph_spatial_numerator = GS.emr_mom(cograph_edge, GS.cind(1)) * &outer_numerator;
        let uv_temporal_numerator = GS.emr_mom(uv_edge, GS.cind(0)).pow(2);
        let uv_spatial_numerator =
            GS.emr_mom(uv_edge, GS.cind(0)) * GS.emr_mom(uv_edge, GS.cind(1));
        let cross_component_numerator = &cograph_temporal_numerator * &uv_temporal_numerator
            - &cograph_spatial_numerator * &uv_spatial_numerator;
        let (cross_component_source, _) = graph.cff_from_4d_denominators_in_uv_edges(
            &dotted_denominators,
            uv_edges,
            &lu_cutset,
            &options,
            &cross_component_numerator,
            None,
        )?;
        let (cograph_temporal, _) = graph.cff_from_4d_denominators(
            &cograph_denominators,
            &lu_cutset,
            &options,
            &cograph_temporal_numerator,
        )?;
        let (cograph_spatial, _) = graph.cff_from_4d_denominators(
            &cograph_denominators,
            &lu_cutset,
            &options,
            &cograph_spatial_numerator,
        )?;
        let (uv_temporal, _) = graph.cff_from_4d_denominators_in_uv_edges(
            &uv_denominators,
            uv_edges,
            &CutSet::empty(graph.n_hedges()),
            &options,
            &uv_temporal_numerator,
            None,
        )?;
        let (uv_spatial, _) = graph.cff_from_4d_denominators_in_uv_edges(
            &uv_denominators,
            uv_edges,
            &CutSet::empty(graph.n_hedges()),
            &options,
            &uv_spatial_numerator,
            None,
        )?;
        let uv_temporal_sum = exact_sum(&uv_temporal, &uv_index)?;
        let uv_spatial_sum = exact_sum(&uv_spatial, &uv_index)?;
        assert_eq!(
            cross_component_source.terms.keys().collect::<BTreeSet<_>>(),
            cograph_temporal.terms.keys().collect::<BTreeSet<_>>(),
            "the cross-component source must preserve both raised cograph orders"
        );
        failures.clear();
        for index in cograph_temporal.terms.keys() {
            let combined_jet = value_and_t_derivative(exact_sum(&cross_component_source, index)?)?;
            let factorized_jet = value_and_t_derivative(
                exact_sum(&cograph_temporal, index)? * &uv_temporal_sum
                    - exact_sum(&cograph_spatial, index)? * &uv_spatial_sum,
            )?;
            for (jet_component, combined_expression, factorized_expression) in
                ["value", "first t derivative"]
                    .into_iter()
                    .zip(combined_jet)
                    .zip(factorized_jet)
                    .map(|((component, combined), factorized)| (component, combined, factorized))
            {
                let combined_value = evaluate_arb(combined_expression)?;
                let factorized_value = evaluate_arb(factorized_expression)?;
                let distance = (combined_value.clone() - factorized_value.clone())
                    .norm()
                    .re;
                let combined_norm = combined_value.clone().norm().re;
                let factorized_norm = factorized_value.clone().norm().re;
                let scale = if combined_norm > factorized_norm {
                    combined_norm
                } else {
                    factorized_norm
                };
                let relative_distance = if scale.is_zero() {
                    distance
                } else {
                    distance / scale
                };
                if !([
                    &combined_value.re,
                    &combined_value.im,
                    &factorized_value.re,
                    &factorized_value.im,
                ]
                .into_iter()
                .all(symbolica::domains::float::SingleFloat::is_finite)
                    && symbolica::domains::float::SingleFloat::is_finite(&relative_distance)
                    && relative_distance <= tolerance)
                {
                    failures.push(format!(
                            "raised LU residue {index} {jet_component} does not factorize for Q_UV^0 (Q_UV^0 Q_outer^0-Q_UV^1 Q_outer^1): combined={combined_value:e}, factorized={factorized_value:e}, relative delta={relative_distance:e}, tolerance={tolerance:e}"
                        ));
                }
            }
        }
        assert!(
            failures.is_empty(),
            "raised-LU cross-component factorization failures:\n{}",
            failures.join("\n")
        );
        Ok(())
    }

    #[test]
    fn exact_cff_quartic_lu_component_factorizes_from_muv_triangle() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(
            digraph exact_quartic_lu_muv_product {
                graph [projector="1"]
                edge [num=1]
                node [num=1]

                a -> b [id=0 lmb_id=0 particle=scalar_1]
                a -> b [id=1 particle=scalar_2]
                b -> c [id=4 particle=scalar_0]
                c -> d [id=2 lmb_id=1 particle=scalar_0]
                c -> d [id=3 lmb_id=2 particle=scalar_0]
                c -> d [id=5 particle=scalar_0]
            },
            "scalars"
        )?;
        let options = graph.denominator_only_cff_3d_expression_options();
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let production = graph.generate_3d_expression_for_integrand(
            &[EdgeIndex(4)],
            &canonization,
            &options,
            Some(&Atom::one()),
        )?;
        let lu_surface = graph
            .determine_raised_esurfaces_from_expression(&production.expression)
            .raised_groups
            .into_iter()
            .find(|group| {
                group.esurface_ids.iter().any(|surface_id| {
                    production.expression.surfaces.esurface_cache[*surface_id]
                        .energies
                        .iter()
                        .copied()
                        .collect::<BTreeSet<_>>()
                        == BTreeSet::from([EdgeIndex(0), EdgeIndex(1)])
                })
            })
            .expect("the nonrepeated cograph bubble supplies an LU residue surface");
        let mut lu_cutset = CutSet::empty(graph.n_hedges());
        lu_cutset.residue_selector.lu = Some(crate::graph::cuts::LuCutSelection {
            raised_group: lu_surface,
            cut_edge_alternatives: vec![vec![EdgeIndex(0), EdgeIndex(1)]],
        });

        let cograph_denominators = [EdgeIndex(0), EdgeIndex(1)].map(|edge| FourDDenominator {
            source_edge: edge,
            momentum: FunctionBuilder::new(GS.emr_mom)
                .add_arg(usize::from(edge))
                .finish(),
            mass_squared: graph.underlying[edge]
                .particle
                .mass_atom(&graph.model)
                .pow(2),
            full_expr: Atom::one(),
        });
        let muv_mass_squared = Atom::var(GS.m_uv_expansion).pow(2);
        let muv_denominators =
            [EdgeIndex(2), EdgeIndex(3), EdgeIndex(5)].map(|edge| FourDDenominator {
                source_edge: edge,
                momentum: FunctionBuilder::new(GS.emr_mom)
                    .add_arg(usize::from(edge))
                    .finish(),
                mass_squared: muv_mass_squared.clone(),
                full_expr: Atom::one(),
            });
        let quartic_numerator = GS.emr_mom(EdgeIndex(0), GS.cind(0)).pow(4);
        let combined_denominators = cograph_denominators
            .iter()
            .cloned()
            .chain(muv_denominators.iter().cloned())
            .collect::<Vec<_>>();
        let uv_edges = [EdgeIndex(2), EdgeIndex(3), EdgeIndex(5)];

        let (combined, _) = graph.cff_from_4d_denominators_in_uv_edges(
            &combined_denominators,
            uv_edges,
            &lu_cutset,
            &options,
            &quartic_numerator,
            None,
        )?;
        let (cograph, _) = graph.cff_from_4d_denominators(
            &cograph_denominators,
            &lu_cutset,
            &options,
            &quartic_numerator,
        )?;
        let (muv, _) = graph.cff_from_4d_denominators_in_uv_edges(
            &muv_denominators,
            uv_edges,
            &CutSet::empty(graph.n_hedges()),
            &options,
            &Atom::one(),
            None,
        )?;
        let exact_sum = |cff: &CutCFF| -> Result<Atom> {
            Ok(cff
                .terms
                .values()
                .flat_map(|term| {
                    term.orientations.iter().map(|orientation| {
                        Ok(orientation.expression.clone()
                            * term.map_exact_source_numerator(&orientation.orientation, None)?)
                    })
                })
                .collect::<Result<Vec<_>>>()?
                .into_iter()
                .fold(Atom::Zero, |sum, term| sum + term)
                * Atom::num(cff.production_prefactor_factor()))
        };
        let combined_sum = exact_sum(&combined)?;
        let isolated_product = exact_sum(&cograph)? * exact_sum(&muv)?;
        let evaluate_arb = |expression: Atom| -> Result<Complex<F<ArbPrec>>> {
            let mut parameters = vec![Atom::var(GS.pi), Atom::var(GS.m_uv_expansion)];
            let zero = F::<ArbPrec>::from(&Rational::from(0));
            let mut values = vec![
                Complex::new(zero.clone().pi(), zero.clone()),
                Complex::new_re(F::from(&Rational::from((7, 5)))),
            ];
            for edge in 0..graph.underlying.n_edges() {
                let edge = EdgeIndex(edge);
                parameters.extend([GS.ose(edge), cut_energy(edge)]);
                let edge_value = F::from(&Rational::from((edge.0 as i64 + 2, 3)));
                values.extend([
                    Complex::new_re(edge_value.clone()),
                    Complex::new_re(edge_value),
                ]);
                for component in 0..=3 {
                    parameters.push(GS.emr_mom(edge, GS.cind(component)));
                    values.push(Complex::new_re(F::from(&Rational::from((
                        edge.0 as i64 + component as i64 + 1,
                        component as i64 + 2,
                    )))));
                }
            }
            let rational: ExpressionEvaluator<SymComplex<Fraction<IntegerRing>>> =
                expression.evaluator(&parameters).build().map_err(|error| {
                    eyre::eyre!("failed to build mixed-component evaluator: {error}")
                })?;
            let mut arb: ExpressionEvaluator<Complex<F<ArbPrec>>> =
                rational.map_coeff(&|coefficient| {
                    Complex::new(F::from(&coefficient.re), F::from(&coefficient.im))
                });
            Ok(arb.evaluate_single(&values))
        };
        let combined_value = evaluate_arb(combined_sum)?;
        let isolated_value = evaluate_arb(isolated_product)?;
        let distance = (combined_value.clone() - isolated_value.clone()).norm().re;
        let combined_norm = combined_value.clone().norm().re;
        let isolated_norm = isolated_value.clone().norm().re;
        let scale = if combined_norm > isolated_norm {
            combined_norm
        } else {
            isolated_norm
        };
        let relative_distance = distance / scale;
        let tolerance = F(ArbPrec::default().epsilon()).sqrt().sqrt().sqrt();
        assert!(
            relative_distance <= tolerance,
            "a nonrepeated quartic LU component must factorize from its pure MUV triangle: combined={combined_value:e}, isolated={isolated_value:e}, relative delta={relative_distance:e}, tolerance={tolerance:e}"
        );
        Ok(())
    }

    #[test]
    fn connected_parent_uv_limit_matches_uncorrected_child_times_outer() -> Result<()> {
        test_initialise()?;
        let check = |label: &str,
                     mut graph: Graph,
                     expected_loop_count: usize,
                     selected_lu_support: Option<&[EdgeIndex]>|
         -> Result<()> {
            let uv_edges = [EdgeIndex(1), EdgeIndex(2)];
            let mut uv_contract: SuBitGraph = graph.empty_subgraph();
            for edge in uv_edges {
                uv_contract.add(graph[&edge].1);
            }
            let uv_subgraph =
                InternalSubGraph::cleaned_filter_optimist(uv_contract.clone(), graph.as_ref());
            assert_eq!(graph.get_loop_number(), expected_loop_count);
            assert_eq!(graph.n_loops(&uv_contract), 1);

            let options = graph.denominator_only_cff_3d_expression_options();
            let cutset = CutSet::empty(graph.n_hedges());
            let pattern = OrientationPattern::default();
            let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
            let root_contract = graph.empty_subgraph::<SuBitGraph>();
            let root = graph.cff(&root_contract, &cutset, &pattern, &options, None)?;
            let outer = graph.cff(&uv_contract, &cutset, &pattern, &options, None)?;

            let crown = graph.dummy_stripped_external_flows_of(&uv_subgraph);
            let child_lmb = graph.try_compatible_sub_lmb(
                &uv_subgraph,
                crown.clone(),
                &graph.loop_momentum_basis,
            )?;
            assert_eq!(child_lmb.loop_edges.len(), 1);
            let muv_mass_squared = Atom::var(GS.m_uv_expansion).pow(2);
            let child_denominators = uv_edges.map(|edge| FourDDenominator {
                source_edge: edge,
                momentum: FunctionBuilder::new(GS.emr_mom)
                    .add_arg(usize::from(edge))
                    .finish(),
                mass_squared: muv_mass_squared.clone(),
                full_expr: Atom::one(),
            });
            let (child, _) = graph.cff_from_4d_denominators_in_uv_sub_lmb(
                &child_denominators,
                uv_edges,
                crown.included_iter(),
                &child_lmb,
                ExactUvSubLmbFrame::RetainedPhysicalCrown,
                &cutset,
                &options,
                &Atom::one(),
                None,
                &[],
                &BTreeMap::new(),
            )?;

            let ordinary_raw_sum = |cff: &CutCFF| {
                cff.terms
                    .values()
                    .flat_map(|term| &term.orientations)
                    .fold(Atom::Zero, |sum, orientation| sum + &orientation.expression)
            };
            let exact_raw_sum = |cff: &CutCFF| -> Result<Atom> {
                Ok(cff
                    .terms
                    .values()
                    .flat_map(|term| {
                        term.orientations.iter().map(|orientation| {
                            Ok(orientation.expression.clone()
                                * term
                                    .map_exact_source_numerator(&orientation.orientation, None)?)
                        })
                    })
                    .collect::<Result<Vec<_>>>()?
                    .into_iter()
                    .fold(Atom::Zero, |sum, term| sum + term))
            };
            let root_bridge = root.production_prefactor_factor();
            let outer_bridge = outer.production_prefactor_factor();
            let child_bridge = child.production_prefactor_factor();
            let parent_raw = ordinary_raw_sum(&root);
            let components_raw = ordinary_raw_sum(&outer) * exact_raw_sum(&child)?;

            // The one-loop outer case has the parity opposite to GL24, while the
            // two-loop outer case matches it. In both, the relative bridge converts
            // separately generated raw child-times-outer data into the raw
            // connected-parent contour frame. It is not also the production host
            // factor: production consumes the root bridge on that connected frame,
            // while the separate components consume their own bridges.
            let relative_bridge = root_bridge * outer_bridge * child_bridge;
            let connected_frame = components_raw.clone() * Atom::num(relative_bridge);
            let parent = parent_raw.clone() * Atom::num(root_bridge);
            let factorized = components_raw.clone() * Atom::num(outer_bridge * child_bridge);

            let zero = F::<ArbPrec>::from(&Rational::from(0));
            let one = F::<ArbPrec>::from(&Rational::from(1));
            let muv_mass = F::<ArbPrec>::from(&Rational::from((7, 5)));
            let outer_spatial = F::<ArbPrec>::from(&Rational::from((3, 7)));
            let extra_outer_spatial = F::<ArbPrec>::from(&Rational::from((2, 5)));
            let mut parameters = vec![Atom::var(GS.pi), Atom::var(GS.m_uv_expansion)];
            let mut edge_parameters = Vec::new();
            for edge in 0..graph.underlying.n_edges() {
                let edge = EdgeIndex(edge);
                parameters.extend([GS.ose(edge), cut_energy(edge), GS.emr_mom(edge, GS.cind(0))]);
                for component in 1..=3 {
                    parameters.push(GS.emr_mom(edge, GS.cind(component)));
                }
                edge_parameters.push(edge);
            }
            let values_at = |scale: &F<ArbPrec>| {
                let child_spatial = [scale.clone(), outer_spatial.clone() - scale];
                let mut values = vec![
                    Complex::new(zero.clone().pi(), zero.clone()),
                    Complex::new_re(muv_mass.clone()),
                ];
                for edge in &edge_parameters {
                    let child_index = uv_edges.iter().position(|candidate| candidate == edge);
                    let (energy, spatial) = if let Some(child_index) = child_index {
                        let spatial = child_spatial[child_index].clone();
                        (
                            (&muv_mass * &muv_mass + &spatial * &spatial).sqrt(),
                            spatial,
                        )
                    } else if let Some(spatial) = match (expected_loop_count, *edge) {
                        (_, EdgeIndex(3)) => Some(outer_spatial.clone()),
                        (2, EdgeIndex(4)) => Some(-&outer_spatial),
                        (3, EdgeIndex(4)) => Some(&extra_outer_spatial - &outer_spatial),
                        (3, EdgeIndex(5)) => Some(extra_outer_spatial.clone()),
                        (3, EdgeIndex(6)) => Some(-&extra_outer_spatial),
                        _ => None,
                    } {
                        ((&one + &spatial * &spatial).sqrt(), spatial)
                    } else {
                        (F::<ArbPrec>::from(&Rational::from(2)), zero.clone())
                    };
                    values.extend([
                        Complex::new_re(energy.clone()),
                        Complex::new_re(energy.clone()),
                        Complex::new_re(energy),
                    ]);
                    for component in 1..=3 {
                        values.push(Complex::new_re(if component == 1 {
                            spatial.clone()
                        } else {
                            zero.clone()
                        }));
                    }
                }
                values
            };
            let evaluate_arb =
                |expression: Atom, values: &[Complex<F<ArbPrec>>]| -> Result<Complex<F<ArbPrec>>> {
                    let rational: ExpressionEvaluator<SymComplex<Fraction<IntegerRing>>> =
                    expression.evaluator(&parameters).build().map_err(|error| {
                        eyre::eyre!(
                            "failed to build {label} connected-parent UV-bridge evaluator: {error}"
                        )
                    })?;
                    let mut arb: ExpressionEvaluator<Complex<F<ArbPrec>>> =
                        rational.map_coeff(&|coefficient| {
                            Complex::new(F::from(&coefficient.re), F::from(&coefficient.im))
                        });
                    Ok(arb.evaluate_single(values))
                };
            let scale = F::<ArbPrec>::from(&Rational::from(10).pow(45));
            let uv_values = values_at(&scale);
            let measure = &scale * &scale * &scale;
            let parent_raw = evaluate_arb(parent_raw, &uv_values)? * &measure;
            let connected_frame = evaluate_arb(connected_frame, &uv_values)? * &measure;
            let parent = evaluate_arb(parent, &uv_values)? * &measure;
            let factorized = evaluate_arb(factorized, &uv_values)? * &measure;
            let raw_distance = (parent_raw.clone() - connected_frame.clone()).norm().re;
            let parent_raw_norm = parent_raw.clone().norm().re;
            let connected_frame_norm = connected_frame.clone().norm().re;
            let raw_norm = if parent_raw_norm > connected_frame_norm {
                parent_raw_norm
            } else {
                connected_frame_norm
            };
            let raw_relative_distance = if raw_norm.is_zero() {
                raw_distance
            } else {
                raw_distance / raw_norm
            };
            let distance = (parent.clone() - factorized.clone()).norm().re;
            let parent_norm = parent.clone().norm().re;
            let factorized_norm = factorized.clone().norm().re;
            let norm = if parent_norm > factorized_norm {
                parent_norm
            } else {
                factorized_norm
            };
            let relative_distance = if norm.is_zero() {
                distance
            } else {
                distance / norm.clone()
            };
            let tolerance = F(ArbPrec::default().epsilon()).sqrt().sqrt().sqrt();
            assert!(
                raw_relative_distance <= tolerance,
                "{label}: raw connected-parent UV frame differs from raw child times outer after one relative/root bridge: parent={parent_raw:e}, connected frame={connected_frame:e}, bridge={relative_bridge}, relative delta={raw_relative_distance:e}, tolerance={tolerance:e}",
            );
            assert!(
                relative_distance <= tolerance,
                "{label}: connected parent UV limit differs from its retained-crown exact child times reduced outer: parent={parent:e}, factorized={factorized:e}, standalone bridge ratio={relative_bridge}, relative delta={relative_distance:e}, tolerance={tolerance:e}",
            );
            if let Some(lu_support) = selected_lu_support {
                let quartic_owner = EdgeIndex(3);
                let outer_momentum_squared = GS.emr_mom(quartic_owner, GS.cind(0)).pow(2)
                    - (1..=3)
                        .map(|component| GS.emr_mom(quartic_owner, GS.cind(component)).pow(2))
                        .fold(Atom::Zero, |sum, component| sum + component);
                let quartic_numerator = outer_momentum_squared.pow(2);
                // Keep the temporal quartic above only to exercise the same VariantLocal
                // construction as GL24.  At a fixed selected residue, GL24's source map has
                // already reduced that numerator to this outer spatial quartic; evaluating it
                // directly here avoids turning this factorization check into a second residue
                // map whose temporal sample would contain the child UV pole.
                let fixed_selected_spatial_quartic = (1..=3)
                    .map(|component| GS.emr_mom(quartic_owner, GS.cind(component)).pow(2))
                    .fold(Atom::Zero, |sum, component| sum - component)
                    .pow(2);
                let root_generated = graph.generate_3d_expression_for_integrand(
                    &[],
                    &canonization,
                    &options,
                    Some(&quartic_numerator),
                )?;
                let target_support = lu_support.iter().copied().collect::<BTreeSet<_>>();
                let lu_surface = graph
                    .determine_raised_esurfaces_from_expression(&root_generated.expression)
                    .raised_groups
                    .into_iter()
                    .find(|group| {
                        group.esurface_ids.iter().any(|surface_id| {
                            root_generated.expression.surfaces.esurface_cache[*surface_id]
                                .energies
                                .iter()
                                .copied()
                                .collect::<BTreeSet<_>>()
                                .eq(&target_support)
                        })
                    })
                    .ok_or_else(|| {
                        eyre::eyre!(
                            "{label}: no selected LU surface has physical support {target_support:?}"
                        )
                    })?;
                let mut selected_cutset = CutSet::empty(graph.n_hedges());
                selected_cutset.residue_selector.lu = Some(crate::graph::cuts::LuCutSelection {
                    raised_group: lu_surface,
                    cut_edge_alternatives: vec![lu_support.to_vec()],
                });
                let variant_root = graph.cff(
                    &root_contract,
                    &selected_cutset,
                    &pattern,
                    &options,
                    Some(&quartic_numerator),
                )?;
                let variant_outer = graph.cff(
                    &uv_contract,
                    &selected_cutset,
                    &pattern,
                    &options,
                    Some(&quartic_numerator),
                )?;
                let fixed_order_one_raw_sum = |cff: &CutCFF| {
                    cff.terms
                        .iter()
                        .filter(|(index, _)| index.lu_cut_order == Some(1))
                        .flat_map(|(_, term)| {
                            term.orientations.iter().map(|orientation| {
                                orientation.expression.clone()
                                    * fixed_selected_spatial_quartic.clone()
                            })
                        })
                        .fold(Atom::Zero, |sum, term| sum + term)
                };
                let variant_parent_raw = fixed_order_one_raw_sum(&variant_root);
                let variant_components_raw =
                    fixed_order_one_raw_sum(&variant_outer) * exact_raw_sum(&child)?;
                let variant_connected_frame =
                    variant_components_raw.clone() * Atom::num(relative_bridge);
                let variant_parent = variant_parent_raw.clone() * Atom::num(root_bridge);
                let variant_factorized =
                    variant_components_raw * Atom::num(outer_bridge * child_bridge);
                let variant_parent_raw = evaluate_arb(variant_parent_raw, &uv_values)? * &measure;
                let variant_connected_frame =
                    evaluate_arb(variant_connected_frame, &uv_values)? * &measure;
                let variant_parent = evaluate_arb(variant_parent, &uv_values)? * &measure;
                let variant_factorized = evaluate_arb(variant_factorized, &uv_values)? * &measure;
                let relative_delta = |left: &Complex<F<ArbPrec>>, right: &Complex<F<ArbPrec>>| {
                    let distance = (left.clone() - right.clone()).norm().re;
                    let left_norm = left.clone().norm().re;
                    let right_norm = right.clone().norm().re;
                    let scale = if left_norm > right_norm {
                        left_norm
                    } else {
                        right_norm
                    };
                    if scale.is_zero() {
                        distance
                    } else {
                        distance / scale
                    }
                };
                let raw_delta = relative_delta(&variant_parent_raw, &variant_connected_frame);
                let production_delta = relative_delta(&variant_parent, &variant_factorized);
                assert!(
                    raw_delta <= tolerance,
                    "{label}: selected-LU quartic raw connected frame differs from child times reduced outer: parent={variant_parent_raw:e}, connected frame={variant_connected_frame:e}, relative delta={raw_delta:e}, tolerance={tolerance:e}",
                );
                assert!(
                    production_delta <= tolerance,
                    "{label}: selected-LU quartic connected-parent UV limit differs from independently bridged child times reduced outer: parent={variant_parent:e}, factorized={variant_factorized:e}, relative delta={production_delta:e}, tolerance={tolerance:e}",
                );
            }
            Ok(())
        };

        check(
            "opposite outer parity",
            dot!(digraph connected_parent_uv_bridge {
                graph [projector="1"]
                edge [num=1 mass=1]
                node [num=1]
                incoming [style=invis]
                outgoing [style=invis]

                incoming -> a [particle=H id=0]
                a -> u [particle=H id=1 lmb_id=0]
                a -> u [particle=H id=2]
                u -> b [particle=H id=3 lmb_id=1]
                a -> b [particle=H id=4]
                b -> outgoing [particle=H id=5]
            })?,
            2,
            None,
        )?;
        check(
            "GL24-matching outer parity",
            dot!(digraph connected_parent_uv_bridge_three_loop {
                graph [projector="1"]
                edge [num=1 mass=1]
                node [num=1]
                incoming [style=invis]
                outgoing [style=invis]

                incoming -> a [particle=H id=0]
                a -> u [particle=H id=1 lmb_id=0]
                a -> u [particle=H id=2]
                u -> b [particle=H id=3 lmb_id=1]
                a -> b [particle=H id=4]
                b -> c [particle=H id=5 lmb_id=2]
                a -> c [particle=H id=6]
                c -> outgoing [particle=H id=7]
            })?,
            3,
            Some(&[EdgeIndex(5), EdgeIndex(6)]),
        )?;
        Ok(())
    }

    #[test]
    fn gl24_selected_quartic_residue_uses_the_reduced_outer_frame() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph gl24_selected_zero_sample {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]

            v0 -> v1 [particle=H id=0 is_cut=0]
            v0 -> v3 [particle=H id=1 lmb_id=0]
            v0 -> v5 [particle=H id=2]
            v1 -> v2 [particle=H id=3 lmb_id=1]
            v1 -> v3 [particle=H id=4]
            v2 -> v4 [particle=H id=5 lmb_id=2]
            v2 -> v4 [particle=H id=6]
            v3 -> v5 [particle=H id=7]
            v4 -> v5 [particle=H id=8 mass=2]
        })?;
        assert_eq!(graph.get_loop_number(), 3);
        assert_eq!(graph.get_edges_in_initial_state_cut(), [EdgeIndex(0)]);

        let uv_edges = [EdgeIndex(5), EdgeIndex(6)];
        let mut uv_contract: SuBitGraph = graph.empty_subgraph();
        for edge in uv_edges {
            uv_contract.add(graph[&edge].1);
        }
        let production_contract = graph.tree_edges.subtract(&graph.initial_state_cut);
        let production_contract_edges = graph.paired_edges(&production_contract);
        let outer_contract = uv_contract.union(&production_contract);
        let options = graph.denominator_only_cff_3d_expression_options();
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let quartic_owner = EdgeIndex(1);
        let momentum_squared = GS.emr_mom(quartic_owner, GS.cind(0)).pow(2)
            - (1..=3)
                .map(|component| GS.emr_mom(quartic_owner, GS.cind(component)).pow(2))
                .fold(Atom::Zero, |sum, component| sum + component);
        let quartic_numerator = momentum_squared.pow(2);
        let root_generated = graph.generate_3d_expression_for_integrand(
            &production_contract_edges,
            &canonization,
            &options,
            Some(&quartic_numerator),
        )?;
        let target_support = [EdgeIndex(3), EdgeIndex(4)]
            .into_iter()
            .collect::<BTreeSet<_>>();
        let lu_surface = graph
            .determine_raised_esurfaces_from_expression(&root_generated.expression)
            .raised_groups
            .into_iter()
            .find(|group| {
                group.esurface_ids.iter().any(|surface_id| {
                    root_generated.expression.surfaces.esurface_cache[*surface_id]
                        .energies
                        .iter()
                        .copied()
                        .collect::<BTreeSet<_>>()
                        .eq(&target_support)
                })
            })
            .ok_or_else(|| eyre::eyre!("GL24 q3/q4 LU surface was not generated"))?;
        let mut cutset = CutSet::empty(graph.n_hedges());
        cutset.residue_selector.lu = Some(crate::graph::cuts::LuCutSelection {
            raised_group: lu_surface,
            cut_edge_alternatives: vec![vec![EdgeIndex(3), EdgeIndex(4)]],
        });
        let pattern = OrientationPattern::default();
        let root = graph.cff(
            &production_contract,
            &cutset,
            &pattern,
            &options,
            Some(&quartic_numerator),
        )?;
        let outer = graph.cff(
            &outer_contract,
            &cutset,
            &pattern,
            &options,
            Some(&quartic_numerator),
        )?;
        // Edge 0 remains the fixed initial-cut alias. A zero mapped energy
        // on edge 1 leaves its spatial quartic, while nonzero samples retain
        // the temporal terms. Compare their complete sum without prescribing
        // interpolation nodes or causal-row ordering.
        let mapped_order_one = |cff: &CutCFF| {
            cff.terms
                .iter()
                .filter(|(index, _)| index.lu_cut_order == Some(1))
                .flat_map(|(_, term)| &term.orientations)
                .fold(Atom::Zero, |sum, orientation| {
                    sum + &orientation.expression
                        * quartic_numerator.replace_multiple(
                            orientation.orientation.energy_replacements_gs(&graph),
                        )
                })
        };
        let root_raw = mapped_order_one(&root);
        let outer_raw = mapped_order_one(&outer);
        assert!(!root_raw.is_zero() && !outer_raw.is_zero());

        let uv_subgraph =
            InternalSubGraph::cleaned_filter_optimist(uv_contract.clone(), graph.as_ref());
        let crown = graph.dummy_stripped_external_flows_of(&uv_subgraph);
        let child_lmb = graph.try_compatible_sub_lmb(
            &uv_subgraph,
            crown.clone(),
            &graph.loop_momentum_basis,
        )?;
        let muv_mass_squared = Atom::var(GS.m_uv_expansion).pow(2);
        let child_denominators = uv_edges.map(|edge| FourDDenominator {
            source_edge: edge,
            momentum: FunctionBuilder::new(GS.emr_mom)
                .add_arg(usize::from(edge))
                .finish(),
            mass_squared: muv_mass_squared.clone(),
            full_expr: Atom::one(),
        });
        let child_cutset = CutSet::empty(graph.n_hedges());
        let (child, _) = graph.cff_from_4d_denominators_in_uv_sub_lmb(
            &child_denominators,
            uv_edges,
            crown.included_iter(),
            &child_lmb,
            ExactUvSubLmbFrame::RetainedPhysicalCrown,
            &child_cutset,
            &options,
            &Atom::one(),
            None,
            &[],
            &BTreeMap::new(),
        )?;
        let exact_raw = |cff: &CutCFF| -> Result<Atom> {
            Ok(cff
                .terms
                .values()
                .flat_map(|term| {
                    term.orientations.iter().map(|orientation| {
                        Ok(orientation.expression.clone()
                            * term.map_exact_source_numerator(&orientation.orientation, None)?)
                    })
                })
                .collect::<Result<Vec<_>>>()?
                .into_iter()
                .fold(Atom::Zero, |sum, term| sum + term))
        };
        let child_raw = exact_raw(&child)?;
        let components_raw = outer_raw * child_raw;
        let root_production = root_raw.clone() * Atom::num(root.production_prefactor_factor());
        let components_production = components_raw.clone()
            * Atom::num(outer.production_prefactor_factor() * child.production_prefactor_factor());

        let zero = F::<ArbPrec>::from(&Rational::from(0));
        let one = F::<ArbPrec>::from(&Rational::from(1));
        let muv_mass = F::<ArbPrec>::from(&Rational::from((7, 5)));
        let k0 = F::<ArbPrec>::from(&Rational::from((3, 7)));
        let k1 = F::<ArbPrec>::from(&Rational::from((2, 5)));
        let mut parameters = vec![Atom::var(GS.pi), Atom::var(GS.m_uv_expansion)];
        for edge in 0..graph.underlying.n_edges() {
            let edge = EdgeIndex(edge);
            parameters.extend([GS.ose(edge), cut_energy(edge), GS.emr_mom(edge, GS.cind(0))]);
            for component in 1..=3 {
                parameters.push(GS.emr_mom(edge, GS.cind(component)));
            }
        }
        let values_at = |scale: &F<ArbPrec>| {
            let mut values = vec![
                Complex::new(zero.clone().pi(), zero.clone()),
                Complex::new_re(muv_mass.clone()),
            ];
            for edge in 0..graph.underlying.n_edges() {
                let edge = EdgeIndex(edge);
                let spatial = match edge {
                    EdgeIndex(1) => k0.clone(),
                    EdgeIndex(2) => -&k0,
                    EdgeIndex(3) | EdgeIndex(8) => k1.clone(),
                    EdgeIndex(4) => -&k1,
                    EdgeIndex(5) => scale.clone(),
                    EdgeIndex(6) => &k1 - scale,
                    EdgeIndex(7) => &k0 - &k1,
                    _ => zero.clone(),
                };
                let mass = match edge {
                    EdgeIndex(5) | EdgeIndex(6) => muv_mass.clone(),
                    EdgeIndex(8) => F::<ArbPrec>::from(&Rational::from(2)),
                    _ => one.clone(),
                };
                let energy = if edge == EdgeIndex(0) {
                    F::<ArbPrec>::from(&Rational::from(2))
                } else {
                    (&mass * &mass + &spatial * &spatial).sqrt()
                };
                values.extend([
                    Complex::new_re(energy.clone()),
                    Complex::new_re(energy.clone()),
                    Complex::new_re(energy),
                ]);
                for component in 1..=3 {
                    values.push(Complex::new_re(if component == 1 {
                        spatial.clone()
                    } else {
                        zero.clone()
                    }));
                }
            }
            values
        };
        let evaluate_arb =
            |expression: Atom, values: &[Complex<F<ArbPrec>>]| -> Result<Complex<F<ArbPrec>>> {
                let rational: ExpressionEvaluator<SymComplex<Fraction<IntegerRing>>> =
                    expression.evaluator(&parameters).build()?;
                let mut arb: ExpressionEvaluator<Complex<F<ArbPrec>>> =
                    rational.map_coeff(&|coefficient| {
                        Complex::new(F::from(&coefficient.re), F::from(&coefficient.im))
                    });
                Ok(arb.evaluate_single(values))
            };
        let scale = F::<ArbPrec>::from(&Rational::from(10).pow(45));
        let values = values_at(&scale);
        let measure = &scale * &scale * &scale;
        let root_raw = evaluate_arb(root_raw, &values)? * &measure;
        let components_raw = evaluate_arb(components_raw, &values)? * &measure;
        let root_production = evaluate_arb(root_production, &values)? * &measure;
        let components_production = evaluate_arb(components_production, &values)? * &measure;
        assert!(
            !components_production.clone().norm().re.is_zero(),
            "the factorized GL24 quartic residue must provide a nonzero UV-limit oracle"
        );
        let relative_delta = |left: &Complex<F<ArbPrec>>, right: &Complex<F<ArbPrec>>| {
            let distance = (left.clone() - right.clone()).norm().re;
            let left_norm = left.clone().norm().re;
            let right_norm = right.clone().norm().re;
            let norm = if left_norm > right_norm {
                left_norm
            } else {
                right_norm
            };
            if norm.is_zero() {
                distance
            } else {
                distance / norm
            }
        };
        let tolerance = F(ArbPrec::default().epsilon()).sqrt().sqrt().sqrt();
        let relative_bridge = root.production_prefactor_factor()
            * outer.production_prefactor_factor()
            * child.production_prefactor_factor();
        let raw_delta = relative_delta(
            &root_raw,
            &(&components_raw * F::<ArbPrec>::from(&Rational::from(relative_bridge))),
        );
        let production_delta = relative_delta(&root_production, &components_production);
        assert!(
            raw_delta <= tolerance,
            "GL24 complete selected quartic residue does not carry the relative parent/outer/child frame: root={root_raw:e}, child*outer={components_raw:e}, relative delta={raw_delta:e}, tolerance={tolerance:e}",
        );
        assert!(
            production_delta <= tolerance,
            "GL24 complete selected quartic residue differs from child times reduced outer: root={root_production:e}, child*outer={components_production:e}, relative delta={production_delta:e}, tolerance={tolerance:e}",
        );
        Ok(())
    }

    #[test]
    fn exact_original_source_matches_production_cff_after_projection() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph exact_root {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]
            incoming [style=invis]
            outgoing [style=invis]

            incoming -> a [particle=H id=2]
            a -> b [particle=H id=0 lmb_id=0]
            a -> b [particle=H id=1]
            b -> outgoing [particle=H id=3]
        })?;
        let options = graph.denominator_only_cff_3d_expression_options();
        let cutset = CutSet::empty(graph.n_hedges());
        let contract: SuBitGraph = graph.empty_subgraph();
        let ordinary = graph.cff(
            &contract,
            &cutset,
            &OrientationPattern::default(),
            &options,
            None,
        )?;
        let denominators = [EdgeIndex::from(0), EdgeIndex::from(1)].map(|edge| FourDDenominator {
            source_edge: edge,
            momentum: FunctionBuilder::new(GS.emr_mom)
                .add_arg(usize::from(edge))
                .finish(),
            mass_squared: graph.underlying[edge]
                .particle
                .mass_atom(&graph.model)
                .pow(2),
            full_expr: Atom::one(),
        });
        let (exact, _) =
            graph.cff_from_4d_denominators(&denominators, &cutset, &options, &Atom::one())?;
        let ordinary_sum = ordinary
            .terms
            .values()
            .flat_map(|term| &term.orientations)
            .fold(Atom::Zero, |sum, orientation| sum + &orientation.expression)
            * Atom::num(ordinary.production_prefactor_factor());
        let exact_sum = exact
            .terms
            .values()
            .flat_map(|term| &term.orientations)
            .fold(Atom::Zero, |sum, orientation| sum + &orientation.expression)
            * Atom::num(exact.production_prefactor_factor());
        // The ordinary route keeps its inverse-energy product in OSE notation,
        // while an exact 4D source derives square roots from each literal
        // denominator. Compare them at two exact rational on-shell points.
        // This avoids Symbolica's polynomial divider, which is not robust for
        // function-valued square-root indeterminates, without introducing any
        // floating-point tolerance.
        let rational =
            |numerator: i64, denominator: i64| Atom::num(numerator) / Atom::num(denominator);
        for (spatial_0, energy_0, spatial_1, energy_1, external_energy) in [
            (
                Atom::Zero,
                Atom::one(),
                Atom::Zero,
                Atom::one(),
                rational(1, 3),
            ),
            (
                rational(3, 4),
                rational(5, 4),
                rational(4, 3),
                rational(5, 3),
                rational(2, 5),
            ),
        ] {
            let at_point = |mut expression: Atom| {
                for (edge, spatial, energy) in [
                    (EdgeIndex(0), spatial_0.clone(), energy_0.clone()),
                    (EdgeIndex(1), spatial_1.clone(), energy_1.clone()),
                ] {
                    expression = expression
                        .replace(GS.ose(edge))
                        .with(energy)
                        .replace(GS.emr_mom(edge, GS.cind(1)))
                        .with(spatial);
                    for spatial_index in 2..=3 {
                        expression = expression
                            .replace(GS.emr_mom(edge, GS.cind(spatial_index)))
                            .with(Atom::Zero);
                    }
                }
                expression
                    .replace(GS.emr_mom(EdgeIndex(3), GS.cind(0)))
                    .with(external_energy.clone())
                    .expand()
            };
            let difference =
                (at_point(exact_sum.clone()) - at_point(ordinary_sum.clone())).expand();
            assert!(
                difference.is_zero(),
                "source-local canonical orientations must reproduce the ordinary CFF at exact on-shell points: {difference}"
            );
        }
        Ok(())
    }

    #[test]
    fn exact_nonliteral_physical_mass_alias_keeps_repeated_frame_and_arb_value() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(
            digraph exact_nonliteral_physical_mass_alias {
                graph [projector="1"]
                edge [num=1]
                node [num=1]
                a -> b [id=0 lmb_id=0 particle=scalar_1]
                a -> b [id=1 particle=scalar_1]
            },
            "scalars"
        )?;
        let edge = EdgeIndex(0);
        let momentum = FunctionBuilder::new(GS.emr_mom)
            .add_arg(usize::from(edge))
            .finish();
        let mass_squared = graph.underlying[edge]
            .particle
            .mass_atom(&graph.model)
            .pow(2);
        let numerator = GS.emr_mom(edge, GS.cind(0)).pow(2)
            - (1..=3).fold(mass_squared.clone(), |norm_squared, spatial_index| {
                norm_squared + GS.emr_mom(edge, GS.cind(spatial_index)).pow(2)
            });
        let literal = [EdgeIndex(0), EdgeIndex(1)].map(|source_edge| FourDDenominator {
            source_edge,
            momentum: FunctionBuilder::new(GS.emr_mom)
                .add_arg(usize::from(source_edge))
                .finish(),
            mass_squared: graph.underlying[source_edge]
                .particle
                .mass_atom(&graph.model)
                .pow(2),
            full_expr: Atom::one(),
        });
        let mut nonliteral = literal.clone();
        nonliteral[1].momentum = -momentum;

        let options = graph.denominator_only_cff_3d_expression_options();
        let cutset = CutSet::empty(graph.n_hedges());
        let (literal_cff, _) =
            graph.cff_from_4d_denominators(&literal, &cutset, &options, &numerator)?;
        let (nonliteral_cff, _) =
            graph.cff_from_4d_denominators(&nonliteral, &cutset, &options, &numerator)?;
        let exact_sum = |cff: &CutCFF| -> Result<Atom> {
            Ok(cff
                .terms
                .values()
                .flat_map(|term| {
                    term.orientations.iter().map(|orientation| {
                        Ok(orientation.expression.clone()
                            * term.map_exact_source_numerator(&orientation.orientation, None)?)
                    })
                })
                .collect::<Result<Vec<_>>>()?
                .into_iter()
                .fold(Atom::Zero, |sum, term| sum + term)
                * Atom::num(cff.production_prefactor_factor()))
        };
        let fixed_point = |mut expression: Atom| {
            expression = expression
                .replace(graph.underlying[edge].particle.mass_atom(&graph.model))
                .with(Atom::one());
            for (source_edge, spatial) in [
                (EdgeIndex(0), Atom::num(Rational::from((3, 4)))),
                (EdgeIndex(1), Atom::num(Rational::from((-3, 4)))),
            ] {
                expression = expression
                    .replace(GS.emr_mom(source_edge, GS.cind(1)))
                    .with(spatial)
                    .replace(GS.ose(source_edge))
                    .with(Atom::num(Rational::from((5, 4))));
                for spatial_index in 2..=3 {
                    expression = expression
                        .replace(GS.emr_mom(source_edge, GS.cind(spatial_index)))
                        .with(Atom::Zero);
                }
            }
            expression
        };
        let evaluate_arb = |expression: Atom| -> Result<Complex<F<ArbPrec>>> {
            let parameters = [Atom::var(GS.pi)];
            let rational: ExpressionEvaluator<SymComplex<Fraction<IntegerRing>>> = expression
                .evaluator(&parameters)
                .build()
                .map_err(|error| eyre::eyre!("failed to build Q-spelling evaluator: {error}"))?;
            let mut arb: ExpressionEvaluator<Complex<F<ArbPrec>>> =
                rational.map_coeff(&|coefficient| {
                    Complex::new(F::from(&coefficient.re), F::from(&coefficient.im))
                });
            let zero = F(ArbPrec::default());
            Ok(arb.evaluate_single(&[Complex::new(zero.clone().pi(), zero)]))
        };
        let literal_value = evaluate_arb(fixed_point(exact_sum(&literal_cff)?))?;
        let nonliteral_value = evaluate_arb(fixed_point(exact_sum(&nonliteral_cff)?))?;
        assert!(!literal_value.clone().norm().re.is_zero());
        let distance = (literal_value.clone() - nonliteral_value.clone()).norm().re;
        let literal_norm = literal_value.clone().norm().re;
        let nonliteral_norm = nonliteral_value.clone().norm().re;
        let scale = if literal_norm > nonliteral_norm {
            literal_norm
        } else {
            nonliteral_norm
        };
        let relative_distance = distance / scale;
        let tolerance = F(ArbPrec::default().epsilon()).sqrt().sqrt().sqrt();
        assert!(
            relative_distance <= tolerance,
            "Q(1) and algebraically equivalent -Q(0) sources differ: literal={literal_value:e}, nonliteral={nonliteral_value:e}, relative delta={relative_distance:e}, tolerance={tolerance:e}"
        );
        Ok(())
    }

    #[test]
    fn exact_two_loop_source_matches_the_signed_theta_contour() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph exact_two_loop_prefactor {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]

            a -> b [particle=H id=0 lmb_id=0]
            a -> b [particle=H id=1 lmb_id=1]
            b -> a [particle=H id=2]
        })?;
        let options = graph.denominator_only_cff_3d_expression_options();
        let cutset = CutSet::empty(graph.n_hedges());
        let contract: SuBitGraph = graph.empty_subgraph();
        let ordinary = graph.cff(
            &contract,
            &cutset,
            &OrientationPattern::default(),
            &options,
            None,
        )?;
        let denominators = [0, 1, 2].map(|edge| {
            let edge = EdgeIndex::from(edge);
            FourDDenominator {
                source_edge: edge,
                momentum: FunctionBuilder::new(GS.emr_mom)
                    .add_arg(usize::from(edge))
                    .finish(),
                mass_squared: graph.underlying[edge]
                    .particle
                    .mass_atom(&graph.model)
                    .pow(2),
                full_expr: Atom::one(),
            }
        });
        let (exact, _) =
            graph.cff_from_4d_denominators(&denominators, &cutset, &options, &Atom::one())?;

        for (route, cff) in [("ordinary", ordinary), ("exact", exact)] {
            let mut actual = cff
                .terms
                .values()
                .flat_map(|term| &term.orientations)
                .fold(Atom::Zero, |sum, orientation| sum + &orientation.expression)
                * Atom::num(cff.production_prefactor_factor())
                * (Atom::num(2) * Atom::var(GS.pi)).pow(6)
                / Atom::i().pow(2);
            for edge in (0..3).map(EdgeIndex) {
                actual = actual.replace(GS.ose(edge)).with(1);
                for component in 1..=3 {
                    actual = actual.replace(GS.emr_mom(edge, GS.cind(component))).with(0);
                }
            }
            // The unit-energy Euclidean theta integral is 1/12; two Wick
            // rotations and three Minkowski denominators give the signed -1/12.
            assert!(
                (actual + Atom::one() / Atom::num(12)).together().is_zero(),
                "the complete {route} two-loop contour must equal its independent integral"
            );
        }
        Ok(())
    }

    #[test]
    fn unused_rank_capacity_preserves_complete_one_loop_cff() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph production_rank_capacity_conversion {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]

            a -> b [particle=H id=0 lmb_id=0]
            a -> b [particle=H id=1]
        })?;
        let ordinary_options = graph.denominator_only_cff_3d_expression_options();
        let mut generalized_options = ordinary_options.clone();
        generalized_options.energy_degree_bounds = Some(vec![(0, 2)]);
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let ordinary_generated = graph.generate_3d_expression_for_integrand(
            &[],
            &canonization,
            &ordinary_options,
            None,
        )?;
        let generalized_generated = graph.generate_3d_expression_for_integrand(
            &[],
            &canonization,
            &generalized_options,
            None,
        )?;
        let cutset = CutSet::empty(graph.n_hedges());
        let pattern = OrientationPattern::default();
        let ordinary =
            graph.cff_from_production_expression(&ordinary_generated, &cutset, &pattern)?;
        let generalized =
            graph.cff_from_production_expression(&generalized_generated, &cutset, &pattern)?;
        let raw_sum = |cff: &CutCFF| {
            cff.terms
                .values()
                .flat_map(|term| &term.orientations)
                .fold(Atom::Zero, |sum, orientation| sum + &orientation.expression)
        };
        let common_energy = Atom::var(symbolica::symbol!(
            "cff_test::production_rank_capacity_energy"
        ));
        let specialize_equal_energies = |expression: Atom| {
            expression
                .replace(GS.ose(EdgeIndex(0)))
                .with(common_energy.clone())
                .replace(GS.ose(EdgeIndex(1)))
                .with(common_energy.clone())
        };
        let ordinary_value = specialize_equal_energies(raw_sum(&ordinary))
            * Atom::num(ordinary.production_prefactor_factor());
        let generalized_typed_value = specialize_equal_energies(raw_sum(&generalized))
            * Atom::num(generalized.production_prefactor_factor());

        assert!(
            (ordinary_value - generalized_typed_value)
                .together()
                .is_zero(),
            "declaring unused rank-two capacity must not change a scalar rational CFF",
        );
        Ok(())
    }

    #[test]
    fn unused_rank_capacity_preserves_complete_two_loop_cff() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph two_loop_rank_capacity_conversion {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]

            a -> b [particle=H id=0 lmb_id=0]
            a -> b [particle=H id=1 lmb_id=1]
            a -> b [particle=H id=2]
        })?;
        let ordinary_options = graph.denominator_only_cff_3d_expression_options();
        let mut generalized_options = ordinary_options.clone();
        generalized_options.energy_degree_bounds = Some(vec![(0, 2)]);
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let ordinary_generated = graph.generate_3d_expression_for_integrand(
            &[],
            &canonization,
            &ordinary_options,
            None,
        )?;
        let generalized_generated = graph.generate_3d_expression_for_integrand(
            &[],
            &canonization,
            &generalized_options,
            None,
        )?;
        let cutset = CutSet::empty(graph.n_hedges());
        let pattern = OrientationPattern::default();
        let ordinary =
            graph.cff_from_production_expression(&ordinary_generated, &cutset, &pattern)?;
        let generalized =
            graph.cff_from_production_expression(&generalized_generated, &cutset, &pattern)?;
        let raw_sum = |cff: &CutCFF| {
            cff.terms
                .values()
                .flat_map(|term| &term.orientations)
                .fold(Atom::Zero, |sum, orientation| sum + &orientation.expression)
        };
        let specialize = |mut expression: Atom| {
            for (edge, energy) in [(0, 2), (1, 3), (2, 5)] {
                expression = expression
                    .replace(GS.ose(EdgeIndex(edge)))
                    .with(Atom::num(energy));
            }
            expression
        };
        let ordinary_value =
            specialize(raw_sum(&ordinary)) * Atom::num(ordinary.production_prefactor_factor());
        let generalized_raw = specialize(raw_sum(&generalized));
        let typed_value = &generalized_raw * Atom::num(generalized.production_prefactor_factor());
        assert!(
            (ordinary_value - typed_value).together().is_zero(),
            "unused rank capacity must preserve the scalar two-loop CFF",
        );
        Ok(())
    }

    #[test]
    fn exact_cff_powered_rational_identities_match_at_arb_precision() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph exact_powered_rational_identities {
            graph [projector="1"]
            edge [num=1 mass=1]
            node [num=1]
            incoming [style=invis]
            outgoing [style=invis]

            incoming -> a [particle=H id=0]
            a -> x [particle=H id=1 lmb_id=0]
            x -> y [particle=H id=2]
            b -> y [particle=H id=3]
            a -> b [particle=H id=4]
            b -> outgoing [particle=H id=5]
        })?;
        let repeated_edges = [EdgeIndex(1), EdgeIndex(2), EdgeIndex(3)];
        let spectator_edge = EdgeIndex(4);
        let carrier = repeated_edges[0];
        let carrier_momentum = FunctionBuilder::new(GS.emr_mom)
            .add_arg(usize::from(carrier))
            .finish();
        let mass_squared = graph.underlying[carrier]
            .particle
            .mass_atom(&graph.model)
            .pow(2);
        let full_expr = GS.emr_mom(carrier, GS.cind(0)).pow(2)
            - (1..=3).fold(mass_squared.clone(), |norm_squared, spatial_index| {
                norm_squared + GS.emr_mom(carrier, GS.cind(spatial_index)).pow(2)
            });
        let repeated_denominators = repeated_edges
            .into_iter()
            .zip([1, 1, -1])
            .map(|(source_edge, routing_sign)| FourDDenominator {
                source_edge,
                momentum: Atom::num(routing_sign) * &carrier_momentum,
                mass_squared: mass_squared.clone(),
                full_expr: full_expr.clone(),
            })
            .collect::<Vec<_>>();
        let spectator_mass_squared = graph.underlying[spectator_edge]
            .particle
            .mass_atom(&graph.model)
            .pow(2);
        let spectator = FourDDenominator {
            source_edge: spectator_edge,
            momentum: FunctionBuilder::new(GS.emr_mom)
                .add_arg(usize::from(spectator_edge))
                .finish(),
            mass_squared: spectator_mass_squared.clone(),
            full_expr: GS.emr_mom(spectator_edge, GS.cind(0)).pow(2)
                - (1..=3).fold(spectator_mass_squared, |norm_squared, spatial_index| {
                    norm_squared + GS.emr_mom(spectator_edge, GS.cind(spatial_index)).pow(2)
                }),
        };
        let powered_denominators = std::iter::once(spectator.clone())
            .chain(repeated_denominators.iter().cloned())
            .collect::<Vec<_>>();
        let lower_denominators = [
            std::iter::once(spectator.clone())
                .chain([
                    repeated_denominators[0].clone(),
                    repeated_denominators[2].clone(),
                ])
                .collect::<Vec<_>>(),
            std::iter::once(spectator)
                .chain([repeated_denominators[2].clone()])
                .collect::<Vec<_>>(),
        ];
        assert_eq!(
            powered_denominators
                .iter()
                .skip(1)
                .map(|denominator| denominator.source_edge)
                .collect::<BTreeSet<_>>()
                .len(),
            3,
            "the cubic denominator must retain three distinct provenance owners"
        );
        assert_eq!(
            repeated_denominators[2].momentum,
            -carrier_momentum.clone(),
            "one occurrence must exercise the even D(-Q) denominator routing"
        );

        let options = graph.denominator_only_cff_3d_expression_options();
        let mut production_options = options.clone();
        production_options.energy_degree_bounds = None;
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let production_contract_edges =
            graph.paired_edges(&graph.tree_edges.subtract(&graph.initial_state_cut));
        let production = graph.generate_3d_expression_for_integrand(
            &production_contract_edges,
            &canonization,
            &production_options,
            None,
        )?;
        let lu_surface = graph
            .determine_raised_esurfaces_from_expression(&production.expression)
            .raised_groups
            .into_iter()
            .find(|group| {
                group.esurface_ids.iter().any(|esurface_id| {
                    !production.expression.surfaces.esurface_cache[*esurface_id]
                        .external_shift
                        .is_empty()
                })
            })
            .expect("the dotted bubble contains an external-shift LU surface");
        assert!(lu_surface.esurface_ids.iter().all(|esurface_id| {
            let alternative = &production.expression.surfaces.esurface_cache[*esurface_id].energies;
            alternative.contains(&spectator_edge)
                && alternative.iter().any(|edge| repeated_edges.contains(edge))
        }));

        let uncut = CutSet::empty(graph.n_hedges());
        let exact_sum = |graph: &mut Graph,
                         denominators: &[FourDDenominator],
                         numerator: &Atom|
         -> Result<Atom> {
            let (cff, _) =
                graph.cff_from_4d_denominators(denominators, &uncut, &options, numerator)?;
            let prefactor = Atom::num(cff.production_prefactor_factor());
            let mut sum = Atom::Zero;
            for term in cff.terms.values() {
                for orientation in &term.orientations {
                    sum += &orientation.expression
                        * term.map_exact_source_numerator(&orientation.orientation, None)?;
                }
            }
            Ok(sum.replace(GS.den(W_.a_, W_.b_, W_.c_, W_.d_)).with(W_.d_) * prefactor)
        };
        let graph_mass_squared = (0..graph.underlying.n_edges())
            .map(|edge| {
                graph.underlying[EdgeIndex(edge)]
                    .particle
                    .mass_atom(&graph.model)
                    .pow(2)
            })
            .collect::<Vec<_>>();
        let external_edges = graph
            .external_momentum_edge_order()
            .into_iter()
            .collect::<BTreeSet<_>>();
        let representative_esurface =
            &production.expression.surfaces.esurface_cache[lu_surface.esurface_ids[0]];
        let rescale_star = Atom::num(Rational::from((3, 4)));
        let external_spatial_momentum = Atom::num(Rational::from((25, 12)));
        let scaled_spatial_momentum = |edge: EdgeIndex, rescale: Atom| {
            if edge == spectator_edge {
                &external_spatial_momentum - rescale
            } else {
                rescale
            }
        };
        let scaled_on_shell_energy = |edge: EdgeIndex, rescale: Atom| {
            (graph_mass_squared[usize::from(edge)].clone()
                + scaled_spatial_momentum(edge, rescale).pow(2))
            .sqrt()
        };
        let root_energy_sum = representative_esurface
            .energies
            .iter()
            .map(|edge| scaled_on_shell_energy(*edge, rescale_star.clone()))
            .fold(Atom::Zero, |sum, energy| sum + energy);
        let external_shift_coefficient = representative_esurface
            .external_shift
            .iter()
            .map(|(_, coefficient)| *coefficient)
            .sum::<i64>();
        assert_ne!(
            external_shift_coefficient, 0,
            "the selected LU surface must have a nonzero net external shift"
        );
        let external_energy = -root_energy_sum / Atom::num(external_shift_coefficient);
        let rescale_expression = |mut expression: Atom| {
            let rescale = Atom::var(GS.rescale);
            for edge in 0..graph_mass_squared.len() {
                let edge = EdgeIndex(edge);
                if external_edges.contains(&edge) {
                    expression = expression
                        .replace(GS.emr_mom(edge, GS.cind(0)))
                        .with(external_energy.clone())
                        .replace(GS.emr_mom(edge, GS.cind(1)))
                        .with(external_spatial_momentum.clone());
                } else {
                    expression = expression
                        .replace(GS.emr_mom(edge, GS.cind(1)))
                        .with(scaled_spatial_momentum(edge, rescale.clone()))
                        .replace(GS.ose(edge))
                        .with(scaled_on_shell_energy(edge, rescale.clone()))
                        .replace(cut_energy(edge))
                        .with(scaled_on_shell_energy(edge, rescale.clone()));
                }
                for spatial_index in 2..=3 {
                    expression = expression
                        .replace(GS.emr_mom(edge, GS.cind(spatial_index)))
                        .with(Atom::Zero);
                }
            }
            expression
        };
        let eta = rescale_expression(representative_esurface.to_atom(&[]));
        assert!(
            eta.replace(GS.rescale)
                .with(rescale_star.clone())
                .expand()
                .is_zero(),
            "the exact test point must lie on the selected LU surface"
        );
        let raised_laurent_residue = |expression: Atom| -> Result<Atom> {
            // After fixing the physical data, the radial Laurent coefficient
            // supplies the same t derivatives as raised-cut pass two without
            // expanding numerator products or assigning raw channels.
            Ok(rescale_expression(expression)
                .series(GS.rescale, rescale_star.clone(), 0)
                .map_err(|error| eyre::eyre!("failed to expand selected LU residue: {error}"))?
                .coefficient(Rational::from(-1))
                .expect("requested coefficient is within series precision"))
        };
        let evaluate_arb = |mut expression: Atom| -> Result<Complex<F<ArbPrec>>> {
            for (edge, mass_squared) in graph_mass_squared.iter().enumerate() {
                let edge = EdgeIndex(edge);
                let on_shell_energy = (1..=3)
                    .fold(mass_squared.clone(), |norm_squared, spatial_index| {
                        norm_squared + GS.emr_mom(edge, GS.cind(spatial_index)).pow(2)
                    })
                    .sqrt();
                expression = expression.replace(GS.ose(edge)).with(on_shell_energy);
            }
            let mut parameters = vec![Atom::var(GS.pi)];
            parameters.extend(
                (0..graph_mass_squared.len())
                    .flat_map(|edge| (0..=3).map(move |component| (edge, component)))
                    .map(|(edge, component)| GS.emr_mom(EdgeIndex(edge), GS.cind(component))),
            );
            let rational: ExpressionEvaluator<SymComplex<Fraction<IntegerRing>>> = expression
                .evaluator(&parameters)
                .build()
                .map_err(|error| eyre::eyre!("failed to build exact-CFF evaluator: {error}"))?;
            let mut arb: ExpressionEvaluator<Complex<F<ArbPrec>>> =
                rational.map_coeff(&|coefficient| {
                    Complex::new(F::from(&coefficient.re), F::from(&coefficient.im))
                });
            let zero = F(ArbPrec::default());
            let values = parameters
                .iter()
                .enumerate()
                .map(|(index, _)| {
                    if index == 0 {
                        Complex::new(zero.clone().pi(), zero.clone())
                    } else {
                        Complex::new(
                            F::<ArbPrec>::from(&Rational::from((170 + 37 * index as i64, 1000))),
                            zero.clone(),
                        )
                    }
                })
                .collect::<Vec<_>>();
            Ok(arb.evaluate_single(&values))
        };
        // One eighth of ArbPrec's requested precision allows substantial and
        // construction-dependent bit loss while still scaling with precision.
        let tolerance = F(ArbPrec::default().epsilon()).sqrt().sqrt().sqrt();
        let mut failures = Vec::new();
        for (power, lower) in [1_i64, 2].into_iter().zip(&lower_denominators) {
            let denominator_numerator = GS
                .den(
                    usize::from(carrier),
                    &carrier_momentum,
                    &mass_squared,
                    &full_expr,
                )
                .pow(power);
            let powered_uncut =
                exact_sum(&mut graph, &powered_denominators, &denominator_numerator)?;
            let lower_uncut = exact_sum(&mut graph, lower, &Atom::one())?;
            let comparisons = [
                (
                    "uncut rational function",
                    powered_uncut.clone(),
                    lower_uncut.clone(),
                ),
                (
                    "selected LU Laurent residue",
                    raised_laurent_residue(powered_uncut)?,
                    raised_laurent_residue(lower_uncut)?,
                ),
            ];
            for (comparison, powered_expression, lower_expression) in comparisons {
                let powered_value = evaluate_arb(powered_expression)?;
                let lower_value = evaluate_arb(lower_expression)?;
                assert!(
                    [
                        &powered_value.re,
                        &powered_value.im,
                        &lower_value.re,
                        &lower_value.im
                    ]
                    .into_iter()
                    .all(symbolica::domains::float::SingleFloat::is_finite),
                    "{comparison} must evaluate to finite Arb values: powered={powered_value:e}, lower={lower_value:e}"
                );
                assert!(
                    !lower_value.clone().norm().re.is_zero(),
                    "{comparison} must provide a nonzero identity oracle"
                );
                let distance = (powered_value.clone() - lower_value.clone()).norm().re;
                let powered_norm = powered_value.norm().re;
                let lower_norm = lower_value.norm().re;
                let scale = if powered_norm > lower_norm {
                    powered_norm
                } else {
                    lower_norm
                };
                let relative_distance = if scale.is_zero() {
                    distance.clone()
                } else {
                    distance.clone() / scale
                };
                if !(symbolica::domains::float::SingleFloat::is_finite(&relative_distance)
                    && relative_distance <= tolerance)
                {
                    failures.push(format!(
                            "D(Q)^{power}/D(Q)^3 differs from 1/D(Q)^{} for {comparison}: powered={powered_value:e}, lower={lower_value:e}, relative delta={relative_distance:e}, tolerance={tolerance:e}",
                            3 - power
                        ));
                }
            }
        }
        assert!(
            failures.is_empty(),
            "exact-CFF powered rational identity failures:\n{}",
            failures.join("\n")
        );
        Ok(())
    }

    #[test]
    fn scalar_amplitude_phases_match_independent_bubble_contours() -> Result<()> {
        test_initialise()?;
        let model = crate::utils::load_generic_model("scalars");
        let coupling = model.get_coupling("SCALAR_COUPLING");
        let lambda = Atom::from(crate::model::UFOSymbol::from("lam"));
        assert_eq!(
            coupling.value,
            Some(feynkit_model::ComplexValue::new(0.0, -1.0))
        );
        assert_eq!(
            coupling
                .expression
                .replace(lambda.to_pattern())
                .with(Atom::one()),
            -Atom::i(),
        );
        let coupling_symbol = Atom::from(crate::model::UFOSymbol::from(coupling.name.as_str()));
        let coupling_expression = coupling.expression.clone();
        // A zero-energy bubble with masses 1 and 2 has poles at 1 and 2.
        // Closing below gives -i times their residue sum:
        // -i * [1/(2*(1-4)) + 1/(4*(4-1))] = i/12.
        // Joining such bubbles at quartic vertices leaves independent energy
        // contours. Strip only the real spatial (2π)^(-3L) measure below.
        // These are energy-integral oracles, not UV-convergent 4D integrals.
        let unit_phases = [
            Atom::one(),
            Atom::i(),
            -Atom::one(),
            -Atom::i(),
            Atom::one(),
        ];
        for (loops, unit_phase) in unit_phases.into_iter().enumerate() {
            let mut dot = format!(
                r#"digraph scalar_phase_{loops} {{
                    graph [projector="1"];
                    node [num="{coupling_symbol}"];
                    edge [particle=scalar_1 num="1𝑖"];
                    incoming0 [style=invis]; incoming1 [style=invis];
                    outgoing0 [style=invis]; outgoing1 [style=invis];
                    incoming0 -> a0 [id={} num=1];
                    incoming1 -> a0 [id={} num=1];
                    a{loops} -> outgoing0 [id={} num=1];
                    a{loops} -> outgoing1 [id={} num=1];
                "#,
                2 * loops,
                2 * loops + 1,
                2 * loops + 2,
                2 * loops + 3,
                coupling_symbol = coupling_symbol.to_canonical_string(),
            );
            for bubble in 0..loops {
                write!(
                    dot,
                    r#"a{bubble} -> a{} [id={} lmb_id={bubble}];
                       a{bubble} -> a{} [id={} particle=scalar_2];
                    "#,
                    bubble + 1,
                    2 * bubble,
                    bubble + 1,
                    2 * bubble + 1,
                )?;
            }
            dot.push('}');
            let physical: Graph = dot.into_graph(&model)?;
            assert_eq!(physical.get_loop_number(), loops);
            let unit = physical.with_global_numerator_only(
                format!("scalar_unit_phase_{loops}"),
                crate::numerator::AppliedFeynmanRule::new(Atom::one())?.expr,
            );
            let expected_unit = unit_phase / Atom::num(12).pow(loops as i64);
            // V=L+1 quartic vertices and I=2L scalar propagators give
            // physical phases -i,+i,-i,+i,-i for positive lambda.
            let expected_physical = (if loops.is_multiple_of(2) {
                -Atom::i()
            } else {
                Atom::i()
            }) / Atom::num(12).pow(loops as i64);
            for (mut graph, expected) in [(unit, expected_unit), (physical, expected_physical)] {
                let numerator = graph
                    .production_numerator_atom_for_full_3d_expression()
                    .replace(coupling_symbol.to_pattern())
                    .with(coupling_expression.to_pattern())
                    .replace(lambda.to_pattern())
                    .with(Atom::one());
                let options = graph.denominator_only_cff_3d_expression_options();
                let cutset = CutSet::empty(graph.n_hedges());
                let production = graph.generate_3d_expression_for_integrand(
                    &[],
                    &graph.get_esurface_canonization(&graph.loop_momentum_basis),
                    &options,
                    Some(&numerator),
                )?;
                let stored = graph.cff_from_production_expression(
                    &production,
                    &cutset,
                    &OrientationPattern::default(),
                )?;
                let direct = graph.cff(
                    &graph.empty_subgraph::<SuBitGraph>(),
                    &cutset,
                    &OrientationPattern::default(),
                    &options,
                    Some(&numerator),
                )?;
                for (route, cff) in [("stored", stored), ("direct", direct)] {
                    let mut actual = cff
                        .terms
                        .values()
                        .flat_map(|term| &term.orientations)
                        .fold(Atom::zero(), |sum, term| sum + &term.expression)
                        * Atom::num(cff.production_prefactor_factor())
                        * &numerator
                        * (Atom::num(2) * Atom::var(GS.pi)).pow(3 * loops as i64);
                    for edge in 0..2 * loops + 4 {
                        let id = EdgeIndex(edge);
                        actual = actual
                            .replace(GS.ose(id))
                            .with(Atom::num(1 + edge as i64 % 2))
                            .replace(GS.emr_mom(id, GS.cind(0)))
                            .with(Atom::zero())
                            .replace(cut_energy(id))
                            .with(Atom::zero());
                    }
                    assert_eq!(
                        actual, expected,
                        "{} {route}: physical contour differs from its exact residue value",
                        graph.name,
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn thermal_mass_cycles_match_partial_fraction_contours() -> Result<()> {
        use crate::integrands::process::param_builder::ParamBuilderGraph;
        use three_dimensional_reps::MediumMode;

        test_initialise()?;
        // Unit numerators check per-orientation consistency and evenness in mu.
        // The convergent two-mass energy moment also pins the particle versus
        // antiparticle sign. |mu| = 3/2 lies between the two energy shells.
        let scalars = crate::utils::load_generic_model("scalars");
        let sm = crate::utils::load_generic_model("sm");
        let b = "particle=\"b\"";
        let media = [
            (&scalars, "", MediumMode::ThermodynamicEquilibrium, (0, 1)),
            (&sm, b, MediumMode::ThermodynamicEquilibrium, (3, 2)),
            (&sm, b, MediumMode::ThermodynamicEquilibrium, (-3, 2)),
            (&sm, b, MediumMode::ZeroTemperatureEquilibrium, (3, 2)),
            (&sm, b, MediumMode::ZeroTemperatureEquilibrium, (-3, 2)),
        ];
        let even_cases =
            itertools::iproduct!(media, [&[1_i64][..], &[1, 2], &[1, 2, 3], &[1, 1, 2]])
                .map(|(medium, masses)| (medium, masses, false, false));
        let odd_cases = itertools::iproduct!(
            [b, "particle=\"b~\""],
            [
                MediumMode::ThermodynamicEquilibrium,
                MediumMode::ZeroTemperatureEquilibrium,
            ],
            [(0, 1), (3, 2), (-3, 2)],
            [false, true]
        )
        .map(|(particle, mode, mu, reversed)| {
            ((&sm, particle, mode, mu), &[1_i64, 2][..], true, reversed)
        });
        for ((model, particle, mode, mu), masses, odd, reversed) in even_cases.chain(odd_cases) {
            if !mode.is_finite_temperature() && masses == [1, 1, 2] {
                // Zero-temperature derivatives are Fermi deltas, which only
                // production localization evaluates.
                continue;
            }
            let fermion = !particle.is_empty();
            // The scalar medium uses the massless scalar, whose mass each edge overrides.
            let edge_particle = if fermion {
                particle
            } else {
                "particle=\"scalar_0\""
            };
            let mut dot = format!(
                "digraph thermal_mass_cycle {{ params=\"m1;m2;m3\"; \
                 edge [num=1 {edge_particle}]; node [num=1];",
            );
            for (edge, mass) in masses.iter().enumerate() {
                let next = (edge + 1) % masses.len();
                let (source, sink) = if reversed { (next, edge) } else { (edge, next) };
                write!(dot, "v{source} -> v{sink} [id={edge} mass=\"m{mass}\"];")?;
            }
            dot.push('}');
            let mut graph: Graph = crate::graph::Graph::unit_numerator_fixtures(&(dot), model)
                .map(|mut graphs| {
                    assert_eq!(graphs.len(), 1);
                    graphs.remove(0)
                })?;
            let numerator = if odd {
                // Hold the reference momentum direction fixed when reversing
                // the DOT arrows: the raw edge energy then changes sign.
                let energy = GS.emr_mom(EdgeIndex(0), GS.cind(0));
                if reversed { -energy } else { energy }
            } else {
                Atom::one()
            };
            let mut options = graph.denominator_only_cff_3d_expression_options();
            options.medium_mode = mode;
            let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
            let production = graph.generate_3d_expression_for_integrand(
                &[],
                &canonization,
                &options,
                Some(&numerator),
            )?;
            let cff = graph.cff_from_production_expression(
                &production,
                &CutSet::empty(graph.n_hedges()),
                &OrientationPattern::default(),
            )?;
            let sum = cff.terms.values().flat_map(|term| &term.orientations).fold(
                Atom::zero(),
                |sum, term| {
                    sum + &term.expression
                        * numerator
                            .replace_multiple(term.orientation.energy_replacements_gs(&graph))
                },
            ) * Atom::num(cff.production_prefactor_factor());
            // Remove the spatial measure and i to compare the signed energy
            // contour J = integral dq0/(2*pi*i), as in the vacuum test below.
            let sum = sum * (Atom::num(2) * Atom::var(GS.pi)).pow(3) / Atom::i();
            let mut explicit = graph
                .make_thermal_distributions_explicit(
                    &graph.model,
                    &sum,
                    mode,
                    graph.iter_edge_ids(),
                )?
                .replace(function!(GS.thermal_weight_wrapper, W_.a_))
                .with(W_.a_);
            if fermion {
                // Expand the model assignment so b~ actually uses minus_mub;
                // replacing the edge's chemical-potential symbol would mask it.
                explicit = model
                    .apply_parameter_replacement_rules(&explicit)
                    .replace(Atom::from(crate::model::UFOSymbol::from(
                        model.get_parameter("muB").name.as_str(),
                    )))
                    .with(Atom::num(3) * Atom::num(mu))
                    .replace(Atom::from(crate::model::UFOSymbol::from(
                        model.get_parameter("muQ").name.as_str(),
                    )))
                    .with(Atom::zero());
            }
            for (edge, mass) in masses.iter().enumerate() {
                // Distinct mass symbols receive distinct values. Every line
                // carries the same spatial momentum, with |k| = 3/5.
                let energy = (Atom::num(mass * mass) + Atom::num((9, 25))).sqrt();
                explicit = explicit.replace(GS.ose(EdgeIndex(edge))).with(energy);
            }
            let rational: ExpressionEvaluator<SymComplex<Fraction<IntegerRing>>> = explicit
                .evaluator(&[Atom::var(GS.inverse_temperature)])
                .function_map(graph.param_builder.fn_map.clone())
                .build()
                .map_err(|error| eyre::eyre!("thermal mass-cycle evaluator: {error}"))?;
            let mut evaluator: ExpressionEvaluator<Complex<F<f64>>> =
                rational.map_coeff(&|coefficient| {
                    Complex::new(F::from(&coefficient.re), F::from(&coefficient.im))
                });
            let mu = mu.0 as f64 / mu.1 as f64;
            let betas = if mode.is_finite_temperature() {
                &[0.7_f64, 2.0][..]
            } else {
                &[f64::INFINITY][..]
            };
            for &beta in betas {
                // The signed contour of 1/D and its derivative in m^2, or the
                // odd moment q0/D used in a convergent partial-fraction sum.
                let medium = |mass: i64| {
                    let energy = ((mass * mass) as f64 + 0.36).sqrt();
                    if !fermion {
                        let arg = beta * energy / 2.0;
                        return (
                            -1.0 / (2.0 * energy * arg.tanh()),
                            1.0 / (4.0 * energy.powi(3) * arg.tanh())
                                + beta / (8.0 * energy.powi(2) * arg.sinh().powi(2)),
                        );
                    }
                    // Particles and antiparticles occupy E -/+ mu.
                    let occupation = |x: f64| {
                        if beta.is_infinite() {
                            if x < 0.0 { 1.0 } else { 0.0 }
                        } else {
                            1.0 / ((beta * x).exp() + 1.0)
                        }
                    };
                    let [particles, antiparticles] =
                        [occupation(energy - mu), occupation(energy + mu)];
                    if odd {
                        let charge = if particle == b { 1.0 } else { -1.0 };
                        let axis = if reversed { -1.0 } else { 1.0 };
                        return (charge * axis * (particles - antiparticles) / 2.0, f64::NAN);
                    }
                    if beta.is_infinite() {
                        // Particles or antiparticles below |mu| fill the Fermi
                        // sea. The derivative is a delta and is never sampled.
                        let open = energy > mu.abs();
                        return (if open { -1.0 / (2.0 * energy) } else { 0.0 }, f64::NAN);
                    }
                    let vacant = 1.0 - particles - antiparticles;
                    let slope = vacant / (2.0 * energy.powi(2))
                        - beta
                            * (particles * (1.0 - particles)
                                + antiparticles * (1.0 - antiparticles))
                            / (2.0 * energy);
                    (-vacant / (2.0 * energy), slope / (2.0 * energy))
                };
                let vacuum = |mass: i64| {
                    let energy = ((mass * mass) as f64 + 0.36).sqrt();
                    (-1.0 / (2.0 * energy), 1.0 / (4.0 * energy.powi(3)))
                };
                // Partial fraction the original quadratic propagators. This
                // oracle does not use CFF contractions or distribution weights.
                let partial_fractions = |contour: &dyn Fn(i64) -> (f64, f64)| {
                    if masses == [1, 1, 2] {
                        // Differentiating the first mass squared creates its
                        // second propagator occurrence: d(1/D)/d(m^2) = 1/D^2.
                        (contour(1).1 * (1.0 - 4.0) - (contour(1).0 - contour(2).0)) / 9.0
                    } else {
                        masses
                            .iter()
                            .map(|&mass| {
                                contour(mass).0
                                    / masses
                                        .iter()
                                        .filter(|&&other| other != mass)
                                        .map(|&other| (mass * mass - other * other) as f64)
                                        .product::<f64>()
                            })
                            .sum()
                    }
                };
                let expected = partial_fractions(&medium);
                // The odd moment vanishes at mu=0; its two single-pole moments
                // each have absolute bound 1/2, giving 1/3 after partial fractions.
                // For even moments a filled sea can cancel the contour, so keep
                // the vacuum contour as the comparison scale.
                let scale = if odd {
                    1.0 / 3.0
                } else {
                    expected.abs().max(partial_fractions(&vacuum).abs())
                };
                let actual = evaluator.evaluate_single(&[Complex::new(F(beta), F(0.0))]);
                assert!(
                    actual.im.0.abs() < 1.0e-13 && (actual.re.0 - expected).abs() < 1.0e-11 * scale,
                    "{mode:?}, {particle}, mu={mu}, masses={masses:?}, beta={beta}, odd={odd}, reversed={reversed}: signed CFF={actual}, partial fractions={expected}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn ordinary_terminal_sources_match_signed_contours() -> Result<()> {
        test_initialise()?;
        let tadpole: Graph = dot!(digraph ordinary_unit_tadpole {
                graph [projector="1"]
                edge [particle="scalar_1" num=1]
                node [num=1]
                incoming [style=invis]
                outgoing [style=invis]
                a -> a [id=0 lmb_id=0]
                incoming -> a [id=1]
                a -> outgoing [id=2]
            }, "scalars")?;
        let attached: Graph = dot!(digraph ordinary_attached_tadpole_bubble {
                graph [projector="1"]
                edge [particle="scalar_1" num=1]
                node [num=1]
                incoming [style=invis]
                outgoing [style=invis]
                a -> a [id=0 lmb_id=0]
                a -> b [id=1 lmb_id=1]
                a -> b [id=2 particle="scalar_2"]
                incoming -> a [id=3]
                a -> outgoing [id=4]
            }, "scalars")?;
        let mut failures = Vec::new();
        for (label, mut graph, energies) in [
            ("unit tadpole", tadpole, vec![2_i64]),
            (
                "attached tadpole and nonrepeated bubble",
                attached,
                vec![2, 3, 5],
            ),
        ] {
            let parsed = graph.to_three_d_parsed_graph()?;
            assert!(repeated_groups(&parsed).is_empty());
            let loop_count = graph.get_loop_number();
            assert_eq!(loop_count, if energies.len() == 1 { 1 } else { 2 });
            // For J = integral dq0/(2*pi*i), closing Below gives minus the
            // positive-pole residue. The unit numerator converges in each
            // energy: the tadpole has degree -2 and the bubble degree -4.
            let et = Atom::num(energies[0]);
            let mut contour = -Atom::one() / (Atom::num(2) * et);
            if energies.len() == 3 {
                let eb = Atom::num(energies[1]);
                let ec = Atom::num(energies[2]);
                let bubble: Atom = -(Atom::one()
                    / (Atom::num(2) * &eb * (eb.clone().pow(2) - ec.clone().pow(2)))
                    + Atom::one() / (Atom::num(2) * &ec * (ec.clone().pow(2) - eb.clone().pow(2))));
                contour *= bubble;
            }
            let contour = contour.together();
            for context in [
                three_dimensional_reps::CffGenerationContext::Standalone,
                three_dimensional_reps::CffGenerationContext::EmbeddedCffFactor,
            ] {
                let mut options = graph.denominator_only_cff_3d_expression_options();
                options.cff_generation_context = context;
                let raw = three_dimensional_reps::generate_3d_expression(&graph, &options)?;
                let raw_bridge = CutCFF::gamma_loop_prefactor_conversion(&raw).product(
                    CffGlobalPrefactorSign::from_exponent(
                        parsed.denominator_internal_edge_ids().len(),
                    ),
                );
                let mut raw_signed = raw
                    .expression
                    .orientations
                    .iter()
                    .fold(Atom::zero(), |sum, orientation| sum + orientation.to_atom())
                    .replace_multiple(raw.expression.surfaces.get_all_replacements(&[]))
                    * Atom::num(raw_bridge.factor());
                let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
                let production = graph.generate_3d_expression_for_integrand(
                    &[],
                    &canonization,
                    &options,
                    Some(&Atom::one()),
                )?;
                let cff = graph.cff_from_production_expression(
                    &production,
                    &CutSet::empty(graph.n_hedges()),
                    &OrientationPattern::default(),
                )?;
                let term_sum = cff
                    .terms
                    .values()
                    .flat_map(|term| &term.orientations)
                    .fold(Atom::zero(), |sum, term| sum + &term.expression)
                    * Atom::num(cff.production_prefactor_factor());
                let selector_sum = cff
                    .expression_with_selectors()
                    .iter()
                    .fold(Atom::zero(), |sum, (_, term)| sum + term)
                    .replace(function!(OrientationID::symbol(), W_.a_))
                    .with(Atom::one());
                assert!(
                    (selector_sum - &term_sum).together().is_zero(),
                    "production selector summation must not introduce an undocumented average"
                );
                let mut gamma_signed = term_sum
                    * (Atom::num(2) * Atom::var(GS.pi)).pow(3 * loop_count as i64)
                    / Atom::i().pow(loop_count as i64);
                for (edge, energy) in energies.iter().enumerate() {
                    raw_signed = raw_signed
                        .replace(three_dimensional_reps::symbols::ose_atom_from_index(
                            EdgeIndex(edge),
                        ))
                        .with(Atom::num(*energy));
                    gamma_signed = gamma_signed
                        .replace(GS.ose(EdgeIndex(edge)))
                        .with(Atom::num(*energy));
                }
                let raw_signed = raw_signed.together();
                let gamma_signed = gamma_signed.together();
                assert!(
                    (raw_signed.clone() - &gamma_signed).is_zero(),
                    "{label} {context:?}: raw bridge {raw_signed} differs from full GammaLoop bridge {gamma_signed}"
                );
                if !(gamma_signed.clone() - &contour).is_zero() {
                    failures.push(format!(
                        "{label} {context:?}: signed CFF={gamma_signed}, exact contour={contour}"
                    ));
                }
            }
        }
        assert!(
            failures.is_empty(),
            "ordinary terminal contour mismatches:\n{}",
            failures.join("\n")
        );
        Ok(())
    }
}
