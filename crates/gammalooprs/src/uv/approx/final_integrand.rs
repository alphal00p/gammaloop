use std::collections::BTreeMap;
use std::sync::Arc;

#[cfg(test)]
use crate::cff::CutCFFIndex;
use crate::debug_tags;
use crate::graph::Graph;
use crate::integrands::process::param_builder::FnMapEntry;
use crate::numerator::symbolica_ext::NumeratorAtomExt;
use crate::utils::{GS, W_};
use crate::uv::approx::ForestNodeLike;
use crate::uv::approx::direct_3d::{Direct3dCts, DirectResidueBranches};
use crate::uv::approx::integrated::IntegratedCts;
use crate::uv::approx::local_3d::{LOCAL_3D_MASS_SCOPE, Localizer};
use crate::uv::approx::projected_4d::Projected4dCts;
use crate::uv::marker::UvMarker;
use crate::uv::{Integrands, PrivateIndexOwner, UVgenerationSettings, UltravioletGraph};
use color_eyre::Result;
use gammaloop_tracing_filter::{LogMessage, debug_instrument};
use idenso::color::ColorSimplifySettings;
use idenso::tensor::{AlgebraContraction, AlgebraSettings, ContractSettings, SymbolicTensor};
#[cfg(test)]
use idenso::{CookMode, CookSettings};
use linnet::half_edge::subgraph::{Inclusion, SuBitGraph, SubSetLike, SubSetOps};
use spenso::shadowing::TensorCollectFilter;
use spenso::structure::IndexedStructure;
use symbolica::atom::{Atom, AtomCore, AtomView, Indeterminate};
use symbolica::evaluate::InliningPolicy;
use symbolica::id::Replacement;
use symbolica::{function, symbol};
use three_dimensional_reps::{CffGenerationContext, RepresentationMode};
#[cfg(test)]
#[path = "projected_assembly_certificate.rs"]
pub(super) mod projected_assembly_certificate;
#[cfg(test)]
use projected_assembly_certificate::{
    ProjectedAssemblyCertificate, ProjectedAssemblyEmission, ProjectedAssemblySkip,
    ProjectedAssemblySource, ProjectedLocalAssembly,
};
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(crate) struct FinalIntegrands {
    integrands: Integrands,
    representation: RepresentationMode,
}

impl FinalIntegrands {
    /// Iterate over finalized semantic expressions for diagnostics.
    #[cfg(test)]
    pub(crate) fn iter(&self) -> impl Iterator<Item = (CutCFFIndex, Atom)> {
        self.integrands
            .resolved()
            .expect("finalized diagnostic numerator definitions must resolve")
            .atoms
            .into_iter()
    }

    /// Apply a production scalar/momentum map, retaining each body's free indices
    /// and existing index identities. Momentum splitting reuses its input slot;
    /// scalar normalization and marker finishing allocate no dummy indices.
    pub(crate) fn map_expressions(
        &self,
        mut map: impl FnMut(&Atom) -> Result<Atom>,
    ) -> Result<Self> {
        Ok(Self {
            integrands: self
                .integrands
                .fallible_map(&mut map)?
                .map_numerators(|tensor| {
                    let mapped = map(tensor.expression())?;
                    debug_tags!(#uv, #final_integrand, #tensor, #trace;
                        stage = "final_integrand_tensor_map",
                        mapper = std::any::type_name_of_val(&map),
                        source_interface = ?tensor.structure(),
                        file.source = %tensor.expression().to_plain_string(),
                        file.mapped = %mapped.to_plain_string(),
                        "Mapped a retained final numerator with its established interface"
                    );
                    Ok(tensor.with_produced_expression(mapped)?)
                })?,
            representation: self.representation,
        })
    }

    pub(crate) fn zip_add(self, others: impl IntoIterator<Item = Self>) -> Result<Self> {
        let representation = self.representation;
        if representation == RepresentationMode::Cff {
            let others = others
                .into_iter()
                .map(|other| {
                    eyre::ensure!(
                        other.representation == representation,
                        "cannot sum final integrands from different representations"
                    );
                    Ok(other.integrands)
                })
                .collect::<Result<Vec<_>>>()?;
            return Ok(Self {
                integrands: self.integrands.zip_add(others)?,
                representation,
            });
        }

        // Independent LTD sources can have different Laurent orders at the
        // same selected physical poles. Missing coefficients are zero in this
        // final additive sum; source multiplication and CFF keep strict shapes.
        // Never merge different selected axes or duplicate numerator bodies.
        let mut axes = None;
        let mut terms = BTreeMap::<_, Vec<Atom>>::new();
        let mut numerators = Vec::new();
        let mut scalars = Vec::new();
        for source in std::iter::once(self).chain(others) {
            eyre::ensure!(
                source.representation == representation,
                "cannot sum final integrands from different representations"
            );
            numerators.extend(source.integrands.numerators);
            scalars.extend(source.integrands.scalars);
            for (index, atom) in source.integrands.atoms {
                let orders = [
                    index.left_threshold_order,
                    index.right_threshold_order,
                    index.lu_cut_order,
                ];
                eyre::ensure!(
                    orders.iter().flatten().all(|order| *order > 0),
                    "invalid zero residue order in {index:?}"
                );
                let selected_axes = orders.map(|order| order.is_some());
                eyre::ensure!(
                    *axes.get_or_insert(selected_axes) == selected_axes,
                    "cannot sum different selected residue axes at {index:?}"
                );
                terms.entry(index).or_default().push(atom);
            }
        }
        let integrands: Integrands = terms
            .into_iter()
            .map(|(index, terms)| (index, terms.into_iter().sum()))
            .collect();
        Ok(Self {
            integrands: integrands
                .with_numerators(numerators)?
                .with_scalar_definitions(scalars)?,
            representation,
        })
    }

    pub(crate) fn collect<const N: usize>(&self, filter: TensorCollectFilter<N>) -> Result<Self> {
        // Dispatch roots contain opaque calls whose tensor interfaces belong to
        // the retained definitions. Collect those typed bodies directly; do not
        // infer a scalar interface from an opaque call's syntax.
        Ok(Self {
            integrands: self
                .integrands
                .map_numerators(|tensor| Ok(tensor.collect(filter)?))?,
            representation: self.representation,
        })
    }

    /// Recover shared numerator factors after all selected forests are assembled.
    /// Denominator powers and function arguments stay opaque at this boundary.
    pub(crate) fn into_integrands(self) -> Integrands {
        self.integrands.map(|atom| atom.collect_compact_factors())
    }
}

pub(crate) struct FinalIntegrandBuilder<'a> {
    localizer: Localizer<'a>,
    marker: UvMarker,
    #[cfg(test)]
    assembly_certificate: Option<&'a std::sync::Mutex<ProjectedAssemblyCertificate>>,
}

impl<'a> FinalIntegrandBuilder<'a> {
    pub(crate) fn new(localizer: Localizer<'a>, settings: &UVgenerationSettings) -> Self {
        Self {
            localizer,
            marker: UvMarker::new(settings),
            #[cfg(test)]
            assembly_certificate: None,
        }
    }

    #[cfg(test)]
    pub(crate) fn with_projected_assembly_certificate(
        mut self,
        certificate: &'a std::sync::Mutex<ProjectedAssemblyCertificate>,
    ) -> Self {
        self.assembly_certificate = Some(certificate);
        self
    }

    #[debug_instrument(
        graph = %graph.log_display(),
        current = %current.log_display(),
    )]
    pub(crate) fn build_direct<S: ForestNodeLike>(
        &self,
        graph: &mut Graph,
        current: &S,
        local_terms: &Direct3dCts,
        integrated: &IntegratedCts,
    ) -> Result<FinalIntegrands> {
        let reduced = graph
            .full_filter()
            .subtract(current.subgraph())
            .subtract(&graph.initial_state_cut);
        let full_graph = graph.full_filter();

        let global_num = graph.global_numerator()?;
        debug_tags!(#generation, #profile, #uv, #graph, #summary;
            global_num = %global_num.expression().log_display(),
            "Computed global numerator"
        );

        // Resolve the cograph's color algebra before residue mapping repeats its
        // momentum numerator. The final pass still closes attached UV/projector
        // color indices that remain open at this boundary.
        let resnum = graph.numerator(&reduced, current.subgraph())?.state.expr;
        let resnum = resnum.simplify_algebra(&AlgebraSettings {
            color: Some(ColorSimplifySettings::default()),
            // Keep momentum and Dirac factors opaque until residue mapping.
            contract: AlgebraContraction::None,
            ..Default::default()
        })?;
        // Its color dummies are private to the cograph numerator.
        let resnum = PrivateIndexOwner::Numerator {
            reduced: &reduced,
            without: current.subgraph(),
        }
        .own(&resnum)?
        .multiply(global_num)?;
        debug_tags!(#generation, #profile, #uv, #numerator, #dump;
            stage = "final_cograph_numerator_ready",
            graph = %graph.name,
            numerator_bytes = resnum.expression().as_view().get_byte_size(),
            file.atom = %resnum.expression().to_canonical_string(),
            "Cograph numerator before residue mapping"
        );
        let localized_integrated = self
            .localizer
            .localize(&integrated.physical_finite_counterterm()?, graph, current)?
            .combine()?;
        let localized_integrated = DirectResidueBranches::from_transient(&localized_integrated)?
            .map(|atom| self.marker.prefix(&full_graph, current.subgraph(), atom));
        let localized_local = local_terms
            .branches()?
            .map(|atom| self.marker.prefix(&full_graph, current.subgraph(), atom));
        let final_branches = localized_integrated
            .zip_add(&localized_local)?
            .multiply_key_mapped(
                self.localizer.orientation,
                graph,
                &resnum,
                DirectResidueBranches::numerator_scope(),
            )?;

        // Normalize complete mapped branches before their orientation sum grows
        // the scalar coefficients seen by color collection. Keep each branch's
        // numerator and CFF factors intact throughout this linear operation.
        // The final copy also simplifies arithmetic across energy-call boundaries
        // (for example even powers), so expose scalar bodies before normalizing.
        let normalize = Self::final_normalizer(graph, &reduced);
        let normalize_scalar = Self::scalar_normalizer(graph, &reduced);
        let finalized = final_branches
            .resolved_scalars()?
            .fallible_map(|_, atom| {
                Ok(normalize_scalar(atom)
                    .replace(GS.m_uv_expansion)
                    .with(GS.m_uv_vacuum)
                    .replace(GS.dim_epsilon)
                    .with(0))
            })?
            .map_numerators(|entry| normalize(&entry.rhs))?;

        // `DirectResidueBranches` is the sparse, factorization-preserving
        // representation of sum_k sigma(k) I_k while the Taylor forest is
        // built. Materialize that opaque residue-map-key selector only at the
        // evaluator boundary, after every branch-owned numerator map has been
        // applied. An explicit sum simply replaces every sigma by one; physical
        // edge directions are separate sign metadata.
        Ok(FinalIntegrands {
            integrands: finalized
                .materialize(!self.localizer.orientation.explicit_orientation_sum_only)?,
            representation: self.localizer.orientation.cff_options()?.representation,
        })
    }

    #[debug_instrument(
        graph = %graph.log_display(),
        current = %current.log_display(),
    )]
    pub(crate) fn build_projected<S: ForestNodeLike>(
        &self,
        graph: &mut Graph,
        current: &S,
        local_terms: &Projected4dCts,
        integrated: &IntegratedCts,
    ) -> Result<FinalIntegrands> {
        if current.subgraph().is_empty() {
            return Err(eyre::eyre!(
                "the empty forest must own the complete production CFF, not projected local-4D coefficients"
            ));
        }

        let reduced = graph
            .full_filter()
            .subtract(current.subgraph())
            .subtract(&graph.initial_state_cut);
        let full_graph = graph.full_filter();

        let global_num = graph.global_numerator()?;
        debug_tags!(#generation, #profile, #uv, #graph, #summary;
            global_num = %global_num.expression().log_display(),
            "Computed global numerator"
        );
        let resnum = graph.numerator(&reduced, current.subgraph())?.state.expr;
        let resnum = resnum.simplify_algebra(&AlgebraSettings {
            color: Some(ColorSimplifySettings::default()),
            // Keep momentum and Dirac factors opaque until residue mapping.
            contract: AlgebraContraction::None,
            ..Default::default()
        })?;
        // Its color dummies are private to the cograph numerator.
        let resnum = PrivateIndexOwner::Numerator {
            reduced: &reduced,
            without: current.subgraph(),
        }
        .own(&resnum)?
        .multiply(global_num)?;
        let localizer = self.localizer.with_independent_source_sum();
        debug_tags!(#generation, #profile, #uv, #numerator, #dump;
            stage = "final_cograph_numerator_ready",
            graph = %graph.name,
            numerator_bytes = resnum.expression().as_view().get_byte_size(),
            file.atom = %resnum.expression().to_canonical_string(),
            "Cograph numerator before residue mapping"
        );
        // Only the projected local-4D route reaches this assembly boundary.
        // Its child Taylor coefficient deliberately omits the untouched
        // cograph; choose its outer CFF per independent sector here, converting
        // only the selected raw routing proposal into physical surfaces.
        let active_sectors = local_terms.sectors();
        #[cfg(test)]
        if let Some(certificate) = self.assembly_certificate {
            let mut certificate = certificate
                .lock()
                .map_err(|_| eyre::eyre!("projected assembly certificate was poisoned"))?;
            eyre::ensure!(
                certificate.emissions.is_empty()
                    && certificate.visited_families.is_empty()
                    && certificate.local_key_domains.is_empty()
                    && certificate.integrated_key_domain.is_empty()
                    && certificate.integrated_is_zero.is_none()
                    && certificate.skips.is_empty(),
                "each projected assembly certificate belongs to one actual builder call"
            );
            certificate.sector_count = active_sectors.len();
        }
        if active_sectors.is_empty() {
            return Err(eyre::eyre!(
                "factorized local term has no active UV sectors"
            ));
        }
        // Restore the production-tree denominators after the outer CFF
        // contracts its loop-energy dependence.  The exact DDx GL0 UV ray
        // verifies that this is the full production tree, including the
        // carrier shared with the factorized self-energy coefficient.
        let fourddenoms = GS.wrap_tree_denoms(graph.denominator(
            &graph.tree_edges.subtract(&graph.initial_state_cut),
            &graph.model,
            |_| -1,
        ));
        let allowed_zero: Integrands = localizer
            .cutset
            .residue_selector
            .generate_allowed_keys()
            .into_iter()
            .map(|index| (index, Atom::Zero))
            .collect();
        let active_edges = graph
            .iter_edges_of(&reduced)
            .filter_map(|(pair, edge, data)| {
                (pair.is_paired()
                    && !data.data.is_dummy
                    && !graph.tree_edges.includes(&graph[&edge].1))
                .then_some(edge)
            })
            .collect::<Vec<_>>();
        let mut selector_free: Option<Vec<Integrands>> = None;
        for sector in active_sectors {
            #[cfg(test)]
            let sector_ordinal = self.assembly_certificate.map_or(0, |_| {
                active_sectors
                    .iter()
                    .position(|candidate| std::ptr::eq(candidate, sector))
                    .expect("the actual sector belongs to this projected input")
            });
            if sector.is_zero() {
                #[cfg(test)]
                if let Some(certificate) = self.assembly_certificate {
                    certificate
                        .lock()
                        .map_err(|_| eyre::eyre!("projected assembly certificate was poisoned"))?
                        .skips
                        .push(ProjectedAssemblySkip::ZeroSector {
                            sector: sector_ordinal,
                        });
                }
                // A disabled integrated prefix can deliberately retain a
                // typed zero sector for later forest replay. Preserve all
                // allowed cut orders without asking the outer CFF to resolve
                // a map for an identically zero coefficient.
                selector_free.get_or_insert_with(Vec::new);
                continue;
            }
            // Keep each ordinary coefficient family visible to both physical
            // rank analysis and soft routing. Distinct scalar weights prevent
            // different residue samples from cancelling in this capacity
            // oracle; they never stand in for hidden energy dependence.
            let family = symbol!("gammalooprs::uv::numerator_family");
            let coefficient = symbol!("gammalooprs::uv::numerator_coefficient"; Scalar);
            if sector
                .factors()
                .any(|factor| factor.numerators().is_empty())
            {
                return Err(eyre::eyre!(
                    "nonzero projected coefficient has no shared numerator family"
                ));
            }
            if !sector.extra_factors.is_empty() {
                // Multi-factor disjoint wood sector: keep each connected UV
                // component's numerator family and scalar carrier separate while
                // planning one consistent outer soft-momentum route across all
                // factors and `resnum`.
                let mut per_factor_entries = Vec::with_capacity(sector.factor_count());
                let mut any_empty = false;
                for factor in sector.factors() {
                    let mut surviving = Vec::new();
                    for entry in factor.numerators() {
                        let weight_scope = DirectResidueBranches::numerator_scope().1;
                        let mut weights = BTreeMap::<Atom, Atom>::new();
                        let carrier =
                            factor.iter().try_fold(Atom::Zero, |sum, (index, root)| {
                                if *index != crate::cff::CutCFFIndex::new_all_none() {
                                    return Err(eyre::eyre!(
                                        "projected child coefficient has a production cut key"
                                    ));
                                }
                                let carrier = root.replace_map(|view, _, output| {
                                    if let AtomView::Fun(call) = view
                                        && call.get_symbol() == family
                                    {
                                        if call.get_nargs() > 0
                                            && call.get(0) == entry.tags[0].as_view()
                                        {
                                            let next = weights.len();
                                            **output = weights
                                                .entry(view.to_owned())
                                                .or_insert_with(|| {
                                                    coefficient.call_args([
                                                        weight_scope.clone(),
                                                        Atom::num(next),
                                                    ])
                                                })
                                                .clone();
                                        } else {
                                            **output = Atom::Zero;
                                        }
                                    }
                                });
                                Ok(sum + carrier)
                            })?;
                        if !carrier.is_zero() {
                            surviving.push((entry, carrier, weights));
                        }
                    }
                    if surviving.is_empty() {
                        any_empty = true;
                        break;
                    }
                    per_factor_entries.push(surviving);
                }
                if any_empty {
                    selector_free.get_or_insert_with(Vec::new);
                    continue;
                }
                let mut combos: Vec<Vec<usize>> = vec![Vec::new()];
                for entries in &per_factor_entries {
                    combos = combos
                        .into_iter()
                        .flat_map(|prefix| {
                            (0..entries.len()).map(move |idx| {
                                let mut next = prefix.clone();
                                next.push(idx);
                                next
                            })
                        })
                        .collect();
                }
                let factor_count = per_factor_entries.len();
                for combo in combos {
                    let mut routing_inputs = Vec::with_capacity(2 * factor_count + 1);
                    for (factor_idx, &entry_idx) in combo.iter().enumerate() {
                        routing_inputs.push(
                            per_factor_entries[factor_idx][entry_idx]
                                .0
                                .rhs
                                .expression()
                                .clone(),
                        );
                    }
                    routing_inputs.push(resnum.expression().clone());
                    for (factor_idx, &entry_idx) in combo.iter().enumerate() {
                        routing_inputs.push(per_factor_entries[factor_idx][entry_idx].1.clone());
                    }
                    let (mut routed, localized) = localizer
                        .projected_cff_from_soft_momentum_proposals(
                            graph,
                            current.subgraph(),
                            &routing_inputs,
                            active_edges.iter().copied(),
                            CffGenerationContext::EmbeddedCffFactor,
                        )?;
                    let mut routed_carriers = routed.split_off(factor_count + 1);
                    let routed_resnum = resnum.with_produced_expression(
                        routed.pop().expect("routing retains the cograph numerator"),
                    )?;
                    let mut routed_entries = Vec::with_capacity(factor_count);
                    for (factor_idx, (&entry_idx, expr)) in
                        combo.iter().zip(routed.into_iter()).enumerate()
                    {
                        let entry = per_factor_entries[factor_idx][entry_idx].0;
                        routed_entries.push(entry.rhs.with_produced_expression(expr)?);
                    }
                    if localized.iter_orientations().next().is_none() {
                        selector_free.get_or_insert_with(Vec::new);
                        continue;
                    }
                    let localized = DirectResidueBranches::from_transient(
                        &localized.map(|atom| atom * &fourddenoms),
                    )?;
                    let mut prepared_factors = Vec::with_capacity(factor_count);
                    for (factor_idx, (&entry_idx, routed_entry)) in
                        combo.iter().zip(routed_entries.iter()).enumerate()
                    {
                        let entry = per_factor_entries[factor_idx][entry_idx].0;
                        let scope = DirectResidueBranches::numerator_scope();
                        let (rhs, outer_parameters, rows) = localized.prepare_numerator(
                            localizer.orientation,
                            graph,
                            routed_entry,
                            scope.0,
                        )?;
                        let child_parameters = entry
                            .args
                            .iter()
                            .cloned()
                            .map(Atom::from)
                            .collect::<Vec<_>>();
                        let parameters = child_parameters
                            .iter()
                            .cloned()
                            .chain(outer_parameters.iter().cloned())
                            .collect::<Vec<_>>();
                        let prepared = Arc::new(FnMapEntry {
                            lhs: family.call_args(
                                std::iter::once(scope.1.clone()).chain(parameters.iter().cloned()),
                            ),
                            rhs,
                            args: parameters
                                .iter()
                                .cloned()
                                .map(Indeterminate::try_from)
                                .collect::<std::result::Result<Vec<_>, _>>()
                                .map_err(|error| eyre::eyre!(error))?,
                            tags: vec![scope.1],
                            inlining: entry.inlining,
                            is_alias: entry.is_alias,
                        });
                        prepared_factors.push((prepared, parameters, rows));
                    }
                    let prepared_resnum = if routed_resnum.is_scalar()
                        && matches!(routed_resnum.expression().as_view(), AtomView::Num(_))
                    {
                        None
                    } else {
                        let resnum_scope = DirectResidueBranches::numerator_scope();
                        let (resnum_rhs, resnum_parameters, resnum_rows) = localized
                            .prepare_numerator(
                                localizer.orientation,
                                graph,
                                &routed_resnum,
                                resnum_scope.0,
                            )?;
                        let resnum_entry = Arc::new(FnMapEntry {
                            lhs: family.call_args(
                                std::iter::once(resnum_scope.1.clone())
                                    .chain(resnum_parameters.iter().cloned()),
                            ),
                            rhs: resnum_rhs,
                            args: resnum_parameters
                                .iter()
                                .cloned()
                                .map(Indeterminate::try_from)
                                .collect::<std::result::Result<Vec<_>, _>>()
                                .map_err(|error| eyre::eyre!(error))?,
                            tags: vec![resnum_scope.1],
                            inlining: InliningPolicy::Always,
                            is_alias: false,
                        });
                        Some((resnum_entry, resnum_parameters, resnum_rows))
                    };
                    for (row_index, (key, integrands)) in localized.iter_keys().enumerate() {
                        let mut mapped_product = Atom::one();
                        for (factor_idx, &entry_idx) in combo.iter().enumerate() {
                            let (entry, _, weights) = &per_factor_entries[factor_idx][entry_idx];
                            let (prepared, parameters, rows) = &prepared_factors[factor_idx];
                            let (row_key, outer_arguments) = &rows[row_index];
                            eyre::ensure!(*key == *row_key, "prepared outer residue order changed");
                            let replacements = weights
                                .iter()
                                .map(|(call, weight)| {
                                    let AtomView::Fun(call) = call.as_view() else {
                                        unreachable!()
                                    };
                                    let arguments = call
                                        .iter()
                                        .skip(entry.tags.len())
                                        .map(|argument| argument.to_owned())
                                        .chain(outer_arguments.iter().cloned());
                                    let call = prepared.lhs.replace_multiple(
                                        parameters.iter().zip(arguments).map(
                                            |(parameter, value)| {
                                                Replacement::new(parameter.to_pattern(), value)
                                            },
                                        ),
                                    );
                                    Replacement::new(weight.to_pattern(), call)
                                })
                                .collect::<Vec<_>>();
                            let mapped_carrier = key
                                .map_numerator(
                                    localizer.orientation,
                                    graph,
                                    &routed_carriers[factor_idx],
                                )?
                                .replace_multiple(replacements);
                            mapped_product *= mapped_carrier;
                        }
                        let resnum_factor = match &prepared_resnum {
                            Some((resnum_entry, resnum_parameters, resnum_rows)) => {
                                let (resnum_row_key, resnum_args) = &resnum_rows[row_index];
                                eyre::ensure!(
                                    *key == *resnum_row_key,
                                    "prepared cograph outer residue order changed"
                                );
                                resnum_entry.lhs.replace_multiple(
                                    resnum_parameters.iter().zip(resnum_args.iter()).map(
                                        |(parameter, value)| {
                                            Replacement::new(parameter.to_pattern(), value.clone())
                                        },
                                    ),
                                )
                            }
                            None => routed_resnum.expression().clone(),
                        };
                        let mapped = integrands
                            .map(|atom| {
                                self.marker.prefix(
                                    &full_graph,
                                    current.subgraph(),
                                    &(atom
                                        * &mapped_product
                                        * &resnum_factor
                                        * &sector.frozen_factor),
                                )
                            })
                            .with_numerators(
                                integrands
                                    .numerators()
                                    .iter()
                                    .cloned()
                                    .chain(
                                        prepared_factors
                                            .iter()
                                            .map(|(prepared, _, _)| Arc::clone(prepared)),
                                    )
                                    .chain(
                                        prepared_resnum
                                            .as_ref()
                                            .map(|(resnum_entry, _, _)| Arc::clone(resnum_entry)),
                                    ),
                            )?;
                        selector_free.get_or_insert_with(Vec::new).push(mapped);
                    }
                    // Ensure `routed_carriers` is consumed without unused-mut warnings.
                    routed_carriers.clear();
                }
                continue;
            }
            for entry in sector.coefficient.numerators() {
                #[cfg(test)]
                if let Some(certificate) = self.assembly_certificate {
                    certificate
                        .lock()
                        .map_err(|_| eyre::eyre!("projected assembly certificate was poisoned"))?
                        .visited_families
                        .push((sector_ordinal, Arc::clone(entry)));
                }
                let weight_scope = DirectResidueBranches::numerator_scope().1;
                let mut weights = BTreeMap::<Atom, Atom>::new();
                let carrier =
                    sector
                        .coefficient
                        .iter()
                        .try_fold(Atom::Zero, |sum, (index, root)| {
                            if *index != crate::cff::CutCFFIndex::new_all_none() {
                                return Err(eyre::eyre!(
                                    "projected child coefficient has a production cut key"
                                ));
                            }
                            let carrier = root.replace_map(|view, _, output| {
                                if let AtomView::Fun(call) = view
                                    && call.get_symbol() == family
                                {
                                    if call.get_nargs() > 0
                                        && call.get(0) == entry.tags[0].as_view()
                                    {
                                        let next = weights.len();
                                        **output = weights
                                            .entry(view.to_owned())
                                            .or_insert_with(|| {
                                                coefficient.call_args([
                                                    weight_scope.clone(),
                                                    Atom::num(next),
                                                ])
                                            })
                                            .clone();
                                    } else {
                                        **output = Atom::Zero;
                                    }
                                }
                            });
                            Ok(sum + carrier)
                        })?;
                if carrier.is_zero() {
                    #[cfg(test)]
                    if let Some(certificate) = self.assembly_certificate {
                        certificate
                            .lock()
                            .map_err(|_| {
                                eyre::eyre!("projected assembly certificate was poisoned")
                            })?
                            .skips
                            .push(ProjectedAssemblySkip::ZeroCarrier {
                                sector: sector_ordinal,
                                child: entry.lhs.clone(),
                            });
                    }
                    continue;
                }
                // Plan one occurrence-local route for the child body, cograph
                // numerator, and scalar carrier without fusing the two open-index
                // tensor families into a single body.
                let (mut factors, localized) = localizer
                    .projected_cff_from_soft_momentum_proposals(
                        graph,
                        current.subgraph(),
                        &[
                            entry.rhs.expression().clone(),
                            resnum.expression().clone(),
                            carrier,
                        ],
                        active_edges.iter().copied(),
                        CffGenerationContext::EmbeddedCffFactor,
                    )?;
                let carrier = factors.pop().expect("routing retains the scalar carrier");
                let routed_resnum = resnum.with_produced_expression(
                    factors
                        .pop()
                        .expect("routing retains the cograph numerator"),
                )?;
                let routed_entry = entry.rhs.with_produced_expression(
                    factors.pop().expect("routing retains the child numerator"),
                )?;
                // A selected cut can exclude every outer source row even
                // when the child coefficient is nonzero. Its contribution
                // keeps the allowed cut zeros without inventing a residue map.
                if localized.iter_orientations().next().is_none() {
                    #[cfg(test)]
                    if let Some(certificate) = self.assembly_certificate {
                        certificate
                            .lock()
                            .map_err(|_| {
                                eyre::eyre!("projected assembly certificate was poisoned")
                            })?
                            .skips
                            .push(ProjectedAssemblySkip::EmptyOuter {
                                sector: sector_ordinal,
                                child: entry.lhs.clone(),
                            });
                    }
                    selector_free.get_or_insert_with(Vec::new);
                    continue;
                }
                let localized = DirectResidueBranches::from_transient(
                    &localized.map(|atom| atom * &fourddenoms),
                )?;
                #[cfg(test)]
                if let Some(certificate) = self.assembly_certificate {
                    certificate
                        .lock()
                        .map_err(|_| eyre::eyre!("projected assembly certificate was poisoned"))?
                        .local_key_domains
                        .push((
                            sector_ordinal,
                            entry.lhs.clone(),
                            localized.iter_keys().map(|(key, _)| key.clone()).collect(),
                        ));
                }
                let scope = DirectResidueBranches::numerator_scope();
                let (rhs, outer_parameters, rows) = localized.prepare_numerator(
                    localizer.orientation,
                    graph,
                    &routed_entry,
                    scope.0,
                )?;
                let child_parameters = entry
                    .args
                    .iter()
                    .cloned()
                    .map(Atom::from)
                    .collect::<Vec<_>>();
                let parameters = child_parameters
                    .iter()
                    .cloned()
                    .chain(outer_parameters.iter().cloned())
                    .collect::<Vec<_>>();
                let prepared = Arc::new(FnMapEntry {
                    lhs: family.call_args(
                        std::iter::once(scope.1.clone()).chain(parameters.iter().cloned()),
                    ),
                    rhs,
                    args: parameters
                        .iter()
                        .cloned()
                        .map(Indeterminate::try_from)
                        .collect::<std::result::Result<Vec<_>, _>>()
                        .map_err(|error| eyre::eyre!(error))?,
                    tags: vec![scope.1],
                    inlining: entry.inlining,
                    is_alias: entry.is_alias,
                });
                let prepared_resnum = if routed_resnum.is_scalar()
                    && matches!(routed_resnum.expression().as_view(), AtomView::Num(_))
                {
                    None
                } else {
                    let resnum_scope = DirectResidueBranches::numerator_scope();
                    let (resnum_rhs, resnum_parameters, resnum_rows) = localized
                        .prepare_numerator(
                            localizer.orientation,
                            graph,
                            &routed_resnum,
                            resnum_scope.0,
                        )?;
                    let resnum_entry = Arc::new(FnMapEntry {
                        lhs: family.call_args(
                            std::iter::once(resnum_scope.1.clone())
                                .chain(resnum_parameters.iter().cloned()),
                        ),
                        rhs: resnum_rhs,
                        args: resnum_parameters
                            .iter()
                            .cloned()
                            .map(Indeterminate::try_from)
                            .collect::<std::result::Result<Vec<_>, _>>()
                            .map_err(|error| eyre::eyre!(error))?,
                        tags: vec![resnum_scope.1],
                        inlining: InliningPolicy::Always,
                        is_alias: false,
                    });
                    Some((resnum_entry, resnum_parameters, resnum_rows))
                };
                // A child's arguments can depend on the entire graph. Bind the
                // cograph body, child body and carrier with this same outer key
                // before summing anything; no selector is materialized here.
                for (row_index, ((key, integrands), (row_key, outer_arguments))) in
                    localized.iter_keys().zip(rows).enumerate()
                {
                    eyre::ensure!(*key == row_key, "prepared outer residue order changed");
                    #[cfg(test)]
                    let mut prepared_calls = self.assembly_certificate.map(|_| BTreeMap::new());
                    let replacements = weights
                        .iter()
                        .map(|(call, weight)| {
                            let AtomView::Fun(call) = call.as_view() else {
                                unreachable!()
                            };
                            let arguments = call
                                .iter()
                                .skip(entry.tags.len())
                                .map(|argument| argument.to_owned())
                                .chain(outer_arguments.iter().cloned());
                            let call = prepared.lhs.replace_multiple(
                                parameters.iter().zip(arguments).map(|(parameter, value)| {
                                    Replacement::new(parameter.to_pattern(), value)
                                }),
                            );
                            #[cfg(test)]
                            if let Some(calls) = &mut prepared_calls {
                                calls.insert(weight.clone(), call.clone());
                            }
                            Replacement::new(weight.to_pattern(), call)
                        })
                        .collect::<Vec<_>>();
                    let mapped_carrier = key
                        .map_numerator(localizer.orientation, graph, &carrier)?
                        .replace_multiple(replacements);
                    let (resnum_factor, resnum_outer_arguments) = match &prepared_resnum {
                        Some((resnum_entry, resnum_parameters, resnum_rows)) => {
                            let (resnum_row_key, resnum_args) = &resnum_rows[row_index];
                            eyre::ensure!(
                                *key == *resnum_row_key,
                                "prepared cograph outer residue order changed"
                            );
                            let call = resnum_entry.lhs.replace_multiple(
                                resnum_parameters.iter().zip(resnum_args.iter()).map(
                                    |(parameter, value)| {
                                        Replacement::new(parameter.to_pattern(), value.clone())
                                    },
                                ),
                            );
                            (call, resnum_args.clone())
                        }
                        None => (routed_resnum.expression().clone(), Vec::new()),
                    };
                    #[cfg(not(test))]
                    let _ = resnum_outer_arguments;
                    let mapped = integrands
                        .map(|atom| {
                            self.marker.prefix(
                                &full_graph,
                                current.subgraph(),
                                &(atom * &mapped_carrier * &resnum_factor * &sector.frozen_factor),
                            )
                        })
                        .with_numerators(
                            integrands
                                .numerators()
                                .iter()
                                .cloned()
                                .chain(std::iter::once(Arc::clone(&prepared)))
                                .chain(
                                    prepared_resnum
                                        .as_ref()
                                        .map(|(resnum_entry, _, _)| Arc::clone(resnum_entry)),
                                ),
                        )?;
                    #[cfg(test)]
                    if let Some(certificate) = self.assembly_certificate {
                        certificate
                            .lock()
                            .map_err(|_| {
                                eyre::eyre!("projected assembly certificate was poisoned")
                            })?
                            .emissions
                            .push(ProjectedAssemblyEmission {
                                source: ProjectedAssemblySource::Local(Box::new(
                                    ProjectedLocalAssembly {
                                        sector: sector_ordinal,
                                        child: Arc::clone(entry),
                                        prepared: Arc::clone(&prepared),
                                        prepared_resnum: prepared_resnum
                                            .as_ref()
                                            .map(|(resnum_entry, _, _)| Arc::clone(resnum_entry)),
                                        routed_entry: routed_entry.clone(),
                                        routed_resnum: routed_resnum.clone(),
                                        routed_carrier: carrier.clone(),
                                        call_weights: weights.clone(),
                                        prepared_calls: prepared_calls.expect(
                                            "an enabled certificate retains actual prepared calls",
                                        ),
                                        outer_arguments,
                                        resnum_outer_arguments,
                                        resnum_factor,
                                        frozen_factor: sector.frozen_factor.clone(),
                                        outer: integrands.clone(),
                                        mapped_carrier,
                                    },
                                )),
                                key: key.clone(),
                                tree_factor: fourddenoms.clone(),
                                mapped: mapped.clone(),
                            });
                    }
                    selector_free.get_or_insert_with(Vec::new).push(mapped);
                }
            }
        }

        // The integrated addback is shared with the direct route. Its localizer
        // hosts the independent cograph sum in both routes, retaining every
        // source map even when no compatible physical-prefix host survives.
        let physical_finite = integrated.physical_finite_counterterm()?;
        #[cfg(test)]
        if let Some(certificate) = self.assembly_certificate {
            certificate
                .lock()
                .map_err(|_| eyre::eyre!("projected assembly certificate was poisoned"))?
                .integrated_is_zero = Some(physical_finite.is_zero());
        }
        let localized_integrated = self.localizer.localize(&physical_finite, graph, current)?;
        #[cfg(test)]
        let frozen_integrands = self
            .assembly_certificate
            .map(|_| localized_integrated.frozen_integrands.clone());
        let localized_integrated = localized_integrated.combine()?;
        // An empty integrated zero contributes no source map. The typed local
        // zero above already retains the allowed cut shape; do not invent an
        // energy map merely to pass it through the nonempty branch owner.
        if localized_integrated.iter_orientations().next().is_some() {
            let localized_integrated =
                DirectResidueBranches::from_transient(&localized_integrated)?
                    .multiply_key_mapped(
                        self.localizer.orientation,
                        graph,
                        &resnum,
                        DirectResidueBranches::numerator_scope(),
                    )?
                    .map(|atom| self.marker.prefix(&full_graph, current.subgraph(), atom));
            #[cfg(test)]
            if let Some(certificate) = self.assembly_certificate {
                certificate
                    .lock()
                    .map_err(|_| eyre::eyre!("projected assembly certificate was poisoned"))?
                    .integrated_key_domain = localized_integrated
                    .iter_keys()
                    .map(|(key, _)| key.clone())
                    .collect();
            }
            // Both legitimate projected maps have now consumed every still-unmapped
            // numerator factor. Production hosts are mapping metadata only in this
            // lane: sum them explicitly without ever materializing a selector or
            // traversing another numerator map.
            for (_key, integrands) in localized_integrated.iter_keys() {
                #[cfg(test)]
                if let Some(certificate) = self.assembly_certificate {
                    certificate
                        .lock()
                        .map_err(|_| eyre::eyre!("projected assembly certificate was poisoned"))?
                        .emissions
                        .push(ProjectedAssemblyEmission {
                            source: ProjectedAssemblySource::Integrated {
                                frozen_integrands: frozen_integrands
                                    .as_ref()
                                    .expect(
                                        "an enabled certificate retains its actual frozen kernel",
                                    )
                                    .clone(),
                            },
                            key: _key.clone(),
                            tree_factor: fourddenoms.clone(),
                            mapped: integrands.clone(),
                        });
                }
                selector_free
                    .get_or_insert_with(Vec::new)
                    .push(integrands.clone());
            }
        } else {
            #[cfg(test)]
            if let Some(certificate) = self.assembly_certificate {
                certificate
                    .lock()
                    .map_err(|_| eyre::eyre!("projected assembly certificate was poisoned"))?
                    .skips
                    .push(ProjectedAssemblySkip::EmptyIntegrated);
            }
        }
        let selector_free = selector_free.ok_or_else(|| {
            eyre::eyre!("final 3D UV integrand contains no production energy maps")
        })?;
        let representation = localizer.orientation.cff_options()?.representation;
        let summed = FinalIntegrands {
            integrands: allowed_zero,
            representation,
        }
        .zip_add(selector_free.into_iter().map(|integrands| FinalIntegrands {
            integrands,
            representation,
        }))?;
        Self::simplify_final(graph, &reduced, summed.integrands, representation)
    }

    fn simplify_final(
        graph: &Graph,
        reduced: &SuBitGraph,
        integrands: Integrands,
        representation: RepresentationMode,
    ) -> Result<FinalIntegrands> {
        let normalize = Self::final_normalizer(graph, reduced);
        let normalize_scalar = Self::scalar_normalizer(graph, reduced);
        Ok(FinalIntegrands {
            integrands: integrands
                .resolved_scalars()?
                .fallible_map(|atom| {
                    Ok(normalize_scalar(atom)
                        .replace(GS.m_uv_expansion)
                        .with(GS.m_uv_vacuum)
                        .replace(GS.dim_epsilon)
                        .with(0))
                })?
                .map_numerators(normalize)?,
            representation,
        })
    }

    /// Scalar kinematic substitutions act on dispatch coefficients and typed
    /// bodies alike. They do not claim a tensor interface for opaque family calls.
    pub(super) fn scalar_normalizer(graph: &Graph, reduced: &SuBitGraph) -> impl Fn(&Atom) -> Atom {
        let energy_replacements = graph
            .as_ref()
            .iter_edges_of(reduced)
            .filter(|(pair, _, _)| pair.is_paired())
            .map(|(_, edge_id, _)| {
                let edge_id = usize::from(edge_id) as i64;
                Replacement::new(function!(GS.energy, edge_id), function!(GS.ose, edge_id))
            })
            .collect::<Vec<_>>();
        move |atom| {
            let atom = atom
                .replace(function!(*LOCAL_3D_MASS_SCOPE, W_.a_))
                .with(Atom::one())
                .replace_multiple(&energy_replacements)
                .replace(function!(GS.ose, W_.mass_, W_.prop_))
                .with(W_.prop_)
                // The source local_3d atom still owns its component labels for
                // outer Taylor operations. This separate final evaluator copy
                // identifies equal physical energies independently of owner.
                .replace(function!(GS.on_shell_energy, W_.a_, W_.prop_))
                .with(function!(GS.on_shell_energy, 0, W_.prop_))
                .replace_map(|view, _, out| {
                    if let AtomView::Pow(power) = view {
                        let (base, exponent) = power.get_base_exp();
                        if let AtomView::Fun(energy) = base
                            && energy.get_symbol() == GS.on_shell_energy
                            && energy.get_nargs() == 2
                            && let Ok(exponent) = i64::try_from(exponent)
                            && exponent % 2 == 0
                        {
                            let squared = energy.get(1);
                            **out = squared.pow(exponent / 2);
                        }
                    }
                });
            atom.replace(GS.dim).with(4)
        }
    }

    /// Normalize a mapped tensor without splitting its numerator factors.
    pub(super) fn final_normalizer(
        graph: &Graph,
        reduced: &SuBitGraph,
    ) -> impl Fn(&SymbolicTensor<IndexedStructure>) -> Result<SymbolicTensor<IndexedStructure>>
    {
        let normalize_scalar = Self::scalar_normalizer(graph, reduced);
        move |tensor| {
            // Map representation metadata and logical ports together, including
            // encoded dimensions and ports carried only by a zero. The remaining
            // scalar rewrite must preserve that established logical interface.
            let tensor = tensor
                .map_representation_dimensions(|_, dimension| dimension.replace(GS.dim).with(4))?;
            let tensor = tensor.with_produced_expression(normalize_scalar(tensor.expression()))?;
            debug_tags!(#generation, #profile, #uv, #numerator, #dump;
                stage = "final_integrand_before_color",
                graph = %graph.name,
                numerator_bytes = tensor.expression().as_view().get_byte_size(),
                file.atom = %tensor.expression().to_canonical_string(),
                "Mapped factorized integrand before final color simplification"
            );
            let reduced = tensor
                .simplify_algebra(&AlgebraSettings {
                    color: Some(ColorSimplifySettings::default().with_cof_dimension_invariants()),
                    contract: AlgebraContraction::None,
                    ..Default::default()
                })?
                .contract(ContractSettings {
                    collect_chains: false,
                    collect_traces: false,
                    expand: false,
                    ..Default::default()
                })?
                .expand_dots()?;

            // Exact production branches have already mapped every owned
            // numerator fragment. The former coarse export sign replacement
            // has no role here and must not remap these factors a second time.
            let reduced = reduced.map_representation_dimensions(|_, dimension| {
                dimension.replace(GS.dim_epsilon).with(0)
            })?;
            Ok(reduced.with_produced_expression(
                reduced
                    .expression()
                    .replace(GS.m_uv_expansion)
                    .with(GS.m_uv_vacuum)
                    .replace(GS.dim_epsilon)
                    .with(0),
            )?)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cff::esurface::RaisedEsurfaceGroup;
    use crate::cff::expression::OrientationID;
    use crate::dot;
    use crate::graph::cuts::CutSet;
    use crate::initialisation::test_initialise;
    use crate::settings::global::OrientationPattern;
    use crate::uv::approx::local_4d::{Full4dCts, Local4dCts, uv_limit};
    use crate::uv::approx::projected_4d::{Projected4dApproximation, Projected4dSector};
    use crate::uv::approx::{OrientationProjection, Rooted, UVCtx};
    use crate::uv::hedge_poset::OwnedForestNode;
    use crate::uv::{ApproximationType, Spinney};
    use idenso::representations::{ColorAdjoint, ColorFundamental, ColorSextet};
    use linnet::half_edge::involution::EdgeIndex;
    use linnet::half_edge::subgraph::InternalSubGraph;
    use spenso::network::tags::SPENSO_TAG;
    use spenso::structure::representation::{Minkowski, RepName};
    use symbolica::{parse, symbol};

    #[test]
    fn final_color_collection_preserves_native_open_ports_and_dispatch_roots() -> Result<()> {
        test_initialise()?;
        let raw = parse!(
            "1/3*gammalooprs::u(0,spenso::bis(4,gammalooprs::hedge(0,1)))*gammalooprs::ubar(1,spenso::bis(4,gammalooprs::hedge(1,1)))*spenso::g(spenso::cof(3,gammalooprs::hedge(1,1)),spenso::dind(spenso::cof(3,gammalooprs::hedge(0,1))))"
        );
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let native = cooking.try_cook(raw.as_view())?;
        assert_eq!(native, raw);
        let tensor = SymbolicTensor::infer_indexed(native.clone())?;
        assert_eq!(tensor.rank(), 4);
        let tag = Atom::var(symbol!("final_color_collection_scope"));
        let lhs = symbol!("gammalooprs::uv::numerator_family").call_args([tag.clone()]);
        let entry = Arc::new(FnMapEntry {
            lhs: lhs.clone(),
            rhs: tensor.clone(),
            args: Vec::new(),
            tags: vec![tag],
            inlining: symbolica::evaluate::InliningPolicy::Always,
            is_alias: false,
        });
        let source = FinalIntegrands {
            integrands: Integrands::from_iter([(
                CutCFFIndex::new_all_none(),
                OrientationID(3).atom() * lhs,
            )])
            .with_numerators([entry])?,
            representation: RepresentationMode::Cff,
        };
        let collected = source.collect(TensorCollectFilter::Reps([
            ColorAdjoint {}.into(),
            ColorFundamental {}.into(),
            ColorSextet {}.into(),
        ]))?;
        assert_eq!(
            collected.integrands.iter().collect::<Vec<_>>(),
            source.integrands.iter().collect::<Vec<_>>(),
        );
        assert_eq!(collected.integrands.numerators().len(), 1);
        let retained = &collected.integrands.numerators()[0].rhs;
        assert_eq!(retained.structure(), tensor.structure());
        assert_eq!(retained.expression(), &native);
        assert_eq!(cooking.uncook(retained.expression().as_view()), raw);
        Ok(())
    }

    #[test]
    fn final_normalization_preserves_logical_axes_and_specializes_encoded_zero_dimensions()
    -> Result<()> {
        use spenso::structure::slot::IsAbstractSlot;

        test_initialise()?;
        let graph: Graph = dot!(digraph final_dimension_ports {
            graph [projector=1]
            edge [num=1 mass=1];
            node [num=1];
            a -> b [particle=H id=0 lmb_id=0];
            a -> b [particle=H id=1];
        })?;
        let reduced = graph.full_filter();
        let normalize = FinalIntegrandBuilder::final_normalizer(&graph, &reduced);
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let tensor_head = spenso::tensor_symbol!("final_dimension_test::matrix");
        let spectator = parse!("(final_dimension_test::a+final_dimension_test::b)^3");
        for (dimension, physical_dimension) in [
            (Atom::var(GS.dim), 4),
            (Atom::var(GS.dim) + 2, 6),
            (
                Atom::var(GS.dim) - Atom::num(2) * Atom::var(GS.dim_epsilon),
                4,
            ),
        ] {
            let raw = (&Atom::var(GS.dim) + Atom::var(GS.dim_epsilon))
                * &spectator
                * function!(
                    tensor_head,
                    Minkowski {}.to_symbolic([dimension.clone(), Atom::num(7)]),
                    Minkowski {}.to_symbolic([dimension.clone(), Atom::num(11)])
                );
            let admitted = SymbolicTensor::infer_indexed(cooking.try_cook(raw.as_view())?)?;
            let physical_slots = admitted.structure().logical_slots();
            if dimension != Atom::var(GS.dim) {
                let encoded = physical_slots[0].dim().to_symbolic().get_symbol().unwrap();
                assert_eq!(
                    CookSettings::dimension_payload(encoded),
                    Some(dimension.clone())
                );
            }
            let source = SymbolicTensor::from_indexed_parts(
                admitted.expression().clone(),
                IndexedStructure::from_iter(physical_slots.into_iter().rev()),
            )?;
            let expected = SymbolicTensor::infer_indexed(
                Atom::num(4)
                    * &spectator
                    * function!(
                        tensor_head,
                        Minkowski {}.to_symbolic([Atom::num(physical_dimension), Atom::num(7)]),
                        Minkowski {}.to_symbolic([Atom::num(physical_dimension), Atom::num(11)])
                    ),
            )?;
            let expected_slots = expected
                .structure()
                .logical_slots()
                .into_iter()
                .rev()
                .collect::<Vec<_>>();
            assert_ne!(
                source.structure().logical_slots()[0].aind,
                admitted.structure().logical_slots()[0].aind,
                "the source's declared axes deliberately reverse its payload order"
            );
            let before = source.clone();
            for input in [&source, &source.with_checked_expression(Atom::Zero)?] {
                let output = normalize(input)?;
                assert_eq!(output.rank(), 2);
                assert_eq!(
                    output.structure().logical_slots(),
                    expected_slots,
                    "dimension={dimension}, zero={}",
                    input.is_zero()
                );
                assert_eq!(output.is_zero(), input.is_zero());
                if !input.is_zero() {
                    assert_eq!(output.expression(), expected.expression());
                    assert!(output.expression().contains(&spectator));
                }
            }
            assert_eq!(
                source, before,
                "finalization must leave the Taylor source unchanged"
            );
        }
        Ok(())
    }

    #[test]
    fn final_energy_copy_coalesces_owners_and_even_powers_after_taylor() -> Result<()> {
        test_initialise()?;
        let graph: Graph = dot!(digraph final_energy { graph [projector=1]
            edge [num=1 mass=1];
            node [num=1];
            a -> b [particle=H id=0 lmb_id=0];
            a -> b [particle=H id=1];
        })?;
        let reduced = graph.full_filter();
        let normalize_tensor = FinalIntegrandBuilder::final_normalizer(&graph, &reduced);
        let normalize = |atom: &Atom| -> Result<Atom> {
            let source = crate::numerator::AppliedFeynmanRule::new(atom.clone())?;
            let result =
                crate::numerator::AppliedFeynmanRule::from_tensor(normalize_tensor(&source.expr)?);
            Ok(crate::numerator::GetSingleAtom::get_single_atom(&result)?)
        };
        let mass_squared = Atom::var(symbol!("final_energy_test::mass")).pow(2);
        let momentum = Atom::var(symbol!("final_energy_test::momentum"));
        let squared = &mass_squared + momentum.pow(2);
        let first = function!(GS.on_shell_energy, 3, &squared);
        let second = function!(GS.on_shell_energy, 7, &squared);
        // The Taylor-side collector must not erase the component boundary.
        assert_eq!(first.collect_compact_factors(), first);
        for source in [
            &first - second,
            first.pow(2) - &squared,
            first.pow(-2) - squared.pow(-1),
        ] {
            assert!(!source.is_zero());
            let normalized = normalize(&source)?;
            // Resolve only numeric signs in this scalar oracle: P - (a + b)
            // need not have the same immediate grouping after replacing E^2.
            assert!(
                normalized.expand_num().is_zero(),
                "{source} -> {normalized}"
            );
        }
        let final_energy = normalize(&first)?;
        assert_eq!(final_energy, function!(GS.on_shell_energy, 0, &squared));
        assert_eq!(first, function!(GS.on_shell_energy, 3, &squared));
        Ok(())
    }

    #[test]
    fn final_integrand_collects_tensor_factors_without_merging_denominators() -> Result<()> {
        test_initialise()?;
        let graph: Graph = dot!(digraph factorized_final {
            projector=1;
            edge [num=1 mass=1];
            node [num=1];
            a -> b [particle=H id=0 lmb_id=0];
            a -> b [particle=H id=1];
        })?;
        let index = CutCFFIndex::new_all_none();
        let (a, b, d1, d2) = symbol!(
            "final_factor_test::a",
            "final_factor_test::b",
            "final_factor_test::D1",
            "final_factor_test::D2"
        );
        let tensor = spenso::tensor!(final_factor_test, spenso::mink!(4, mu));
        let numerator = &tensor * (Atom::var(a) + b).pow(3);
        let first = Atom::var(a) / Atom::var(d1).pow(2);
        let second = Atom::var(b) / Atom::var(d2).pow(3);
        let distinct = &numerator * &first - &numerator * &second;
        let factored = &numerator * (&first - &second);
        let selector = OrientationID(4).atom();
        // Final expressions expose shared tensor numerators while the original
        // inverse powers remain separate. Opaque arguments and powers retain
        // their exact representation, including an input using our local head.
        // A shared selector belongs to each contribution, not its numerator.
        for (input, expected) in [
            (distinct.clone(), factored.clone()),
            (
                &numerator * &selector * &first - &numerator * &selector * &second,
                &numerator * (&selector * &first - &selector * &second),
            ),
            (
                &distinct + &numerator * (&first + &second).pow(2),
                &numerator * (&first - &second + (&first + &second).pow(2)),
            ),
            (
                function!(symbol!("gammalooprs::uv::opaque_factor"), &distinct),
                function!(symbol!("gammalooprs::uv::opaque_factor"), &distinct),
            ),
            (
                &tensor * (&first + &second).pow(-1),
                &tensor * (&first + &second).pow(-1),
            ),
            (
                &tensor * &first
                    + spenso::tensor!(other_factor_test, spenso::mink!(4, mu)) * &second,
                &tensor * &first
                    + spenso::tensor!(other_factor_test, spenso::mink!(4, mu)) * &second,
            ),
        ] {
            let output = FinalIntegrandBuilder::simplify_final(
                &graph,
                &graph.full_filter(),
                [(index, input)].into_iter().collect(),
                RepresentationMode::Cff,
            )?
            .into_integrands();
            assert_eq!(output, [(index, expected)].into_iter().collect());
            assert_eq!(
                FinalIntegrandBuilder::simplify_final(
                    &graph,
                    &graph.full_filter(),
                    output.clone(),
                    RepresentationMode::Cff,
                )?
                .into_integrands(),
                output
            );
        }
        // The bounded collector need not choose the fully factored form. Check
        // exact scalar equivalence, compactness and idempotency independently,
        // keeping complete original powers and functions opaque in the oracle.
        let x = Atom::var(a);
        let y = Atom::var(b);
        let z = Atom::var(d1);
        let opaque = symbol!("final_factor_test::bounded_opaque");
        for input in [
            Atom::Zero,
            Atom::num(1),
            x.clone(),
            &x * &y,
            &x * 2 / 3 + &y * 2 / 3,
            &x * &y * 2 / 3 + &x * &z * 5 / 7,
            x.pow(3) * &y + x.pow(3) * &z,
            (&x + &y) * &z + (&x + &y) * Atom::var(d2),
            &x * (&y * &z + &y * Atom::var(d2)),
            (&x * &y + &x * &z).pow(2),
            function!(opaque, &x * &y + &x * &z),
        ] {
            let output = FinalIntegrands {
                integrands: [(index, input.clone())].into_iter().collect(),
                representation: RepresentationMode::Cff,
            }
            .into_integrands();
            let compact = output.atoms.get(&index).unwrap();
            let mut opaque_atoms = BTreeMap::new();
            let mut protect = |atom: &Atom| {
                atom.replace_map(|view, _, out| {
                    if matches!(view, AtomView::Pow(_) | AtomView::Fun(_)) {
                        let next = opaque_atoms.len();
                        **out = opaque_atoms
                            .entry(view.to_owned())
                            .or_insert_with(|| function!(opaque, next))
                            .clone();
                    }
                })
            };
            // Only this small scalar skeleton is expanded. A changed opaque
            // payload gets a distinct key and cannot pass by expanding its body.
            assert!(
                (protect(&input) - protect(compact)).expand().is_zero(),
                "bounded scalar equivalence for {input}"
            );
            assert!(
                compact.as_view().get_byte_size() <= input.as_view().get_byte_size(),
                "bounded scalar size for {input}"
            );
            assert_eq!(
                FinalIntegrands {
                    integrands: output.clone(),
                    representation: RepresentationMode::Cff,
                }
                .into_integrands(),
                output,
                "bounded scalar idempotency for {input}"
            );
        }
        let first_forest = FinalIntegrandBuilder::simplify_final(
            &graph,
            &graph.full_filter(),
            [(index, &numerator * &first)].into_iter().collect(),
            RepresentationMode::Cff,
        )?;
        let second_forest = FinalIntegrandBuilder::simplify_final(
            &graph,
            &graph.full_filter(),
            [(index, -&numerator * &second)].into_iter().collect(),
            RepresentationMode::Cff,
        )?;
        assert_eq!(
            first_forest.zip_add([second_forest])?.into_integrands(),
            [(index, factored)].into_iter().collect()
        );
        Ok(())
    }

    #[test]
    fn final_factor_collection_preserves_inactive_singular_branches() -> Result<()> {
        use crate::cff::expression::OrientationID;
        use crate::integrands::process::evaluators::{EvaluatorStack, GenericEvaluatorFloat};
        use crate::integrands::process::param_builder::{ParamBuilder, ParamValuePairs};
        use crate::processes::EvaluatorSettings;
        use crate::settings::global::{CompilationOptimizationLevel, CompilationOptionsSnapshot};
        use crate::utils::F;
        use linnet::half_edge::involution::{EdgeIndex, EdgeVec, Orientation};
        use spenso::algebra::complex::Complex;

        test_initialise()?;
        let x = Atom::var(symbol!("final_factor_test::guarded_x"));
        let wrapper = symbol!("final_factor_test::guarded_wrapper");
        let argument = symbol!("final_factor_test::guarded_argument");
        let numerator = (&x + 1).pow(3);
        let production_ids = [OrientationID(4), OrientationID(9), OrientationID(17)];
        let orientations = vec![EdgeVec::from_iter([Orientation::Default]); 3];
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.residue_map_id = ParamValuePairs::default_from_symbol(GS.residue_map_id);
        builder.pairs.orientations = [GS.sign(EdgeIndex(0))].into_iter().collect();
        builder.pairs.additional_params = [x.clone()].into_iter().collect();
        builder
            .add_function(wrapper, vec![argument], Atom::var(argument))
            .map_err(|error| eyre::eyre!(error))?;
        let parameter_count = builder.pairs.update_ranges();
        builder.values = vec![vec![Complex::new_re(F(0.0)); parameter_count]];

        // This cut has no contribution from map 17. A shared inverse must stay
        // within the guards of maps 4 and 9 even when x vanishes on map 17.
        for (factor, factor_at_two) in [
            (x.pow(-1), 0.5),
            ((x.pow(-1) + 1).pow(2), 2.25),
            (function!(wrapper, x.pow(-1)), 0.5),
        ] {
            let source = &numerator
                * (production_ids[0].atom() * 2 * &factor + production_ids[1].atom() * 3 * &factor);
            let collected = FinalIntegrands {
                integrands: [(CutCFFIndex::new_all_none(), source.clone())]
                    .into_iter()
                    .collect(),
                representation: RepresentationMode::Cff,
            }
            .into_integrands();
            let finalized = collected.iter().next().unwrap().1;
            for atom in [&source, finalized] {
                let (mut stack, _) = EvaluatorStack::new_with_timings(
                    std::slice::from_ref(atom),
                    &builder,
                    &[],
                    &orientations,
                    &production_ids,
                    None,
                    &EvaluatorSettings::default(),
                )?;
                for compiled in [false, true] {
                    if compiled {
                        stack
                            .single_parametric
                            .activate_symjit(&CompilationOptionsSnapshot {
                                optimization_level: CompilationOptimizationLevel::O0,
                                ..Default::default()
                            })?;
                    }
                    for (map_id, input_x, expected) in [
                        (4, 2.0, 54.0 * factor_at_two),
                        (9, 2.0, 81.0 * factor_at_two),
                        (17, 2.0, 0.0),
                        (17, 0.0, 0.0),
                    ] {
                        let mut values = vec![Complex::new_re(F(1.0)); parameter_count];
                        values[builder.pairs.residue_map_id.value_range.start] =
                            Complex::new_re(F(map_id as f64));
                        values[builder.pairs.additional_params.value_range.start] =
                            Complex::new_re(F(input_x));
                        assert_eq!(
                            <f64 as GenericEvaluatorFloat>::get_evaluator_single(
                                &mut stack.single_parametric
                            )(&values),
                            Complex::new_re(F(expected))
                        );
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn final_factor_collection_preserves_closed_tensor_pairs() -> Result<()> {
        use crate::cff::expression::OrientationID;
        use crate::integrands::process::evaluators::{EvaluatorStack, GenericEvaluatorFloat};
        use crate::integrands::process::param_builder::{ParamBuilder, ParamValuePairs};
        use crate::processes::EvaluatorSettings;
        use crate::settings::global::{CompilationOptimizationLevel, CompilationOptionsSnapshot};
        use crate::utils::F;
        use linnet::half_edge::involution::{EdgeIndex, EdgeVec, Orientation};
        use spenso::algebra::complex::Complex;
        use symbolica::parse_lit;

        test_initialise()?;
        let index = parse_lit!(spenso::mink(4, 1));
        let temporal = GS.energy_delta(index.as_view());
        let v1 = GS.emr_vec(EdgeIndex(1), index.as_view()) + GS.ose(EdgeIndex(1)) * &temporal;
        let v2_minus = GS.emr_vec(EdgeIndex(2), index.as_view()) - GS.ose(EdgeIndex(2)) * &temporal;
        let v2_plus = GS.emr_vec(EdgeIndex(2), index.as_view()) + GS.ose(EdgeIndex(2)) * &temporal;
        let d = Atom::var(symbol!("final_factor_test::closed_pair_denominator"));
        let numerator = (&d + 1).pow(3);
        let production_ids = [OrientationID(4), OrientationID(9), OrientationID(17)];
        let orientations = vec![EdgeVec::from_iter([Orientation::Default]); 3];
        let first = production_ids[0].atom() * &v1 * &v2_minus * d.pow(-1);
        let second = production_ids[1].atom() * &v1 * &v2_plus * 3 * d.pow(-2);
        let source = &numerator * &first + &numerator * &second;
        let collected = FinalIntegrands {
            integrands: [(CutCFFIndex::new_all_none(), source.clone())]
                .into_iter()
                .collect(),
            representation: RepresentationMode::Cff,
        }
        .into_integrands();
        let finalized = collected.iter().next().unwrap().1;
        // Recover the shared scalar numerator while each vector pair still
        // closes within its own branch before finite component evaluation.
        assert_eq!(*finalized, &numerator * (&first + &second));

        let mut builder = ParamBuilder::new_empty();
        builder.pairs.residue_map_id = ParamValuePairs::default_from_symbol(GS.residue_map_id);
        builder.pairs.orientations = [GS.sign(EdgeIndex(0))].into_iter().collect();
        builder.pairs.additional_params = std::iter::once(d)
            .chain((1..=2).flat_map(|edge| {
                (1..=3).map(move |component| GS.emr_mom(EdgeIndex(edge), GS.cind(component)))
            }))
            .chain([GS.ose(EdgeIndex(1)), GS.ose(EdgeIndex(2))])
            .collect();
        let parameter_count = builder.pairs.update_ranges();
        builder.values = vec![vec![Complex::new_re(F(0.0)); parameter_count]];
        for atom in [&source, finalized] {
            let (mut stack, _) = EvaluatorStack::new_with_timings(
                std::slice::from_ref(atom),
                &builder,
                &[],
                &orientations,
                &production_ids,
                None,
                &EvaluatorSettings::default(),
            )?;
            for compiled in [false, true] {
                if compiled {
                    stack
                        .single_parametric
                        .activate_symjit(&CompilationOptionsSnapshot {
                            optimization_level: CompilationOptimizationLevel::O0,
                            ..Default::default()
                        })?;
                }
                // For q1=(3,4,0), q2=(-3,-4,0), E1=5, the contractions
                // are 25-5*E2 and 25+5*E2. The scalar numerator at D=2 is 27.
                for (map_id, input_d, e2, expected) in [
                    (4, 2.0, 5.0, 0.0),
                    (4, 2.0, 4.0, 67.5),
                    (9, 2.0, 5.0, 1012.5),
                    (17, 2.0, 5.0, 0.0),
                    (17, 0.0, 5.0, 0.0),
                ] {
                    let mut values = vec![Complex::new_re(F(1.0)); parameter_count];
                    values[builder.pairs.residue_map_id.value_range.start] =
                        Complex::new_re(F(map_id as f64));
                    for (slot, value) in values[builder.pairs.additional_params.value_range.clone()]
                        .iter_mut()
                        .zip([input_d, 3.0, 4.0, 0.0, -3.0, -4.0, 0.0, 5.0, e2])
                    {
                        *slot = Complex::new_re(F(value));
                    }
                    assert_eq!(
                        <f64 as GenericEvaluatorFloat>::get_evaluator_single(
                            &mut stack.single_parametric
                        )(&values),
                        Complex::new_re(F(expected))
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn projected_zero_sectors_preserve_cut_orders_without_energy_maps() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph projected_zero {
            projector=1;
            edge [num=1 mass=1];
            node [num=1];
            a -> b [particle=H id=0 lmb_id=0];
            a -> b [particle=H id=1];
        })?;
        let current = OwnedForestNode {
            spinney: Spinney::new(
                InternalSubGraph::cleaned_filter_optimist(graph.full_filter(), graph.as_ref()),
                &graph,
                &graph.loop_momentum_basis,
            )?
            .expect("the bubble has a compatible UV spinney"),
            topo_order: 1,
        };
        let mut cutset = CutSet::empty(graph.n_hedges());
        // This is a key-shape diagnostic: a typed zero needs neither actual
        // threshold surfaces nor a production map to preserve two cut orders.
        cutset.residue_selector.left_th_cut = Some(RaisedEsurfaceGroup {
            esurface_ids: Vec::new(),
            max_occurence: 2,
        });
        let production = Default::default();
        let pattern = OrientationPattern::default();
        let options = graph.denominator_only_cff_3d_expression_options();
        let localizer = Localizer::new(
            &cutset,
            OrientationProjection::exact(&production, &options, &pattern, true),
        );
        let settings = UVgenerationSettings {
            local_uv_cts_from_expanded_4d_integrands: true,
            ..Default::default()
        };
        let builder = FinalIntegrandBuilder::new(localizer, &settings);
        let local = Projected4dCts::new(vec![Projected4dSector::single(
            Integrands::from_iter([(CutCFFIndex::new_all_none(), Atom::Zero)]),
            Atom::var(GS.numerator_sampling_scale),
        )]);
        let finalized =
            builder.build_projected(&mut graph, &current, &local, &IntegratedCts::root())?;
        assert_eq!(
            finalized.into_integrands(),
            cutset
                .residue_selector
                .generate_allowed_keys()
                .into_iter()
                .map(|index| (index, Atom::Zero))
                .collect(),
        );
        // A disabled integrated pole prefix is a legitimate zero recursion
        // input. Its next Taylor operation prunes the zero FourDSector, so
        // exercise the actual producer before the final assembly boundary.
        let zero_prefix = Full4dCts::recursion_input(
            &Local4dCts::root(),
            &IntegratedCts::root(),
            ApproximationType::PolePart,
            false,
            current.lmb(),
        )?;
        let given = OwnedForestNode {
            spinney: Spinney::empty(&graph),
            topo_order: 0,
        };
        let zero_local = uv_limit(
            &zero_prefix,
            &UVCtx::new(&graph, &graph.model, &settings),
            &current,
            &given,
            &current,
            &given,
        )?;
        assert!(zero_local.atom().is_zero());
        let produced = Projected4dApproximation::new(localizer, &mut graph, &settings)
            .project_local_4d(
                &zero_local,
                &mut crate::uv::approx::projected_4d::Local4dProjectionContext::default(),
            )?;
        assert_eq!(
            builder
                .build_projected(&mut graph, &current, &produced, &IntegratedCts::root())?
                .into_integrands(),
            cutset
                .residue_selector
                .generate_allowed_keys()
                .into_iter()
                .map(|index| (index, Atom::Zero))
                .collect(),
            "a pruned local zero must preserve every allowed cut order without energy maps",
        );
        let missing_maps = Projected4dApproximation::new(localizer, &mut graph, &settings)
            .project_local_4d(
                &Local4dCts::root(),
                &mut crate::uv::approx::projected_4d::Local4dProjectionContext::default(),
            )
            .expect_err("a nonzero local source still requires production maps");
        assert!(
            missing_maps
                .to_string()
                .contains("no production energy maps")
        );
        let error = builder
            .build_projected(
                &mut graph,
                &current,
                &Projected4dCts::new(Vec::new()),
                &IntegratedCts::root(),
            )
            .expect_err("absent sectors are different from a deliberate typed zero");
        assert!(error.to_string().contains("no active UV sectors"));
        Ok(())
    }

    #[test]
    fn ltd_final_addition_preserves_sparse_orders_and_numerator_rows() -> Result<()> {
        test_initialise()?;
        let family = symbol!("gammalooprs::uv::numerator_family");
        let parameter = symbol!("ltd_final_addition_test::parameter");
        let (x, y, z) = symbol!(
            "ltd_final_addition_test::x",
            "ltd_final_addition_test::y",
            "ltd_final_addition_test::z"
        );
        let first = Arc::new(FnMapEntry {
            is_alias: false,
            inlining: Default::default(),
            lhs: function!(family, 11, parameter),
            rhs: SymbolicTensor::infer_indexed((Atom::var(parameter) + 1).pow(4))?,
            args: vec![Indeterminate::try_from(Atom::var(parameter)).unwrap()],
            tags: vec![Atom::num(11)],
        });
        let second = Arc::new(FnMapEntry {
            lhs: function!(family, 12, parameter),
            rhs: SymbolicTensor::infer_indexed((Atom::var(parameter) - 1).pow(3))?,
            tags: vec![Atom::num(12)],
            ..first.as_ref().clone()
        });
        let indices = [1, 2, 3].map(|order| CutCFFIndex {
            left_threshold_order: None,
            right_threshold_order: Some(1),
            lu_cut_order: Some(order),
        });
        let first_x = function!(family, 11, x);
        let first_y = function!(family, 11, y);
        let second_x = function!(family, 12, x);
        let second_z = function!(family, 12, z);
        let source = |terms: Vec<_>, numerators: Vec<_>| -> Result<FinalIntegrands> {
            Ok(FinalIntegrands {
                integrands: Integrands::from_iter(terms).with_numerators(numerators)?,
                representation: RepresentationMode::Ltd,
            })
        };
        let initial = source(
            vec![(indices[0], &first_x * 2), (indices[1], &first_y * 5)],
            vec![Arc::clone(&first)],
        )?;
        let sum = initial.clone().zip_add([
            source(
                vec![(indices[0], -&first_x), (indices[2], second_z.clone())],
                vec![Arc::new(first.as_ref().clone()), Arc::clone(&second)],
            )?,
            source(
                vec![(indices[1], -&first_y * 5), (indices[2], second_x.clone())],
                vec![Arc::clone(&first), Arc::clone(&second)],
            )?,
        ])?;
        let expected = [
            (indices[0], first_x),
            (indices[1], Atom::Zero),
            (indices[2], &second_x + &second_z),
        ];
        assert_eq!(sum.integrands.atoms, BTreeMap::from(expected));
        assert_eq!(
            sum.integrands.numerators(),
            &[Arc::clone(&first), Arc::clone(&second)]
        );
        assert!(Arc::ptr_eq(&sum.integrands.numerators()[0], &first));
        // Argument rows stay opaque throughout summation; canceled orders keep
        // a typed zero. A diagnostic view resolves each surviving binding once.
        assert_eq!(
            sum.integrands.resolved()?.atoms,
            BTreeMap::from([
                (indices[0], (Atom::var(x) + 1).pow(4)),
                (indices[1], Atom::Zero),
                (
                    indices[2],
                    (Atom::var(x) - 1).pow(3) + (Atom::var(z) - 1).pow(3)
                ),
            ])
        );
        let bound = |index, value: i64| -> Result<FinalIntegrands> {
            source(
                vec![(index, function!(family, 11, value))],
                vec![Arc::clone(&first)],
            )
        };
        let bound_sum = bound(indices[0], 2)?
            .zip_add([bound(indices[2], 3)?])?
            .into_integrands();
        assert_eq!(
            bound_sum
                .iter()
                .map(|(index, _)| *index)
                .collect::<Vec<_>>(),
            vec![indices[0], indices[2]]
        );
        let resolved = bound_sum.resolved()?;
        for (index, expected) in [(indices[0], 81), (indices[2], 256)] {
            assert_eq!(resolved.atoms.get(&index), Some(&Atom::num(expected)));
        }
        // Sparse LTD addition must retain the soft-Taylor scalar store even
        // when only one independent source references it through a scalar carrier.
        let scalar_head = Integrands::scalar_symbol();
        let scalar = Arc::new(FnMapEntry {
            lhs: function!(scalar_head, 19, parameter),
            rhs: Atom::var(parameter) + 1,
            args: vec![parameter.into()],
            tags: vec![Atom::num(19)],
            inlining: symbolica::evaluate::InliningPolicy::Always,
            is_alias: false,
        });
        let mut scalar_source = bound(indices[0], 2)?;
        scalar_source.integrands = scalar_source
            .integrands
            .map(|carrier| carrier * function!(scalar_head, 19, x))
            .with_scalar_definitions([Arc::clone(&scalar)])?;
        let mixed = scalar_source.zip_add([bound(indices[2], 3)?])?;
        assert_eq!(mixed.integrands.scalar_definitions(), &[scalar]);
        let resolved = mixed.integrands.resolved()?;
        assert_eq!(
            resolved.atoms.get(&indices[0]),
            Some(&(81 * (Atom::var(x) + 1)))
        );
        assert_eq!(resolved.atoms.get(&indices[2]), Some(&Atom::num(256)));

        let conflict = Arc::new(FnMapEntry {
            rhs: SymbolicTensor::infer_indexed(Atom::var(parameter))?,
            ..first.as_ref().clone()
        });
        let error = initial
            .zip_add([source(
                vec![(indices[2], function!(family, 11, z))],
                vec![conflict],
            )?])
            .expect_err("sparse addition must reject conflicting family bodies");
        assert!(error.to_string().contains("conflicting retained numerator"));
        Ok(())
    }

    #[test]
    fn final_addition_rejects_incompatible_residue_support() -> Result<()> {
        test_initialise()?;
        let first = CutCFFIndex {
            left_threshold_order: None,
            right_threshold_order: Some(1),
            lu_cut_order: Some(1),
        };
        let second = CutCFFIndex {
            lu_cut_order: Some(2),
            ..first
        };
        let source = |representation, index| FinalIntegrands {
            integrands: [(index, Atom::one())].into_iter().collect(),
            representation,
        };
        for (left, right) in [
            (RepresentationMode::Cff, RepresentationMode::Ltd),
            (RepresentationMode::Ltd, RepresentationMode::Cff),
        ] {
            let error = source(left, first)
                .zip_add([source(right, first)])
                .expect_err("representation identity must survive final assembly");
            assert!(error.to_string().contains("different representations"));
        }
        for wrong_axis in [
            CutCFFIndex {
                right_threshold_order: None,
                ..first
            },
            CutCFFIndex {
                left_threshold_order: Some(1),
                right_threshold_order: None,
                ..first
            },
            CutCFFIndex::new_all_none(),
        ] {
            let error = source(RepresentationMode::Ltd, first)
                .zip_add([source(RepresentationMode::Ltd, wrong_axis)])
                .expect_err("different selected physical axes cannot be added");
            assert!(
                error
                    .to_string()
                    .contains("different selected residue axes")
            );
        }
        for invalid in [
            CutCFFIndex {
                left_threshold_order: Some(0),
                ..first
            },
            CutCFFIndex {
                right_threshold_order: Some(0),
                ..first
            },
            CutCFFIndex {
                lu_cut_order: Some(0),
                ..first
            },
        ] {
            let error = source(RepresentationMode::Ltd, invalid)
                .zip_add([])
                .expect_err("zero is not a selected residue order");
            assert!(error.to_string().contains("invalid zero residue order"));
        }
        for (left, right) in [(first, second), (second, first)] {
            let error = source(RepresentationMode::Cff, left)
                .zip_add([source(RepresentationMode::Cff, right)])
                .expect_err("CFF addition must retain its strict support invariant");
            assert!(error.to_string().contains("missing key"));
        }
        Ok(())
    }

    #[test]
    fn frozen_localization_uses_actual_source_orders_and_strict_products() -> Result<()> {
        use crate::uv::approx::local_3d::{FrozenActiveCt, OrientationIntegrands};

        test_initialise()?;
        let mut parent = CutSet::empty(0).residue_selector;
        parent.lu = Some(crate::graph::cuts::LuCutSelection {
            raised_group: RaisedEsurfaceGroup {
                esurface_ids: Vec::new(),
                max_occurence: 1,
            },
            cut_edge_alternatives: Vec::new(),
        });
        let first = parent.generate_allowed_keys()[0];
        let second = CutCFFIndex {
            lu_cut_order: Some(2),
            ..first
        };
        let source: Integrands = [(first, Atom::num(3)), (second, Atom::num(7))]
            .into_iter()
            .collect();
        let active: OrientationIntegrands = [
            (OrientationID(4), source.clone()),
            (OrientationID(9), source.map(|atom| -atom)),
        ]
        .into_iter()
        .collect();
        let mut localized = FrozenActiveCt::from(active);
        let factor = Atom::var(symbol!("ltd_final_addition_test::smooth_localizer"));
        localized.frozen_integrands = localized.frozen_integrands.map(|_| factor.clone());
        let combined = localized.combine()?;
        for ((id, _, actual), sign) in combined.iter_orientations().zip([1, -1]) {
            assert!(matches!(id, OrientationID(4) | OrientationID(9)));
            assert_eq!(actual, &source.map(|atom| atom * &factor * sign));
        }
        assert_eq!(combined.iter_orientations().count(), 2);
        // A smooth factor is defined on every actual source order. A partial
        // multiplier is still an invalid product, even for an LTD source.
        localized.frozen_integrands = parent
            .generate_allowed_keys()
            .into_iter()
            .map(|index| (index, factor.clone()))
            .collect();
        assert!(
            localized
                .combine()
                .expect_err("multiplication must remain strict")
                .to_string()
                .contains("missing key")
        );
        Ok(())
    }

    #[test]
    fn final_factor_collection_handles_many_distinct_denominators() -> Result<()> {
        test_initialise()?;
        let (a, b, denominator) = symbol!(
            "final_sparse_factor_test::a",
            "final_sparse_factor_test::b",
            "final_sparse_factor_test::denominator"
        );
        let tensor = spenso::tensor!(final_sparse_factor_test, spenso::mink!(4, mu));
        let numerator = &tensor * (Atom::var(a) + b).pow(3);
        let inverse_denominators = (0..2048)
            .map(|index| function!(denominator, index).pow(-1))
            .collect::<Vec<_>>();
        let source = Atom::add_many(
            inverse_denominators
                .iter()
                .map(|inverse| &numerator * inverse)
                .collect::<Vec<_>>(),
        );
        let expected = &numerator * Atom::add_many(&inverse_denominators);
        let index = CutCFFIndex::new_all_none();
        let collected = FinalIntegrands {
            integrands: [(index, source)].into_iter().collect(),
            representation: RepresentationMode::Ltd,
        }
        .into_integrands();
        assert_eq!(collected, [(index, expected)].into_iter().collect());
        assert_eq!(
            FinalIntegrands {
                integrands: collected.clone(),
                representation: RepresentationMode::Ltd,
            }
            .into_integrands(),
            collected,
        );
        Ok(())
    }

    #[test]
    fn branch_normalization_preserves_selectors_and_cut_support() -> Result<()> {
        test_initialise()?;
        let graph: Graph = dot!(digraph normalization { graph [projector=1]
            edge [num=1 mass=1];
            node [num=1];
            a -> b [particle=H id=0 lmb_id=0];
            a -> b [particle=H id=1];
        })?;
        let reduced = graph.full_filter();
        let normalize_tensor = FinalIntegrandBuilder::final_normalizer(&graph, &reduced);
        let normalize = |atom: &Atom| -> Result<Atom> {
            let source = crate::numerator::AppliedFeynmanRule::new(atom.clone())?;
            let result =
                crate::numerator::AppliedFeynmanRule::from_tensor(normalize_tensor(&source.expr)?);
            Ok(crate::numerator::GetSingleAtom::get_single_atom(&result)?)
        };
        let index = CutCFFIndex::new_all_none();
        let raised = CutCFFIndex {
            lu_cut_order: Some(1),
            ..index
        };
        // Algebra-only mapped branch fixtures: keep a common closed color
        // factor attached to its scalar sum rather than distributing it.
        let color = parse!("id(dind(cof(3,0)),cof(3,1))*id(dind(cof(3,1)),cof(3,0))/Nc");
        let energy = function!(GS.energy, 0);
        let body = &color * (Atom::one() / (&energy + 1) + Atom::one() / (&energy + 2));
        let mut branches = DirectResidueBranches::production(
            OrientationID(0),
            [(index, body.clone()), (raised, 2 * &body)]
                .into_iter()
                .collect(),
        )?;
        for (id, atom) in [(1, &color / (&energy + 3)), (2, Atom::var(GS.dim) - 4)] {
            branches = branches.zip_add(&DirectResidueBranches::production(
                OrientationID(id),
                [(index, atom.clone()), (raised, 2 * atom)]
                    .into_iter()
                    .collect(),
            )?)?;
        }
        let finalized = branches.fallible_map(|_, atom| normalize(atom))?;
        assert_eq!(finalized.iter_keys().count(), 2);
        for with_selectors in [false, true] {
            let before = finalized.materialize(with_selectors)?;
            let after = branches
                .materialize(with_selectors)?
                .fallible_map(&normalize)?;
            assert_eq!(
                before.iter().map(|(key, _)| *key).collect::<Vec<_>>(),
                vec![index, raised]
            );
            before.checked_zip(&after, |_, left, right| {
                let difference = (left - right).together().cancel();
                assert!(
                    difference.is_zero(),
                    "branch normalization changed the sum: {difference}"
                );
                Ok(Atom::Zero)
            })?;
        }
        let localized = finalized.materialize(true)?;
        for (_, atom) in localized.iter() {
            assert!(OrientationID(2).select(atom.as_view()).is_zero());
        }
        Ok(())
    }

    #[test]
    fn termwise_tensor_normalization_matches_the_unfactored_pipeline() -> Result<()> {
        test_initialise()?;
        let color = parse!("id(dind(cof(3,0)),cof(3,1))*id(dind(cof(3,1)),cof(3,0))/Nc");
        let minkowski = Minkowski {}.new_rep(4).to_symbolic([]);
        let q0 = GS.emr_vec(EdgeIndex::from(0), minkowski.clone());
        let q1 = GS.emr_vec(EdgeIndex::from(1), minkowski);
        let q0_dot_q1 = function!(SPENSO_TAG.dot, q0.clone(), q1.clone());
        let q0_squared = function!(SPENSO_TAG.dot, q0.clone(), q0);
        let q1_squared = function!(SPENSO_TAG.dot, q1.clone(), q1);
        let x = Atom::var(symbol!("final_integrand_normalization_x"));
        let y = Atom::var(symbol!("final_integrand_normalization_y"));
        let input =
            &color * (&q0_dot_q1 / (&x + 1) + &q0_squared / (&y + 2)) + &q1_squared / (&x + &y + 3);
        let color_settings = ColorSimplifySettings::default().with_cof_dimension_invariants();

        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let normalize = |atom: &Atom| -> Result<Atom> {
            let reduced = SymbolicTensor::infer_indexed(cooking.try_cook(atom.as_view())?)?
                .simplify_algebra(&idenso::tensor::AlgebraSettings {
                    color: Some(color_settings),
                    ..Default::default()
                })?
                .contract(ContractSettings {
                    collect_chains: false,
                    collect_traces: false,
                    ..Default::default()
                })?
                .expand_dots()?;
            Ok(cooking.uncook(reduced.expression().as_view()))
        };
        let factored = normalize(&input)?;
        // Compare separately supplied linear branches, without distributing any
        // numerator product in the diagnostic copy.
        let termwise = normalize(&(&color * &q0_dot_q1 / (&x + 1)))?
            + normalize(&(&color * &q0_squared / (&y + 2)))?
            + normalize(&(q1_squared / (&x + &y + 3)))?;
        let difference = (factored - termwise).together().cancel().expand();
        assert!(
            difference.is_zero(),
            "termwise color/dot normalization changed the exact expression: {difference}"
        );
        Ok(())
    }
}
