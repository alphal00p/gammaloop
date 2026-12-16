use std::{
    borrow::Borrow,
    collections::{BTreeMap, BTreeSet},
};

use color_eyre::{Report, Result};
use eyre::eyre;
use linnet::half_edge::{
    involution::{EdgeIndex, EdgeVec, Orientation},
    subgraph::{SuBitGraph, SubSetLike, SubSetOps},
};
use symbolica::atom::Atom;
use three_dimensional_reps::{
    CffGenerationContext, Generate3DExpressionOptions, GeneratedThreeDExpression, GenerationError,
};

use crate::{
    cff::{
        CutCFF, CutCFFIndex,
        expression::{OrientationExpression, OrientationID, OrientationSelector},
        orientations::GraphOrientation,
        surface::LinearEnergyExpr,
    },
    debug_tags,
    graph::{FeynmanGraph, Graph, cuts::CutSet},
    settings::global::OrientationPattern,
    utils::GS,
    uv::approx::OrientationProjection,
};

use super::{Localizer, OrientationIntegrandBranch, OrientationIntegrands, SourceSelectorHosting};

impl<'a> Localizer<'a> {
    pub(crate) fn new(cutset: &'a CutSet, orientation: OrientationProjection<'a>) -> Self {
        Self {
            cutset,
            orientation,
            source_selector_hosting: SourceSelectorHosting::PhysicalPrefix,
        }
    }

    /// Projected local-4D pieces and integrated finite addbacks carry independent
    /// CFF sums. Their source maps own evaluation; a production key only hosts
    /// each contribution once. A missing complete physical extension cannot
    /// discard a source-local residue map.
    pub(in crate::uv::approx) fn with_independent_source_sum(mut self) -> Self {
        self.source_selector_hosting = SourceSelectorHosting::IndependentSum;
        self
    }

    fn cff_setup(
        self,
        graph: &Graph,
        to_contract: &SuBitGraph,
        generation_context: CffGenerationContext,
    ) -> Result<(SuBitGraph, Generate3DExpressionOptions)> {
        let contract_subgraph = to_contract
            .union(&graph.tree_edges)
            .subtract(&graph.initial_state_cut);
        let mut options = self.orientation.cff_options()?.clone();
        options.cff_generation_context = generation_context;
        Ok((contract_subgraph, options))
    }

    fn cff(
        self,
        graph: &mut Graph,
        to_contract: &SuBitGraph,
        analysis_numerators: impl IntoIterator<Item = impl Borrow<Atom>>,
        generation_context: CffGenerationContext,
    ) -> Result<(CutCFF, SuBitGraph)> {
        let (contract_subgraph, mut options) =
            self.cff_setup(graph, to_contract, generation_context)?;
        // Exact projection applies the user pattern to full production maps.
        // Contracted edges are undirected in the reduced CFF and cannot be
        // filtered against a pattern that still constrains those edges.
        let orientation_pattern = &OrientationPattern::default();
        // Production exact maps own numerator-energy capacity. Isolated
        // denominator-only tests call graph.cff directly; there is no identity
        // numerator-mapping or legacy export fallback at this boundary.
        let cff = if to_contract.is_empty()
            && let Some(root_expression) = self.orientation.root_expression()
        {
            graph.cff_from_production_expression(
                root_expression,
                self.cutset,
                orientation_pattern,
            )?
        } else if options.representation == three_dimensional_reps::RepresentationMode::Cff {
            let capacity_started = std::time::Instant::now();
            debug_tags!(#generation, #profile, #uv, #summary;
                stage = "outer_cff_capacity_start",
                "Analyzing independent factorized numerator ranks"
            );
            // Match the external CFF domain used by graph generation: initial
            // cuts and tree edges carry no internal numerator-energy capacity.
            let excluded_edges = graph
                .iter_edges_of(&graph.initial_state_cut)
                .chain(graph.iter_edges_of(&graph.tree_edges))
                .map(|(_, edge, _)| edge);
            options.energy_degree_bounds = Some(
                graph.automatic_numerator_energy_degree_bounds_in_atoms_excluding_with_min_degree(
                    analysis_numerators,
                    excluded_edges,
                    1,
                )?,
            );
            debug_tags!(#generation, #profile, #uv, #summary;
                stage = "outer_cff_capacity_done",
                elapsed_ms = capacity_started.elapsed().as_secs_f64() * 1000.0,
                bounds = ?options.energy_degree_bounds,
                "Analyzed independent factorized numerator ranks"
            );
            graph.cff(
                &contract_subgraph,
                self.cutset,
                orientation_pattern,
                &options,
                None,
            )?
        } else {
            // LTD only needs degree bounds when this actual localized source
            // has raised poles. Its full numerator is analyzed on that request.
            options.energy_degree_bounds = None;
            match graph.cff(
                &contract_subgraph,
                self.cutset,
                orientation_pattern,
                &options,
                None,
            ) {
                Err(error)
                    if matches!(
                        error.downcast_ref::<three_dimensional_reps::generation::GenerationError>(),
                        Some(
                            three_dimensional_reps::generation::GenerationError::LtdRepeatedPropagatorsRequireEnergyBounds
                                | three_dimensional_reps::generation::GenerationError::LtdResidueRequiresEnergyBounds
                        )
                    ) =>
                {
                    options.energy_degree_bounds = Some(graph.automatic_numerator_energy_degree_bounds_in_atoms_excluding_with_min_degree(
                        analysis_numerators,
                        graph.iter_edges_of(&graph.initial_state_cut)
                            .chain(graph.iter_edges_of(&graph.tree_edges))
                            .map(|(_, edge, _)| edge),
                        1,
                    )?);
                    graph.cff(
                        &contract_subgraph,
                        self.cutset,
                        orientation_pattern,
                        &options,
                        None,
                    )?
                }
                result => result?,
            }
        };
        self.orientation
            .record_energy_degree_bound_report(&cff.energy_degree_bound_report);
        Ok((
            cff.with_medium_projection(
                self.orientation.vacuum_subtraction,
                self.orientation.phase_quenched_difference,
            )?,
            contract_subgraph,
        ))
    }

    #[cfg(test)]
    pub(super) fn exact_representatives(
        self,
        graph: &Graph,
        reduced: &OrientationExpression,
        contract_subgraph: &SuBitGraph,
    ) -> Result<Vec<OrientationID>> {
        let production = self.orientation.exact_orientations()?;
        let contracted_edges = graph.paired_edges(contract_subgraph);
        // Contracted edges are undirected in the reduced CFF, so applying
        // the original full-graph pattern again is not equivalent to admitting
        // the reduced maps compatible with selected full orientations.
        // A UV source's contracted-edge orientations resolve its internal
        // energy residues; they are not outer production-map directions.
        let mut explicit_reduced_orientation = reduced.data.orientation.clone();
        for edge in &contracted_edges {
            if explicit_reduced_orientation
                .iter()
                .any(|(explicit_edge, _)| explicit_edge == *edge)
            {
                explicit_reduced_orientation[*edge] = Orientation::Undirected;
            }
        }
        let surviving_edges = graph
            .as_ref()
            .iter_edges()
            .filter_map(|(pair, edge_id, edge)| {
                (pair.is_paired() && !edge.data.is_dummy && !contracted_edges.contains(&edge_id))
                    .then_some(edge_id)
            })
            .collect::<Vec<_>>();

        let exact_matches = production
            .iter_enumerated()
            .filter(|(_, full)| {
                full.data
                    .orientation
                    .is_compatible_with(&explicit_reduced_orientation)
                    && surviving_edges.iter().all(|edge_id| {
                        let edge = usize::from(*edge_id);
                        full.edge_energy_map
                            .get(edge)
                            .cloned()
                            .unwrap_or_default()
                            .canonical()
                            == reduced
                                .edge_energy_map
                                .get(edge)
                                .cloned()
                                .unwrap_or_default()
                                .canonical()
                    })
            })
            .map(|(id, _)| id)
            .collect::<Vec<_>>();

        if exact_matches.is_empty() {
            let compatible = production
                .iter_enumerated()
                .filter(|(_, full)| {
                    full.data
                        .orientation
                        .is_compatible_with(&explicit_reduced_orientation)
                })
                .collect::<Vec<_>>();
            let first_mismatch = compatible.first().map(|(id, full)| {
                let mismatches = surviving_edges
                    .iter()
                    .filter_map(|edge_id| {
                        let edge = usize::from(*edge_id);
                        let full_energy = full
                            .edge_energy_map
                            .get(edge)
                            .cloned()
                            .unwrap_or_default()
                            .canonical();
                        let reduced_energy = reduced
                            .edge_energy_map
                            .get(edge)
                            .cloned()
                            .unwrap_or_default()
                            .canonical();
                        (full_energy != reduced_energy).then_some((
                            *edge_id,
                            full_energy,
                            reduced_energy,
                        ))
                    })
                    .collect::<Vec<_>>();
                (
                    *id,
                    full.data.label.as_deref(),
                    full.data.numerator_map_index,
                    full.variants
                        .iter()
                        .filter_map(|variant| variant.origin.as_deref())
                        .collect::<Vec<_>>(),
                    mismatches,
                )
            });
            Err(eyre!(
                "no production energy map exactly extends normalized reduced map {} after contracting edges {:?}; reduced provenance (label, numerator map, origins): ({:?}, {:?}, {:?}); {} production orientations match the surviving directions; first mismatch (orientation, label, numerator map, origins, edge/production/reduced): {first_mismatch:#?}",
                GS.orientation_delta(&explicit_reduced_orientation),
                contracted_edges,
                reduced.data.label,
                reduced.data.numerator_map_index,
                reduced
                    .variants
                    .iter()
                    .filter_map(|variant| variant.origin.as_deref())
                    .collect::<Vec<_>>(),
                compatible.len(),
            ))
        } else {
            Ok(exact_matches
                .into_iter()
                .filter(|id| {
                    self.orientation.orientation_pattern.filter_orientation(
                        &production
                            .get(*id)
                            .expect("exact representative belongs to the production map set")
                            .data
                            .orientation,
                    )
                })
                .collect())
        }
    }

    pub(crate) fn source_selector_representatives(
        self,
        graph: &Graph,
        reduced: &OrientationExpression,
        contract_subgraph: &SuBitGraph,
    ) -> Result<Vec<OrientationID>> {
        let production = self.orientation.exact_orientations()?;
        let contracted_edges = graph.paired_edges(contract_subgraph);
        // The reduced source map owns numerator energies. Production maps only
        // host its surviving physical graph-edge directions. Exact denominator
        // occurrences may append synthetic directions, but those are algebraic
        // contour pieces rather than selector coordinates and are deliberately
        // excluded from this physical prefix. Contracted and initial-cut edges
        // cannot constrain the outer production host. No LMB or energy-frame
        // reconstruction is involved at this selector boundary.
        let mut explicit_reduced_orientation = EdgeVec::from_iter(
            reduced
                .data
                .orientation
                .iter()
                .take(graph.underlying.n_edges())
                .map(|(_, orientation)| *orientation),
        );
        for edge in &contracted_edges {
            if explicit_reduced_orientation
                .iter()
                .any(|(explicit_edge, _)| explicit_edge == *edge)
            {
                explicit_reduced_orientation[*edge] = Orientation::Undirected;
            }
        }
        // Initial-state cut energies are external to every UV-child contour.
        // Their exact source values still map the numerator, but they cannot
        // constrain the production orientation which hosts that child.
        for (_, edge, _) in graph.iter_edges_of(&graph.initial_state_cut) {
            explicit_reduced_orientation[edge] = Orientation::Undirected;
        }
        let compatible = production
            .iter_enumerated()
            .filter(|(_, full)| {
                full.data
                    .orientation
                    .is_compatible_with(&explicit_reduced_orientation)
            })
            .map(|(id, _)| id)
            .collect::<Vec<_>>();

        if compatible.is_empty() {
            return Err(eyre!(
                "no valid global orientation matches reduced orientation {}",
                GS.orientation_delta(&explicit_reduced_orientation)
            ));
        }

        Ok(compatible
            .into_iter()
            .filter(|id| {
                self.orientation.orientation_pattern.filter_orientation(
                    &production
                        .get(*id)
                        .expect("source selector belongs to the production map set")
                        .data
                        .orientation,
                )
            })
            .collect())
    }

    /// Assign a reduced CFF map to one complete production-map key. Ordinary
    /// 3D evaluation carries that key as the opaque sparse selector; explicit-
    /// sum evaluation keeps the same reduced residue once with the key used as
    /// mapping metadata only.
    #[allow(clippy::too_many_arguments, clippy::type_complexity)]
    pub(super) fn localized_orientation_terms(
        self,
        graph: &Graph,
        reduced: &OrientationExpression,
        reduced_expression: &Atom,
        contract_subgraph: &SuBitGraph,
        internal_edges: &[EdgeIndex],
        valid_production_ids: Option<&BTreeSet<OrientationID>>,
        production_orientation_id: Option<OrientationID>,
    ) -> Result<Vec<(OrientationID, Atom)>> {
        let production = self.orientation.exact_orientations()?;
        if self.orientation.cff_options()?.representation
            == three_dimensional_reps::generation::RepresentationMode::Ltd
        {
            // Localization changes LTD's affine map. It need not extend any
            // production orientation, and its selected physical residue is
            // already authoritative. Retain it once under a bookkeeping key;
            // the branch's source map continues to own its numerator arguments.
            let id = self
                .orientation
                .orientation_ids()?
                .into_iter()
                .next()
                .ok_or_else(|| eyre!("LTD projection has no production residue maps"))?;
            return Ok(vec![(id, reduced_expression.clone())]);
        }
        if let Some(id) = production_orientation_id {
            if valid_production_ids.is_some_and(|valid| !valid.contains(&id)) {
                return Ok(Vec::new());
            }
            // A stored root residue is already diagonal in its complete
            // production-map key. Keep that key in the sparse branch sidecar:
            // the UV Taylor operators act on the branch body and therefore see
            // the exact factorized equivalent of `sigma(id) * body` without
            // mistaking the coarser physical edge directions for the selector.
            // Reduced/new CFF terms have no stored production ID and continue
            // through representative reconstruction below.
            return Ok(production
                .get(id)
                .map(|map| &map.data.orientation)
                .filter(|orientation| {
                    self.orientation
                        .orientation_pattern
                        .filter_orientation(orientation)
                })
                .map(|_| vec![(id, reduced_expression.clone())])
                .unwrap_or_default());
        }
        let candidate_representatives =
            match self.source_selector_representatives(graph, reduced, contract_subgraph) {
                Ok(representatives) if !representatives.is_empty() => representatives,
                Ok(_) | Err(_)
                    if self.source_selector_hosting == SourceSelectorHosting::IndependentSum =>
                {
                    // A compatible physical-prefix host is the most stable
                    // mapping frame. Some generalized numerator samples do
                    // not define a complete production orientation at all;
                    // an independently summed source must keep them once
                    // under a permitted deterministic bookkeeping host.
                    self.orientation.orientation_ids()?
                }
                Ok(representatives) => representatives,
                Err(error) => return Err(error),
            };
        let mut representatives = candidate_representatives
            .iter()
            .copied()
            .filter(|id| valid_production_ids.is_none_or(|valid| valid.contains(id)))
            .collect::<Vec<_>>();
        if representatives.is_empty()
            && (self.source_selector_hosting == SourceSelectorHosting::IndependentSum
                || self.orientation.explicit_orientation_sum_only)
        {
            // A selected cut can exclude every otherwise compatible physical
            // host. An independently summed source—or any source after the
            // orientation selectors have explicitly been summed—still owns
            // this residue through its exact energy map. Use a remaining
            // cut-valid ID only as deterministic bookkeeping rather than
            // dropping that residue-map sample.
            representatives = self
                .orientation
                .orientation_ids()?
                .into_iter()
                .filter(|id| valid_production_ids.is_none_or(|valid| valid.contains(id)))
                .collect();
        }
        let mut selector_edges = graph
            .as_ref()
            .iter_edges()
            .filter_map(|(pair, edge_id, edge)| {
                (pair.is_paired() && !edge.data.is_dummy).then_some(edge_id)
            })
            .collect::<Vec<_>>();
        for edge_id in internal_edges {
            if !selector_edges.contains(edge_id) {
                selector_edges.push(*edge_id);
            }
        }
        let representative_score = |id: &OrientationID| {
            production.get(*id).map(|map| {
                let orientation = &map.data.orientation;
                // Generalized numerator sampling can add under-resolved maps
                // to the CFF carrier. They own numerator values, but are not
                // additional physical orientation channels, so resolve as many
                // selector directions as possible before applying the ordinary
                // deterministic representative ordering.
                let directed_count = selector_edges
                    .iter()
                    .filter(|edge_id| orientation[**edge_id] != Orientation::Undirected)
                    .count();
                (directed_count, orientation.score(&selector_edges))
            })
        };
        // Exact production maps keep their complete selector key in the sparse
        // sidecar. Physical-theta selectors are tested at the graph-orientation
        // owner; they are not a fallback for an opaque runtime residue key.
        Ok(representatives
            .into_iter()
            .max_by_key(representative_score)
            .map(|representative| (representative, reduced_expression.clone()))
            .into_iter()
            .collect())
    }

    pub(crate) fn projected_cff(
        self,
        graph: &mut Graph,
        to_contract: &SuBitGraph,
        analysis_numerators: impl IntoIterator<Item = impl Borrow<Atom>>,
        generation_context: CffGenerationContext,
    ) -> Result<OrientationIntegrands> {
        let (cff, contract_subgraph) =
            self.cff(graph, to_contract, analysis_numerators, generation_context)?;
        self.project_cff(graph, to_contract, cff, contract_subgraph)
    }

    pub(crate) fn projected_cff_from_soft_momentum_proposals(
        self,
        graph: &mut Graph,
        to_contract: &SuBitGraph,
        numerators: &[Atom],
        active_edges: impl IntoIterator<Item = EdgeIndex>,
        generation_context: CffGenerationContext,
    ) -> Result<(Vec<Atom>, OrientationIntegrands)> {
        let selection_started = std::time::Instant::now();
        debug_tags!(#generation, #profile, #uv, #summary;
            stage = "outer_cff_routing_start",
            graph = %graph.name,
            "Preparing bounded soft-momentum routing proposals"
        );
        let preparation_started = std::time::Instant::now();
        let optimize = self.orientation.cff_options()?.representation
            == three_dimensional_reps::generation::RepresentationMode::Cff;
        let mut proposals =
            graph.soft_momentum_routing_proposals(numerators, active_edges, optimize)?;
        let proposal_preparation_time = preparation_started.elapsed();
        let prepared_candidates = proposals.len();
        let setup_started = std::time::Instant::now();
        let root_reuse = to_contract.is_empty() && self.orientation.root_expression().is_some();
        if !optimize || root_reuse {
            // LTD needs an exact soft routing but no capacity optimization.
            // Existing root maps also already own their source's routing.
            let numerator = proposals.remove(0);
            drop(proposals);
            debug_tags!(#generation, #profile, #uv, #summary;
                stage = "outer_cff_routing_selection",
                graph = %graph.name,
                root_reuse,
                prepared_candidates,
                admitted_candidates = 0,
                selected_proposal = 0,
                proposal_preparation_ms = proposal_preparation_time.as_secs_f64() * 1000.0,
                setup_ms = setup_started.elapsed().as_secs_f64() * 1000.0,
                elapsed_ms = selection_started.elapsed().as_secs_f64() * 1000.0,
                "Selected the baseline routing without capacity scoring"
            );
            let projected = self.projected_cff(
                graph,
                to_contract,
                [numerator
                    .iter()
                    .fold(Atom::one(), |product, factor| product * factor)],
                generation_context,
            )?;
            return Ok((numerator, projected));
        }
        let (contract_subgraph, options) =
            self.cff_setup(graph, to_contract, generation_context)?;
        let mut contract_edges = graph.paired_edges(&contract_subgraph);
        contract_edges.sort_unstable();
        contract_edges.dedup();
        let setup_time = setup_started.elapsed();
        // These are actual native source rows. Selected host/map branches
        // can differ after cuts; rank proposal order only breaks count ties.
        let SelectedProposal {
            source_maps: native_source_maps,
            index: selected_proposal,
            proposal: numerator,
            generated,
            unlocalized: unlocalized_candidates,
        } = select_fewest_source_maps(
            proposals,
            |proposal, numerator: &Vec<Atom>| {
                let started = std::time::Instant::now();
                let analysis = numerator
                    .iter()
                    .fold(Atom::one(), |product, factor| product * factor);
                let generated = graph.generate_raw_3d_expression_for_integrand(
                    &contract_edges,
                    &options,
                    Some(&analysis),
                );
                match &generated {
                    Ok(generated) => debug_tags!(#generation, #profile, #uv, #summary;
                        stage = "outer_cff_routing_proposal",
                        proposal,
                        native_source_maps = generated.expression.orientations.len(),
                        bounds = ?generated.source_energy_degree_bounds,
                        elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
                        "Scored bounded soft-momentum routing proposal"
                    ),
                    Err(error) => debug_tags!(#generation, #profile, #uv, #summary;
                        stage = "outer_cff_routing_proposal",
                        proposal,
                        error = %error,
                        elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
                        "Rejected bounded soft-momentum routing proposal"
                    ),
                }
                generated
            },
            |generated: &GeneratedThreeDExpression| generated.expression.orientations.len(),
        )?
        .expect("soft routing always supplies a baseline");
        // This enclosing timer includes every discarded proposal, including
        // preparation and destruction. The nested raw-generation event keeps
        // the winner's native generation separate from selection overhead.
        debug_tags!(#generation, #profile, #uv, #summary;
            stage = "outer_cff_routing_selection",
            graph = %graph.name,
            root_reuse = false,
            prepared_candidates,
            admitted_candidates = prepared_candidates - unlocalized_candidates,
            unlocalized_candidates,
            selected_proposal,
            native_source_maps,
            proposal_preparation_ms = proposal_preparation_time.as_secs_f64() * 1000.0,
            setup_ms = setup_time.as_secs_f64() * 1000.0,
            elapsed_ms = selection_started.elapsed().as_secs_f64() * 1000.0,
            "Selected bounded soft routing before surface conversion"
        );
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let initial_cut_edges = graph
            .iter_edges_of(&graph.initial_state_cut)
            .map(|(_, edge, _)| edge)
            .collect::<Vec<_>>();
        // This is the first persistent surface mutation. Losing raw proposals
        // have already been dropped, and the winner is never generated twice.
        let generated = graph.convert_generated_expression_surfaces(
            generated,
            &canonization,
            &initial_cut_edges,
        )?;
        let cff = graph
            .cff_from_generated_expression(
                generated,
                &contract_subgraph,
                self.cutset,
                &OrientationPattern::default(),
                &options,
                None,
            )?
            .with_medium_projection(
                self.orientation.vacuum_subtraction,
                self.orientation.phase_quenched_difference,
            )?;
        self.orientation
            .record_energy_degree_bound_report(&cff.energy_degree_bound_report);
        let projected = self.project_cff(graph, to_contract, cff, contract_subgraph)?;
        Ok((numerator, projected))
    }

    pub(in crate::uv::approx) fn project_cff(
        self,
        graph: &Graph,
        to_contract: &SuBitGraph,
        cff: CutCFF,
        contract_subgraph: SuBitGraph,
    ) -> Result<OrientationIntegrands> {
        // A generalized source map can have several resolved production
        // extensions, but only some of them support the selected Cutkosky
        // residue. Restrict selector hosts to those admissible production IDs,
        // separately for every raised order. The root CFF is already the
        // authoritative selected source; reduced CFFs must consult that root.
        let has_selected_residue = self.cutset.residue_selector.lu.is_some()
            || self.cutset.residue_selector.left_th_cut.is_some()
            || self.cutset.residue_selector.right_th_cut.is_some();
        let valid_production_ids = if self.orientation.cff_options()?.representation
            == three_dimensional_reps::RepresentationMode::Ltd
        {
            // The selected source maps already own the complete LTD residue
            // sum. Reprojecting production maps cannot constrain their hosts.
            None
        } else if has_selected_residue && to_contract.is_empty() {
            Some(
                cff.terms
                    .iter()
                    .map(|(index, term)| {
                        let ids = term
                            .orientations
                            .iter()
                            .filter(|orientation| !orientation.orientation.variants.is_empty())
                            .filter_map(|orientation| orientation.production_orientation_id)
                            .collect::<BTreeSet<_>>();
                        (*index, ids)
                    })
                    .collect::<BTreeMap<_, _>>(),
            )
        } else if has_selected_residue
            && let Some(root_expression) = self.orientation.root_expression()
        {
            let unfiltered = OrientationPattern::default();
            Some(
                graph
                    .cff_from_production_expression(root_expression, self.cutset, &unfiltered)?
                    .terms
                    .into_iter()
                    .map(|(index, term)| {
                        let ids = term
                            .orientations
                            .into_iter()
                            .filter(|orientation| !orientation.orientation.variants.is_empty())
                            .filter_map(|orientation| orientation.production_orientation_id)
                            .collect::<BTreeSet<_>>();
                        (index, ids)
                    })
                    .collect::<BTreeMap<_, _>>(),
            )
        } else {
            None
        };
        let no_valid_production_ids = BTreeSet::new();
        let indices = cff.terms.keys().copied().collect::<Vec<_>>();
        let source_orientation_count = cff
            .terms
            .values()
            .map(|term| term.orientations.len())
            .sum::<usize>();
        let source_variant_count = cff
            .terms
            .values()
            .flat_map(|term| &term.orientations)
            .map(|term| term.orientation.variants.len())
            .sum::<usize>();
        // Convert this reduced CFF's energy-factor convention once. Any
        // localized finite coefficient keeps its existing forest signs.
        let production_prefactor = Atom::num(cff.production_prefactor_factor());
        let ids = self.orientation.orientation_ids()?;
        if ids.is_empty() {
            return Err(eyre!(
                "orientation pattern selects no production energy maps"
            ));
        }
        #[allow(clippy::type_complexity)]
        let mut terms: Vec<(
            OrientationID,
            Option<Vec<LinearEnergyExpr>>,
            BTreeMap<CutCFFIndex, Atom>,
        )> = Vec::new();
        // Full maps recover selectors for graph tree edges contracted by the
        // CFF source, not only the explicit UV subgraph. The former coarse
        // convention at to_contract alone is not a production projection.
        let internal_edges = graph.paired_edges(&contract_subgraph);
        for (index, cff_term) in cff.terms {
            let valid_production_ids = valid_production_ids.as_ref().map(|valid_by_index| {
                valid_by_index
                    .get(&index)
                    .unwrap_or(&no_valid_production_ids)
            });
            for reduced in cff_term.orientations {
                // A generalized carrier map can be under-resolved even for a
                // stored root residue. Keep that branch-owned numerator map
                // separate from the resolved production orientation selected
                // solely to partition the ordinary runtime orientation sum.
                let source_edge_energy_map = Some(reduced.orientation.edge_energy_map.clone());
                let reduced_expression = &reduced.expression * &production_prefactor;
                let localized = self.localized_orientation_terms(
                    graph,
                    &reduced.orientation,
                    &reduced_expression,
                    &contract_subgraph,
                    &internal_edges,
                    valid_production_ids,
                    reduced.production_orientation_id,
                )?;
                for (id, expression) in localized {
                    let branch = terms
                        .iter()
                        .position(|(selector_id, energy_map, _)| {
                            *selector_id == id && energy_map == &source_edge_energy_map
                        })
                        .unwrap_or_else(|| {
                            terms.push((
                                id,
                                source_edge_energy_map.clone(),
                                indices.iter().map(|index| (*index, Atom::Zero)).collect(),
                            ));
                            terms.len() - 1
                        });
                    *terms[branch]
                        .2
                        .get_mut(&index)
                        .expect("all projected CFF branch keys were initialized") += expression;
                }
            }
        }

        if terms.is_empty() {
            // A reduced cograph can have no residue at the selected threshold.
            // Preserve that zero on its cut-order support, just as for a zero
            // integrated coefficient, before entering the nonempty direct lane.
            debug_tags!(#generation, #uv, #integrated, #projection;
                stage = "empty_cff_projection",
                source_orientation_count,
                source_variant_count,
                contracted = %to_contract.string_label(),
                residue_selector = ?self.cutset.residue_selector,
                "Retaining a zero CFF projection on the selected cut orders"
            );
            return Ok(OrientationIntegrands::from_ids_and_indices(ids, &indices));
        }

        Ok(OrientationIntegrands(
            terms
                .into_iter()
                .map(|(selector_id, source_edge_energy_map, integrands)| {
                    OrientationIntegrandBranch {
                        selector_id,
                        source_edge_energy_map,
                        integrands: integrands.into_iter().collect(),
                    }
                })
                .collect(),
        ))
    }

    #[cfg(test)]
    pub(crate) fn map_numerator(
        self,
        graph: &Graph,
        orientation_id: OrientationID,
        source_edge_energy_map: Option<&[LinearEnergyExpr]>,
        numerator: &Atom,
    ) -> Result<Atom> {
        self.orientation
            .map_numerator(graph, orientation_id, source_edge_energy_map, numerator)
    }

    /// Materialize the opaque selector carried by an exact production-map
    /// branch. Explicit sums omit its runtime selector.
    #[cfg(test)]
    pub(crate) fn residue_map_key_selector(self, id: OrientationID) -> Atom {
        if !self.orientation.explicit_orientation_sum_only {
            id.atom()
        } else {
            Atom::one()
        }
    }
}

/// The generated soft-momentum routing proposal with the fewest native
/// source maps.
pub(super) struct SelectedProposal<P, G> {
    pub(super) source_maps: usize,
    pub(super) index: usize,
    pub(super) proposal: P,
    pub(super) generated: G,
    /// The number of proposals skipped because a contact stayed unlocalized.
    pub(super) unlocalized: usize,
}

/// Generates every proposal and keeps the one with the fewest native source
/// maps; earlier proposals win ties.
///
/// A routing can leave a loop energy whose last denominator carries more than
/// two powers, which no contact term localizes. Such a proposal is skipped, and
/// the error of the first one, the highest ranked, is returned only when no
/// proposal localizes. Every other generation error aborts the selection.
pub(super) fn select_fewest_source_maps<P, G>(
    proposals: impl IntoIterator<Item = P>,
    mut generate: impl FnMut(usize, &P) -> Result<G>,
    source_maps: impl Fn(&G) -> usize,
) -> Result<Option<SelectedProposal<P, G>>> {
    let mut selected: Option<SelectedProposal<P, G>> = None;
    let mut unlocalized = 0;
    let mut first_unlocalized_error = None;
    for (index, proposal) in proposals.into_iter().enumerate() {
        let generated = match generate(index, &proposal) {
            Ok(generated) => generated,
            Err(error) if is_unlocalized_energy_contact(&error) => {
                unlocalized += 1;
                first_unlocalized_error.get_or_insert(error);
                continue;
            }
            Err(error) => return Err(error),
        };
        let count = source_maps(&generated);
        if selected
            .as_ref()
            .is_none_or(|best| count < best.source_maps)
        {
            selected = Some(SelectedProposal {
                source_maps: count,
                index,
                proposal,
                generated,
                unlocalized: 0,
            });
        }
    }
    match (selected, first_unlocalized_error) {
        (None, Some(error)) => Err(error),
        (selected, _) => Ok(selected.map(|selected| SelectedProposal {
            unlocalized,
            ..selected
        })),
    }
}

/// Recognizes the native CFF rejection of an unlocalized energy contact
/// anywhere in a contextual error chain.
pub(super) fn is_unlocalized_energy_contact(error: &Report) -> bool {
    error.chain().any(|cause| {
        matches!(
            cause.downcast_ref::<GenerationError>(),
            Some(GenerationError::UnlocalizedEnergyContact { .. })
        )
    })
}
