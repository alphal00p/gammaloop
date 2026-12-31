//! Projected-4D mixed OS woods through the production hedge-poset forests.
//!
//! Each wood is admitted publicly, integrated with Vakint and projected to
//! CFF with exact denominator-reconstruction certificates. The checks keep
//! completed-component ownership, integrated policies and the auxiliary
//! vacuum-mass independence of the summed parent poles separate.
use super::*;
use crate::graph::FeynmanGraph;
use crate::initialisation;
use crate::utils;
use crate::uv::approx::integrated::native_mass_tests::QcdMassReference;
use crate::uv::orchestrator;
use crate::uv::orchestrator::os_wood_inventory_tests;
use crate::uv::orchestrator::{LocalCountertermValidationError, MixedOnShellPolicyRejection};
use crate::uv::settings::FinalIntegrandDimension;
use crate::uv::{CTIdentifier, CTRenormalizationRule};
use idenso::color::ColorSimplifySettings;
use idenso::tensor::AlgebraSettings;
use std::slice;
use symbolica::atom::AtomView;

const SELF_ENERGY_AND_VERTEX: &str =
    include_str!("../../../../tests/resources/graphs/local_disjoint_os_bottom_se_muv_vertex.dot");
const SELF_ENERGY_AND_GLUON_SELF_ENERGY: &str =
    include_str!("../../../../tests/resources/graphs/local_disjoint_os_bottom_se_ir_gluon_se.dot");
const GLUON_BUBBLE_IN_SELF_ENERGY: &str = include_str!(
    "../../../../tests/resources/graphs/local_os_bottom_self_energy_with_gluon_bubble.dot"
);
const CROSSED_SELF_ENERGY: &str =
    include_str!("../../../../tests/resources/graphs/local_os_bottom_crossed_self_energy.dot");
const SELF_ENERGY_IN_VERTEX: &str = include_str!(
    "../../../../tests/resources/graphs/local_muv_vertex_with_os_bottom_self_energy.dot"
);

/// The inventory's wildcard bottom rule, on the production hedge-poset route.
fn bottom_os_settings(projected: bool, ir_gluon: bool) -> GenerationSettings {
    GenerationSettings {
        explicit_orientation_sum_only: true,
        uv: UVgenerationSettings {
            final_integrand: FinalIntegrandDimension::ThreeD,
            add_marker: false,
            ..os_wood_inventory_tests::bottom_os_settings(projected, ir_gluon)
        },
        ..Default::default()
    }
}

fn import(source: &str) -> Result<Graph> {
    let mut graphs = Graph::from_dot(source, &utils::load_generic_model("sm"))?;
    assert_eq!(graphs.len(), 1, "one fixture graph expected");
    Ok(graphs.remove(0))
}

fn edges(graph: &Graph, filter: &SuBitGraph) -> Vec<usize> {
    graph
        .paired_edges(filter)
        .into_iter()
        .map(|edge| edge.0)
        .collect()
}

fn os_point_owners(atom: &Atom) -> BTreeSet<usize> {
    let mut owners = BTreeSet::new();
    let _ = atom.replace_map(|view, _, _| {
        if let AtomView::Fun(point) = view
            && point.get_symbol() == GS.os_mom
            && let Ok(edge) = usize::try_from(point.get(0))
        {
            owners.insert(edge);
        }
    });
    owners
}

struct ProjectedWood {
    graph: Graph,
    forests: Forests,
    settings: GenerationSettings,
}

impl ProjectedWood {
    /// Admit, integrate and project one mixed wood. The direct-3D rejection
    /// reason is returned for the caller's typed boundary check.
    fn certify(source: &str, ir_gluon: bool) -> Result<(Self, MixedOnShellPolicyRejection)> {
        let mut graph = import(source)?;
        let settings = bottom_os_settings(true, ir_gluon);
        let cuts = CutStructure::empty(&graph);
        assert!(
            orchestrator::validate_local_counterterm_schemes(&graph, &cuts, &settings.uv)?,
            "the projected route admits the wood and its massive OS frame"
        );
        let direct = bottom_os_settings(false, ir_gluon);
        let rejection =
            match orchestrator::validate_local_counterterm_schemes(&graph, &cuts, &direct.uv) {
                Err(LocalCountertermValidationError::MixedOnShellPolicy { reason, .. }) => reason,
                outcome => panic!("direct 3D replay has no mixed OS history: {outcome:?}"),
            };
        let model = graph.model.clone();
        let mut forests = Wood::new(cuts, &graph, &model, &settings)?.unfold();
        forests.integrate(&graph, &model, utils::vakint()?, &settings.uv)?;
        // Production CFF source, as in full_forest_evaluator; every projected
        // source preparation carries its exact denominator certificate.
        let numerator = graph
            .numerator(&graph.full_filter(), &graph.empty_subgraph())?
            .state
            .expr;
        let options = graph.denominator_only_cff_3d_expression_options();
        let surfaces = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let contracted_edges =
            graph.paired_edges(&graph.tree_edges.subtract(&graph.initial_state_cut));
        let production = graph.generate_3d_expression_for_integrand(
            &contracted_edges,
            &surfaces,
            &options,
            Some(numerator.expression()),
        )?;
        let orientation = OrientationProjection::exact_expression(
            &production,
            &options,
            &settings.orientation_pattern,
            true,
        );
        let mut context = Local4dProjectionContext {
            certify_denominator_reconstruction: true,
            ..Default::default()
        };
        for (compatible_subset, cutset) in forests.cuts.clone() {
            let localizer = Localizer::new(&cutset, orientation);
            for node in forests.compatible_topological_order(&compatible_subset)? {
                let operation = forests.graph[node].clone();
                let computed = forests.local_3d_for_node(
                    node,
                    &mut graph,
                    &cutset,
                    localizer,
                    &settings.uv,
                    &mut context,
                )?;
                forests
                    .compute_store
                    .entry(operation)
                    .or_default()
                    .cuts
                    .insert(cutset.clone(), computed);
            }
        }
        assert!(context.denominator_reconstruction_certificates > 0);
        assert_eq!(
            context.denominator_reconstruction_certificates,
            context.source_preparation_builds
        );
        let generated = forests.orientation_parametric_exprs(&graph, &settings.uv)?;
        assert_eq!(generated.len(), 1);
        assert!(
            generated[0]
                .integrands
                .iter()
                .any(|(_, root)| !root.is_zero())
        );
        Ok((
            Self {
                graph,
                forests,
                settings,
            },
            rejection,
        ))
    }

    /// Operation histories as source-edge lists, one per forest node.
    fn histories(&self) -> BTreeMap<NodeIndex, Vec<Vec<usize>>> {
        self.forests
            .graph
            .iter_nodes()
            .map(|(node, _, _)| {
                let mut history = Vec::new();
                let mut cursor = node;
                while !self.forests.graph[cursor].key.is_empty() {
                    history.push(edges(
                        &self.graph,
                        self.forests.source_spinney(cursor).filter(),
                    ));
                    match self.forests.graph.unique_parent(cursor) {
                        Some((previous, _)) => cursor = previous,
                        None => break,
                    }
                }
                history.reverse();
                (node, history)
            })
            .collect()
    }

    fn node_with_history(&self, expected: &[&[usize]]) -> NodeIndex {
        self.histories()
            .into_iter()
            .find_map(|(node, history)| {
                (history.len() == expected.len()
                    && history
                        .iter()
                        .zip(expected)
                        .all(|(left, right)| left == right))
                .then_some(node)
            })
            .unwrap_or_else(|| panic!("no forest node has history {expected:?}"))
    }

    fn computed(&self, node: NodeIndex) -> Result<&ComputeNode> {
        self.forests
            .compute_store
            .require(&self.forests.graph[node])
    }

    /// The summed integrated poles of every history ending in one connected
    /// parent are independent of the auxiliary vacuum mass. With
    /// `bare_has_scale_log`, the bare parent history alone must not be.
    fn assert_parent_poles_are_auxiliary_scale_free(
        &self,
        parent: &[usize],
        bare_has_scale_log: bool,
    ) -> Result<()> {
        let mut sum: Option<SymbolicTensor<IndexedStructure>> = None;
        let mut histories = 0;
        for (node, _, operation) in self.forests.graph.iter_nodes() {
            if operation.key.is_empty()
                || self.forests.graph.is_disjoint_union(node)
                || edges(&self.graph, self.forests.source_spinney(node).filter()) != parent
            {
                continue;
            }
            let pole = self
                .computed(node)?
                .integrated(operation)?
                .physical_pole()?;
            assert!(!pole.is_zero(), "{operation}: the parent pole is nonzero");
            histories += 1;
            sum = Some(match sum {
                Some(sum) => sum.try_add(&pole)?,
                None => pole,
            });
        }
        assert!(histories > 1, "the parent has completed-child histories");
        let sum = sum.expect("at least one parent history");
        assert!(
            sum.expression().contains_symbol(GS.dim_epsilon),
            "the summed parent pole is a nonzero Laurent series"
        );
        let derivative =
            sum.with_checked_expression(sum.expression().derivative(GS.m_uv_vacuum))?;
        let derivative = derivative.simplify_algebra(&AlgebraSettings {
            color: Some(ColorSimplifySettings::default().with_cof_dimension_invariants()),
            ..Default::default()
        })?;
        QcdMassReference::certify_finite_tagged_rows_zero(
            "summed parent poles are independent of the auxiliary vacuum mass",
            derivative,
        )?;
        if !bare_has_scale_log {
            return Ok(());
        }
        // The bare history alone keeps a nonlocal scale logarithm; only the
        // sum is local. This rejects a vacuous derivative certificate.
        let single = self
            .forests
            .graph
            .iter_nodes()
            .find(|(node, _, operation)| {
                operation.key.op_count() == 1
                    && edges(&self.graph, self.forests.source_spinney(*node).filter()) == parent
            })
            .map(|(node, _, _)| node)
            .expect("the bare parent history");
        let operation = &self.forests.graph[single];
        let alone = self
            .computed(single)?
            .integrated(operation)?
            .physical_pole()?;
        let alone = alone
            .with_checked_expression(alone.expression().derivative(GS.m_uv_vacuum))?
            .simplify_algebra(&AlgebraSettings {
                color: Some(ColorSimplifySettings::default().with_cof_dimension_invariants()),
                ..Default::default()
            })?;
        assert!(
            QcdMassReference::certify_finite_tagged_rows_zero(
                "a bare two-loop parent pole alone depends on the auxiliary mass",
                alone,
            )
            .is_err()
        );
        Ok(())
    }

    /// A disconnected union is the product of its completed components:
    /// local/local, local/frozen, frozen/local and frozen/frozen sectors.
    fn assert_completed_disjoint_product(
        &self,
        components: [(&[usize], ApproximationType); 2],
    ) -> Result<()> {
        let union = self
            .forests
            .graph
            .iter_nodes()
            .find_map(|(node, _, operation)| {
                (self.forests.graph.is_disjoint_union(node) && operation.key.op_count() == 2)
                    .then_some(node)
            })
            .expect("the primitive disconnected union");
        let mut nodes = self.forests.disconnected_component_nodes(union)?;
        nodes.sort_by_key(|node| edges(&self.graph, self.forests.source_spinney(*node).filter()));
        let mut expected = components.to_vec();
        expected.sort_by_key(|(edges, _)| edges.to_vec());
        for (node, (edges_expected, scheme)) in nodes.iter().zip(&expected) {
            let source = self.forests.source_spinney(*node);
            assert_eq!(&edges(&self.graph, source.filter()), edges_expected);
            assert_eq!(source.renormalization_scheme, *scheme);
        }
        let completed = nodes
            .iter()
            .map(|node| self.forests.recursion_input_4d(*node))
            .collect::<Result<Vec<_>>>()?;
        let operation = &self.forests.graph[union];
        let actual = self.computed(union)?.local_4d(operation)?;
        let forward = Local4dCts::from_full_product(completed.clone())?;
        let reverse = Local4dCts::from_full_product(completed.iter().rev().cloned())?;
        assert_eq!(actual.atom(), forward.atom());
        assert!(
            actual
                .atom()
                .try_sub(reverse.atom())?
                .simplify_algebra(&AlgebraSettings::default())?
                .is_zero(),
            "both component enumeration orders give the same union"
        );

        // Every product sector is one exact signed pair of completed sectors.
        let factors = completed
            .iter()
            .map(|factor| factor.sectors().cloned().collect::<Vec<_>>())
            .collect::<Vec<_>>();
        let mut classes = BTreeSet::new();
        let sectors = actual
            .active_sectors()
            .iter()
            .chain(actual.recursive_completion())
            .collect::<Vec<_>>();
        assert_eq!(sectors.len(), factors[0].len() * factors[1].len());
        for (index, sector) in sectors.iter().enumerate() {
            let pair = factors[0]
                .iter()
                .flat_map(|left| factors[1].iter().map(move |right| (left, right)))
                .find(|(left, right)| {
                    left.atom.try_mul(&right.atom).ok().as_ref() == Some(&sector.atom)
                })
                .unwrap_or_else(|| {
                    panic!("union sector {index} is a product of completed sectors")
                });
            let frozen = [pair.0, pair.1].map(|factor| !factor.frozen_lmbs().is_empty());
            classes.insert(frozen);
            // The union keeps both frozen frames, in its own factor order.
            let frames = |lmbs: &mut dyn Iterator<Item = &LoopMomentumBasis>| {
                let mut frames = lmbs
                    .map(|lmb| lmb.loop_edges.raw.clone())
                    .collect::<Vec<_>>();
                frames.sort();
                frames
            };
            assert_eq!(
                frames(&mut sector.frozen_lmbs().iter()),
                frames(&mut pair.0.frozen_lmbs().iter().chain(pair.1.frozen_lmbs()))
            );
            // A frozen OS factor is its vacuum finite addback: no fixed point.
            let owners = os_point_owners(sector.atom.expression());
            for (factor, (_, scheme)) in [pair.0, pair.1].into_iter().zip(&expected) {
                if *scheme == ApproximationType::OS && !factor.frozen_lmbs().is_empty() {
                    assert!(os_point_owners(factor.atom.expression()).is_empty());
                }
            }
            assert!(owners.len() <= 1, "one OS factor owns at most one point");
        }
        assert_eq!(
            classes,
            BTreeSet::from([[false, false], [false, true], [true, false], [true, true]]),
            "local/local, local/frozen, frozen/local and frozen/frozen all occur"
        );
        assert_eq!(
            actual.recursive_completion().len(),
            1,
            "only the frozen/frozen product is fully integrated"
        );

        // Integrated projections factorize; the product pole is local.
        let integrated = self.computed(union)?.integrated(operation)?;
        let pole = integrated.physical_pole()?;
        assert!(!pole.is_zero());
        let derivative =
            pole.with_checked_expression(pole.expression().derivative(GS.m_uv_vacuum))?;
        QcdMassReference::certify_finite_tagged_rows_zero(
            "the disconnected product pole has no auxiliary vacuum mass",
            derivative.simplify_algebra(&AlgebraSettings {
                color: Some(ColorSimplifySettings::default().with_cof_dimension_invariants()),
                ..Default::default()
            })?,
        )?;
        for node in nodes {
            let operation = &self.forests.graph[node];
            let computed = self.computed(node)?;
            let integrated = computed.integrated(operation)?;
            let finite = integrated.finite_counterterm()?;
            assert!(!integrated.physical_pole()?.is_zero());
            assert!(
                finite
                    .expression()
                    .derivative(GS.dim_epsilon)
                    .replace(GS.dim_epsilon)
                    .with(0)
                    .replace(GS.integrated_loop_scale)
                    .with(1)
                    .expand()
                    != Atom::Zero,
                "each factor retains its positive-epsilon finite coefficient"
            );
            let local = computed.local_4d(operation)?;
            let differs = local
                .active_sectors()
                .iter()
                .any(|sector| sector.integration_atom().expression() != sector.atom.expression());
            assert_eq!(
                differs,
                self.forests.source_spinney(node).renormalization_scheme == ApproximationType::OS,
                "only OS integrates its vacuum remainder instead of the complete local term"
            );
        }
        Ok(())
    }
}

#[test]
fn projected_disjoint_os_self_energy_and_muv_vertex_compose_completed_components() -> Result<()> {
    initialisation::test_initialise()?;
    let (wood, rejection) = ProjectedWood::certify(SELF_ENERGY_AND_VERTEX, false)?;
    assert_eq!(
        rejection,
        MixedOnShellPolicyRejection::DirectThreeDDisconnectedNonOs
    );
    wood.assert_completed_disjoint_product([
        (&[3, 4], ApproximationType::OS),
        (&[6, 7, 8], ApproximationType::MUV),
    ])
}

#[test]
fn projected_disjoint_os_self_energy_and_ir_gluon_self_energy_compose_completed_components()
-> Result<()> {
    initialisation::test_initialise()?;
    let (wood, rejection) = ProjectedWood::certify(SELF_ENERGY_AND_GLUON_SELF_ENERGY, true)?;
    assert_eq!(
        rejection,
        MixedOnShellPolicyRejection::DirectThreeDDisconnectedNonOs
    );
    wood.assert_completed_disjoint_product([
        (&[3, 4], ApproximationType::OS),
        (&[7, 8], ApproximationType::IR),
    ])
}

#[test]
fn projected_os_self_energy_over_muv_gluon_bubbles_has_local_parent_poles() -> Result<()> {
    initialisation::test_initialise()?;
    for source in [
        GLUON_BUBBLE_IN_SELF_ENERGY.to_owned(),
        GLUON_BUBBLE_IN_SELF_ENERGY.replace("particle=d", "particle=b"),
    ] {
        let (wood, rejection) = ProjectedWood::certify(&source, false)?;
        assert_eq!(
            rejection,
            MixedOnShellPolicyRejection::DirectThreeDOsOverMuv
        );
        let child = wood.node_with_history(&[&[3, 4]]);
        assert_eq!(
            wood.forests.source_spinney(child).renormalization_scheme,
            ApproximationType::MUV
        );
        assert_eq!(wood.forests.source_spinney(child).dod, 2);
        let nested = wood.node_with_history(&[&[3, 4], &[2, 3, 4, 5, 6]]);
        assert_eq!(
            wood.forests.source_spinney(nested).renormalization_scheme,
            ApproximationType::OS
        );
        let operation = &wood.forests.graph[nested];
        let local = wood.computed(nested)?.local_4d(operation)?;
        // O_v, U_1 and U_1 O_v act on the local child and on its frozen
        // finite addback; the OS parent integrates only U_1 - U_1 O_v.
        let frozen = local
            .active_sectors()
            .iter()
            .filter(|sector| !sector.frozen_lmbs().is_empty())
            .collect::<Vec<_>>();
        assert_eq!(frozen.len(), 1);
        assert_eq!(
            frozen[0].frozen_lmbs(),
            slice::from_ref(&wood.forests.source_spinney(child).lmb)
        );
        assert!(local.active_sectors().iter().all(|sector| {
            sector.integration_atom().expression() != sector.atom.expression()
                && os_point_owners(sector.atom.expression()) == BTreeSet::from([0])
        }));
        // The transverse bubble insertion has no double pole in the field-like
        // vacuum remainder, so even its bare parent pole is scale free.
        wood.assert_parent_poles_are_auxiliary_scale_free(&[2, 3, 4, 5, 6], false)?;
    }
    Ok(())
}

#[test]
fn projected_crossed_os_self_energy_over_muv_vertices_has_local_parent_poles() -> Result<()> {
    initialisation::test_initialise()?;
    let (wood, rejection) = ProjectedWood::certify(CROSSED_SELF_ENERGY, false)?;
    assert_eq!(
        rejection,
        MixedOnShellPolicyRejection::DirectThreeDOsOverMuv
    );
    let histories = wood.histories().into_values().collect::<BTreeSet<_>>();
    let parent = vec![2, 3, 4, 5, 6];
    assert_eq!(
        histories,
        BTreeSet::from([
            vec![],
            vec![vec![2, 3, 5]],
            vec![vec![3, 4, 6]],
            vec![parent.clone()],
            vec![vec![2, 3, 5], parent.clone()],
            vec![vec![3, 4, 6], parent.clone()],
        ]),
        "overlapping vertex children never share a history"
    );
    wood.assert_parent_poles_are_auxiliary_scale_free(&parent, true)
}

#[test]
fn projected_logarithmic_muv_vertex_over_os_self_energy_has_local_parent_poles() -> Result<()> {
    initialisation::test_initialise()?;
    let (wood, rejection) = ProjectedWood::certify(SELF_ENERGY_IN_VERTEX, false)?;
    assert_eq!(
        rejection,
        MixedOnShellPolicyRejection::DirectThreeDMuvOverOs
    );
    let child = wood.node_with_history(&[&[4, 5]]);
    let parent = [3, 4, 5, 6, 7, 8];
    let nested = wood.node_with_history(&[&[4, 5], &parent]);
    let source = wood.forests.source_spinney(nested);
    assert_eq!(source.renormalization_scheme, ApproximationType::MUV);
    assert_eq!(source.dod, 0);
    let operation = &wood.forests.graph[nested];
    let local = wood.computed(nested)?.local_4d(operation)?;
    // The MUV parent integrates its complete local expansion of both the
    // physical OS child branch and the child's frozen vacuum addback.
    assert_eq!(local.active_sectors().len(), 2);
    for sector in local.active_sectors() {
        assert_eq!(sector.integration_atom(), &sector.atom);
    }
    assert_eq!(
        local
            .active_sectors()
            .iter()
            .filter(|sector| sector.frozen_lmbs()
                == slice::from_ref(&wood.forests.source_spinney(child).lmb))
            .count(),
        1
    );
    let child_operation = &wood.forests.graph[child];
    let child_integrated = wood.computed(child)?.integrated(child_operation)?;
    assert!(
        child_integrated
            .finite_counterterm()?
            .expression()
            .contains_symbol(GS.dim_epsilon),
        "the OS child retains positive epsilon orders for the parent pole"
    );
    wood.assert_parent_poles_are_auxiliary_scale_free(&parent, true)?;
    // The completed wood is exported once through its terminal projections.
    let origins = PartOrigins::new(&wood.graph, &wood.settings.uv)?;
    wood.forests
        .renormalization_part_of_ends(&wood.graph, &wood.settings.uv, &origins)?;
    Ok(())
}

#[test]
fn mixed_os_admission_keeps_unqualified_policies_rejected() -> Result<()> {
    initialisation::test_initialise()?;
    let pole_part = |projected: bool| {
        let mut settings = bottom_os_settings(projected, false).uv;
        settings.renormalization_prescription.log_divergent = ApproximationType::PolePart;
        settings
    };
    // The self-energy and vertex fixture may also expose its 1PR two-loop
    // parent; either relation must be rejected with the typed reason.
    let nested = MixedOnShellPolicyRejection::UnsupportedNestedPair;
    let disconnected = MixedOnShellPolicyRejection::UnsupportedDisconnectedPair;
    for (source, reasons) in [
        (SELF_ENERGY_AND_VERTEX, [nested, disconnected].as_slice()),
        (SELF_ENERGY_IN_VERTEX, [nested].as_slice()),
    ] {
        let graph = import(source)?;
        let cuts = CutStructure::empty(&graph);
        for projected in [false, true] {
            let error = orchestrator::validate_local_counterterm_schemes(
                &graph,
                &cuts,
                &pole_part(projected),
            )
            .expect_err("OS with PolePart needs pole-times-positive-epsilon qualification");
            assert!(
                matches!(
                    error,
                    LocalCountertermValidationError::MixedOnShellPolicy {
                        other_scheme: ApproximationType::PolePart,
                        reason,
                        ..
                    } if reasons.contains(&reason)
                ),
                "{error}"
            );
        }
    }

    // A degree-two MUV gluon parent over an OS top child stays deferred on
    // both routes: its local soft branch is not qualified.
    let graph = import(include_str!(
        "../../../../tests/resources/graphs/paper_appendix_b1_nested_gluon_self_energy.dot"
    ))?;
    let cuts = CutStructure::empty(&graph);
    for projected in [false, true] {
        let mut settings = bottom_os_settings(projected, false).uv;
        settings.renormalization_prescription.overrides = vec![CTRenormalizationRule::new(
            CTIdentifier::new(vec![-6, 6], None),
            ApproximationType::OS,
        )];
        let error = orchestrator::validate_local_counterterm_schemes(&graph, &cuts, &settings)
            .expect_err("positive-degree MUV over OS is deferred");
        assert!(
            matches!(
                error,
                LocalCountertermValidationError::MixedOnShellPolicy {
                    reason: MixedOnShellPolicyRejection::PositiveDegreeMuvOverOs,
                    ..
                }
            ),
            "{error}"
        );
    }
    Ok(())
}
