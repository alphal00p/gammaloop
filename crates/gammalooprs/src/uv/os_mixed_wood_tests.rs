//! Projected-4D mixed OS woods through the production hedge-poset forests.
//!
//! Each wood is admitted publicly, integrated with Vakint and projected to
//! CFF with exact denominator-reconstruction certificates. The checks keep
//! completed-component ownership, integrated policies and the auxiliary
//! vacuum-mass independence of the summed parent poles separate.
use super::*;
use crate::graph::FeynmanGraph;
use crate::initialisation::test_initialise;
use crate::utils;
use crate::uv::approx::integrated::native_mass_tests::QcdMassReference;
use crate::uv::approx::local_4d::FourDSector;
use crate::uv::lorentz::UvLorentzScheme;
use crate::uv::orchestrator::os_wood_inventory_tests;
use crate::uv::orchestrator::validate_local_counterterm_schemes;
use crate::uv::settings::FinalIntegrandDimension;
use crate::uv::{CTIdentifier, CTRenormalizationRule, UVOrchestrator};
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
            orchestrator: UVOrchestrator::HedgePoset,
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
    /// message is returned for the caller's typed boundary check.
    fn certify(source: &str, ir_gluon: bool) -> Result<(Self, String)> {
        let (wood, direct) = Self::certify_projected(source, ir_gluon)?;
        let rejection = direct
            .expect_err("direct 3D replay has no mixed OS history")
            .to_string();
        Ok((wood, rejection))
    }

    /// Admit, integrate and project one wood on the projected route; the
    /// direct-3D admission outcome is returned unchanged.
    fn certify_projected(source: &str, ir_gluon: bool) -> Result<(Self, Result<bool>)> {
        let (mut wood, direct) = Self::integrate_admitted(source, ir_gluon)?;
        wood.project_to_cff()?;
        Ok((wood, direct))
    }

    /// Admit one wood on the projected route and integrate it with Vakint.
    fn integrate_admitted(source: &str, ir_gluon: bool) -> Result<(Self, Result<bool>)> {
        let (wood, on_shell, direct) = Self::integrate_with(
            source,
            bottom_os_settings(true, ir_gluon),
            &bottom_os_settings(false, ir_gluon),
        )?;
        assert!(
            on_shell,
            "the projected route admits the wood and its massive OS frame"
        );
        Ok((wood, direct))
    }

    /// Admit one wood under `settings`, returning whether it has a massive OS
    /// frame, and integrate it with Vakint; the admission outcome under
    /// `direct` is returned unchanged.
    fn integrate_with(
        source: &str,
        settings: GenerationSettings,
        direct: &GenerationSettings,
    ) -> Result<(Self, bool, Result<bool>)> {
        let graph = import(source)?;
        let cuts = CutStructure::empty(&graph);
        let on_shell = validate_local_counterterm_schemes(&graph, &cuts, &settings.uv)?;
        let rejection = validate_local_counterterm_schemes(&graph, &cuts, &direct.uv);
        let model = graph.model.clone();
        let mut forests = Wood::new(cuts, &graph, &model, &settings)?.unfold();
        forests.integrate(&graph, &model, utils::vakint()?, &settings.uv)?;
        Ok((
            Self {
                graph,
                forests,
                settings,
            },
            on_shell,
            rejection,
        ))
    }

    /// Project every node to CFF as production does, each source preparation
    /// with its exact denominator-reconstruction certificate.
    fn project_to_cff(&mut self) -> Result<()> {
        let Self {
            graph,
            forests,
            settings,
        } = self;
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
                let computed = forests
                    .local_3d_for_node(node, graph, &cutset, localizer, &settings.uv, &mut context)
                    .wrap_err_with(|| format!("projecting {operation} to CFF"))?;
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
        let generated = forests.orientation_parametric_exprs(graph, &settings.uv)?;
        assert_eq!(generated.len(), 1);
        assert!(
            generated[0]
                .integrands
                .iter()
                .any(|(_, root)| !root.is_zero())
        );
        Ok(())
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

    /// The physical pole of one node at the completed physical boundary,
    /// where the expansion bookkeeping mass is the auxiliary vacuum mass.
    /// A positive-degree MUV parent produces both in separate mUV² terms.
    fn identified_pole(&self, node: NodeIndex) -> Result<SymbolicTensor<IndexedStructure>> {
        let pole = self
            .computed(node)?
            .integrated(&self.forests.graph[node])?
            .physical_pole()?;
        Ok(pole.with_checked_expression(
            pole.expression()
                .replace(GS.m_uv_expansion)
                .with(GS.m_uv_vacuum),
        )?)
    }

    /// The summed integrated physical poles of every nonzero history ending
    /// in one connected parent.
    fn summed_parent_pole(&self, parent: &[usize]) -> Result<SymbolicTensor<IndexedStructure>> {
        let mut sum: Option<SymbolicTensor<IndexedStructure>> = None;
        let mut histories = 0;
        for (node, _, operation) in self.forests.graph.iter_nodes() {
            if operation.key.is_empty()
                || self.forests.graph.is_disjoint_union(node)
                || edges(&self.graph, self.forests.source_spinney(node).filter()) != parent
            {
                continue;
            }
            let pole = self.identified_pole(node)?;
            if pole.is_zero() {
                continue;
            }
            histories += 1;
            sum = Some(match sum {
                Some(sum) => sum.try_add(&pole)?,
                None => pole,
            });
        }
        assert!(histories > 1, "the parent has completed-child histories");
        Ok(sum.expect("at least one parent history"))
    }

    /// The summed integrated poles of every history ending in one connected
    /// parent are independent of the auxiliary vacuum mass. With
    /// `bare_has_scale_log`, the bare parent history alone must not be.
    fn assert_parent_poles_are_auxiliary_scale_free(
        &self,
        parent: &[usize],
        bare_has_scale_log: bool,
    ) -> Result<()> {
        let sum = self.summed_parent_pole(parent)?;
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
        let alone = self.identified_pole(single)?;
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
                    left.atom.clone().multiply(right.atom.clone()).ok().as_ref()
                        == Some(&sector.atom)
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
            // OS integrates its vacuum remainder; a certified gauge-boson
            // two-point IR component integrates U - US, its soft jet cancelling
            // over the gauge set. Every other component integrates its complete
            // local term.
            let spinney = self.forests.source_spinney(node);
            let vacuum_policy = match spinney.renormalization_scheme {
                ApproximationType::OS => true,
                ApproximationType::IR => {
                    spinney.dod == 2
                        && self.graph.has_unbroken_gauge_boson_two_point_ward_identity(
                            &self.graph.model,
                            spinney.filter(),
                        )
                }
                _ => false,
            };
            assert_eq!(
                differs, vacuum_policy,
                "only OS and certified gauge-boson two-point IR components integrate a vacuum remainder instead of the complete local term"
            );
        }
        Ok(())
    }
}

#[test]
fn projected_disjoint_os_self_energy_and_muv_vertex_compose_completed_components() -> Result<()> {
    test_initialise()?;
    let (wood, rejection) = ProjectedWood::certify(SELF_ENERGY_AND_VERTEX, false)?;
    assert!(rejection.contains("direct 3D disjoint replay supports only OS factors"));
    wood.assert_completed_disjoint_product([
        (&[3, 4], ApproximationType::OS),
        (&[6, 7, 8], ApproximationType::MUV),
    ])
}

#[test]
fn projected_disjoint_os_self_energy_and_ir_gluon_self_energy_compose_completed_components()
-> Result<()> {
    test_initialise()?;
    let (wood, rejection) = ProjectedWood::certify(SELF_ENERGY_AND_GLUON_SELF_ENERGY, true)?;
    assert!(rejection.contains("direct 3D disjoint replay supports only OS factors"));
    wood.assert_completed_disjoint_product([
        (&[3, 4], ApproximationType::OS),
        (&[7, 8], ApproximationType::IR),
    ])
}

#[test]
fn projected_os_self_energy_over_muv_gluon_bubbles_has_local_parent_poles() -> Result<()> {
    test_initialise()?;
    for source in [
        GLUON_BUBBLE_IN_SELF_ENERGY.to_owned(),
        GLUON_BUBBLE_IN_SELF_ENERGY.replace("particle=d", "particle=b"),
    ] {
        let (wood, rejection) = ProjectedWood::certify(&source, false)?;
        assert!(rejection.contains("direct 3D OS replay has no MUV child prefix"));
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
    test_initialise()?;
    let (wood, rejection) = ProjectedWood::certify(CROSSED_SELF_ENERGY, false)?;
    assert!(rejection.contains("direct 3D OS replay has no MUV child prefix"));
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
    test_initialise()?;
    let (wood, rejection) = ProjectedWood::certify(SELF_ENERGY_IN_VERTEX, false)?;
    assert!(rejection.contains("direct 3D OS replay has no MUV parent history"));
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
    wood.forests
        .renormalization_part_of_ends(&wood.graph, &wood.settings.uv)?;
    Ok(())
}

#[test]
fn mixed_os_admission_keeps_unqualified_policies_rejected() -> Result<()> {
    test_initialise()?;
    let pole_part = |projected: bool| {
        let mut settings = bottom_os_settings(projected, false).uv;
        settings.renormalization_prescription.log_divergent = ApproximationType::PolePart;
        settings
    };
    // The self-energy and vertex fixture may also expose its 1PR two-loop
    // parent; either relation must be rejected with the typed reason.
    for (source, relation) in [
        (SELF_ENERGY_AND_VERTEX, ""),
        (SELF_ENERGY_IN_VERTEX, "nested "),
    ] {
        let graph = import(source)?;
        let cuts = CutStructure::empty(&graph);
        for projected in [false, true] {
            let error = validate_local_counterterm_schemes(&graph, &cuts, &pole_part(projected))
                .expect_err("OS with PolePart needs pole-times-positive-epsilon qualification")
                .to_string();
            assert!(
                error.contains(&format!("no mixed OS policy exists for this {relation}")),
                "{error}"
            );
        }
    }

    // A degree-two MUV gluon parent over an OS top child is admitted on the
    // projected route by its Ward certificate; direct 3D still rejects it.
    // Exchanging a photon in the child removes the certificate.
    let top = include_str!(
        "../../../../tests/resources/graphs/paper_appendix_b1_nested_gluon_self_energy.dot"
    );
    for (source, projected_reason) in [
        (top.to_owned(), None),
        (
            top.replace("id=4 particle=g", "id=4 particle=a"),
            Some(
                "a positive-degree MUV parent over OS requires a degree-two parent with the canonical-QCD self-energy-insertion Ward certificate",
            ),
        ),
    ] {
        let graph = import(&source)?;
        let cuts = CutStructure::empty(&graph);
        for projected in [false, true] {
            let mut settings = bottom_os_settings(projected, false).uv;
            settings.renormalization_prescription.overrides = vec![CTRenormalizationRule::new(
                CTIdentifier::new(BTreeSet::from([-6, 6]), None),
                ApproximationType::OS,
            )];
            let outcome = validate_local_counterterm_schemes(&graph, &cuts, &settings);
            let expected = if projected {
                projected_reason
            } else {
                Some("direct 3D OS replay has no MUV parent history")
            };
            match (outcome, expected) {
                (Ok(admitted), None) => assert!(admitted),
                (Err(error), Some(reason)) => {
                    assert!(error.to_string().contains(reason), "{error}")
                }
                (outcome, expected) => {
                    panic!("unexpected admission {outcome:?}, expected rejection {expected:?}")
                }
            }
        }
    }
    Ok(())
}

const GLUON_BUBBLE_OVER_OS_SELF_ENERGY: &str = include_str!(
    "../../../../tests/resources/graphs/local_muv_gluon_self_energy_with_os_bottom_self_energy.dot"
);

#[test]
fn projected_degree_two_muv_gluon_parent_over_os_has_the_poles_of_its_ir_partner() -> Result<()> {
    test_initialise()?;
    let child = [3, 4];
    let parent = [2, 3, 4, 5, 6];
    // Admission and Vakint integration of the wood and of its Ward-certified
    // IR partner; their CFF projection is a separate boundary checked below.
    let (mut ir, _) = ProjectedWood::integrate_admitted(GLUON_BUBBLE_OVER_OS_SELF_ENERGY, true)?;
    let (mut muv, direct) =
        ProjectedWood::integrate_admitted(GLUON_BUBBLE_OVER_OS_SELF_ENERGY, false)?;
    assert!(
        direct
            .expect_err("direct 3D has no MUV parent history")
            .to_string()
            .contains("direct 3D OS replay has no MUV parent history")
    );
    let nested = muv.node_with_history(&[&child, &parent]);
    let source = muv.forests.source_spinney(nested);
    assert_eq!(source.renormalization_scheme, ApproximationType::MUV);
    assert_eq!(source.dod, 2);
    let operation = &muv.forests.graph[nested];
    let local = muv.computed(nested)?.local_4d(operation)?;
    // The local child keeps its soft rearrangement of W outside the analytic
    // input; the frozen vacuum addback carries the ordinary MUV operation.
    let child_lmb = &muv
        .forests
        .source_spinney(muv.node_with_history(&[&child]))
        .lmb;
    for sector in local.active_sectors() {
        let frozen = sector.frozen_lmbs() == slice::from_ref(child_lmb);
        assert_eq!(
            sector.integration_atom() == &sector.atom,
            frozen,
            "only the local OS child sector has a separate analytic input"
        );
    }
    assert_eq!(
        local
            .active_sectors()
            .iter()
            .filter(|sector| sector.frozen_lmbs().is_empty())
            .count(),
        1
    );
    // The overlapping bottom box owns the correlated hard stratum that the
    // four-family oracle omits; it is an ordinary logarithmic MUV component.
    let bottom_box = muv.node_with_history(&[&[2, 3, 5, 6]]);
    let bottom_box = muv.forests.source_spinney(bottom_box);
    assert_eq!(bottom_box.renormalization_scheme, ApproximationType::MUV);
    assert_eq!(bottom_box.dod, 0);
    muv.assert_parent_poles_are_auxiliary_scale_free(&parent, true)?;

    // The IR partner has the same summed parent poles: the two schemes
    // differ by a finite local rearrangement.
    let ir_nested = ir.node_with_history(&[&child, &parent]);
    assert_eq!(
        ir.forests.source_spinney(ir_nested).renormalization_scheme,
        ApproximationType::IR
    );
    let difference = muv
        .summed_parent_pole(&parent)?
        .try_sub(&ir.summed_parent_pole(&parent)?)?;
    QcdMassReference::certify_finite_tagged_rows_zero(
        "MUV and IR over OS have equal summed parent poles",
        difference.simplify_algebra(&AlgebraSettings {
            color: Some(ColorSimplifySettings::default().with_cof_dimension_invariants()),
            ..Default::default()
        })?,
    )?;

    // The parent soft branch keeps the child's typed on-shell point in each
    // denominator polynomial, so both woods reach CFF with every source
    // preparation carrying its exact denominator-reconstruction certificate.
    for wood in [&mut ir, &mut muv] {
        wood.project_to_cff()?;
    }
    Ok(())
}

const THREE_LOOP_CHAIN_OVER_OS: &str = include_str!(
    "../../../../tests/resources/graphs/local_os_bottom_self_energy_with_muv_bubble_over_os.dot"
);

/// The epsilon^power coefficient of a node's physical finite counterterm.
fn finite_epsilon_coefficient(wood: &ProjectedWood, node: NodeIndex, power: u32) -> Result<Atom> {
    let finite = wood
        .computed(node)?
        .integrated(&wood.forests.graph[node])?
        .physical_finite_counterterm()?;
    let mut coefficient = finite.expression().clone();
    for _ in 0..power {
        coefficient = coefficient.derivative(GS.dim_epsilon);
    }
    Ok(coefficient
        .replace(GS.dim_epsilon)
        .with(Atom::Zero)
        .expand())
}

#[test]
fn projected_three_loop_os_chain_over_muv_bubble_over_os_keeps_child_laurent_depth() -> Result<()> {
    test_initialise()?;
    let (mut wood, direct) = ProjectedWood::integrate_admitted(THREE_LOOP_CHAIN_OVER_OS, false)?;
    // The chain has an MUV parent over the one-loop OS child and an MUV child
    // under the three-loop OS parent; direct 3D replay rejects either history.
    let rejection = direct
        .expect_err("direct 3D replays no MUV history next to OS")
        .to_string();
    assert!(
        rejection.contains("direct 3D OS replay has no MUV parent history")
            || rejection.contains("direct 3D OS replay has no MUV child prefix"),
        "{rejection}"
    );
    // wood.max_loops + 1: a three-loop master keeps epsilon^-3..epsilon^0, a
    // one-loop child epsilon^-1..epsilon^2.
    assert_eq!(
        wood.forests
            .wood
            .vakint_settings
            .number_of_terms_in_epsilon_expansion,
        4
    );
    let one = [4, 5];
    let two = [3, 4, 5, 6, 7];
    let three = [2, 3, 4, 5, 6, 7, 8, 9];
    // The full chain OS[3L] > MUV[2L] > OS[1L] and its skipped middle.
    for history in [&[&one[..], &two, &three][..], &[&one, &three]] {
        let node = wood.node_with_history(history);
        assert_eq!(
            wood.forests.source_spinney(node).renormalization_scheme,
            ApproximationType::OS
        );
    }
    let middle = wood.node_with_history(&[&one, &two]);
    assert_eq!(
        wood.forests.source_spinney(middle).renormalization_scheme,
        ApproximationType::MUV
    );
    assert_eq!(wood.forests.source_spinney(middle).dod, 2);
    // A one-loop child under two enclosing poles needs its epsilon^2 finite
    // coefficient; the two-loop child under one pole its epsilon^1 one.
    let primitive = wood.node_with_history(&[&one]);
    assert!(!finite_epsilon_coefficient(&wood, primitive, 2)?.is_zero());
    assert!(!finite_epsilon_coefficient(&wood, middle, 1)?.is_zero());
    wood.assert_parent_poles_are_auxiliary_scale_free(&three, false)?;
    // The MUV-over-OS soft branch also reaches CFF under its OS parent.
    wood.project_to_cff()
}

const CURRENT_TRIANGLE_OVER_OS_SELF_ENERGY: &str = include_str!(
    "../../../../tests/resources/graphs/local_muv_z_triangle_with_os_top_self_energy.dot"
);
const SINGLET_VERTEX_OVER_TRIANGLE_OVER_OS: &str = include_str!(
    "../../../../tests/resources/graphs/local_muv_singlet_z_vertex_over_triangle_over_os_top_self_energy.dot"
);

/// The NDR-Larin projected route with every top two-point component OS, or
/// with the default MUV prescription when `top_os` is false.
fn top_os_settings(projected: bool, top_os: bool) -> GenerationSettings {
    let mut settings = bottom_os_settings(projected, false);
    settings.uv.lorentz_scheme = UvLorentzScheme::NdrLarin;
    settings.uv.renormalization_prescription.overrides = if top_os {
        vec![CTRenormalizationRule::new(
            CTIdentifier::new(BTreeSet::from([-6, 6]), None),
            ApproximationType::OS,
        )]
    } else {
        Vec::new()
    };
    settings
}

/// The local sector of the nested node `[child, parent]` with no frozen
/// child: the completed local child inserted in the cograph.
fn local_child_sector(
    wood: &ProjectedWood,
    child: &[usize],
    parent: &[usize],
) -> Result<FourDSector> {
    let nested = wood.node_with_history(&[child, parent]);
    let local = wood
        .computed(nested)?
        .local_4d(&wood.forests.graph[nested])?;
    let mut sectors = local
        .active_sectors()
        .iter()
        .filter(|sector| sector.frozen_lmbs().is_empty());
    let sector = sectors.next().expect("the local child sector").clone();
    assert!(sectors.next().is_none(), "one local child sector");
    Ok(sector)
}

/// The parity-certified degree-one MUV parent over the OS top self-energy in
/// the closed top triangle with a Z (axial and vector, NDR-Larin) or photon
/// current and two gluons: admitted only on the projected route; its local
/// child sector integrates the analytic input U[(X - W) Y] apart from the
/// on-shell atom; the summed parent poles do not depend on the auxiliary
/// vacuum mass and equal those of the MUV-over-MUV wood; and every node
/// reaches CFF with exact denominator-reconstruction certificates.
#[test]
fn projected_degree_one_muv_current_triangle_over_os_top_has_local_parent_poles() -> Result<()> {
    test_initialise()?;
    let child = [4, 8];
    let parent = [3, 4, 5, 6, 7, 8];
    for current in ["Z", "a"] {
        let source = CURRENT_TRIANGLE_OVER_OS_SELF_ENERGY
            .replace("id=0 particle=Z", &format!("id=0 particle={current}"));
        let (mut os, on_shell, direct) = ProjectedWood::integrate_with(
            &source,
            top_os_settings(true, true),
            &top_os_settings(false, true),
        )?;
        assert!(
            on_shell,
            "{current}: the OS top child gives a massive frame"
        );
        let rejection = direct
            .expect_err("direct 3D has no MUV parent history")
            .to_string();
        assert!(
            rejection.contains("direct 3D OS replay has no MUV parent history"),
            "{rejection}"
        );
        let nested = os.node_with_history(&[&child, &parent]);
        let source_spinney = os.forests.source_spinney(nested);
        assert_eq!(
            source_spinney.renormalization_scheme,
            ApproximationType::MUV
        );
        assert_eq!(source_spinney.dod, 1);

        // The local OS child keeps S_0[W Y] outside its analytic input; the
        // frozen vacuum addback carries the ordinary MUV operation.
        let os_sector = local_child_sector(&os, &child, &parent)?;
        assert_ne!(os_sector.integration_atom(), &os_sector.atom);
        let (muv, muv_on_shell, _) = ProjectedWood::integrate_with(
            &source,
            top_os_settings(true, false),
            &top_os_settings(false, false),
        )?;
        assert!(!muv_on_shell);
        let muv_sector = local_child_sector(&muv, &child, &parent)?;
        assert_eq!(muv_sector.integration_atom(), &muv_sector.atom);

        os.assert_parent_poles_are_auxiliary_scale_free(&parent, false)?;
        muv.assert_parent_poles_are_auxiliary_scale_free(&parent, false)?;
        // The OS child changes the child counterterm by a finite amount and
        // S_0[W Y] integrates to zero by parity, so the summed parent poles
        // equal those of the MUV-over-MUV wood.
        let difference = os
            .summed_parent_pole(&parent)?
            .try_sub(&muv.summed_parent_pole(&parent)?)?;
        QcdMassReference::certify_finite_tagged_rows_zero(
            &format!("{current}: MUV over OS and MUV over MUV have equal summed parent poles"),
            difference.simplify_algebra(&AlgebraSettings {
                color: Some(ColorSimplifySettings::default().with_cof_dimension_invariants()),
                ..Default::default()
            })?,
        )?;
        os.project_to_cff()?;
    }

    // A Higgs current has no parity certificate on either route.
    let higgs = import(
        &CURRENT_TRIANGLE_OVER_OS_SELF_ENERGY.replace("id=0 particle=Z", "id=0 particle=H"),
    )?;
    let error = validate_local_counterterm_schemes(
        &higgs,
        &CutStructure::empty(&higgs),
        &top_os_settings(true, true).uv,
    )
    .expect_err("the H g g triangle over OS has no certified MUV parent")
    .to_string();
    assert!(
        error.contains("vector-triangle self-energy-insertion parity certificate"),
        "{error}"
    );
    Ok(())
}

/// MUV(d=0) > MUV(d=1) > OS(d=1): the three-loop singlet Z b b~ vertex over
/// the parity-certified triangle over the OS top self-energy. The enclosing
/// logarithmic MUV parent acts on the reinserted closed Larin counterterm of
/// the triangle, whose Levi-Civita tensors of rescaled momenta the Taylor
/// operations distribute; every node reaches CFF with exact certificates.
#[test]
fn projected_singlet_vertex_over_muv_triangle_over_os_top_reaches_cff() -> Result<()> {
    test_initialise()?;
    let (mut wood, on_shell, direct) = ProjectedWood::integrate_with(
        SINGLET_VERTEX_OVER_TRIANGLE_OVER_OS,
        top_os_settings(true, true),
        &top_os_settings(false, true),
    )?;
    assert!(on_shell);
    assert!(direct.is_err(), "direct 3D replays no MUV history over OS");
    let child = [4, 8];
    let triangle = [3, 4, 5, 6, 7, 8];
    let vertex = [3, 4, 5, 6, 7, 8, 9, 10, 11];
    let chain = wood.node_with_history(&[&child, &triangle, &vertex]);
    let source = wood.forests.source_spinney(chain);
    assert_eq!(source.renormalization_scheme, ApproximationType::MUV);
    assert_eq!(source.dod, 0);
    let middle = wood.node_with_history(&[&child, &triangle]);
    assert_eq!(wood.forests.source_spinney(middle).dod, 1);
    wood.project_to_cff()
}
