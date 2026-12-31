use super::*;
use crate::cff::VertexSet;
use crate::cff::esurface::RaisedEsurfaceGroup;
use crate::dot;
use crate::graph::lmb::LMBext;
use crate::initialisation::test_initialise;
use crate::momentum::sample::{BareMomentumSample, ExternalThreeMomenta};
use crate::momentum::{FourMomentum, RotationMethod};
use crate::processes::{
    CrossSectionGraph, ResolvedCutGroupThresholdCounterterms, ResolvedThresholdCountertermVariant,
    ResolvedThresholdCounterterms, ThresholdCountertermPrograms, ThresholdCountertermVariantStatus,
    build_derivative_structure, params_for_derivative_order,
};
use crate::subtraction::generate_rstar_t_dependence_evaluator;
use crate::utils::DEFAULT_ESURFACE_EXISTENCE_THRESHOLD;
use crate::utils::hyperdual_utils::mixed_derivative_shape;
use linnet::half_edge::involution::EdgeIndex;
use symbolica::atom::Atom;

/// Two loop edges and one dependent edge between the two vertices of a forward amplitude.
fn sunset_graph() -> Graph {
    dot!(digraph shared_weights {
            graph [projector=1]
        ext [style=invis]
        edge [num=1 mass=0]
        node [num=1]
        ext->a:0 [particle=H id=0]
        a->b [particle=H id=1 lmb_id=0]
        b->a [particle=H id=2]
        a->b [particle=H id=3 lmb_id=1]
        ext->b:1 [particle=H id=4]
    })
    .unwrap()
}

/// One left threshold of order two and one right threshold of order one in a single cut group.
fn metadata_registry(
    graph: &Graph,
    lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
    left: &SubspaceData,
    right: &SubspaceData,
) -> ThresholdCountertermMetadataRegistry {
    let resolved = ResolvedThresholdCounterterms {
        legacy_equivalent: true,
        variants: [
            (ThresholdCountertermSide::Left, left, 2),
            (ThresholdCountertermSide::Right, right, 1),
        ]
        .into_iter()
        .map(
            |(side, subspace, order)| ResolvedThresholdCountertermVariant {
                name: format!("{side:?}"),
                group_id: None,
                cut_group_id: Some(CutGroupId(0)),
                associations: vec![],
                side,
                threshold_esurface_ids: vec![EsurfaceID(0)],
                raised_esurface_group: RaisedEsurfaceGroup {
                    esurface_ids: vec![EsurfaceID(0)],
                    max_occurence: order,
                },
                requested_subspace: None,
                requested_parent_lmb: None,
                resolved_parent_lmb: subspace.get_lmb(lmbs).loop_edges.clone().into(),
                subspace: subspace.clone(),
                subspace_loop_count: 1,
                multiplier: None,
            },
        )
        .collect(),
        cross_section_cut_groups: ti_vec![ResolvedCutGroupThresholdCounterterms {
            left: vec![ThresholdCountertermVariantId(0)],
            right: vec![ThresholdCountertermVariantId(1)],
        }],
    };
    ThresholdCountertermMetadataRegistry::build(
        &graph.name,
        &resolved,
        lmbs,
        &[ThresholdCountertermVariantStatus {
            generated: true,
            active: true,
        }; 2],
        vec![],
    )
    .unwrap()
}

/// A sample with the active and fixed loop momenta `(active, 0, 0)` and `(fixed, 0, 0)` and the
/// back-to-back externals of energy `energy`.
fn make_sample<T: FloatLike>(active: f64, fixed: f64, energy: f64) -> MomentumSample<T> {
    MomentumSample {
        sample: BareMomentumSample {
            loop_moms: LoopMomenta::from_iter(
                [active, fixed].map(|px| {
                    ThreeMomentum::new(F::from_f64(px), F::from_f64(0.0), F::from_f64(0.0))
                }),
            ),
            dual_loop_moms: None,
            loop_mom_cache_id: 0,
            loop_mom_base_cache_id: 0,
            external_moms: [
                FourMomentum::from_args(
                    F::from_f64(energy),
                    F::from_f64(0.0),
                    F::from_f64(0.0),
                    F::from_f64(0.0),
                ),
                FourMomentum::from_args(
                    F::from_f64(-energy),
                    F::from_f64(0.0),
                    F::from_f64(0.0),
                    F::from_f64(0.0),
                ),
            ]
            .into_iter()
            .collect(),
            external_mom_cache_id: 0,
            external_mom_base_cache_id: 0,
            external_rotations: Vec::new(),
            jacobian: F::from_f64(1.0),
            orientation: None,
            parameterization_branch: None,
        },
    }
}

/// A kinematic point at `sample` without LU cut data.
fn make_point<T: FloatLike>(sample: MomentumSample<T>) -> LUCTKinematicPoint<T> {
    LUCTKinematicPoint {
        unrescaled_sample: sample.clone(),
        dualized_momentum_sample_cache: vec![sample],
        lu_cut_parameter_cache: vec![],
        lu_cut_esurface_values: vec![],
    }
}

#[test]
fn shared_group_weights_preserve_foreign_cut_data_and_radial_derivatives() {
    test_initialise().unwrap();
    let graph = sunset_graph();
    let mut alternate = graph.loop_momentum_basis.clone();
    alternate.swap_loops(LoopIndex(0), LoopIndex(1));
    let lmbs = ti_vec![graph.loop_momentum_basis.clone(), alternate];
    let selected = lmbs[LmbIndex::from(0)].loop_edges[LoopIndex(0)];
    let support = graph
        .iter_loop_edges()
        .map(|(_, edge, _)| edge)
        .find(|edge| !graph.loop_momentum_basis.loop_edges.contains(edge))
        .unwrap();
    let external = lmbs[LmbIndex::from(0)].ext_edges[ExternalIndex(0)];
    let subspaces = [0, 1].map(|parent| {
        SubspaceData::new_from_parent_basis_edges(
            &[selected],
            &graph.full_filter(),
            LmbIndex::from(parent),
            &graph,
            &lmbs,
        )
        .unwrap()
    });
    assert_eq!(
        subspaces[0].solve_signature(&lmbs),
        subspaces[1].solve_signature(&lmbs)
    );
    let masses = graph.underlying.new_edgevec(|_, _, _| F(0.0));
    let surface_a = Esurface {
        energies: vec![selected],
        external_shift: vec![(external, -1)],
        vertex_set: VertexSet::dummy(),
    };
    let surface_bc = Esurface {
        energies: vec![support],
        ..surface_a.clone()
    };
    let signature = &lmbs[LmbIndex::from(0)].edge_signatures[support].internal;
    let active_sign = signature[LoopIndex(0)] as i8 as f64;
    let fixed_sign = signature[LoopIndex(1)] as i8 as f64;
    assert_ne!(fixed_sign, 0.0);
    // At the common active coordinate x=4, B and C have eta=1 and eta=3.
    // Their own fixed coordinates differ from the target cut's fixed coordinate 17.
    let point = make_point(make_sample::<f64>(3.0, 17.0, 4.0));
    let mut overlap = OverlapStructure {
        existing_esurfaces: ti_vec![EsurfaceID(0), EsurfaceID(1), EsurfaceID(2)],
        overlap_groups: [2.0, 0.0]
            .map(|center| OverlapGroup {
                existing_esurfaces: vec![],
                complement: vec![],
                center: LoopMomenta::from_iter(
                    [center, 0.0].map(|px| ThreeMomentum::new(F(px), F(0.0), F(0.0))),
                ),
            })
            .to_vec(),
    };
    overlap.overlap_groups[0].existing_esurfaces =
        vec![ExistingEsurfaceId::from(0), ExistingEsurfaceId::from(1)];
    overlap.overlap_groups[1].existing_esurfaces =
        vec![ExistingEsurfaceId::from(0), ExistingEsurfaceId::from(2)];
    overlap.fill_in_complements();
    let group = Arc::new(ThresholdSolveGroup::new(
        vec![surface_a.clone(), surface_bc.clone(), surface_bc].into(),
        subspaces[0].clone(),
        vec![
            point.representative_sample().clone(),
            make_sample::<f64>(100.0, -2.0 * active_sign / fixed_sign, 1.0),
            make_sample::<f64>(-100.0, 0.0, 1.0),
        ],
        (0..3)
            .map(|index| GlobalOverlapRecord {
                cut_group_id: CutGroupId(index),
                side: ThresholdCountertermSide::Left,
                local_threshold_id: 0,
                variant_id: None,
            })
            .collect(),
        overlap,
        2,
    ));
    // An independently labelled group can have identical coordinates. Its center must not
    // enter this group's denominator, even though both are dispatched by the same cut.
    let independent = Arc::new(ThresholdSolveGroup::new(
        vec![surface_a.clone()].into(),
        subspaces[0].clone(),
        vec![point.representative_sample().clone()],
        vec![GlobalOverlapRecord {
            cut_group_id: CutGroupId(0),
            side: ThresholdCountertermSide::Left,
            local_threshold_id: 1,
            variant_id: None,
        }],
        OverlapStructure {
            existing_esurfaces: ti_vec![EsurfaceID(0)],
            overlap_groups: vec![OverlapGroup {
                existing_esurfaces: vec![ExistingEsurfaceId::from(0)],
                complement: vec![],
                center: group.overlap.overlap_groups[1].center.clone(),
            }],
        },
        2,
    ));
    // Local dispatch sees A and the independent variant. A's channel normalization must still
    // contain both foreign thresholds, although neither local complement contains them.
    let mut local = OverlapStructure {
        existing_esurfaces: ti_vec![EsurfaceID(0)],
        overlap_groups: group
            .overlap
            .overlap_groups
            .iter()
            .map(|center| OverlapGroup {
                existing_esurfaces: vec![ExistingEsurfaceId::from(0)],
                complement: vec![],
                center: center.center.clone(),
            })
            .collect(),
    };
    local.existing_esurfaces.push(EsurfaceID(1));
    local.overlap_groups.push(OverlapGroup {
        existing_esurfaces: vec![ExistingEsurfaceId::from(1)],
        complement: vec![],
        center: independent.overlap.overlap_groups[0].center.clone(),
    });
    let contexts = [
        (Arc::clone(&group), 0),
        (Arc::clone(&group), 1),
        (independent, 0),
    ];
    let settings = RuntimeSettings::default();
    let rotation = Rotation::new(RotationMethod::Identity);
    let thresholds: EsurfaceCollection = vec![surface_a.clone(), surface_a].into();
    let builder = CounterTermBuilder::new(
        &graph,
        &settings,
        &thresholds,
        &point,
        &local,
        &masses,
        &lmbs,
        &subspaces[1],
        None,
        &rotation,
        CutGroupId(0),
        &contexts,
    );
    let root_sample = make_sample::<f64>(4.0, 17.0, 4.0)
        .lmb_transform(&lmbs[LmbIndex::from(0)], &lmbs[LmbIndex::from(1)]);
    let dual = |value, derivative| {
        HyperDual::from_values(simple_n_deriv_shape(1), vec![F(value), F(derivative)])
    };
    let geometry = |active| {
        let mut dual_momenta = dualize_loop_momenta(&dual(0.0, 0.0), root_sample.loop_moms());
        dual_momenta[LoopIndex(1)].px = dual(active, 1.0);
        dual_momenta[LoopIndex(0)].px = dual(17.0, 7.0);
        DualRstarGeometry {
            radius: dual(1.0, 0.0),
            radius_star: dual(2.0, 1.0),
            esurface_derivative: dual(1.0, 0.0),
            rstar_loop_momenta: dual_momenta,
            external_moms: dualize_external_momenta(&dual(0.0, 0.0), root_sample.external_moms()),
        }
    };
    let mut undefined_sample = root_sample.clone();
    undefined_sample.sample.loop_moms[LoopIndex(1)].px = F(f64::NAN);
    // The single center of the independent group takes everything without a look at its surfaces.
    for (index, surface, sample, active, expected, derivative) in [
        (0, 0, &root_sample, 4.0, 0.9, -0.12),
        (1, 0, &root_sample, 4.0, 0.1, 0.12),
        (2, 1, &undefined_sample, f64::NAN, 1.0, 0.0),
    ] {
        let overlap_builder = builder.new_overlap_builder(index, EsurfaceID(surface));
        assert_eq!(
            overlap_builder.center[LoopIndex(1)].px,
            F(if index == 0 { 2.0 } else { 0.0 })
        );
        assert_eq!(overlap_builder.center[LoopIndex(0)].px, F(0.0));
        let solution = RstarSolution {
            esurface_ct_builder: overlap_builder
                .new_esurface_builder(ExistingEsurfaceId::from(surface)),
            solution: NewtonIterationResult {
                solution: F(2.0),
                derivative_at_solution: F(1.0),
                error_of_function: F(0.0),
                num_iterations_used: 0,
            },
            alpha: F(2.0) / overlap_builder.radius,
            alpha_t_dependence: None,
            leading_star: OnceCell::new(),
        };
        let weight = solution.non_dual_multichanneling_factor(sample);
        assert!((weight.re.0 - expected).abs() < 1e-12);
        let weight = solution.dual_multichanneling_factor(&geometry(active));
        assert!((weight.values[0].0 - expected).abs() < 1e-12);
        assert!((weight.values[1].0 - derivative).abs() < 1e-12);
    }

    // A nontrivial center changes the physical radius even though the selected
    // energy is simply |q0|. The center (0, 2) t moves along with the source (3, 0) t, so the ray
    // keeps its direction and alpha = 4/(3 t) projects to the constant radius sqrt(13) 4/3.
    {
        let full_subspace = SubspaceData::new_from_parent_basis_edges(
            &lmbs[LmbIndex::from(0)]
                .loop_edges
                .iter()
                .copied()
                .collect_vec(),
            &graph.full_filter(),
            LmbIndex::from(0),
            &graph,
            &lmbs,
        )
        .unwrap();
        let source = make_sample::<f64>(3.0, 0.0, 4.0);
        let center = make_sample::<f64>(0.0, 2.0, 4.0).loop_moms().clone();
        let shape = HyperDual::new(simple_n_deriv_shape(3));
        let t = shape.variable(0, F(1.0));
        let expected = new_constant(&t, &(F(13.0).sqrt() * F(4.0 / 3.0)));
        let alpha = generate_rstar_t_dependence_evaluator(3)
            .unwrap()
            .evaluate_alpha(
                RstarTDependenceInput {
                    t_star: &F(1.0),
                    alpha: &(F(4.0) / F(3.0)),
                    overlap_center: &center,
                    external_shift: &source
                        .external_shift(&graph.loop_momentum_basis, full_subspace.get_lmb(&lmbs)),
                    subspace: &full_subspace,
                    unrescaled_momentum_sample: &source,
                    representative_sample: &source,
                    masses: &masses,
                    threshold_esurface: &thresholds[EsurfaceID(0)],
                    lmb: &graph.loop_momentum_basis,
                    all_lmbs: &lmbs,
                },
                &mut EvaluationMetaData::new_empty(),
            );
        let actual = alpha * t * F(13.0).sqrt();
        for (order, (actual, expected)) in actual.values.iter().zip(&expected.values).enumerate() {
            assert!(
                (actual - expected).abs() < F(1.0e-10),
                "physical rstar Taylor order {order}: actual={actual}, expected={expected}"
            );
        }
    }

    // A massive sphere with a nonzero center 2t/t* has alpha(t)=(4-2t/t*)/(3t-2t/t*).
    // The other loop is a null direction of this surface, but contributes to
    // the physical hyper-radius and all mixed threshold-r derivatives.
    fn check_alpha<T: FloatLike>(
        graph: &Graph,
        selected: EdgeIndex,
        support: EdgeIndex,
        surface: &Esurface,
    ) {
        let f = F::<T>::from_f64;
        let masses = graph.underlying.new_edgevec(|_, _, _| f(0.0));
        let settings = RuntimeSettings::default();
        let rotation = Rotation::new(RotationMethod::Identity);
        let alternate = graph
            .generate_loop_momentum_bases()
            .into_iter()
            .find(|basis| {
                basis.loop_edges.contains(&selected) && basis.loop_edges.contains(&support)
            })
            .unwrap();
        let mut projection_masses = masses.clone();
        projection_masses[selected] = f(3.0);
        let mut evaluator = generate_rstar_t_dependence_evaluator(3).unwrap();
        let mut checked_center_rotation = false;
        for native_lmb in [graph.loop_momentum_basis.clone(), alternate] {
            let native_lmbs = ti_vec![native_lmb];
            let native_lmb = &native_lmbs[LmbIndex::from(0)];
            let full_subspace = SubspaceData::new_from_parent_basis_edges(
                &native_lmb.loop_edges.iter().copied().collect_vec(),
                &graph.full_filter(),
                LmbIndex::from(0),
                graph,
                &native_lmbs,
            )
            .unwrap();
            let normal = native_lmb
                .loop_edges
                .iter_enumerated()
                .find_map(|(index, edge)| (*edge == selected).then_some(index))
                .unwrap();
            let tangent = LoopIndex(1 - normal.0);
            for p in [0.7, 1.0e8] {
                let tau = f(1.2);
                let mut raw = make_sample::<T>(3.0, p, 5.0);
                // Native source perturbation is introduced before root/frame work.
                raw.sample.loop_moms[LoopIndex(0)].px += f(1.0e-25);
                let velocity = raw.loop_moms()[LoopIndex(0)].px.clone();
                raw.sample.external_moms[ExternalIndex(0)].spatial.px = f(0.7);
                raw.sample.external_moms[ExternalIndex(1)].spatial.px = f(-0.7);
                if native_lmb != &graph.loop_momentum_basis {
                    let mut origin = raw.clone();
                    origin.sample.loop_moms = LoopMomenta::from_iter(
                        (0..2).map(|_| ThreeMomentum::new(f(0.0), f(0.0), f(0.0))),
                    );
                    let native_origin =
                        origin.lmb_transform(&graph.loop_momentum_basis, native_lmb);
                    assert_ne!(
                        native_origin.loop_moms()[tangent].px,
                        f(0.0),
                        "alternate parent must exercise an actual external affine shift"
                    );
                }
                let mut point = make_point(raw.rescaled_loop_momenta(&tau, None));
                point.unrescaled_sample = raw.clone();
                point.lu_cut_parameter_cache = vec![LUParams {
                    tstar: DualOrNot::NonDual(tau.clone()),
                    h_function: DualOrNot::NonDual(f(1.0)),
                }];
                for order in 1..=3 {
                    let shape = HyperDual::new(simple_n_deriv_shape(order));
                    let t = shape.variable(0, tau.clone());
                    let mut packet = raw.clone();
                    packet.sample.dual_loop_moms =
                        Some(raw.loop_moms().rescale_with_hyper_dual(&t, None));
                    point.dualized_momentum_sample_cache.push(packet);
                }
                let native_sample = point
                    .representative_sample()
                    .lmb_transform(&graph.loop_momentum_basis, native_lmb);
                let center = LoopMomenta::from_iter((0..2).map(|index| {
                    ThreeMomentum::new(
                        F(if index == normal.0 { 2.0 } else { 1.25 }),
                        F(0.0),
                        F(0.0),
                    )
                }));
                let overlap = OverlapStructure {
                    existing_esurfaces: ti_vec![EsurfaceID(0)],
                    overlap_groups: vec![OverlapGroup {
                        existing_esurfaces: vec![ExistingEsurfaceId::from(0)],
                        complement: vec![],
                        center,
                    }],
                };
                let shared = Arc::new(ThresholdSolveGroup::new(
                    vec![surface.clone()].into(),
                    full_subspace.clone(),
                    vec![native_sample],
                    vec![GlobalOverlapRecord {
                        cut_group_id: CutGroupId(0),
                        side: ThresholdCountertermSide::Left,
                        local_threshold_id: 0,
                        variant_id: None,
                    }],
                    overlap.clone(),
                    4,
                ));
                let shared_context = [(Arc::clone(&shared), 0)];
                let builder = CounterTermBuilder::new(
                    graph,
                    &settings,
                    &shared.thresholds,
                    &point,
                    &overlap,
                    &projection_masses,
                    &native_lmbs,
                    &full_subspace,
                    None,
                    &rotation,
                    CutGroupId(0),
                    &shared_context,
                );
                if !checked_center_rotation {
                    checked_center_rotation = true;
                    // Retain one nonzero identity center with a non-dyadic f64
                    // coordinate. Both actual consumers must promote its bits
                    // before rotation, including complete-member validation.
                    let mut canonical_overlap = overlap.clone();
                    canonical_overlap.overlap_groups[0].center[normal].py = F(0.1);
                    type RadialGeometry<T> = (F<T>, F<T>, LoopMomenta<F<T>>);
                    let mut identity_geometry: Option<RadialGeometry<T>> = None;
                    for method in [
                        RotationMethod::Identity,
                        RotationMethod::EulerAngles(0.1, 0.2, 0.3),
                        RotationMethod::Pi2Z,
                    ] {
                        let rotation = Rotation::new(method);
                        let mut rotated_point = point.clone();
                        rotated_point.unrescaled_sample =
                            rotated_point.unrescaled_sample.rotate(&rotation, 0, 0);
                        for sample in &mut rotated_point.dualized_momentum_sample_cache {
                            *sample = sample.rotate(&rotation, 0, 0);
                        }
                        let rotated_group = Arc::new(ThresholdSolveGroup::new(
                            shared.thresholds.clone(),
                            shared.subspace.clone(),
                            shared
                                .kinematics
                                .iter()
                                .map(|sample| sample.rotate(&rotation, 0, 0))
                                .collect(),
                            shared.records.clone(),
                            canonical_overlap.clone(),
                            shared.prefactor_power,
                        ));
                        let contexts = [(Arc::clone(&rotated_group), 0)];
                        let rotated_builder = CounterTermBuilder::new(
                            graph,
                            &settings,
                            &rotated_group.thresholds,
                            &rotated_point,
                            &canonical_overlap,
                            &projection_masses,
                            &native_lmbs,
                            &full_subspace,
                            None,
                            &rotation,
                            CutGroupId(0),
                            &contexts,
                        );
                        let adopted = rotated_builder.new_overlap_builder(0, EsurfaceID(0));
                        let expected = canonical_overlap.overlap_groups[0].center[normal]
                            .map(&|value| F(T::from_f64_exact_binary(value.0)))
                            .rotate(&rotation);
                        assert_eq!(adopted.center[normal], expected);
                        if rotation.is_identity() {
                            assert_eq!(adopted.center[normal].py.0, T::from_f64_exact_binary(0.1));
                        }
                        let root = adopted
                            .new_esurface_builder(ExistingEsurfaceId::from(0))
                            .solve_rstar(
                                &mut evaluator,
                                &RadialRootIdentity::new("native canonical center rotation".into()),
                                &mut EvaluationMetaData::new_empty(),
                            )
                            .expect("the same canonical center remains inside the rotated sphere");
                        let star = root.base_rstar_loop_momenta();
                        let residual = surface.compute_from_momenta(
                            native_lmb,
                            &projection_masses,
                            &star,
                            adopted
                                .transformed_kinematic_point
                                .representative_sample()
                                .external_moms(),
                        );
                        let tolerance = tau.epsilon().sqrt() * f(100.0);
                        assert!(residual.abs() < &tolerance * f(10.0));
                        if let Some((radius, alpha, original_star)) = &identity_geometry {
                            assert!((&adopted.radius - radius).abs() < &tolerance * radius);
                            assert!((&root.alpha - alpha).abs() < &tolerance * alpha);
                            for (actual, expected) in
                                star.iter().zip(original_star.rotate(&rotation).iter())
                            {
                                assert!((&actual.px - &expected.px).abs() < &tolerance * f(100.0));
                                assert!((&actual.py - &expected.py).abs() < &tolerance * f(100.0));
                                assert!((&actual.pz - &expected.pz).abs() < &tolerance * f(100.0));
                            }
                        } else {
                            identity_geometry =
                                Some((adopted.radius.clone(), root.alpha.clone(), star));
                        }
                    }
                }
                // The center cannot follow a vanishing rescaling.
                let mut unscaled_point = point.clone();
                unscaled_point.lu_cut_parameter_cache[0].tstar = DualOrNot::NonDual(f(0.0));
                assert!(
                    CounterTermBuilder::new(
                        graph,
                        &settings,
                        &shared.thresholds,
                        &unscaled_point,
                        &overlap,
                        &projection_masses,
                        &native_lmbs,
                        &full_subspace,
                        None,
                        &rotation,
                        CutGroupId(0),
                        &shared_context,
                    )
                    .new_overlap_builder(0, EsurfaceID(0))
                    .new_esurface_builder(ExistingEsurfaceId::from(0))
                    .solve_rstar(
                        &mut evaluator,
                        &RadialRootIdentity::new("vanishing rescaling".into()),
                        &mut EvaluationMetaData::new_empty(),
                    )
                    .is_none()
                );
                let overlap_builder = builder.new_overlap_builder(0, EsurfaceID(0));
                let solution = overlap_builder
                    .new_esurface_builder(ExistingEsurfaceId::from(0))
                    .solve_rstar(
                        &mut evaluator,
                        &RadialRootIdentity::new("analytic alpha projection".into()),
                        &mut EvaluationMetaData::new_empty(),
                    )
                    .unwrap();
                let t = HyperDual::new(simple_n_deriv_shape(3)).variable(0, tau.clone());
                let center = t.clone() * &(f(2.0) / &tau);
                let expected_alpha =
                    (new_constant(&t, &f(4.0)) - &center) / (t.clone() * &velocity - &center);
                for (order, (actual, expected)) in solution
                    .alpha_t_dependence
                    .as_ref()
                    .unwrap()
                    .values
                    .iter()
                    .zip(&expected_alpha.values)
                    .enumerate()
                {
                    assert!(
                        (actual - expected).abs() < f(1.0e-9),
                        "alpha Taylor order {order}, p={p}: actual={actual}, expected={expected}"
                    );
                }
                if f(1.0e-25) > tau.epsilon() * f(1000.0) {
                    let unperturbed = f(2.0) / (f(3.0) * &tau - f(2.0));
                    assert!((&solution.alpha - unperturbed).abs() > f(1.0e-27));
                    assert!((&solution.alpha - &expected_alpha.values[0]).abs() < f(1.0e-28));
                    for (actual, expected) in solution
                        .alpha_t_dependence
                        .as_ref()
                        .unwrap()
                        .values
                        .iter()
                        .zip(&expected_alpha.values)
                    {
                        assert!((actual - expected).abs() < f(1.0e-27));
                    }
                }
                let base = solution.base_rstar_loop_momenta();
                assert!((&base[normal].px - f(4.0)).abs() < f(1.0e-11));
                assert!(
                    (&solution.solution.derivative_at_solution * &overlap_builder.radius
                        - f(0.8) * (&velocity * &tau - f(2.0)))
                    .abs()
                        < f(1.0e-11)
                );
                for order in 1..=3 {
                    let geometry = solution.dual_geometry_for_order(order);
                    for (momentum, base) in geometry.rstar_loop_momenta.iter().zip(base.iter()) {
                        assert_eq!(momentum.px.values[0], base.px);
                    }
                    for derivative in &geometry.rstar_loop_momenta[normal].px.values[1..] {
                        assert!(
                            derivative.abs() < f(1.0e-8),
                            "projected normal must remain on shell"
                        );
                    }
                    let index = CutCFFIndex {
                        lu_cut_order: Some(order + 1),
                        left_threshold_order: Some(3),
                        right_threshold_order: None,
                    };
                    let variable = variable_indices_from_cut_cff_index(&index).left_threshold;
                    let mixed = solution.dual_geometry_for_cut_cff_index(&index, variable);
                    let (orders, coefficients) =
                        extract_coefficient_t_duals(&mixed.rstar_loop_momenta[normal].px, 0);
                    let radial = orders.iter().position(|order| order == &[1]).unwrap();
                    let rescaling = HyperDual::new(simple_n_deriv_shape(order))
                        .variable(0, tau.clone())
                        * &tau.inv();
                    // The displacement is (t/t*)(K - C), also for active lines which carry an
                    // external momentum in the parent basis.
                    let displacement = overlap_builder
                        .shifted_loop_momenta
                        .iter()
                        .map(|momentum| momentum.map_ref(&|value| rescaling.clone() * value))
                        .collect::<LoopMomenta<_>>();
                    let expected_radius = rescaling.clone() * &overlap_builder.radius;
                    let (radius_orders, mixed_radius) =
                        extract_coefficient_t_duals(&mixed.radius, 0);
                    let constant = radius_orders
                        .iter()
                        .position(|order| order == &[0])
                        .unwrap();
                    for (slot, (radius, expected)) in geometry
                        .radius
                        .values
                        .iter()
                        .zip(&expected_radius.values)
                        .enumerate()
                    {
                        let tolerance = &overlap_builder.radius * f(1.0e-12);
                        assert!((radius - expected).abs() < tolerance);
                        assert!(
                            (&mixed_radius[constant].values[slot] - expected).abs() < tolerance
                        );
                    }
                    let expected_direction = displacement[normal].px.clone()
                        / dual_shifted_radius(&displacement, &full_subspace);
                    for (actual, expected) in coefficients[radial]
                        .values
                        .iter()
                        .zip(&expected_direction.values)
                    {
                        assert!((actual - expected).abs() < f(1.0e-10));
                    }
                    // eta_r=E'(4+delta_r*D(t))*D(t), with E(q)=sqrt(q^2+9).
                    // Its first three radial Taylor coefficients are known exactly.
                    let (radial_orders, radial_coefficients) =
                        extract_coefficient_t_duals(&mixed.esurface_derivative, 0);
                    for (power, factor) in
                        [f(4.0) / f(5.0), f(9.0) / f(125.0), -f(108.0) / f(6250.0)]
                            .into_iter()
                            .enumerate()
                    {
                        let slot = radial_orders
                            .iter()
                            .position(|order| order == &[power])
                            .unwrap();
                        let expected = (0..power).fold(expected_direction.clone(), |value, _| {
                            value * &expected_direction
                        }) * factor;
                        for (actual, expected) in radial_coefficients[slot]
                            .values
                            .iter()
                            .zip(&expected.values)
                        {
                            assert!(
                                (actual - expected).abs() < f(1.0e-8),
                                "mixed eta_r order {power}: actual={actual}, expected={expected}"
                            );
                        }
                    }
                    assert_eq!(
                        mixed.rstar_loop_momenta[tangent].px.values[0],
                        base[tangent].px
                    );
                    assert_eq!(mixed.radius_star.values[0], geometry.radius_star.values[0]);
                }
            }
        }
    }

    check_alpha::<f64>(&graph, selected, support, &thresholds[EsurfaceID(0)]);
    check_alpha::<crate::utils::f128>(&graph, selected, support, &thresholds[EsurfaceID(0)]);
    check_alpha::<crate::utils::ArbPrec>(&graph, selected, support, &thresholds[EsurfaceID(0)]);

    // Exercise the complete raised iterated evaluation, including the recording branch: a
    // second multiplication by the channel weight after the helper changes this result.
    // This is an algebraic diagnostic with a constant residue, not a generated cross section.
    let right_edge = lmbs[LmbIndex::from(0)].loop_edges[LoopIndex(1)];
    let right_subspace = SubspaceData::new_from_parent_basis_edges(
        &[right_edge],
        &graph.full_filter(),
        LmbIndex::from(0),
        &graph,
        &lmbs,
    )
    .unwrap();
    let right_threshold = Esurface {
        energies: vec![right_edge],
        ..thresholds[EsurfaceID(0)].clone()
    };
    let mut runtime_point = make_point(make_sample::<f64>(3.0, 17.0, 4.0));
    runtime_point.lu_cut_parameter_cache = vec![LUParams {
        tstar: DualOrNot::NonDual(F(1.0)),
        h_function: DualOrNot::NonDual(F(1.0)),
    }];
    runtime_point.lu_cut_esurface_values = vec![DualOrNot::NonDual(F(1.0))];
    let raised_group = Arc::new(ThresholdSolveGroup::new(
        group.thresholds.clone(),
        group.subspace.clone(),
        group.kinematics.clone(),
        group.records.clone(),
        group.overlap.clone(),
        4,
    ));
    let right_group = Arc::new(ThresholdSolveGroup::new(
        vec![right_threshold.clone()].into(),
        right_subspace.clone(),
        vec![runtime_point.representative_sample().clone()],
        vec![GlobalOverlapRecord {
            cut_group_id: CutGroupId(0),
            side: ThresholdCountertermSide::Right,
            local_threshold_id: 0,
            variant_id: None,
        }],
        OverlapStructure {
            existing_esurfaces: ti_vec![EsurfaceID(0)],
            overlap_groups: vec![OverlapGroup {
                existing_esurfaces: vec![ExistingEsurfaceId::from(0)],
                complement: vec![],
                center: group.overlap.overlap_groups[1].center.clone(),
            }],
        },
        2,
    ));
    let shared = LUSharedOverlaps {
        left: OverlapStructure {
            existing_esurfaces: ti_vec![EsurfaceID(0)],
            overlap_groups: local.overlap_groups[..2].to_vec(),
        },
        right: right_group.overlap.clone(),
        left_groups: vec![(Arc::clone(&raised_group), 0), (raised_group, 1)],
        right_groups: vec![(right_group, 0)],
    };
    let index = CutCFFIndex {
        left_threshold_order: Some(2),
        right_threshold_order: Some(1),
        lu_cut_order: Some(1),
    };
    let metadata_registry = metadata_registry(&graph, &lmbs, &subspaces[1], &right_subspace);
    let mut param_builder = graph.param_builder.clone();
    param_builder.initialize_duals(2);
    let evaluator_settings = GlobalSettings::default().generation.evaluator;
    let orientation = graph.underlying.new_edgevec(|_, _, _| Orientation::Default);
    let (residue, _) = EvaluatorStack::new_with_timings(
        &[Atom::num(1)],
        &param_builder,
        &[],
        std::slice::from_ref(&orientation),
        &[OrientationID(0)],
        shape_from_cut_cff_index(&index),
        &evaluator_settings,
    )
    .unwrap();
    let helper = CrossSectionGraph::new(graph.clone())
        .iterated_th_helper(
            2,
            1,
            1,
            1,
            true,
            LUThresholdHelperOutputs::LegacyAndPieces,
            None,
            evaluator_settings.optimization_settings(),
            &evaluator_settings,
        )
        .unwrap();
    let mut counterterm = LUCounterTerm {
        evaluators: ti_vec![LUCounterTermEvaluators {
            integrands: BTreeMap::from([(
                crate::settings::global::RepresentationMode::Cff,
                crate::subtraction::lu_counterterm::LUCounterTermRepresentationEvaluators {
                    left_thresholds_evaluator: ti_vec![BTreeMap::new()],
                    right_thresholds_evaluator: ti_vec![BTreeMap::new()],
                    iterated_evaluator: IteratedCtCollection::new(
                        vec![BTreeMap::from([(index, residue)])],
                        1,
                        1,
                    ),
                }
            )]),
            threshold_helpers: LUThresholdHelperEvaluators {
                left_thresholds: ti_vec![BTreeMap::new()],
                right_thresholds: ti_vec![BTreeMap::new()],
                iterated: IteratedCtCollection::new(vec![BTreeMap::from([(index, helper)])], 1, 1,),
            },
            threshold_multipliers: None,
            residue_from_e_surface_evaluators: vec![build_derivative_structure(
                1,
                -1,
                &evaluator_settings,
            )],
        }],
        thresholds: ti_vec![(
            ti_vec![thresholds[EsurfaceID(0)].clone()],
            ti_vec![right_threshold]
        )],
        subspaces: ti_vec![(subspaces[1].clone(), right_subspace)],
        variant_subspaces: None,
        metadata_registry: Some(metadata_registry),
        active_cut_groups: ti_vec![true],
        active_left_thresholds: ti_vec![ti_vec![true]],
        active_right_thresholds: ti_vec![ti_vec![true]],
        active_iterated_thresholds: ti_vec![IteratedCtCollection::new(vec![true], 1, 1)],
        rstar_dependence_calculator: ti_vec![generate_rstar_t_dependence_evaluator(0).unwrap()],
        threshold_plan: RuntimeCache::default(),
        damped_threshold_orders: RuntimeCache::default(),
    };
    let [unrecorded, recorded] = [false, true].map(|record_components| {
        counterterm
            .evaluate(
                &runtime_point,
                CutGroupId(0),
                &lmbs,
                &graph,
                &masses,
                &rotation,
                &settings,
                crate::settings::global::RepresentationMode::Cff,
                &mut param_builder,
                SingleOrAllOrientations::Single {
                    orientation: &orientation,
                    id: OrientationID(0),
                },
                &mut EvaluationMetaData::new_empty(),
                record_components,
                Some(&shared),
            )
            .unwrap()
    });
    assert!(unrecorded.components.is_none());
    assert!(unrecorded.total.re.0.is_finite() && unrecorded.total.im.0.is_finite());
    let scale = unrecorded.total.norm_squared().0.sqrt();
    assert!(scale > 0.0);
    assert!((recorded.total - unrecorded.total).norm_squared().0.sqrt() < 1e-12 * scale);
    let components = recorded.components.unwrap();
    assert_eq!(components.len(), 8);
    assert!(components.iter().all(|component| matches!(
        &component.occurrence,
        ThresholdCountertermComponentOccurrence::LocalUnitarity {
            left_threshold_order: Some(2),
            right_threshold_order: Some(1),
            ..
        }
    )));
    let component_sum = components
        .iter()
        .fold(Complex::new_re(F(0.0)), |sum, component| {
            sum + component.weighted
        });
    assert!((component_sum - recorded.total).norm_squared().0.sqrt() < 1e-12 * scale);
}

/// The full subspace of the parent basis `parent`.
fn full_subspace(
    graph: &Graph,
    lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
    parent: usize,
) -> SubspaceData {
    let parent = LmbIndex::from(parent);
    SubspaceData::new_from_parent_basis_edges(
        &lmbs[parent].loop_edges.iter().copied().collect_vec(),
        &graph.full_filter(),
        parent,
        graph,
        lmbs,
    )
    .unwrap()
}

/// The generation basis of the sunset and one whose first defining edge carries the external
/// momentum, with that edge.
fn native_and_affine_bases(graph: &Graph) -> (TiVec<LmbIndex, LoopMomentumBasis>, EdgeIndex) {
    let native = graph.loop_momentum_basis.clone();
    let [replaced, kept] = [0, 1].map(|index| native.loop_edges[LoopIndex(index)]);
    let dependent = graph
        .iter_loop_edges()
        .map(|(_, edge, _)| edge)
        .find(|edge| !native.loop_edges.contains(edge))
        .unwrap();
    let mut affine = graph
        .generate_loop_momentum_bases()
        .into_iter()
        .find(|basis| !basis.loop_edges.contains(&replaced))
        .unwrap();
    if affine.loop_edges[LoopIndex(0)] == kept {
        affine.swap_loops(LoopIndex(0), LoopIndex(1));
    }
    assert_eq!(affine.loop_edges[LoopIndex(0)], dependent);
    (ti_vec![native, affine], dependent)
}

/// `sample` with the back-to-back external momentum `spatial`.
fn with_external_momentum(
    mut sample: MomentumSample<f64>,
    spatial: [f64; 3],
) -> MomentumSample<f64> {
    for (index, sign) in [(0, 1.0), (1, -1.0)] {
        let [x, y, z] = spatial.map(|component| F(sign * component));
        sample.sample.external_moms[ExternalIndex(index)].spatial = ThreeMomentum::new(x, y, z);
    }
    sample
}

/// The `t`-derivatives of the projection `α(t)` on a raised cut follow the ray from the center
/// `C(t) = s + (t/t*)(C - s)`, so they stay bounded relative to `α` where the sample approaches the
/// center, also in a parent basis whose defining edges carry an external momentum `s`.
#[test]
fn raised_cut_projections_follow_the_comoving_center() {
    test_initialise().unwrap();
    let graph = sunset_graph();
    let (lmbs, _) = native_and_affine_bases(&graph);
    let generation_lmb = &lmbs[LmbIndex::from(0)];
    // All three energies of the sunset, so the projection depends on every coordinate of the ray.
    let surface = Esurface {
        energies: graph
            .iter_loop_edges()
            .map(|(_, edge, _)| edge)
            .collect_vec(),
        external_shift: vec![(generation_lmb.ext_edges[ExternalIndex(0)], -1)],
        vertex_set: VertexSet::dummy(),
    };
    let masses = graph.underlying.new_edgevec(|_, _, _| F(0.5));
    let vectors = |components: [[f64; 3]; 2]| {
        LoopMomenta::from_iter(components.map(|[x, y, z]| ThreeMomentum::new(F(x), F(y), F(z))))
    };
    let t_star = F(1.25);
    let direction = vectors([[0.48, -0.36, 0.2], [0.3, 0.6, -0.4]]);
    let direction = direction.rescale(&direction.hyper_radius_squared(None).sqrt().inv(), None);
    let mut evaluator = generate_rstar_t_dependence_evaluator(3).unwrap();
    for ((parent, center), (distance, sign)) in [0, 1]
        .into_iter()
        .cartesian_product([
            vectors([[0.0; 3]; 2]),
            vectors([[0.7, 0.2, -0.4], [-0.5, 0.6, 0.3]]),
        ])
        .cartesian_product(
            [1.0, 1.0e-2, 1.0e-4, 1.0e-6]
                .into_iter()
                .cartesian_product([1.0, -1.0]),
        )
    {
        let lmb = &lmbs[LmbIndex::from(parent)];
        let subspace = full_subspace(&graph, &lmbs, parent);
        let mut representative =
            with_external_momentum(make_sample::<f64>(0.0, 0.0, 10.0), [0.8, -0.5, 0.6]);
        let shift = representative.external_shift(generation_lmb, lmb);
        assert_eq!(shift[LoopIndex(0)].norm_squared() > F(0.0), parent == 1);
        representative.sample.loop_moms = &direction.rescale(&F(sign * distance), None) + &center;
        let source = representative
            .lmb_transform(lmb, generation_lmb)
            .rescaled_loop_momenta(&t_star.inv(), None);
        // The projection at a rescaling `t`, solved directly on the ray from C(t).
        let solve = |t: F<f64>| {
            let moving_center = &(&center - &shift).rescale(&(t / t_star), None) + &shift;
            let momenta = source
                .rescaled_loop_momenta(&t, None)
                .lmb_transform(generation_lmb, lmb);
            let displacement = momenta.loop_moms() - &moving_center;
            let value = |alpha: F<f64>| {
                surface.compute_from_momenta(
                    lmb,
                    &masses,
                    &(&displacement.rescale(&alpha, None) + &moving_center),
                    source.external_moms(),
                )
            };
            let (mut inside, mut outside) = (F(0.0), F(20.0 / distance));
            assert!(value(inside) < F(0.0) && value(outside) > F(0.0));
            for _ in 0..200 {
                let middle = (inside + outside) / F(2.0);
                if value(middle) < F(0.0) {
                    inside = middle;
                } else {
                    outside = middle;
                }
            }
            (inside + outside) / F(2.0)
        };
        let alpha = solve(t_star);
        let series = evaluator.evaluate_alpha(
            RstarTDependenceInput {
                t_star: &t_star,
                alpha: &alpha,
                overlap_center: &center,
                external_shift: &shift,
                subspace: &subspace,
                unrescaled_momentum_sample: &source,
                representative_sample: &representative,
                masses: &masses,
                threshold_esurface: &surface,
                lmb: generation_lmb,
                all_lmbs: &lmbs,
            },
            &mut EvaluationMetaData::new_empty(),
        );
        // A fixed center would give the first ratio the size |C|/(t* distance), and the center
        // (t/t*) C the size |s|/(t* distance).
        for coefficient in &series.values[1..] {
            assert!(
                (coefficient / alpha).abs() < F(5.0),
                "parent {parent}, distance {distance}: {coefficient} against {alpha}"
            );
        }
        for step in [F(1.0e-3), F(-1.0e-3)] {
            let expected = solve(t_star + step);
            let actual = series
                .values
                .iter()
                .rev()
                .fold(F(0.0), |sum, coefficient| sum * step + coefficient);
            // The rounding of the sample is amplified by the inverse distance.
            let tolerance = F(1.0e-9 + 1.0e-14 / distance);
            assert!(
                ((actual - expected) / expected).abs() < tolerance,
                "parent {parent}, distance {distance}: {actual} instead of {expected}"
            );
        }
        if (&center - &shift)
            .iter()
            .all(|momentum| momentum.norm_squared() == F(0.0))
        {
            // Around the shift only the sample moves: alpha(t) = alpha t*/t.
            let mut expected = alpha;
            for coefficient in &series.values {
                assert!(((coefficient - expected) / alpha).abs() < F(1.0e-9));
                expected = -expected / t_star;
            }
        }
    }
}

/// The unit sphere around the external momentum `s = e_x` of its parent line, with the center
/// `C = s`. The counterterm `(r*/r)²` is `1/(t r)²` there, whose derivative `-2/r²` at `t* = 1` is
/// absolutely integrable. The center `t C` would add the dipole `2 n_x/r³`.
#[test]
fn raised_cut_counterterms_have_no_dipole_around_an_external_shift() {
    test_initialise().unwrap();
    let graph = sunset_graph();
    let (lmbs, dependent) = native_and_affine_bases(&graph);
    let generation_lmb = &lmbs[LmbIndex::from(0)];
    let affine_lmb = &lmbs[LmbIndex::from(1)];
    let subspace = SubspaceData::new_from_parent_basis_edges(
        &[dependent],
        &graph.full_filter(),
        LmbIndex::from(1),
        &graph,
        &lmbs,
    )
    .unwrap();
    // The energy |k| = 1 of the line which has no external momentum.
    let surface = Esurface {
        energies: vec![generation_lmb.loop_edges[LoopIndex(0)]],
        external_shift: vec![(generation_lmb.ext_edges[ExternalIndex(0)], -1)],
        vertex_set: VertexSet::dummy(),
    };
    let masses = graph.underlying.new_edgevec(|_, _, _| F(0.0));
    let mut evaluator = generate_rstar_t_dependence_evaluator(2).unwrap();
    let source = with_external_momentum(make_sample::<f64>(0.0, 0.0, 1.0), [1.0, 0.0, 0.0]);
    let center = source.external_shift(generation_lmb, affine_lmb);
    assert_eq!(center[LoopIndex(0)].norm_squared(), F(1.0));
    assert_eq!(center[LoopIndex(1)].norm_squared(), F(0.0));
    for (radius, [x, y, z]) in [0.5, 1.0e-3, 1.0e-6].into_iter().cartesian_product([
        [1.0, 0.0, 0.0],
        [-1.0, 0.0, 0.0],
        [0.6, 0.0, -0.8],
        [0.0, 1.0, 0.0],
    ]) {
        let mut source = source.clone();
        source.sample.loop_moms[LoopIndex(0)] =
            ThreeMomentum::new(F(radius * x), F(radius * y), F(radius * z));
        let series = evaluator.evaluate_alpha(
            RstarTDependenceInput {
                t_star: &F(1.0),
                alpha: &F(1.0 / radius),
                overlap_center: &center,
                external_shift: &center,
                subspace: &subspace,
                unrescaled_momentum_sample: &source,
                representative_sample: &source.lmb_transform(generation_lmb, affine_lmb),
                masses: &masses,
                threshold_esurface: &surface,
                lmb: generation_lmb,
                all_lmbs: &lmbs,
            },
            &mut EvaluationMetaData::new_empty(),
        );
        let counterterm = series.clone() * &series * F(radius * radius);
        for (coefficient, expected) in counterterm.values.iter().zip([1.0, -2.0, 3.0]) {
            assert!(
                (coefficient - F(expected)).abs() < F(1.0e-9),
                "radius {radius}, direction {x} {y} {z}: {coefficient} instead of {expected}"
            );
        }
    }
}

/// The displacement `(t/t*)(K - C)` and the center `s + (t/t*)(C - s)` add up to the momentum
/// `t k + s` of the active lines. They vary in the LU rescaling only, wherever its variable sits
/// among the threshold variables, and inactive lines have no center.
#[test]
fn comoving_ray_scales_the_displacement_about_the_external_shift() {
    test_initialise().unwrap();
    let graph = sunset_graph();
    let (lmbs, dependent) = native_and_affine_bases(&graph);
    let [generation_lmb, affine_lmb] = [0, 1].map(|index| &lmbs[LmbIndex::from(index)]);
    let mut source = with_external_momentum(make_sample::<f64>(0.9, -1.7, 4.0), [0.8, -0.5, 0.6]);
    source.sample.loop_moms[LoopIndex(0)].pz = F(0.4);
    let shift = source.external_shift(generation_lmb, affine_lmb);
    let t_star = F(1.3);
    let shape = HyperDual::new(mixed_derivative_shape(&[2, 1, 1]));
    let externals = source
        .external_moms()
        .iter()
        .map(|p| p.spatial.map_ref(&|value| new_constant(&shape, value)))
        .collect::<ExternalThreeMomenta<_>>();
    let partial_subspace = SubspaceData::new_from_parent_basis_edges(
        &[dependent],
        &graph.full_filter(),
        LmbIndex::from(1),
        &graph,
        &lmbs,
    )
    .unwrap();
    let components = |momentum: &ThreeMomentum<HyperDual<F<f64>>>| {
        [
            momentum.px.clone(),
            momentum.py.clone(),
            momentum.pz.clone(),
        ]
    };
    for (subspace, t_variable) in [&partial_subspace, &full_subspace(&graph, &lmbs, 1)]
        .into_iter()
        .cartesian_product([None, Some(0), Some(1), Some(2)])
    {
        let t = match t_variable {
            Some(t_variable) => shape.variable(t_variable, t_star),
            None => new_constant(&shape, &t_star),
        };
        let growth = t.clone() * t_star.inv();
        let momenta = source
            .loop_moms()
            .rescale_with_hyper_dual(&t, None)
            .lmb_transform(generation_lmb, affine_lmb, &externals);
        let mut center = LoopMomenta::from_iter([
            ThreeMomentum::new(F(0.7), F(-0.3), F(0.0)),
            ThreeMomentum::new(F(0.2), F(0.5), F(-0.6)),
        ]);
        for index in [LoopIndex(0), LoopIndex(1)] {
            if !subspace.contains_loop_index(index) {
                center[index] = ThreeMomentum::new(F(0.0), F(0.0), F(0.0));
            }
        }
        let [displacement, moving_center] = comoving_ray(
            &momenta,
            &center,
            &shift,
            t_variable.map(|t_variable| (t_variable, &t_star)),
            subspace,
        );
        for index in [LoopIndex(0), LoopIndex(1)] {
            let active = subspace.contains_loop_index(index);
            for (((momentum, displacement), moving), (center, shift)) in components(&momenta[index])
                .into_iter()
                .zip(components(&displacement[index]))
                .zip(components(&moving_center[index]))
                .zip(
                    [center[index].px, center[index].py, center[index].pz]
                        .into_iter()
                        .zip([shift[index].px, shift[index].py, shift[index].pz]),
                )
            {
                assert_eq!(moving.values[0], center);
                let (expected_displacement, expected_center) = if active {
                    (
                        growth.clone() * (momentum.values[0] - center),
                        growth.clone() * (center - shift) + shift,
                    )
                } else {
                    (momentum.clone(), new_constant(&shape, &F(0.0)))
                };
                for (actual, expected) in [
                    (displacement.clone(), expected_displacement),
                    (moving.clone(), expected_center),
                    (displacement + moving, momentum),
                ] {
                    for (actual, expected) in actual.values.iter().zip(&expected.values) {
                        assert!(
                            (actual - expected).abs() < F(1.0e-14),
                            "t variable {t_variable:?}, active {active}: {actual} instead of \
                             {expected}"
                        );
                    }
                }
            }
        }
    }
}

/// An energy which occurs twice counts twice in the shift, mass sum, radial value and derivative,
/// while its boundary edge carries momentum once. The reference evaluates every occurrence from
/// closed-form edge momenta, independently of the planned partition.
#[test]
fn repeated_energies_match_an_occurrence_by_occurrence_reference() {
    test_initialise().unwrap();
    let graph = sunset_graph();
    let lmbs = ti_vec![graph.loop_momentum_basis.clone()];
    let lmb = &lmbs[LmbIndex::from(0)];
    let [active, fixed] = [0, 1].map(|index| lmb.loop_edges[LoopIndex(index)]);
    let dependent = graph
        .iter_loop_edges()
        .map(|(_, edge, _)| edge)
        .find(|edge| ![active, fixed].contains(edge))
        .unwrap();
    let subspace = SubspaceData::new_from_parent_basis_edges(
        &[active],
        &graph.full_filter(),
        LmbIndex::from(0),
        &graph,
        &lmbs,
    )
    .unwrap();
    let vector = |x: f64, y: f64, z: f64| ThreeMomentum::new(F(x), F(y), F(z));
    let e_cm = F(10.0);
    let tolerance = F(DEFAULT_ESURFACE_EXISTENCE_THRESHOLD);
    let total = vector(1.0, 0.0, 0.0);
    let externals: ExternalFourMomenta<F<f64>> = [
        FourMomentum::from_args(F(10.0), total.px, total.py, total.pz),
        FourMomentum::from_args(F(-10.0), -total.px, -total.py, -total.pz),
    ]
    .into_iter()
    .collect();
    let signature = &lmb.edge_signatures[dependent];
    // The dependent line carries a1 k1 + a2 k2 + P up to a common external sign.
    let [a1, a2] = [0, 1].map(|index| F(f64::from(signature.internal[LoopIndex(index)] as i8)));
    let external_momenta = externals
        .iter()
        .map(|p| p.spatial)
        .collect::<ExternalThreeMomenta<_>>();
    let external_part = signature.compute_momentum(
        &LoopMomenta::from_iter([vector(0.0, 0.0, 0.0); 2]),
        &external_momenta,
    );
    let dependent_momentum =
        |k1: &ThreeMomentum<F<f64>>, k2: &ThreeMomentum<F<f64>>| k1 * a1 + k2 * a2 + external_part;
    let close = |actual: F<f64>, expected: F<f64>| {
        (actual - expected).abs() <= F(1.0e-12) * (F(1.0) + expected.abs())
    };

    let mut configurations = Vec::new();
    for (active_occurrences, fixed_occurrences) in [(1, 1), (1, 2), (2, 1), (2, 2), (1, 3)] {
        let mut energies = vec![active; active_occurrences];
        energies.extend(vec![fixed; fixed_occurrences]);
        // Occurrences of one edge need not be adjacent.
        energies.insert(1, dependent);
        let surface = Esurface {
            energies,
            external_shift: vec![(lmb.ext_edges[ExternalIndex(0)], -1)],
            vertex_set: VertexSet::dummy(),
        };
        for (fixed_mass, light_mass, k2) in [
            // The fixed energy is 6: one occurrence shifts the surface to -4, and two to +2.
            (6.0, 0.0, vector(0.0, 0.0, 0.0)),
            (0.0, 0.0, vector(2.0, 4.0, 4.0)),
            (0.5, 1.75, vector(0.75, -0.25, 0.5)),
        ] {
            let masses = graph.underlying.new_edgevec(|_, edge, _| {
                F(match edge {
                    _ if edge == fixed => fixed_mass,
                    _ if edge == active => light_mass,
                    _ if edge == dependent => 0.5 * light_mass,
                    _ => 0.0,
                })
            });
            let energy = |momentum: &ThreeMomentum<F<f64>>, edge: EdgeIndex| {
                (momentum.norm_squared() + masses[edge] * masses[edge]).sqrt()
            };
            let mut shift = -F(10.0);
            let mut mass_sum = F(0.0);
            for &edge in &surface.energies {
                if edge == fixed {
                    shift += energy(&k2, fixed);
                } else {
                    mass_sum += masses[edge];
                }
            }
            // Conservation fixes a1 q_active - q_dependent, up to an overall sign.
            let recoil = k2 * a2 + external_part;
            let margin = shift * shift - recoil.norm_squared() - mass_sum * mass_sum;
            let is_existing = shift < F(0.0) && margin > tolerance * e_cm * e_cm;

            let displacement = LoopMomenta::from_iter([vector(0.6, -0.48, 0.64), k2]);
            let center = LoopMomenta::from_iter([vector(0.2, 0.1, -0.3), vector(0.0, 0.0, 0.0)]);
            assert!(close(
                surface.compute_shift_part_from_momenta_in_subspace(
                    &displacement,
                    &externals,
                    &subspace,
                    &lmbs,
                    &graph,
                    &masses,
                ),
                shift
            ));
            let classification = surface
                .classify_existence_subspace(
                    &displacement,
                    &externals,
                    &subspace,
                    &lmbs,
                    &graph,
                    &masses,
                    &e_cm,
                    &tolerance,
                )
                .unwrap();
            let normalized = *classification.normalized_margin().unwrap();
            assert!(
                close(normalized, margin / (e_cm * e_cm)),
                "{:?}: {normalized} instead of {}",
                surface.energies,
                margin / (e_cm * e_cm)
            );
            assert_eq!(classification.is_existing(), is_existing);
            let certified = surface
                .subspace_plan(&subspace, &lmbs, &graph)
                .certified_existence(
                    &surface,
                    &displacement,
                    &externals,
                    lmb,
                    &masses,
                    &e_cm,
                    &tolerance,
                    &KinematicErrorBall {
                        scale: F(10.0),
                        relative_error: F(1.0e-15),
                    },
                );
            assert_eq!(certified, Some(is_existing));
            configurations.push((shift, is_existing));

            // Every radial energy here has the same speed, and only the dependent one is offset.
            let speed = displacement[LoopIndex(0)].norm_squared().sqrt();
            let radial_count = F((active_occurrences + 1) as f64);
            let guess = (displacement[LoopIndex(0)] * recoil).abs() / (speed * speed)
                + shift.abs() / (radial_count * speed);
            let (positive, negative) = surface.get_radius_guess_subspace(
                &displacement,
                &externals,
                &subspace,
                &lmbs,
                &graph,
                &masses,
            );
            assert!(close(positive, guess) && close(negative, -guess));

            for radius in [F(0.0), F(0.75), F(3.5)] {
                let k1 = displacement[LoopIndex(0)] * radius + center[LoopIndex(0)];
                let mut value = -F(10.0);
                let mut derivative = F(0.0);
                for &edge in &surface.energies {
                    let velocity = displacement[LoopIndex(0)];
                    let (momentum, velocity) = if edge == active {
                        (k1, velocity)
                    } else if edge == dependent {
                        (dependent_momentum(&k1, &k2), velocity * a1)
                    } else {
                        (k2, vector(0.0, 0.0, 0.0))
                    };
                    value += energy(&momentum, edge);
                    // A fixed line at rest has no radial derivative.
                    if edge != fixed {
                        derivative += momentum * velocity / energy(&momentum, edge);
                    }
                }
                let primal = surface.compute_self_and_r_derivative_subspace(
                    &radius,
                    &displacement,
                    &center,
                    &externals,
                    &masses,
                    &subspace,
                    &lmbs,
                    &graph,
                );
                assert!(close(primal.0, value) && close(primal.1, derivative));
                let shape = HyperDual::new(simple_n_deriv_shape(1));
                let dual = compute_self_and_r_derivative_subspace_dual(
                    &surface,
                    &shape.variable(0, radius),
                    &dualize_loop_momenta(&shape, &displacement),
                    &dualize_loop_momenta(&shape, &center),
                    &dualize_external_momenta(&shape, &externals),
                    &masses,
                    &subspace,
                    &lmbs,
                    &graph,
                );
                assert!(close(dual.0.values[0], value) && close(dual.0.values[1], derivative));
                assert!(close(dual.1.values[0], derivative));
            }
        }
    }
    // Repeating the fixed energy of the first configuration removes its threshold.
    assert_eq!(configurations[0], (F(-4.0), true));
    assert_eq!(configurations[3], (F(2.0), false));
}

/// A raised cut whose configured thresholds do not exist at this point has an exactly zero
/// counterterm. An invalid LU derivative packet must still fail, with or without components.
#[test]
fn empty_overlaps_keep_the_raised_cut_packet_validation() {
    test_initialise().unwrap();
    let graph = sunset_graph();
    let lmbs = ti_vec![graph.loop_momentum_basis.clone()];
    let lmb = &lmbs[LmbIndex::from(0)];
    let edges = [0, 1].map(|index| lmb.loop_edges[LoopIndex(index)]);
    let [left, right] = edges.map(|edge| {
        SubspaceData::new_from_parent_basis_edges(
            &[edge],
            &graph.full_filter(),
            LmbIndex::from(0),
            &graph,
            &lmbs,
        )
        .unwrap()
    });
    let [left_threshold, right_threshold] = edges.map(|edge| Esurface {
        energies: vec![edge],
        external_shift: vec![(lmb.ext_edges[ExternalIndex(0)], -1)],
        vertex_set: VertexSet::dummy(),
    });
    let evaluator_settings = GlobalSettings::default().generation.evaluator;
    let mut counterterm = LUCounterTerm {
        evaluators: ti_vec![LUCounterTermEvaluators {
            integrands: BTreeMap::new(),
            threshold_helpers: LUThresholdHelperEvaluators {
                left_thresholds: ti_vec![BTreeMap::new()],
                right_thresholds: ti_vec![BTreeMap::new()],
                iterated: IteratedCtCollection::new(vec![BTreeMap::new()], 1, 1),
            },
            threshold_multipliers: None,
            residue_from_e_surface_evaluators: [1, 2]
                .map(|order| build_derivative_structure(order, -1, &evaluator_settings))
                .into(),
        }],
        thresholds: ti_vec![(ti_vec![left_threshold], ti_vec![right_threshold])],
        metadata_registry: Some(metadata_registry(&graph, &lmbs, &left, &right)),
        subspaces: ti_vec![(left, right)],
        variant_subspaces: None,
        active_cut_groups: ti_vec![true],
        active_left_thresholds: ti_vec![ti_vec![true]],
        active_right_thresholds: ti_vec![ti_vec![true]],
        active_iterated_thresholds: ti_vec![IteratedCtCollection::new(vec![true], 1, 1)],
        rstar_dependence_calculator: ti_vec![generate_rstar_t_dependence_evaluator(0).unwrap()],
        threshold_plan: RuntimeCache::default(),
        damped_threshold_orders: RuntimeCache::default(),
    };
    let zero = ThreeMomentum::new(F(0.0), F(0.0), F(0.0));
    let sample = MomentumSample {
        sample: BareMomentumSample {
            loop_moms: LoopMomenta::from_iter([zero; 2]),
            dual_loop_moms: None,
            loop_mom_cache_id: 0,
            loop_mom_base_cache_id: 0,
            external_moms: [1.0, -1.0]
                .map(|energy| FourMomentum::from_args(F(energy), F(0.0), F(0.0), F(0.0)))
                .into_iter()
                .collect(),
            external_mom_cache_id: 0,
            external_mom_base_cache_id: 0,
            external_rotations: Vec::new(),
            jacobian: F(1.0),
            orientation: None,
            parameterization_branch: None,
        },
    };
    let shared = LUSharedOverlaps {
        left: OverlapStructure::new_empty(),
        right: OverlapStructure::new_empty(),
        left_groups: Vec::new(),
        right_groups: Vec::new(),
    };
    let masses = graph.underlying.new_edgevec(|_, _, _| F(0.0));
    let orientation = graph.underlying.new_edgevec(|_, _, _| Orientation::Default);
    let mut param_builder = graph.param_builder.clone();
    // The leading derivative of each order, then the second derivative of the raised order.
    for (packet, is_valid) in [
        ([2.0, 2.0, 0.5], true),
        ([2.0, 2.0, 0.0], true),
        ([0.0, 2.0, 0.5], false),
        ([f64::NAN, 2.0, 0.5], false),
        ([2.0, 0.0, 0.5], false),
        ([2.0, f64::NAN, 0.5], false),
        ([2.0, 2.0, f64::NAN], false),
        ([2.0, 2.0, f64::INFINITY], false),
    ] {
        let [simple, leading, second] = packet.map(F);
        let params = LUParams {
            tstar: DualOrNot::NonDual(F(1.0)),
            h_function: DualOrNot::NonDual(F(1.0)),
        };
        let point = LUCTKinematicPoint {
            unrescaled_sample: sample.clone(),
            dualized_momentum_sample_cache: vec![sample.clone(); 2],
            lu_cut_parameter_cache: vec![params; 2],
            lu_cut_esurface_values: vec![
                DualOrNot::NonDual(simple),
                DualOrNot::Dual(HyperDual::from_values(
                    simple_n_deriv_shape(2),
                    vec![F(0.0), leading, second],
                )),
            ],
        };
        // The complete residue of a vanishing threshold sum is the reference for the shortcut.
        let residue = (0..2).fold(Complex::new_re(F(0.0)), |sum, order| {
            sum + counterterm.evaluators[CutGroupId(0)].evaluate_residue_from_esurface(
                CutGroupId(0),
                order,
                zero_dual_or_not_complex(order, &F(0.0)),
                point.cut_esurface_for_order(order),
                &mut EvaluationMetaData::new_empty(),
            )
        });
        assert_eq!(residue.re.0 == 0.0, is_valid, "{packet:?}: {residue}");
        for record_components in [false, true] {
            let mut metadata = EvaluationMetaData::new_empty();
            let evaluation = counterterm
                .evaluate(
                    &point,
                    CutGroupId(0),
                    &lmbs,
                    &graph,
                    &masses,
                    &Rotation::new(RotationMethod::Identity),
                    &RuntimeSettings::default(),
                    RepresentationMode::Cff,
                    &mut param_builder,
                    SingleOrAllOrientations::Single {
                        orientation: &orientation,
                        id: OrientationID(0),
                    },
                    &mut metadata,
                    record_components,
                    Some(&shared),
                )
                .unwrap();
            assert_eq!(metadata.threshold_counterterm_error.is_none(), is_valid);
            if is_valid {
                assert_eq!(evaluation.total, Complex::new_re(F(0.0)));
                assert_eq!(
                    evaluation.components.map(|components| components.len()),
                    record_components.then_some(0)
                );
            } else {
                assert!(evaluation.total.re.is_nan());
                assert!(evaluation.components.is_none());
            }
        }
    }
}

/// A helper of the original layout reads no raised-pole dampers: its raised pole stays undamped
/// and its simple pole keeps the damper of the layout, of edge order `N = n`, which is the
/// Gaussian `exp(-u²R²)` at `n = 0`. A current helper of the same order-two threshold damps its
/// raised pole and shares the edge order `N = n + p_max - 1 = 1` of the side instead. Both reach
/// the helper through the damped threshold orders of the counterterm and its projection at a
/// runtime point with `R = 1` and `u = 1/2`.
#[test]
fn original_layout_helpers_keep_the_legacy_simple_pole_damper() {
    use crate::settings::runtime::UVLocalisationSettings;
    use crate::utils::GS;
    use symbolica::evaluate::{FunctionMap, OptimizationSettings};

    test_initialise().unwrap();
    let graph = sunset_graph();
    let lmbs = ti_vec![graph.loop_momentum_basis.clone()];
    let lmb = &lmbs[LmbIndex::from(0)];
    let selected = lmb.loop_edges[LoopIndex(0)];
    let subspace = SubspaceData::new_from_parent_basis_edges(
        &[selected],
        &graph.full_filter(),
        LmbIndex::from(0),
        &graph,
        &lmbs,
    )
    .unwrap();
    let threshold = Esurface {
        energies: vec![selected],
        external_shift: vec![(lmb.ext_edges[ExternalIndex(0)], -1)],
        vertex_set: VertexSet::dummy(),
    };
    let masses = graph.underlying.new_edgevec(|_, _, _| F(0.0));
    let point = make_point(make_sample::<f64>(3.0, 17.0, 4.0));
    let overlap = OverlapStructure {
        existing_esurfaces: ti_vec![EsurfaceID(0)],
        overlap_groups: vec![OverlapGroup {
            existing_esurfaces: vec![ExistingEsurfaceId::from(0)],
            complement: vec![],
            center: LoopMomenta::from_iter(
                [0.0; 2].map(|px| ThreeMomentum::new(F(px), F(0.0), F(0.0))),
            ),
        }],
    };
    let contexts = [(
        Arc::new(ThresholdSolveGroup::new(
            vec![threshold.clone()].into(),
            subspace.clone(),
            vec![point.representative_sample().clone()],
            vec![GlobalOverlapRecord {
                cut_group_id: CutGroupId(0),
                side: ThresholdCountertermSide::Left,
                local_threshold_id: 0,
                variant_id: None,
            }],
            overlap.clone(),
            2,
        )),
        0,
    )];
    // A hard sliver of width W = 1 at e_cm = 1, as wide as its Gaussian: R = 1.
    let mut settings = RuntimeSettings::default();
    settings.kinematics.e_cm = 1.0;
    settings.subtraction.local_ct_settings.uv_localisation = UVLocalisationSettings {
        sliver_width: 1.0,
        gaussian_width: 1.0,
        ..Default::default()
    };
    let rotation = Rotation::new(RotationMethod::Identity);
    let thresholds: EsurfaceCollection = vec![threshold.clone()].into();
    let builder = CounterTermBuilder::new(
        &graph,
        &settings,
        &thresholds,
        &point,
        &overlap,
        &masses,
        &lmbs,
        &subspace,
        None,
        &rotation,
        CutGroupId(0),
        &contexts,
    );
    let overlap_builder = builder.new_overlap_builder(0, EsurfaceID(0));
    let radius = overlap_builder.radius;
    assert!(radius > F(1.0), "{radius}");
    // The threshold half a sliver width below the radius: u = 1/2.
    let radius_star = radius - F(0.5);
    let solution = RstarSolution {
        esurface_ct_builder: overlap_builder.new_esurface_builder(ExistingEsurfaceId::from(0)),
        solution: NewtonIterationResult {
            solution: radius_star,
            derivative_at_solution: F(1.0),
            error_of_function: F(0.0),
            num_iterations_used: 0,
        },
        alpha: radius_star / radius,
        alpha_t_dependence: None,
        leading_star: OnceCell::new(),
    };

    let index = CutCFFIndex {
        left_threshold_order: Some(2),
        right_threshold_order: None,
        lu_cut_order: Some(1),
    };
    let threshold_result = DualOrNot::Dual(HyperDual::from_values(
        shape_from_cut_cff_index(&index).unwrap(),
        vec![Complex::new_re(F(2.0)), Complex::new_re(F(7.0))],
    ));
    let gaussian = (-0.25_f64).exp();
    let edge = (-1.0_f64).exp();
    for (layout, expected_orders, expected_damper) in [
        (LUThresholdHelperLayout::Original, (1, 1), gaussian),
        (
            LUThresholdHelperLayout::DividedDifferenceRaisedDampers,
            (2, 1),
            (gaussian - edge) / (1.0 - edge),
        ),
    ] {
        // The helper returns the simple-pole damper it receives.
        let helper = GenericEvaluator::new_from_raw_params(
            [Atom::var(GS.uv_damp_plus_left)],
            &layout
                .helper_parameters(LUThresholdHelperKind::Left, &index)
                .unwrap(),
            &FunctionMap::new(),
            vec![],
            OptimizationSettings::default(),
            None,
            &Default::default(),
        )
        .unwrap()
        .into_eager_only();
        let mut counterterm = LUCounterTerm {
            evaluators: ti_vec![LUCounterTermEvaluators {
                integrands: BTreeMap::new(),
                threshold_helpers: LUThresholdHelperEvaluators {
                    left_thresholds: ti_vec![BTreeMap::from([(index, helper)])],
                    right_thresholds: TiVec::new(),
                    iterated: IteratedCtCollection::new(Vec::new(), 1, 0),
                },
                threshold_multipliers: None,
                residue_from_e_surface_evaluators: Vec::new(),
            }],
            thresholds: ti_vec![(ti_vec![threshold.clone()], TiVec::new())],
            subspaces: ti_vec![(subspace.clone(), subspace.clone())],
            variant_subspaces: None,
            metadata_registry: None,
            active_cut_groups: ti_vec![true],
            active_left_thresholds: ti_vec![ti_vec![true]],
            active_right_thresholds: ti_vec![TiVec::new()],
            active_iterated_thresholds: ti_vec![IteratedCtCollection::new(Vec::new(), 1, 0)],
            rstar_dependence_calculator: ti_vec![generate_rstar_t_dependence_evaluator(0).unwrap()],
            threshold_plan: RuntimeCache::default(),
            damped_threshold_orders: RuntimeCache::default(),
        };
        counterterm.ensure_damped_threshold_orders();
        let orders = counterterm.damped_threshold_orders(CutGroupId(0), 1);
        assert_eq!(orders, expected_orders, "{layout:?}");

        let sample = solution.rstar_sample_for_cut_cff_index(
            &index,
            variable_indices_from_cut_cff_index(&index).left_threshold,
            orders.0,
        );
        let projected = match &sample.threshold_parameters().uv_damp_plus {
            DualOrNot::Dual(damper) => damper.values[0].0,
            DualOrNot::NonDual(damper) => damper.0,
        };
        let helper = counterterm.evaluators[CutGroupId(0)]
            .threshold_helpers
            .left_thresholds[LeftThresholdId(0)]
        .get_mut(&index)
        .unwrap();
        let received = evaluate_threshold_helper_single(
            ThresholdHelperEvaluationContext {
                helper,
                cut_cff_index: &index,
                threshold_result: &threshold_result,
                outputs: LUThresholdHelperOutputs::Legacy,
                evaluation_meta_data: &mut EvaluationMetaData::new_empty(),
            },
            sample.helper_side(),
        )
        .into_legacy()
        .unwrap_real();
        for (name, value) in [("projected", projected), ("received", received.re.0)] {
            assert!(
                (value - expected_damper).abs() < 1e-12,
                "{layout:?} {name} damper {value}, expected {expected_damper}"
            );
        }
    }
}

#[test]
fn threshold_counterterm_programs_share_identical_helper_programs() {
    test_initialise().unwrap();
    let graph: Graph = dot!(digraph shared_helper_programs {
            graph [projector=1]
        ext [style=invis]
        edge [num=1 mass=0]
        node [num=1]
        ext->a:0 [particle=H id=0]
        a->b [particle=H id=1 lmb_id=0]
        b->a [particle=H id=2]
        a->b [particle=H id=3 lmb_id=1]
        ext->b:1 [particle=H id=4]
    })
    .unwrap();
    let cross_section_graph = CrossSectionGraph::new(graph);
    let settings = GlobalSettings::default().generation.evaluator;
    let outputs = LUThresholdHelperOutputs::LegacyAndPieces;
    let mut programs =
        ThresholdCountertermPrograms::new(&cross_section_graph, true, outputs, &settings);

    let shared_single = [
        programs.single(2, 1, true, None).unwrap(),
        programs.single(2, 1, true, None).unwrap(),
    ];
    let other_side = programs.single(2, 1, false, None).unwrap();
    let shared_iterated = [
        programs.iterated(2, 1, 1, 1, None).unwrap(),
        programs.iterated(2, 1, 1, 1, None).unwrap(),
    ];
    let pass_two = programs.pass_two(2);
    let lower_pass_two = programs.pass_two(1);
    assert_eq!(pass_two.len(), 2);
    assert_eq!(lower_pass_two.len(), 1);
    // Two single helpers, one iterated helper and two pass-two orders are built;
    // the repeated single, iterated and lower-order pass-two requests are shared.
    assert_eq!(programs.built(), 5);
    assert_eq!(programs.hits(), 3);

    let evaluate = |mut program: GenericEvaluator, parameter_count: usize| {
        let params = (0..parameter_count)
            .map(|position| Complex::new_re(F(0.75 + 0.5 * position as f64)))
            .collect::<Vec<_>>();
        let mut metadata = EvaluationMetaData::new_empty();
        format!(
            "{:?}",
            evaluate_evaluator::<f64>(&mut program, &params, &mut metadata)
        )
    };
    let single_parameters = CrossSectionGraph::single_th_prefactor_helper_params(2, true).len();
    let direct_single = cross_section_graph
        .single_th_helper(
            2,
            1,
            true,
            true,
            outputs,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
    let expected_single = evaluate(direct_single, single_parameters);
    for program in shared_single {
        assert_eq!(evaluate(program, single_parameters), expected_single);
    }
    assert_ne!(evaluate(other_side, single_parameters), expected_single);

    let iterated_parameters = CrossSectionGraph::iterated_th_prefactor_helper_params(2, 1).len();
    let direct_iterated = cross_section_graph
        .iterated_th_helper(
            2,
            1,
            1,
            1,
            true,
            outputs,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
    let expected_iterated = evaluate(direct_iterated, iterated_parameters);
    for program in shared_iterated {
        assert_eq!(evaluate(program, iterated_parameters), expected_iterated);
    }

    let pass_two_parameters = params_for_derivative_order(1).len();
    assert_eq!(
        evaluate(lower_pass_two[0].clone(), pass_two_parameters),
        evaluate(
            build_derivative_structure(1, -1, &settings),
            pass_two_parameters
        )
    );
}
