use super::*;
use crate::cff::VertexSet;
use crate::cff::esurface::Esurface;
use crate::dot;
use crate::initialisation::test_initialise;
use crate::momentum::{Energy, FourMomentum, Rotatable, RotationMethod};
use crate::utils::{ArbPrec, FloatLike};
use linnet::half_edge::involution::EdgeIndex;
use typed_index_collections::ti_vec;

#[test]
fn gl638_c7_keeps_a_certified_full_overlap_after_solver_failure() {
    test_initialise().unwrap();
    // GL638's directed topology with scalar numerators and common parent [4,10,7,12].
    // The paired initial-state halfedges are sewn exactly as in the imported graph.
    // Only routing and masses enter this test; no numerator or integrand is evaluated.
    let graph: Graph = dot!(digraph GL638_C7 {
            graph [projector=1]
        edge [num=1 mass=0]
        node [num=1]
        v8:28 -> v9:0 [particle=H id=0 is_cut=28]
        v8:29 -> v9:1 [particle=H id=1 is_cut=29]
        v0:2 -> v1:3 [particle=H id=2]
        v0:4 -> v6:5 [particle=H id=3]
        v7:6 -> v0:7 [particle=H id=4 lmb_id=0]
        v3:8 -> v1:9 [particle=H id=5]
        v1:10 -> v7:11 [particle=H id=6]
        v2:12 -> v5:13 [particle=H id=7 lmb_id=2]
        v6:14 -> v2:15 [particle=H id=8]
        v2:16 -> v9:17 [particle=H id=9]
        v4:18 -> v3:19 [particle=H id=10 lmb_id=1]
        v3:20 -> v8:21 [particle=H id=11]
        v5:22 -> v4:23 [particle=H id=12 lmb_id=3]
        v4:24 -> v7:25 [particle=H id=13]
        v5:26 -> v6:27 [particle=H id=14]
    })
    .unwrap();
    let lmbs = ti_vec![graph.loop_momentum_basis.clone()];
    assert_eq!(
        graph
            .loop_momentum_basis
            .loop_edges
            .iter()
            .map(|edge| usize::from(*edge))
            .collect_vec(),
        vec![4, 10, 7, 12]
    );
    let subspace = SubspaceData::new_from_parent_basis_edges(
        &[EdgeIndex::from(7)],
        &graph.full_filter(),
        LmbIndex::from(0),
        &graph,
        &lmbs,
    )
    .unwrap();
    assert_eq!(
        subspace.iter_lmb_indices().collect_vec(),
        vec![LoopIndex::from(2)]
    );
    // Exact fixed momenta from the live all-orientation point5586 SOCP capture.
    // Three last-bit differences from recomputing cut roots change Clarabel's status:
    // identity reported NumericalError and z InsufficientProgress, although both
    // candidates lay >70GeV inside every surface. Do not assert platform-specific status.
    let p3 = [-211.12977078180307, 54.95284617175551, -368.5885668818366];
    let p4 = [-177.57308684481387, 46.218714156193634, -310.0055920799352];
    let t4 = [6.095429701834923, -19.027527107331455, -28.559764597935715];
    let p0 = [-154.54706340567736, 40.22550192793898, -269.80695524633524];
    // Keep all seven instances, including the four identical A thresholds. Only
    // p=k12 and t=k10 enter the fixed complement; the other inactive coordinate is zero.
    let surfaces = [
        (vec![7, 8], p3, [0.0; 3]),
        (vec![8, 12, 14], p3, [0.0; 3]),
        (vec![7, 8], p4, t4),
        (vec![8, 10, 13, 14], p4, t4),
        (vec![7, 8], [0.0; 3], [0.0; 3]),
        (vec![7, 8], p0, [0.0; 3]),
        (vec![8, 12, 14], p0, [0.0; 3]),
    ];
    let thresholds: EsurfaceCollection = surfaces
        .iter()
        .map(|(edges, _, _)| Esurface {
            energies: edges.iter().copied().map(EdgeIndex::from).collect(),
            external_shift: vec![(EdgeIndex::from(0), -1), (EdgeIndex::from(1), -1)],
            vertex_set: VertexSet::dummy(),
        })
        .collect::<Vec<_>>()
        .into();
    let external: ExternalFourMomenta<_> = [
        FourMomentum::from_args(F(500.0), F(0.0), F(0.0), F(500.0)),
        FourMomentum::from_args(F(500.0), F(0.0), F(0.0), F(-500.0)),
    ]
    .into_iter()
    .collect();
    let masses = graph.underlying.new_edgevec(|_, edge, _| {
        F(if [3, 4, 5, 6, 7, 8, 10, 12].contains(&usize::from(edge)) {
            173.0
        } else {
            0.0
        })
    });
    let mut settings = RuntimeSettings::default();
    settings.kinematics.e_cm = 1000.0;
    let existing: ExistingThresholds = thresholds.keys().collect();
    let selected = (0..7).map(ExistingEsurfaceId::from).collect_vec();
    let mut identity_center: Option<LoopMomenta<F<f64>>> = None;
    for method in [
        RotationMethod::Identity,
        RotationMethod::Pi2Z,
        RotationMethod::EulerAngles(0.1, 0.2, 0.3),
    ] {
        let rotation = Rotation::new(method);
        let kinematics = surfaces
            .iter()
            .map(|(_, p, t)| {
                let loops: LoopMomenta<_> = [[0.0; 3], *t, [0.0; 3], *p]
                    .into_iter()
                    .map(|[x, y, z]| ThreeMomentum::new(F(x), F(y), F(z)))
                    .collect();
                OverlapKinematics {
                    loop_moms: loops.rotate(&rotation),
                    external_momenta: external
                        .iter()
                        .map(|p| FourMomentum {
                            temporal: p.temporal,
                            spatial: p.spatial.rotate(&rotation),
                        })
                        .collect(),
                    edge_masses: None,
                }
            })
            .collect_vec();
        let input = OverlapInput {
            graph: &graph,
            settings: &settings,
            subspace: &subspace,
            threshold_subspaces: None,
            lmbs: &lmbs,
            thresholds: &thresholds,
            edge_masses: masses.clone(),
            surface_kinematics: Some(&kinematics),
            exact_center_validator: None,
        };
        let first = &kinematics[0];
        let center = find_center(
            &input,
            &selected,
            &existing,
            &first.loop_moms,
            &first.external_momenta,
            false,
        )
        .unwrap()
        .expect("the full seven-surface overlap has a strictly interior witness");
        assert!(check_global_center(
            &input,
            &existing,
            &center,
            &first.loop_moms,
            &first.external_momenta
        ));
        if let Some(identity) = &identity_center {
            let expected = identity.rotate(&rotation);
            for (actual, expected) in center[LoopIndex::from(2)]
                .into_iter()
                .zip(&expected[LoopIndex::from(2)])
            {
                assert!(
                    (actual.0 - expected.0).abs() < 2e-6,
                    "center failed rotation covariance for {method}"
                );
            }
        } else {
            identity_center = Some(center.clone());
        }
        let overlap = find_maximal_overlap(
            &input,
            &existing,
            &first.loop_moms,
            &first.external_momenta,
            &rotation,
        )
        .unwrap();
        assert_eq!(
            overlap.overlap_groups.len(),
            1,
            "lost full overlap for {method}"
        );
        assert_eq!(overlap.overlap_groups[0].existing_esurfaces, selected);
        assert!(overlap.overlap_groups[0].complement.is_empty());
        assert!(check_global_center(
            &input,
            &existing,
            &overlap.overlap_groups[0].center,
            &first.loop_moms,
            &first.external_momenta
        ));
    }
}

/// One-loop surface `|k + p| - energy` in the coordinate `k` of the other propagator.
struct ShiftedSphere {
    graph: Graph,
    lmbs: TiVec<LmbIndex, LoopMomentumBasis>,
    subspace: SubspaceData,
    thresholds: EsurfaceCollection,
    settings: RuntimeSettings,
}

impl ShiftedSphere {
    fn new() -> Self {
        test_initialise().unwrap();
        let graph: Graph = dot!(digraph shifted_sphere {
                graph [projector=1]
            ext [style=invis]
            edge [num=1 mass=0]
            node [num=1]
            ext->a:0 [particle=H id=0]
            a->b [particle=H id=1 lmb_id=0]
            a->b [particle=H id=2]
            ext->b:1 [particle=H id=3]
        })
        .unwrap();
        let lmbs = ti_vec![graph.loop_momentum_basis.clone()];
        let subspace = SubspaceData::new_from_parent_basis_edges(
            &[EdgeIndex::from(1)],
            &graph.full_filter(),
            LmbIndex::from(0),
            &graph,
            &lmbs,
        )
        .unwrap();
        let external = lmbs[LmbIndex::from(0)].ext_edges.first().copied().unwrap();
        let thresholds = vec![Esurface {
            energies: vec![EdgeIndex::from(2)],
            external_shift: vec![(external, -1)],
            vertex_set: VertexSet::dummy(),
        }]
        .into();
        let mut settings = RuntimeSettings::default();
        settings.kinematics.e_cm = 91.188;
        assert!(settings.subtraction.overlap_settings.try_origin);
        Self {
            graph,
            lmbs,
            subspace,
            thresholds,
            settings,
        }
    }

    fn external_momenta<T: FloatLike>(
        shift: &ThreeMomentum<F<T>>,
        energy: F<T>,
    ) -> ExternalFourMomenta<F<T>> {
        [
            FourMomentum {
                temporal: Energy::new(energy.clone()),
                spatial: shift.clone(),
            },
            FourMomentum {
                temporal: Energy::new(-energy),
                spatial: -shift.clone(),
            },
        ]
        .into_iter()
        .collect()
    }

    fn value<T: FloatLike>(
        &self,
        center: &LoopMomenta<F<f64>>,
        external_momenta: &ExternalFourMomenta<F<T>>,
    ) -> F<T> {
        self.thresholds[EsurfaceID(0)].compute_from_momenta(
            &self.lmbs[LmbIndex::from(0)],
            &self
                .graph
                .underlying
                .new_edgevec(|_, _, _| F::from_f64(0.0)),
            &center
                .iter()
                .map(|momentum| momentum.map(&|value| F(T::from_f64_exact_binary(value.0))))
                .collect(),
            external_momenta,
        )
    }

    fn input<'a>(
        &'a self,
        exact_center_validator: Option<ExactCenterValidator<'a>>,
    ) -> OverlapInput<'a> {
        OverlapInput {
            graph: &self.graph,
            settings: &self.settings,
            subspace: &self.subspace,
            threshold_subspaces: None,
            lmbs: &self.lmbs,
            thresholds: &self.thresholds,
            edge_masses: self.graph.underlying.new_edgevec(|_, _, _| F(0.0)),
            surface_kinematics: None,
            exact_center_validator,
        }
    }

    fn center(
        &self,
        validator: Option<ExactCenterValidator<'_>>,
        external_momenta: &ExternalFourMomenta<F<f64>>,
    ) -> Result<LoopMomenta<F<f64>>> {
        let mut overlap = find_maximal_overlap(
            &self.input(validator),
            &self.thresholds.keys().collect(),
            &Self::origin(),
            external_momenta,
            &Rotation::new(RotationMethod::Identity),
        )?;
        assert_eq!(overlap.overlap_groups.len(), 1);
        Ok(overlap.overlap_groups.remove(0).center)
    }

    fn origin() -> LoopMomenta<F<f64>> {
        LoopMomenta::from_iter([ThreeMomentum::new(F(0.0), F(0.0), F(0.0))])
    }
}

#[test]
fn origin_on_a_surface_is_not_a_center_after_rounding_inside() {
    let sphere = ShiftedSphere::new();
    let e_cm = F(sphere.settings.kinematics.e_cm);
    let existing: ExistingThresholds = sphere.thresholds.keys().collect();
    let origin = ShiftedSphere::origin();
    // The surface passes exactly through the origin. Select a shift whose rounded kinematics
    // place the origin strictly inside, as for about one percent of the N3LO ladder samples.
    let (exact, rounded) = (0..1000)
        .map(|step| {
            let shift =
                [612.37 + 0.11 * f64::from(step), -433.91, 1287.53].map(F::<ArbPrec>::from_f64);
            let [x, y, z] = shift;
            let shift = ThreeMomentum::new(x, y, z);
            let exact = ShiftedSphere::external_momenta(&shift, shift.norm());
            let rounded: ExternalFourMomenta<_> =
                exact.iter().map(|momentum| momentum.to_f64()).collect();
            (exact, rounded)
        })
        .find(|(_, rounded)| {
            esurface_value_is_strictly_inside(&sphere.value(&origin, rounded), &e_cm)
        })
        .expect("rounding moves some surface across the origin");
    assert!(sphere.value(&origin, &exact).abs() < F::from_f64(1.0e-290));

    let validate = |surfaces: &ExistingThresholds, center: &LoopMomenta<F<f64>>| {
        assert_eq!(surfaces, &existing);
        esurface_value_is_strictly_inside(
            &sphere.value(center, &exact),
            &F::from_f64(sphere.settings.kinematics.e_cm),
        )
    };
    for (validator, accepts_origin) in [
        (None, true),
        (Some(&validate as ExactCenterValidator<'_>), false),
    ] {
        assert_eq!(
            check_global_center(
                &sphere.input(validator),
                &existing,
                &origin,
                &origin,
                &rounded
            ),
            accepts_origin
        );
        // The margin alone already sends this surface to the solver.
        let center = sphere.center(validator, &rounded).unwrap();
        assert!(sphere.value(&center, &exact) < F::from_f64(-1.0));
    }
}

#[test]
fn exact_center_validation_applies_to_every_center_source() {
    let mut sphere = ShiftedSphere::new();
    let shift = ThreeMomentum::new(F(1.0), F(2.0), F(3.0));
    let external_momenta = ShiftedSphere::external_momenta(&shift, F(20.0));
    // The origin lies deep inside, so the heuristic skips the solver.
    assert_eq!(
        sphere.center(None, &external_momenta).unwrap(),
        ShiftedSphere::origin()
    );
    let reject_origin =
        |_: &ExistingThresholds, center: &LoopMomenta<F<f64>>| *center != ShiftedSphere::origin();
    let center = sphere
        .center(Some(&reject_origin), &external_momenta)
        .unwrap();
    assert_ne!(center, ShiftedSphere::origin());
    let reject_all = |_: &ExistingThresholds, _: &LoopMomenta<F<f64>>| false;
    assert!(sphere.center(Some(&reject_all), &external_momenta).is_err());
    sphere
        .settings
        .subtraction
        .overlap_settings
        .force_global_center = Some(vec![[0.0; 3]]);
    assert!(sphere.center(None, &external_momenta).is_ok());
    assert!(
        sphere
            .center(Some(&reject_origin), &external_momenta)
            .is_err()
    );
}

#[test]
fn shallow_origin_is_left_to_the_solver() {
    let sphere = ShiftedSphere::new();
    let shift = ThreeMomentum::new(F(3.0), F(0.0), F(4.0));
    let e_cm = sphere.settings.kinematics.e_cm;
    for (depth, keeps_origin) in [(5.0e-10, false), (2.0e-9, true)] {
        let external_momenta = ShiftedSphere::external_momenta(&shift, F(5.0 + depth * e_cm));
        let center = sphere.center(None, &external_momenta).unwrap();
        assert_eq!(center == ShiftedSphere::origin(), keeps_origin, "{depth}");
        assert!(sphere.value(&center, &external_momenta) < F(0.0));
    }
}

#[test]
fn surface_below_the_origin_margin_keeps_a_center() {
    let sphere = ShiftedSphere::new();
    // Deep soft limits shrink a complete surface below the margin of the origin heuristic.
    for scale in [1.0e-7, 1.0e-9, 5.0e-10, 1.0e-10, 1.0e-12] {
        let size = scale * sphere.settings.kinematics.e_cm;
        let shift = ThreeMomentum::new(F(0.3 * size), F(0.0), F(0.0));
        let external_momenta = ShiftedSphere::external_momenta(&shift, F(size));
        let center = sphere.center(None, &external_momenta);
        assert!(sphere.value(&center.unwrap(), &external_momenta) < F(0.0));
    }
}

#[test]
fn exact_center_validator_preserves_original_surface_ids_across_subsets() {
    use std::cell::RefCell;

    let mut sphere = ShiftedSphere::new();
    // Duplicate the sphere into two disjoint thresholds via distinct per-surface kinematics.
    let second = sphere.thresholds[EsurfaceID(0)].clone();
    sphere.thresholds.push(second);
    let existing: ExistingThresholds = sphere.thresholds.keys().collect();
    let kin0 = OverlapKinematics {
        loop_moms: ShiftedSphere::origin(),
        external_momenta: ShiftedSphere::external_momenta(
            &ThreeMomentum::new(F(-10.0), F(0.0), F(0.0)),
            F(2.0),
        ),
        edge_masses: None,
    };
    let kin1 = OverlapKinematics {
        loop_moms: ShiftedSphere::origin(),
        external_momenta: ShiftedSphere::external_momenta(
            &ThreeMomentum::new(F(10.0), F(0.0), F(0.0)),
            F(2.0),
        ),
        edge_masses: None,
    };
    let surface_kinematics = vec![kin0, kin1];
    let seen = RefCell::new(Vec::<Vec<EsurfaceID>>::new());
    let validator = |surfaces: &ExistingThresholds, center: &LoopMomenta<F<f64>>| {
        seen.borrow_mut().push(surfaces.iter().copied().collect());
        surfaces
            .iter()
            .all(|&id| sphere.value(center, &surface_kinematics[id.0].external_momenta) < F(0.0))
    };
    let input = OverlapInput {
        graph: &sphere.graph,
        settings: &sphere.settings,
        subspace: &sphere.subspace,
        threshold_subspaces: None,
        lmbs: &sphere.lmbs,
        thresholds: &sphere.thresholds,
        edge_masses: sphere.graph.underlying.new_edgevec(|_, _, _| F(0.0)),
        surface_kinematics: Some(&surface_kinematics),
        exact_center_validator: Some(&validator),
    };
    let overlap = find_maximal_overlap(
        &input,
        &existing,
        &surface_kinematics[0].loop_moms,
        &surface_kinematics[0].external_momenta,
        &Rotation::new(RotationMethod::Identity),
    )
    .unwrap();
    assert_eq!(overlap.overlap_groups.len(), 2);
    let seen = seen.into_inner();
    assert!(
        seen.iter().any(|ids| ids == &[EsurfaceID(0)]),
        "expected singleton validation for EsurfaceID(0), saw {seen:?}"
    );
    assert!(
        seen.iter().any(|ids| ids == &[EsurfaceID(1)]),
        "expected singleton validation for EsurfaceID(1), saw {seen:?}"
    );
}
