use super::*;
use crate::cff::VertexSet;
use crate::cff::esurface::Esurface;
use crate::dot;
use crate::initialisation::test_initialise;
use crate::momentum::{FourMomentum, Rotatable, RotationMethod};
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

/// A one-loop forward-scattering graph whose loop line carries edges 3 and 4 in series through a
/// two-point vertex, so both propagators have the same routing.
fn series_propagator_graph() -> Graph {
    dot!(digraph series_bubble {
        graph [projector=1]
        edge [num=1 mass=0]
        node [num=1]
        v3:12 -> v4:0 [particle=H id=0 is_cut=12 initial_state_connection=true source="{ufo_order:1}" sink="{ufo_order:0}"]
        v3:13 -> v4:1 [particle=H id=1 is_cut=13 initial_state_connection=true source="{ufo_order:2}" sink="{ufo_order:1}"]
        v4:2 -> v0:3 [particle=H id=2 source="{ufo_order:2}" sink="{ufo_order:0}"]
        v0:4 -> v1:5 [particle=H id=3 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:0}"]
        v1:6 -> v2:7 [particle=H id=4 source="{ufo_order:1}" sink="{ufo_order:0}"]
        v2:8 -> v0:9 [particle=H id=5 source="{ufo_order:1}" sink="{ufo_order:2}"]
        v2:10 -> v3:11 [particle=H id=6 source="{ufo_order:2}" sink="{ufo_order:0}"]
    })
    .unwrap()
}

#[test]
fn shared_propagator_cones_respect_mass_and_multiplicity() {
    test_initialise().unwrap();
    let graph = series_propagator_graph();
    let lmbs = ti_vec![graph.loop_momentum_basis.clone()];
    let subspace = SubspaceData::new_from_parent_basis_edges(
        &[EdgeIndex::from(3)],
        &graph.full_filter(),
        LmbIndex::from(0),
        &graph,
        &lmbs,
    )
    .unwrap();
    assert_eq!(
        graph.loop_momentum_basis.edge_signatures[EdgeIndex::from(3)],
        graph.loop_momentum_basis.edge_signatures[EdgeIndex::from(4)],
    );
    let energy = 4.0;
    let mut settings = RuntimeSettings::default();
    settings.kinematics.e_cm = energy;
    let surface = |energies: &[usize]| -> EsurfaceCollection {
        vec![Esurface {
            energies: energies.iter().copied().map(EdgeIndex::from).collect(),
            external_shift: vec![(EdgeIndex::from(0), -1), (EdgeIndex::from(1), -1)],
            vertex_set: VertexSet::dummy(),
        }]
        .into()
    };
    let masses = |edge_masses: &[(usize, f64)]| {
        graph.underlying.new_edgevec(|_, edge, _| {
            F(edge_masses
                .iter()
                .find_map(|&(mass_edge, mass)| (mass_edge == usize::from(edge)).then_some(mass))
                .unwrap_or(0.0))
        })
    };
    let loop_moms = LoopMomenta::from_iter([ThreeMomentum::new(F(0.0), F(0.0), F(0.0))]);
    let externals: ExternalFourMomenta<_> = [
        FourMomentum::from_args(F(energy / 2.0), F(0.0), F(0.0), F(energy / 2.0)),
        FourMomentum::from_args(F(energy / 2.0), F(0.0), F(0.0), F(-energy / 2.0)),
    ]
    .into_iter()
    .collect();
    let solve = |energies: &[usize], edge_masses: &[(usize, f64)]| {
        let thresholds = surface(energies);
        let existing: ExistingThresholds = thresholds.keys().collect();
        let input = OverlapInput {
            graph: &graph,
            settings: &settings,
            subspace: &subspace,
            threshold_subspaces: None,
            lmbs: &lmbs,
            thresholds: &thresholds,
            edge_masses: masses(edge_masses),
            surface_kinematics: None,
        };
        find_center(
            &input,
            &[ExistingEsurfaceId::from(0)],
            &existing,
            &loop_moms,
            &externals,
            false,
        )
        .unwrap()
    };
    // E3 + E4 >= m3 + m4 > E_cm: no interior. A cone reused across masses would bound the pair by
    // 2 E(k; 0.5), and a single coefficient for a reused cone by one energy; both admit k = 0.
    assert!(solve(&[3, 4], &[(3, 0.5), (4, 3.8)]).is_none());
    // Equal masses share one cone, which must be counted twice: 2 m = 6 > E_cm.
    assert!(solve(&[3, 4], &[(3, 3.0), (4, 3.0)]).is_none());
    // Below threshold both configurations have a strictly interior center.
    assert!(solve(&[3, 4], &[(3, 0.5), (4, 1.0)]).is_some());
    assert!(solve(&[3, 4], &[(3, 1.5), (4, 1.5)]).is_some());

    // A repeated active energy counts once per occurrence: 2 E3 >= 6 > E_cm.
    assert!(solve(&[3, 3], &[(3, 3.0)]).is_none());
    assert!(solve(&[3, 3], &[(3, 1.5)]).is_some());

    // Edge 6 lies outside the subspace and carries no spatial momentum, so its fixed energy is
    // its mass and a repeated occurrence adds it again to the shift.
    assert_eq!(
        subspace
            .contains(&[EdgeIndex::from(6)], &graph)
            .collect_vec(),
        Vec::<EdgeIndex>::new()
    );
    let shift = |energies: &[usize], mass_6: f64| {
        surface(energies)[EsurfaceID::from(0)].compute_shift_part_from_momenta_in_subspace(
            &loop_moms,
            &externals,
            &subspace,
            &lmbs,
            &graph,
            &masses(&[(6, mass_6)]),
        )
    };
    assert_eq!(shift(&[3, 6], 2.5), F(2.5 - energy));
    assert_eq!(shift(&[3, 6, 6], 2.5), F(2.0 * 2.5 - energy));
    // E3 + 2 E6 >= 2 m6 = 5 > E_cm, while a single fixed occurrence would leave 1.5 for E3.
    assert!(solve(&[3, 6, 6], &[(6, 2.5)]).is_none());
    assert!(solve(&[3, 6, 6], &[(6, 1.5)]).is_some());
}
