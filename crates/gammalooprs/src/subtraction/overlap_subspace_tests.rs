use super::*;
use crate::cff::VertexSet;
use crate::cff::esurface::{Esurface, esurface_value_is_strictly_inside};
use crate::dot;
use crate::initialisation::test_initialise;
use crate::momentum::sample::ExternalIndex;
use crate::momentum::{FourMomentum, Rotatable, RotationMethod};
use crate::utils::hyperdual_utils::{mixed_derivative_shape, new_constant, simple_n_deriv_shape};
use crate::utils::newton_solver::{RadialRootDiagnostics, RadialRootIdentity};
use crate::utils::{ArbPrec, f128};
use linnet::half_edge::involution::EdgeIndex;
use symbolica::domains::dual::HyperDual;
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
        v3:12 -> v4:0 [particle=H id=0 is_cut=12 initial_state_connection=true]
        v3:13 -> v4:1 [particle=H id=1 is_cut=13 initial_state_connection=true]
        v4:2 -> v0:3 [particle=H id=2]
        v0:4 -> v1:5 [particle=H id=3 lmb_id=0]
        v1:6 -> v2:7 [particle=H id=4]
        v2:8 -> v0:9 [particle=H id=5]
        v2:10 -> v3:11 [particle=H id=6]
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

/// Two cuts of a three-loop banana with active momentum `k0` and fixed complements `k1`, `k2`.
/// Surface 0 is `|k0| - 81`, so the origin lies deep inside it. Surface 1 is
/// `|k0 + k1 + k2| - shell_energy` with `k1` and `k2` above 4 TeV and nearly opposite.
struct CancellingComplement {
    graph: Graph,
    lmbs: TiVec<LmbIndex, LoopMomentumBasis>,
    subspace: SubspaceData,
    thresholds: EsurfaceCollection,
    settings: RuntimeSettings,
}

impl CancellingComplement {
    /// `|k1 + k2|` of every complement, in GeV.
    const RESIDUAL: f64 = 45.33;
    const E_CM: f64 = 91.188;

    fn new() -> Self {
        test_initialise().unwrap();
        let graph: Graph = dot!(digraph cancelling_complement {
            graph [projector=1]
            ext [style=invis]
            edge [num=1 mass=0]
            node [num=1]
            ext->a [particle=H id=0]
            b->ext [particle=H id=1]
            a->b [particle=H id=2 lmb_id=0]
            a->b [particle=H id=3 lmb_id=1]
            a->b [particle=H id=4 lmb_id=2]
            a->b [particle=H id=5]
        })
        .unwrap();
        let lmbs = ti_vec![graph.loop_momentum_basis.clone()];
        let subspace = SubspaceData::new_from_parent_basis_edges(
            &[EdgeIndex::from(2)],
            &graph.full_filter(),
            LmbIndex::from(0),
            &graph,
            &lmbs,
        )
        .unwrap();
        let thresholds = [2, 5]
            .map(|edge| Esurface {
                energies: vec![EdgeIndex::from(edge)],
                external_shift: vec![(EdgeIndex::from(0), -1)],
                vertex_set: VertexSet::dummy(),
            })
            .to_vec()
            .into();
        let mut settings = RuntimeSettings::default();
        settings.kinematics.e_cm = Self::E_CM;
        settings.subtraction.overlap_settings.try_origin = true;
        Self {
            graph,
            lmbs,
            subspace,
            thresholds,
            settings,
        }
    }

    /// The complement of one draw at canonical precision, rescaled by an irrational factor as a
    /// cut solution is, so that `|k1 + k2|` equals [`Self::RESIDUAL`] only before rounding.
    fn canonical_loops(draw: i64) -> LoopMomenta<F<ArbPrec>> {
        let number = F::<ArbPrec>::default();
        let momentum =
            |components: [i64; 3]| ThreeMomentum::from(components.map(|x| number.from_i64(x)));
        let first = momentum([2300 + draw, 2600 - draw, 2400 + 2 * draw]);
        let second = momentum([-2280 - draw, draw - 2570, -2372 - 2 * draw]);
        let rescaling = F(ArbPrec::from_f64_exact_binary(Self::RESIDUAL))
            / (first.clone() + second.clone()).norm();
        LoopMomenta::from_iter([momentum([0; 3]), first * &rescaling, second * &rescaling])
    }

    fn externals<T: FloatLike>(energy: f64) -> ExternalFourMomenta<F<T>> {
        let energy = F(T::from_f64_exact_binary(energy));
        let zero = energy.zero();
        (0..2)
            .map(|_| {
                FourMomentum::from_args(energy.clone(), zero.clone(), zero.clone(), zero.clone())
            })
            .collect()
    }

    fn kinematics(loops: &LoopMomenta<F<ArbPrec>>, shell_energy: f64) -> [OverlapKinematics; 2] {
        [81.0, shell_energy].map(|energy| OverlapKinematics {
            loop_moms: loops.iter().map(ThreeMomentum::to_f64).collect(),
            external_momenta: Self::externals(energy),
            edge_masses: None,
        })
    }

    fn masses<T: FloatLike>(&self) -> EdgeVec<F<T>> {
        self.graph.underlying.new_edgevec(|_, _, _| F::default())
    }

    fn input<'a>(&'a self, kinematics: &'a [OverlapKinematics]) -> OverlapInput<'a> {
        OverlapInput {
            graph: &self.graph,
            settings: &self.settings,
            subspace: &self.subspace,
            threshold_subspaces: None,
            lmbs: &self.lmbs,
            thresholds: &self.thresholds,
            edge_masses: self.masses(),
            surface_kinematics: Some(kinematics),
        }
    }

    fn origin() -> LoopMomenta<F<f64>> {
        (0..3)
            .map(|_| ThreeMomentum::new(F(0.0), F(0.0), F(0.0)))
            .collect()
    }

    /// The single complete overlap group's center.
    fn common_center(&self, kinematics: &[OverlapKinematics]) -> LoopMomenta<F<f64>> {
        let existing = self.thresholds.keys().collect();
        let overlap = find_maximal_overlap(
            &self.input(kinematics),
            &existing,
            &kinematics[0].loop_moms,
            &kinematics[0].external_momenta,
            &Rotation::new(RotationMethod::Identity),
        )
        .unwrap();
        let [group] = overlap.overlap_groups.as_slice() else {
            panic!("both surfaces share one group: {overlap:?}");
        };
        assert_eq!(group.existing_esurfaces.len(), 2);
        group.center.clone()
    }
}

/// In a solve group over several cuts, the origin can lie exactly on another cut's surface. The
/// `f64` rounding of its large cancelling complement shifts the value by several `1e-13` GeV,
/// beyond `8 * epsilon * e_cm`. The origin must not become a center then, because every precision
/// would reject it.
#[test]
fn origin_on_a_surface_is_rejected_however_its_complement_rounds() {
    let fixture = CancellingComplement::new();
    let lmb = &fixture.lmbs[LmbIndex::from(0)];
    let shell = &fixture.thresholds[EsurfaceID(1)];
    let shell_energy = CancellingComplement::RESIDUAL;
    let e_cm = F(CancellingComplement::E_CM);
    let origin = CancellingComplement::origin();
    let existing = fixture.thresholds.keys().collect();
    let mut inward_roundings = 0;
    for draw in 0..200 {
        let mut canonical = CancellingComplement::canonical_loops(draw);
        let canonical_shell = |loops: &_| {
            shell
                .compute_from_momenta::<ArbPrec>(
                    lmb,
                    &fixture.masses(),
                    loops,
                    &CancellingComplement::externals(shell_energy),
                )
                .into_ff64()
                .0
        };
        assert!(canonical_shell(&canonical).abs() < 1e-200, "draw {draw}");

        let kinematics = CancellingComplement::kinematics(&canonical, shell_energy);
        assert!(
            !check_global_center(
                &fixture.input(&kinematics),
                &existing,
                &origin,
                &kinematics[0].loop_moms,
                &kinematics[0].external_momenta,
            ),
            "draw {draw} accepted a boundary point"
        );
        let rounded = shell.compute_from_momenta(
            lmb,
            &fixture.masses(),
            &kinematics[1].loop_moms,
            &kinematics[1].external_momenta,
        );
        if !esurface_value_is_strictly_inside(&rounded, &e_cm) {
            continue;
        }
        // The rounding alone places the origin inside by the margin that ignores the complement.
        inward_roundings += 1;
        assert!(rounded.0 > -1e-11, "draw {draw}: {rounded}");
        let center = fixture.common_center(&kinematics);
        let active = center[LoopIndex(0)];
        assert!(active.norm().0 < 80.0, "draw {draw}: {active}");
        canonical[LoopIndex(0)] = active.map(&|x| F(ArbPrec::from_f64_exact_binary(x.0)));
        let depth = canonical_shell(&canonical);
        assert!(depth < -1.0, "draw {draw} has a center at {depth} GeV");
    }
    assert!(
        inward_roundings > 0,
        "no draw rounds the boundary origin into the surface"
    );
}

#[test]
fn deeply_interior_origin_is_accepted_with_a_large_cancelling_complement() {
    let fixture = CancellingComplement::new();
    for depth in [1.0, 10.0, 80.0] {
        for draw in 0..20 {
            let kinematics = CancellingComplement::kinematics(
                &CancellingComplement::canonical_loops(draw),
                CancellingComplement::RESIDUAL + depth,
            );
            assert_eq!(
                fixture.common_center(&kinematics),
                CancellingComplement::origin(),
                "draw {draw} at depth {depth}"
            );
        }
    }
}

/// The margin of an accepted center can be smaller than the residual tolerance of the threshold
/// root. The solver must still find the root from every center which the overlap tests accept.
#[test]
fn every_accepted_center_opens_the_threshold_root_bracket() {
    let mut fixture = CancellingComplement::new();
    // Powers of two make every depth below exact.
    let e_cm = F(128.0);
    fixture.settings.kinematics.e_cm = e_cm.0;
    let lmb = &fixture.lmbs[LmbIndex::from(0)];
    let surface_id = EsurfaceID(0);
    let surface = &fixture.thresholds[surface_id];
    let masses = fixture.masses();
    let unit = e_cm.epsilon() * e_cm;
    let tolerance = fixture.settings.subtraction.radial_root_residual_tolerance;
    let mut displacement = CancellingComplement::origin();
    displacement[LoopIndex(0)] = ThreeMomentum::new(F(60.0), F(-48.0), F(64.0));

    // The surface is the sphere |k0| = radius. The center lies on the x axis, `depth` inside it.
    // The summed magnitude is about twice the radius, so the margin is 16 or 24 units.
    for (sphere_radius, margin) in [(None, 16), (Some(e_cm / F(4.0)), 24)] {
        let mut accepted_below_tolerance = 0;
        for depth_in_units in 1..=80_i64 {
            let depth = unit * unit.from_i64(depth_in_units);
            let sphere_radius = sphere_radius.unwrap_or(depth);
            let mut center = CancellingComplement::origin();
            center[LoopIndex(0)].px = sphere_radius - depth;
            let kinematics = [(); 2].map(|_| OverlapKinematics {
                loop_moms: CancellingComplement::origin(),
                external_momenta: CancellingComplement::externals(sphere_radius.0),
                edge_masses: None,
            });
            let externals = &kinematics[0].external_momenta;
            let value = surface.compute_from_momenta(lmb, &masses, &center, externals);
            assert_eq!(value, -depth);

            let is_center = check_global_center(
                &fixture.input(&kinematics),
                &ti_vec![surface_id],
                &center,
                &kinematics[0].loop_moms,
                externals,
            );
            // The margin itself depends on how its own product rounds.
            if depth_in_units != margin {
                assert_eq!(is_center, depth_in_units > margin, "{depth_in_units} units");
            }
            // The native recheck of a frozen center has the smaller margin of 8 units.
            let is_inside = esurface_value_is_strictly_inside(&value, &e_cm);
            assert_eq!(is_inside, depth_in_units > 8, "{depth_in_units} units");
            if !is_inside {
                continue;
            }
            accepted_below_tolerance += usize::from(is_center && depth <= unit * F(tolerance));

            let ray = surface.subspace_ray(
                &displacement,
                &center,
                externals,
                &masses,
                &fixture.subspace,
                &fixture.lmbs,
                &fixture.graph,
            );
            let root = RadialRootDiagnostics::default()
                .solve(
                    &RadialRootIdentity::new("shallow center".to_string()),
                    &F(0.0),
                    &F(1.0),
                    |radius| ray.evaluate(radius),
                    &F(tolerance),
                    40,
                    64,
                    &e_cm,
                )
                .unwrap_or_else(|error| panic!("{depth_in_units} units: {error}"));
            assert!(root.solution > F(0.0) && root.derivative_at_solution > F(0.0));
            assert!(root.error_of_function.abs() <= depth);
        }
        assert!(accepted_below_tolerance > 0);
    }
}

/// A threshold with a fixed complement of two loop momenta which are far above `e_cm` and cancel
/// in `k1 + k2`. The roundoff of the routed momentum then exceeds the tolerance in units of `e_cm`
/// at every precision, even when the radial energy `r |f'|` is added to `e_cm`.
#[test]
fn threshold_roots_converge_far_in_the_ultraviolet() {
    fn failures_with_radial_energy<T: FloatLike>(fixture: &CancellingComplement) -> usize {
        let zero = F::<T>::default();
        let f = |value: i64| zero.from_i64(value);
        let e_cm = f(500);
        let tolerance = F::from_f64(fixture.settings.subtraction.radial_root_residual_tolerance);
        let origin = || ThreeMomentum::new(zero.clone(), zero.clone(), zero.clone());
        // The energies are |k0| and |k0 + k1 + k2|, up to the sign of k0.
        let surface = Esurface {
            energies: vec![EdgeIndex::from(2), EdgeIndex::from(5)],
            external_shift: vec![(EdgeIndex::from(0), -1)],
            vertex_set: VertexSet::dummy(),
        };
        let mut failures = 0;
        for draw in 0..400 {
            let boost = ThreeMomentum::new(f(60), f(-41), f(23));
            let large = ThreeMomentum::new(f(1_600_000 + 37 * draw), f(-900_000), f(700_000));
            let half = boost.clone() * (zero.one() / f(2));
            let displacement = LoopMomenta::from_iter([
                ThreeMomentum::new(f(3 + draw % 7), f(5), f(-2)),
                boost.clone() - large.clone(),
                large,
            ]);
            let route = &fixture.lmbs[LmbIndex::from(0)].edge_signatures[EdgeIndex::from(5)];
            // The two energies share the boost, so their sum is smallest halfway.
            let sign = if route.internal[LoopIndex(0)] == route.internal[LoopIndex(1)] {
                -zero.one()
            } else {
                zero.one()
            };
            let center = LoopMomenta::from_iter([half * &sign, origin(), origin()]);
            // The pair has an invariant mass of e_cm.
            let mut externals = CancellingComplement::externals::<T>(0.0);
            externals[ExternalIndex(0)].temporal.value =
                (boost.norm_squared() + &e_cm * &e_cm).sqrt();
            let masses = fixture.masses();
            let ray = surface.subspace_ray(
                &displacement,
                &center,
                &externals,
                &masses,
                &fixture.subspace,
                &fixture.lmbs,
                &fixture.graph,
            );
            let identity = RadialRootIdentity::new("ultraviolet threshold".to_string());
            let solve = |magnitude: &dyn Fn(&F<T>) -> F<T>| {
                RadialRootDiagnostics::default().solve_with_magnitude(
                    &identity,
                    &zero,
                    &f(100),
                    |radius| ray.evaluate(radius),
                    magnitude,
                    &tolerance,
                    40,
                    64,
                    &e_cm,
                )
            };
            let root = solve(&|radius| ray.summed_magnitude(radius))
                .unwrap_or_else(|error| panic!("draw {draw}: {error}"));
            let radial_energy = &root.solution * &root.derivative_at_solution;
            assert!(ray.summed_magnitude(&root.solution) >= radial_energy);
            // The exact radius follows from the invariant mass M of the pair: with k = P/2 + r v,
            // 4 r^2 (E^2 v^2 - (P.v)^2) = E^2 M^2.
            let velocity = displacement[LoopIndex(0)].clone();
            let energy_squared = boost.norm_squared() + &e_cm * &e_cm;
            let longitudinal = boost * &velocity;
            let expected = (&energy_squared * &e_cm * &e_cm
                / (f(4)
                    * (&energy_squared * velocity.norm_squared() - &longitudinal * &longitudinal)))
                .sqrt();
            let relative_error = (&root.solution - &expected).abs() / &expected;
            let roundoff = zero.epsilon() * (&e_cm + ray.summed_magnitude(&root.solution));
            assert!(
                relative_error <= f(2) * &tolerance * roundoff / &radial_energy,
                "draw {draw}: {relative_error}"
            );
            failures += usize::from(solve(&|radius| radius * ray.evaluate(radius).1).is_err());
        }
        failures
    }

    let fixture = CancellingComplement::new();
    assert!(failures_with_radial_energy::<f64>(&fixture) > 0);
    assert!(failures_with_radial_energy::<ArbPrec>(&fixture) > 0);
}

/// Every energy occurrence and shift coefficient adds its full magnitude, without cancellation.
#[test]
fn summed_magnitude_counts_masses_multiplicities_and_shift_coefficients() {
    let fixture = CancellingComplement::new();
    let edge = EdgeIndex::from;
    let loops = [[1.0, -2.0, 3.0], [-10.0, 20.0, 30.0], [100.0, 0.0, -200.0]]
        .map(|[x, y, z]| ThreeMomentum::new(F(x), F(y), F(z)))
        .into_iter()
        .collect();
    let externals = (0..2)
        .map(|_| FourMomentum::from_args(F(-7.0), F(0.5), F(0.0), F(-0.25)))
        .collect();
    let mut masses = fixture.masses();
    masses[edge(5)] = F(4.0);
    let magnitude = |energies: &[usize], external_shift| {
        Esurface {
            energies: energies.iter().copied().map(edge).collect(),
            external_shift,
            vertex_set: VertexSet::dummy(),
        }
        .summed_magnitude(
            &fixture.lmbs[LmbIndex::from(0)],
            &masses,
            &loops,
            &externals,
        )
    };
    // The L1 norms of k0, k1, k2 are 6, 60 and 300. Edge 5 also routes one external, of norm 0.75.
    assert_eq!(magnitude(&[2], vec![]), F(6.0));
    assert_eq!(magnitude(&[5], vec![]), F(370.75));
    assert_eq!(magnitude(&[2, 5, 5], vec![]), F(6.0 + 2.0 * 370.75));
    assert_eq!(magnitude(&[2], vec![(edge(0), -1)]), F(13.0));
    assert_eq!(
        magnitude(&[2], vec![(edge(0), -3), (edge(1), 2)]),
        F(6.0 + 5.0 * 7.0)
    );
}

/// `count` surfaces and one overlap group for each list of the surfaces that its center covers.
fn overlap_covering(count: usize, groups: &[&[usize]]) -> OverlapStructure {
    let mut overlap = OverlapStructure {
        existing_esurfaces: (0..count).map(EsurfaceID::from).collect(),
        overlap_groups: groups
            .iter()
            .map(|covered| OverlapGroup {
                existing_esurfaces: covered
                    .iter()
                    .map(|&id| ExistingEsurfaceId::from(id))
                    .collect(),
                complement: vec![],
                center: LoopMomenta::from_iter([]),
            })
            .collect(),
    };
    overlap.fill_in_complements();
    overlap
}

fn multichanneling_weight<T: FloatLike, X: DamperNumber<T>>(
    overlap: &OverlapStructure,
    values: &TiVec<ExistingEsurfaceId, X>,
    group: usize,
    power: usize,
    one: &X,
) -> X {
    OverlapGroup::multichanneling_weight(&overlap.overlap_groups, group, values, power, one)
}

fn assert_close(actual: F<f64>, expected: F<f64>, tolerance: f64) {
    assert!(
        (actual - expected).abs().0 <= tolerance * (1.0 + expected.abs().0),
        "actual={actual}, expected={expected}"
    );
}

#[test]
fn multichanneling_weights_are_independent_of_the_energy_unit() {
    // The complements hold one, two and two surfaces.
    let overlap = overlap_covering(3, &[&[0, 1], &[2], &[1]]);
    let shape = HyperDual::new(mixed_derivative_shape(&[2, 1]));
    let values = [120.0, -35.0, 80.0].map(F);
    let dual = |index: usize, unit: f64| {
        let mut value = new_constant(&shape, &values[index]);
        for (slot, coefficient) in value.values.iter_mut().enumerate().skip(1) {
            *coefficient = F(7.0 * index as f64 - 3.0 * slot as f64 + 2.0);
        }
        value * F(unit)
    };
    for power in 0..=5 {
        for group in 0..3 {
            let scalar_weight = |unit: f64| {
                multichanneling_weight(
                    &overlap,
                    &values.iter().map(|&value| value * F(unit)).collect(),
                    group,
                    power,
                    &F(1.0),
                )
            };
            let dual_weight = |unit: f64| {
                multichanneling_weight(
                    &overlap,
                    &(0..3).map(|index| dual(index, unit)).collect(),
                    group,
                    power,
                    &new_constant(&shape, &F(1.0)),
                )
            };
            let reference = dual_weight(1.0);
            assert_close(reference.values[0], scalar_weight(1.0), 1.0e-13);
            for unit in [1.0e-6, 1.0e3] {
                assert_close(scalar_weight(unit), scalar_weight(1.0), 1.0e-13);
                for (actual, expected) in dual_weight(unit).values.iter().zip(&reference.values) {
                    assert_close(*actual, *expected, 1.0e-12);
                }
            }
        }
    }
}

#[test]
fn multichanneling_weights_match_their_definition_for_every_power() {
    let overlap = overlap_covering(3, &[&[0, 1], &[2]]);
    let values = [120.0, -35.0, 80.0];
    let root_mean_square = (values.iter().map(|value| value * value).sum::<f64>() / 3.0).sqrt();
    let weight = |values: [f64; 3], group, power| {
        multichanneling_weight(
            &overlap,
            &values.map(F).to_vec().into(),
            group,
            power,
            &F(1.0),
        )
    };
    for power in 0..=5 {
        let [a, b, c] = values.map(|value| (value / root_mean_square).powi(power as i32));
        assert_close(weight(values, 0, power), F(c / (c + a * b)), 1.0e-13);
        assert_close(weight(values, 1, power), F(a * b / (c + a * b)), 1.0e-13);

        // The derivatives along a direction in the space of the values.
        let shape = HyperDual::new(simple_n_deriv_shape(1));
        let velocities = [3.0, -2.0, 5.0];
        let dual_values = values
            .iter()
            .zip(velocities)
            .map(|(&value, velocity)| {
                new_constant(&shape, &F(value)) + shape.variable(0, F(0.0)) * F(velocity)
            })
            .collect();
        let dual = multichanneling_weight(
            &overlap,
            &dual_values,
            0,
            power,
            &new_constant(&shape, &F(1.0)),
        );
        let step = 1.0e-3;
        let [plus, minus] = [step, -step].map(|step| {
            let displaced = [0, 1, 2].map(|index| values[index] + step * velocities[index]);
            weight(displaced, 0, power)
        });
        assert_close(dual.values[1], (plus - minus) / F(2.0 * step), 1.0e-8);
    }
}

#[test]
fn a_center_with_fewer_omitted_surfaces_does_not_dominate() {
    // The first center omits one surface, the second one two.
    let overlap = overlap_covering(3, &[&[0, 1], &[2]]);
    let weight = |values: [f64; 3], group| {
        multichanneling_weight(&overlap, &values.map(F).to_vec().into(), group, 2, &F(1.0))
    };
    // Powers of values in GeV would give the second center the weight 0.9999.
    for group in 0..2 {
        assert_close(weight([100.0; 3], group), F(0.5), 1.0e-13);
    }
    // They would also leave it the weight 0.99 at a tenth of the scale from a pole that it omits.
    assert!(weight([10.0, 100.0, 100.0], 1) < F(0.02));
    assert!(weight([100.0, 100.0, 10.0], 0) < F(0.02));
}

#[test]
fn degenerate_multichanneling_weights_keep_the_plain_powers() {
    let shape = HyperDual::new(simple_n_deriv_shape(2));
    let one = new_constant(&shape, &F(1.0));
    // Every value vanishes, but none of the derivatives does.
    let vanishing: TiVec<ExistingEsurfaceId, _> = (0..2)
        .map(|index| shape.variable(0, F(0.0)) * F(3.0 + index as f64))
        .collect();
    let zeros: TiVec<ExistingEsurfaceId, _> = vec![F(0.0); 2].into();

    // A single center covers everything.
    let single = overlap_covering(2, &[&[0, 1]]);
    // A center without a complement next to one that omits a surface.
    let nested = overlap_covering(2, &[&[0, 1], &[0]]);
    let disjoint = overlap_covering(2, &[&[0], &[1]]);
    for power in 1..=4 {
        for overlap in [&single, &nested] {
            assert_eq!(
                multichanneling_weight(overlap, &zeros, 0, power, &F(1.0)),
                F(1.0)
            );
        }
        assert_eq!(
            multichanneling_weight(&nested, &zeros, 1, power, &F(1.0)),
            F(0.0)
        );
        assert_eq!(
            multichanneling_weight(&single, &vanishing, 0, power, &one).values,
            one.values
        );
        // The plain powers of the nested pair are 1 and (4 t)^power.
        let plain = (0..power).fold(one.clone(), |product, _| {
            product * &vanishing[ExistingEsurfaceId::from(1)]
        });
        assert_eq!(
            multichanneling_weight(&nested, &vanishing, 1, power, &one).values,
            (plain.clone() / (one.clone() + &plain)).values
        );
        // The weights of two disjoint surfaces that vanish together remain undefined.
        assert!(multichanneling_weight(&disjoint, &zeros, 0, power, &F(1.0)).is_nan());
    }
    // The zeroth power never looks at the values.
    for group in 0..2 {
        assert_eq!(
            multichanneling_weight(&disjoint, &zeros, group, 0, &F(1.0)),
            F(0.5)
        );
        let half = new_constant(&shape, &F(0.5));
        for values in [
            &vanishing,
            &(0..2).map(|_| new_constant(&shape, &F(0.0))).collect(),
        ] {
            assert_eq!(
                multichanneling_weight(&disjoint, values, group, 0, &one).values,
                half.values
            );
        }
    }
    let empty = overlap_covering(0, &[&[]]);
    assert_eq!(
        multichanneling_weight(&empty, &TiVec::new(), 0, 2, &F(1.0)),
        F(1.0)
    );
}

/// Neither the squares and products of the values nor their mean leave the exponent range, in any
/// precision and at any derivative order.
#[test]
fn multichanneling_weights_resolve_extreme_values() {
    /// The values `coefficient · 2^exponent · (1 + rate t)`, the surfaces which each group covers,
    /// the power and the weights of all groups at `t = 0`.
    struct Case {
        values: &'static [(f64, i32, f64)],
        covered: &'static [&'static [usize]],
        power: usize,
        weights: &'static [f64],
    }
    const COMPLEMENT_1_AND_2: &[&[usize]] = &[&[0, 2], &[0, 1]];
    let equal = |values, power| Case {
        values,
        covered: COMPLEMENT_1_AND_2,
        power,
        weights: &[0.5, 0.5],
    };
    let cases = [
        // The sum of squares overflows.
        equal(&[(0.0, 0, 0.0), (1.0, 520, 0.4), (1.0, 520, -0.3)], 2),
        // The squares underflow.
        equal(&[(0.0, 0, 0.0), (1.0, -540, 0.4), (1.0, -540, -0.3)], 2),
        // The mean is subnormal, and its reciprocal overflows.
        equal(&[(0.0, 0, 0.0), (1.0, -515, 0.4), (1.0, -515, -0.3)], 2),
        // The fourth powers overflow.
        equal(&[(0.0, 0, 0.0), (1.0, 300, 0.4), (1.0, 300, -0.3)], 4),
        // The sum of squares is the smallest positive number, and the mean rounds to zero.
        Case {
            values: &[(0.0, 0, 0.0), (0.0, 0, 0.0), (1.0, -537, 0.4)],
            covered: COMPLEMENT_1_AND_2,
            power: 2,
            weights: &[0.0, 1.0],
        },
        // Every product underflows relative to the mean.
        Case {
            values: &[
                (0.0, 0, 0.0),
                (1.0, 0, 0.7),
                (1.0, -300, 0.4),
                (1.0, -299, -0.3),
            ],
            covered: &[&[0, 1, 3], &[0, 1, 2]],
            power: 4,
            weights: &[1.0 / 17.0, 16.0 / 17.0],
        },
        // A high power of moderate values.
        equal(&[(3.0, 0, 0.1), (1.0, 40, 0.4), (1.0, 40, -0.3)], 60),
    ];
    fn check<T: FloatLike>(case: &Case) {
        let overlap = overlap_covering(case.values.len(), case.covered);
        let unit = F::<T>::from_f64(1.0);
        let float = |value: f64| F(T::from_f64_exact_binary(value));
        let scale = |&(coefficient, exponent, _): &(f64, i32, f64)| {
            float(coefficient * 2.0_f64.powi(exponent))
        };
        let scalars = case.values.iter().map(scale).collect();
        for (group, &expected) in case.weights.iter().enumerate() {
            let weight = multichanneling_weight(&overlap, &scalars, group, case.power, &unit);
            assert_close(weight.into_ff64(), F(expected), 1.0e-14);
        }
        for shape in [simple_n_deriv_shape(3), mixed_derivative_shape(&[2, 1])] {
            let shape = HyperDual::new(shape);
            let one = new_constant(&shape, &unit);
            let t = shape.variable(0, unit.zero());
            let growth = |&(_, _, rate): &(f64, i32, f64)| one.clone() + t.clone() * &float(rate);
            let values = case
                .values
                .iter()
                .map(|value| growth(value) * &scale(value))
                .collect();
            // Both groups omit a single surface here, so the weights are 1/(1 + ρ^±power) for the
            // ratio ρ of these surfaces, whose growths carry the entire derivative.
            let [first, second] = [1, 0].map(|group: usize| {
                let covered = case.covered[group];
                let other = case.covered[1 - group];
                &case.values[*covered.iter().find(|id| !other.contains(id)).unwrap()]
            });
            let power = |value: HyperDual<F<T>>| {
                (0..case.power).fold(one.clone(), |product, _| product * &value)
            };
            let products = [
                power(growth(first)) * &F::<T>::from_f64(case.weights[0]),
                power(growth(second)) * &F::<T>::from_f64(case.weights[1]),
            ];
            let sum = products[0].clone() + &products[1];
            for (group, product) in products.into_iter().enumerate() {
                let weight = multichanneling_weight(&overlap, &values, group, case.power, &one);
                let expected = product / &sum;
                for (actual, expected) in weight.values.iter().zip(&expected.values) {
                    assert_close(actual.into_ff64(), expected.into_ff64(), 1.0e-12);
                }
            }
        }
    }
    for case in &cases {
        check::<f64>(case);
        check::<f128>(case);
        check::<ArbPrec>(case);
    }
}

/// Complements of different sizes also take powers of the mean, which stay in range too.
#[test]
fn unequal_complements_resolve_extreme_values() {
    fn check<T: FloatLike>() {
        // The complements hold one and two surfaces.
        let overlap = overlap_covering(3, &[&[0, 1], &[2]]);
        let shape = HyperDual::new(simple_n_deriv_shape(3));
        let unit = F::<T>::from_f64(1.0);
        let one = new_constant(&shape, &unit);
        for power in 1..=5 {
            for group in 0..2 {
                let weight = |exponent: i32| {
                    let scale = F(T::from_f64_exact_binary(2.0_f64.powi(exponent)));
                    let values = [(1.5, 0.4), (-0.75, 0.3), (2.0, -0.2)]
                        .map(|(value, rate)| {
                            shape.variable(0, unit.zero()) * &F::<T>::from_f64(rate)
                                + &F::<T>::from_f64(value)
                        })
                        .into_iter()
                        .map(|value| value * &scale)
                        .collect();
                    multichanneling_weight(&overlap, &values, group, power, &one)
                };
                let reference = weight(0);
                assert!(reference.values[0].into_ff64().0.is_finite());
                for exponent in [-1000, -515, 300, 1000] {
                    for (actual, expected) in weight(exponent).values.iter().zip(&reference.values)
                    {
                        assert_close(actual.into_ff64(), expected.into_ff64(), 1.0e-13);
                    }
                }
            }
        }
    }
    check::<f64>();
    check::<f128>();
    check::<ArbPrec>();
}
