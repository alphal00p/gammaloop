use super::*;
use crate::cff::VertexSet;
use crate::cff::esurface::{Esurface, esurface_value_is_strictly_inside};
use crate::dot;
use crate::initialisation::test_initialise;
use crate::momentum::sample::ExternalIndex;
use crate::momentum::{FourMomentum, Rotatable, RotationMethod};
use crate::utils::hyperdual_utils::{mixed_derivative_shape, new_constant, simple_n_deriv_shape};
use crate::utils::newton_solver::{RadialRootDiagnostics, RadialRootIdentity};
use crate::utils::{ArbPrec, SamplingFloat, f128};
use linnet::half_edge::involution::EdgeIndex;
use symbolica::domains::dual::HyperDual;
use symbolica::domains::float::Numeric;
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
    for power in [0, 2, 4, 6] {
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
fn multichanneling_weights_match_their_definition_for_every_even_power() {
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
    for power in [0, 2, 4, 6] {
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
    for power in [2, 4] {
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
        for power in [2, 4, 6] {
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

/// The coefficients of the weights of the groups which omit the second and the third of three
/// `values`, for the fourth power that raised thresholds take.
fn disjoint_pair_weights<T: FloatLike>(
    shape: &HyperDual<F<f64>>,
    values: &[Vec<f64>; 3],
) -> [Vec<F<T>>; 2] {
    let float = |value: &f64| F(T::from_f64_exact_binary(*value));
    let like = HyperDual::<F<T>>::new(shape.monomials().into_iter().map(<[_]>::to_vec).collect());
    let values = values
        .iter()
        .map(|coefficients| {
            let mut value = like.clone();
            value.values = coefficients.iter().map(float).collect();
            value
        })
        .collect();
    let overlap = overlap_covering(3, &[&[0, 2], &[0, 1]]);
    let one = new_constant(&like, &float(&1.0));
    [0, 1].map(|group| multichanneling_weight(&overlap, &values, group, 4, &one).values)
}

/// A product far below the other one in the denominator still decides derivatives of order one.
/// Along the values `[0, x, 2^-150]` with `x = 2^-120 + t`, the weights are `1/(1 + ρ)` and
/// `ρ/(1 + ρ)` for `ρ = (2^-150/x)^4 = 2^-120 (1 - 4·2^120 t + 10·2^240 t² - …)`. A denominator
/// rounded to `x^4` leaves the first weight without derivatives.
#[test]
fn multichanneling_weights_keep_small_products_in_every_derivative() {
    let pow2 = |exponent: i32| 2.0_f64.powi(exponent);
    fn check<T: FloatLike>(values: &[Vec<f64>; 3], expected: &[f64; 3]) {
        let shape = HyperDual::new(simple_n_deriv_shape(2));
        let [first, second] = disjoint_pair_weights::<T>(&shape, values);
        for (order, &expected) in expected.iter().enumerate() {
            let sum = first[order].clone() + &second[order];
            let unit = if order == 0 { 1.0 } else { 0.0 };
            assert_eq!(sum.into_ff64(), F(unit), "order {order}");
            let first = first[order].into_ff64().0;
            assert!(
                (first / expected - 1.0).abs() < 1.0e-15,
                "order {order}: {first} instead of {expected}"
            );
        }
        let ratio = second[0].into_ff64().0;
        assert!((ratio / 2.0_f64.powi(-120) - 1.0).abs() < 1.0e-15);
    }
    let values = [
        vec![0.0; 3],
        vec![pow2(-120), 1.0, 0.0],
        vec![pow2(-150), 0.0, 0.0],
    ];
    let expected = [1.0, 4.0, -10.0 * pow2(120)];
    check::<f64>(&values, &expected);
    check::<f128>(&values, &expected);
    check::<ArbPrec>(&values, &expected);
}

/// Surfaces of a constant ratio leave constant weights, whatever the scale of their derivatives
/// and in several variables. The values `[0, x, c x]` with `x = 2^-540 + t + …` and `c = 2^-13`
/// have the weights `1/(1 + c^4)` and `c^4/(1 + c^4)`, where the derivatives of a rounded
/// denominator leave the binary64 range at the second order.
#[test]
fn multichanneling_weights_of_proportional_surfaces_are_constant() {
    fn check<T: FloatLike>(shape: &HyperDual<F<f64>>, coefficients: &[f64], ratio: f64) {
        let values = [
            vec![0.0; coefficients.len()],
            coefficients.to_vec(),
            coefficients.iter().map(|x| ratio * x).collect(),
        ];
        let weights = disjoint_pair_weights::<T>(shape, &values);
        let power = ratio.powi(4);
        for (weight, expected) in weights
            .iter()
            .zip([1.0 / (1.0 + power), power / (1.0 + power)])
        {
            assert_close(weight[0].into_ff64(), F(expected), 1.0e-15);
            for derivative in &weight[1..] {
                assert_eq!(*derivative, derivative.zero());
            }
        }
    }
    let one_variable = HyperDual::new(simple_n_deriv_shape(3));
    let two_variables = HyperDual::new(mixed_derivative_shape(&[2, 2]));
    // Every `ratio * x` below is exact.
    for ratio in [2.0_f64.powi(-13), 3.0, -0.75] {
        for shape in [&one_variable, &two_variables] {
            let coefficients = (0..shape.values.len())
                .map(|slot| match slot {
                    0 => 2.0_f64.powi(-540),
                    1 => 1.0,
                    _ => slot as f64 - 3.5,
                })
                .collect_vec();
            check::<f64>(shape, &coefficients, ratio);
            check::<f128>(shape, &coefficients, ratio);
            check::<ArbPrec>(shape, &coefficients, ratio);
        }
    }
}

/// The weights of all groups for the Taylor `coefficients` of the values, in the variables of
/// `shape`.
fn weights_of<T: FloatLike>(
    overlap: &OverlapStructure,
    shape: Vec<Vec<usize>>,
    coefficients: &[Vec<F<T>>],
    power: usize,
) -> Vec<Vec<F<T>>> {
    let like = HyperDual::<F<T>>::new(shape);
    let values = coefficients
        .iter()
        .map(|coefficients| {
            let mut value = like.clone();
            value.values.clone_from_slice(coefficients);
            value
        })
        .collect();
    let one = new_constant(&like, &F(T::from_f64_exact_binary(1.0)));
    (0..overlap.overlap_groups.len())
        .map(|group| multichanneling_weight(overlap, &values, group, power, &one).values)
        .collect()
}

/// `value` in the precision `T`, without the decimal rounding of [`F::from_f64`].
fn native<T: FloatLike>(value: f64) -> F<T> {
    F(T::from_f64_exact_binary(value))
}

/// Coefficients of moderate size with digits of their own, for the constant exponents `scales` of
/// the surfaces.
fn mixed_coefficients(slots: usize, scales: &[i32], seed: usize) -> Vec<Vec<f64>> {
    scales
        .iter()
        .enumerate()
        .map(|(surface, &scale)| {
            (0..slots)
                .map(|slot| {
                    let digits = 0.7 + ((5 * surface + 3 * slot + seed) % 7) as f64 / 3.0;
                    let sign = if (surface + slot) % 3 == 1 { -1.0 } else { 1.0 };
                    let exponent = if slot == 0 { scale } else { 0 };
                    sign * digits * 2.0_f64.powi(exponent)
                })
                .collect_vec()
        })
        .collect_vec()
}

/// Every coefficient of every weight has the accuracy of the precision at hand, whatever cancels
/// in it, and the weights add up to one at every order: for three groups with one, two and two
/// omitted surfaces, in two variables, at surface values and derivatives of very different scales.
/// The exact weights round once, also in binary64, where the certified ones take the ordinary
/// points.
#[test]
fn multichanneling_weights_add_up_to_one_at_every_order() {
    let shape = || mixed_derivative_shape(&[2, 1]);
    let overlap = overlap_covering(3, &[&[0, 1], &[2], &[1]]);
    let check = |weights: &[Vec<f64>], reference: &[Vec<f64>], tolerance: f64| {
        for slot in 0..reference[0].len() {
            let largest = weights
                .iter()
                .map(|weight| weight[slot].abs())
                .fold(0.0, f64::max);
            assert!(largest.is_finite());
            let start = if slot == 0 { -1.0 } else { 0.0 };
            let residual = weights.iter().fold(start, |sum, weight| sum + weight[slot]);
            assert!(
                residual.abs() <= tolerance * largest,
                "slot {slot}: {residual} beside {largest}"
            );
            for (actual, reference) in weights.iter().zip(reference) {
                let [actual, reference] = [actual[slot], reference[slot]];
                assert!(
                    (actual - reference).abs() <= tolerance * reference.abs(),
                    "slot {slot}: {actual} instead of {reference}"
                );
            }
        }
    };
    fn rounded<T: FloatLike>(weights: Vec<Vec<F<T>>>) -> Vec<Vec<f64>> {
        weights
            .into_iter()
            .map(|weight| weight.iter().map(|value| value.into_ff64().0).collect())
            .collect()
    }
    fn lift<T: FloatLike>(coefficients: &[Vec<f64>]) -> Vec<Vec<F<T>>> {
        coefficients
            .iter()
            .map(|values| values.iter().map(|&value| native(value)).collect())
            .collect()
    }
    for scales in [[0, 0, 0], [-40, 0, 30], [-120, -150, 0], [10, -300, -290]] {
        let coefficients = mixed_coefficients(shape().len(), &scales, 0);
        for power in [0, 2, 4, 6] {
            let reference = rounded(weights_of::<ArbPrec>(
                &overlap,
                shape(),
                &lift(&coefficients),
                power,
            ));
            check(&reference, &reference, 1.0e-15);
            let quad = weights_of::<f128>(&overlap, shape(), &lift(&coefficients), power);
            check(&rounded(quad), &reference, 1.0e-15);
            let double = weights_of::<f64>(&overlap, shape(), &lift(&coefficients), power);
            check(&rounded(double), &reference, 1.2e-13);

            if power > 0 {
                let like = HyperDual::<F<f64>>::new(shape());
                let taylor = TaylorShape::new(&like);
                let values = lift::<f64>(&coefficients)
                    .into_iter()
                    .map(|values| HyperDual::from_values(shape(), values))
                    .collect();
                let exact = (0..3)
                    .map(|group| {
                        OverlapGroup::exact_weight(
                            &overlap.overlap_groups,
                            group,
                            &values,
                            power,
                            &taylor,
                        )
                        .unwrap()
                    })
                    .collect_vec();
                // Correct rounding makes binary64 the rounded reference, up to its own rounding.
                check(&rounded(exact), &reference, 6.0e-16);
            }
        }
    }
}

/// Binary64 arithmetic certifies the weights of ordinary points, scalar ones and those with
/// derivatives, but not the constant weights of proportional surfaces.
#[test]
fn ordinary_multichanneling_weights_are_certified() {
    let overlaps = [
        overlap_covering(3, &[&[0, 1], &[0, 2]]),
        overlap_covering(3, &[&[0, 1], &[2], &[1]]),
        overlap_covering(5, &[&[0, 1], &[2, 3, 4], &[1, 2]]),
    ];
    for (order, share) in [(0, 1.0), (1, 0.9), (2, 0.9), (3, 0.8)] {
        let like = HyperDual::<F<f64>>::new(simple_n_deriv_shape(order));
        let shape = TaylorShape::new(&like);
        let mut certified = 0;
        let mut total = 0;
        for overlap in &overlaps {
            for seed in 0..7 {
                let scales = [6, 9, 7, 5, 8];
                let values: TiVec<ExistingEsurfaceId, _> = mixed_coefficients(
                    like.values.len(),
                    &scales[..overlap.existing_esurfaces.len()],
                    seed,
                )
                .into_iter()
                .map(|values| {
                    let mut value = like.clone();
                    value.values = values.into_iter().map(F).collect();
                    value
                })
                .collect();
                for group in 0..overlap.overlap_groups.len() {
                    for power in [2, 4] {
                        let groups = &overlap.overlap_groups;
                        let exact =
                            OverlapGroup::exact_weight(groups, group, &values, power, &shape)
                                .unwrap();
                        let fast =
                            OverlapGroup::certified_weight(groups, group, &values, power, &shape);
                        total += 1;
                        let Some(fast) = fast else { continue };
                        certified += 1;
                        for (fast, exact) in fast.iter().zip(&exact) {
                            assert!((fast - exact.0).abs() <= 1.2e-13 * exact.0.abs());
                        }
                    }
                }
            }
        }
        assert!(
            f64::from(certified) >= share * f64::from(total),
            "order {order}: {certified} of {total}"
        );
    }
    let like = HyperDual::<F<f64>>::new(simple_n_deriv_shape(1));
    let proportional = [[0.0, 0.0], [1.0, 1.0], [3.0, 3.0]]
        .map(|values| HyperDual::from_values(simple_n_deriv_shape(1), values.map(F).to_vec()))
        .to_vec()
        .into();
    let weight = OverlapGroup::certified_weight(
        &overlaps[0].overlap_groups,
        0,
        &proportional,
        4,
        &TaylorShape::new(&like),
    );
    assert!(weight.is_none());
}

/// Each coefficient rounds once from its exact value, at both ends of the binary64 range:
/// - along `x = 2^-1024 + 50133480.74999999 t` beside `y = 119·2^-1024`, the derivative of
///   `x⁴/(x⁴ + y⁴)` is the largest number but one, where a separately rounded numerator and
///   denominator leave an infinite quotient;
/// - at `x = 131836323·2^-538` and `y = 93222358`, the weight `x²/(x² + y²)` lies slightly above
///   `2^-1075`, the tie between zero and the smallest subnormal number.
#[test]
fn multichanneling_weights_round_once_at_the_ends_of_the_exponent_range() {
    fn check<T: FloatLike>() {
        let overlap = overlap_covering(3, &[&[0, 2], &[0, 1]]);
        let unit = 2.0_f64.powi(-1023) / 2.0;
        let values = [[0.0, 0.0], [unit, 50133480.74999999], [119.0 * unit, 0.0]]
            .map(|values| values.map(native::<T>).to_vec());
        let [first, second] = &weights_of(&overlap, simple_n_deriv_shape(1), &values, 4)[..] else {
            panic!("there are two groups");
        };
        assert_eq!(first[1].into_ff64().0, 1.7976931348623155e308);
        assert_eq!(second[1].into_ff64().0, -1.7976931348623155e308);

        let values = [0.0, 131836323.0 * 2.0_f64.powi(-538), 93222358.0]
            .map(native::<T>)
            .to_vec()
            .into();
        let weight = multichanneling_weight(&overlap, &values, 0, 2, &native(1.0));
        assert_eq!(weight.into_ff64().0, f64::from_bits(1));
    }
    check::<f64>();
    check::<f128>();
}

/// The common scale of the surfaces drops out, and the gaps between them cost nothing, also beyond
/// every binary64 exponent: surfaces `K` of `2^(±(2^20 + 1))` share equally, and those of
/// `2^(±2^20)` give everything to one center, even in the power 2048, whose products lie `2^32`
/// binary orders apart, and with a denominator that a derivative order of 60 could raise to the
/// power 61.
#[test]
fn multichanneling_weights_hold_at_any_exponent() {
    fn far<T: FloatLike>(step: f64) -> F<T> {
        (0..20).fold(native(step), |power: F<T>, _| power.clone() * &power)
    }
    fn check<T: FloatLike>() {
        let one = native::<T>(1.0);
        let equal = overlap_covering(3, &[&[0, 2], &[0, 1]]);
        let unequal = overlap_covering(3, &[&[0, 1], &[2]]);
        for step in [2.0, 0.5] {
            let scale = far::<T>(step) * native(step);
            for power in [2, 4] {
                let values = vec![one.zero(), scale.clone(), scale.clone()].into();
                for group in 0..2 {
                    assert_eq!(
                        multichanneling_weight(&equal, &values, group, power, &one),
                        native(0.5)
                    );
                }
                let moderate = [[3.0, 1.0], [-2.0, 0.5], [1.5, 2.0]]
                    .map(|values| values.map(native::<T>).to_vec());
                let scaled = moderate
                    .clone()
                    .map(|values| values.into_iter().map(|value| value * &scale).collect_vec());
                let shape = || simple_n_deriv_shape(1);
                assert_eq!(
                    weights_of(&unequal, shape(), &moderate, power),
                    weights_of(&unequal, shape(), &scaled, power)
                );
            }
        }
        for power in [4, 2048] {
            for order in [0, 1, 60] {
                let values = [one.zero(), far(2.0), far(0.5)].map(|value| {
                    let mut coefficients = vec![one.zero(); order + 1];
                    coefficients[0] = value;
                    coefficients
                });
                for overlap in [&equal, &unequal] {
                    let weights = weights_of(overlap, simple_n_deriv_shape(order), &values, power);
                    // The second center omits the smallest or the vanishing surface.
                    for (weight, expected) in weights.iter().zip([1.0, 0.0]) {
                        assert!((weight[0].clone() - native::<T>(expected)).into_ff64().0 == 0.0);
                        assert!(weight[1..].iter().all(|value| *value == one.zero()));
                    }
                }
            }
        }
    }
    check::<SamplingFloat>();
    check::<ArbPrec>();
}

/// Powers whose exact value would take more memory than there is leave the correctly rounded
/// weights, from an enclosure of their leading bits:
/// - at the values `[0, 1, 2^4096, 2^4194304]` in the power 2048, the mean enters as `S^1024` with
///   `S = 1 + 2^8192 + 2^8388608`, more than half a million limbs;
/// - at `[1 + t, a, b, 2ab]` with `a = 2^-4096` and `b = 2^-4194304`, the ratio of the products is
///   `S^1024` with `S = (1 + t)² + a² + b² + (2ab)²`, next to one, so the weights are `1/2 ∓ 512 t`
///   up to terms of order `2^-8180`;
/// - in the power `2^34`, `(1 + 2^-34)^(2^34)` takes `2^39` bits.
///
/// A common factor `1 + t` of all surfaces leaves exactly vanishing derivatives, whose cancellation
/// no enclosure resolves. The weights are then undefined.
#[test]
fn multichanneling_weights_of_huge_powers_take_little_memory() {
    fn check<T: FloatLike>() {
        let float = |exponent: i32| native::<T>(2.0).pow(exponent.unsigned_abs().into());
        let power = |exponent: i32| {
            if exponent < 0 {
                native::<T>(1.0) / float(exponent)
            } else {
                float(exponent)
            }
        };
        let zero = native::<T>(0.0);
        let one = native::<T>(1.0);
        let overlap = overlap_covering(4, &[&[0, 1, 2], &[0, 3]]);
        let values = [zero.clone(), one.clone(), power(4096), power(4_194_304)];
        let scalars = values.to_vec().into();
        for (group, expected) in [1.0, 0.0].into_iter().enumerate() {
            let weight = multichanneling_weight(&overlap, &scalars, group, 2048, &one);
            assert_eq!(weight, native(expected));
        }
        let proportional = values.map(|value| vec![value.clone(), value]);
        for weight in weights_of(&overlap, simple_n_deriv_shape(1), &proportional, 2048) {
            assert!(weight.iter().all(|value| value.is_nan()));
        }

        let overlap = overlap_covering(4, &[&[0, 3], &[0, 1, 2]]);
        let product = power(1 - 4096 - 4_194_304);
        let values = [one.clone(), power(-4096), power(-4_194_304), product];
        let along = |slopes: [F<T>; 4]| {
            let coefficients = values.clone().into_iter().zip(slopes);
            let coefficients = coefficients.map(|(value, slope)| vec![value, slope]);
            weights_of(
                &overlap,
                simple_n_deriv_shape(1),
                &coefficients.collect_vec(),
                2048,
            )
        };
        let slopes = [one.clone(), zero.clone(), zero.clone(), zero];
        let expected = [[0.5, -512.0], [0.5, 512.0]].map(|weight| weight.map(native::<T>).to_vec());
        assert_eq!(along(slopes), expected);
    }
    check::<SamplingFloat>();
    check::<ArbPrec>();

    fn check_long<T: FloatLike>() {
        let overlap = overlap_covering(2, &[&[1], &[0]]);
        let step = 2.0_f64.powi(-34);
        let ratio = (step.ln_1p() / step).exp();
        let weights = |slopes: [f64; 2]| {
            let values = [[1.0 + step, slopes[0]], [1.0, slopes[1]]];
            let values = values.map(|values| values.map(native::<T>).to_vec());
            weights_of(&overlap, simple_n_deriv_shape(1), &values, 1 << 34)
        };
        // The logarithm of the ratio of the products has the slope `-2^34 step = -1`.
        let slope = -ratio / (1.0 + ratio).powi(2);
        let expected = [
            [ratio / (1.0 + ratio), slope],
            [1.0 / (1.0 + ratio), -slope],
        ];
        for (weight, expected) in weights([0.0, step]).iter().zip(expected) {
            for (actual, expected) in weight.iter().zip(expected) {
                assert_close(actual.into_ff64(), F(expected), 1.0e-15);
            }
        }
        for weight in weights([1.0 + step, 1.0]) {
            assert!(weight.iter().all(|value| value.is_nan()));
        }
    }
    check_long::<f64>();
    check_long::<f128>();
    check_long::<ArbPrec>();
}

/// The derivatives of a weight next to one are those of its small remainder, whose digits survive
/// where the product of the group itself takes more bits than its enclosure, and which keeps its
/// sign where it rounds to zero:
/// - along `a = 3(1 + 2^s t)` beside `1`, the slope `p 2^s 3^p/(3^p + 1)²` has order one for
///   `p = 2^20, s = 1661933` and for `p = 658990, s = 1044455`;
/// - in the power 2, for the complements `{A}` and `{B_0, …, B_5}` with `A = 1 + 2^76439533 t` and
///   `B_i = 2^(-4096·6^i)` beside a vanishing surface, the slope is 3/4 up to terms of order
///   `2^-8000`, although the mean enters in the fifth power of a sum of far summands;
/// - along `a = 3(1 - t)` beside `1` in the power 65536, the slope is negative and far below the
///   binary64 range.
#[test]
fn dominant_multichanneling_weights_keep_small_derivatives() {
    let power_of_two = |exponent: i32| {
        let power = native::<ArbPrec>(2.0).pow(exponent.unsigned_abs().into());
        if exponent < 0 {
            native::<ArbPrec>(1.0) / power
        } else {
            power
        }
    };
    let pair = overlap_covering(2, &[&[1], &[0]]);
    let one = native::<ArbPrec>(1.0);
    let zero = native::<ArbPrec>(0.0);
    let three = native::<ArbPrec>(3.0);
    for (power, shift, approximate) in [
        (1_u32 << 20, 1_661_933, 0.6420883878428455),
        (658_990, 1_044_455, 0.927582053466057),
    ] {
        let values = [
            vec![three.clone(), three.clone() * power_of_two(shift)],
            vec![one.clone(), zero.clone()],
        ];
        let weights = weights_of(&pair, simple_n_deriv_shape(1), &values, power as usize);
        // `3^-p`, up to `9^-p` of it beyond every precision here.
        let slope =
            native::<ArbPrec>(f64::from(power)) * power_of_two(shift) / three.pow(u64::from(power));
        assert_close(slope.into_ff64(), F(approximate), 1.0e-14);
        assert_eq!(weights[0][0], one);
        for (weight, expected) in weights.iter().zip([slope.clone(), -slope]) {
            let error = (weight[1].clone() - &expected) / &expected;
            assert!(error.abs() < native(1.0e-290));
        }
    }

    let overlap = overlap_covering(8, &[&[0, 2, 3, 4, 5, 6, 7], &[0, 1]]);
    let mut values = vec![
        vec![zero.clone(), zero.clone()],
        vec![one.clone(), power_of_two(76_439_533)],
    ];
    values.extend((0..6).map(|i| vec![power_of_two(-4096 * 6_i32.pow(i)), zero.clone()]));
    let weights = weights_of(&overlap, simple_n_deriv_shape(1), &values, 2);
    assert_eq!(weights[0], [one, native(0.75)]);
    assert_eq!(weights[1][1], native(-0.75));

    fn check_sign<T: FloatLike>(pair: &OverlapStructure) {
        let values = [[3.0, -3.0], [1.0, 0.0]].map(|values| values.map(native::<T>).to_vec());
        let weights = weights_of(pair, simple_n_deriv_shape(1), &values, 65_536);
        let bits = |value: &F<T>| {
            let limbs = value.0.double_double_limbs();
            limbs.unwrap_or([value.into_ff64().0; 2]).map(f64::to_bits)
        };
        assert_eq!(bits(&weights[0][1]), [(-0.0_f64).to_bits(); 2]);
        assert_eq!(bits(&weights[1][1]), [0.0_f64.to_bits(); 2]);
        assert_eq!(weights[0][0], native(1.0));
    }
    check_sign::<f64>(&pair);
    check_sign::<f128>(&pair);
}

/// Two equal centers `a = b = 3(1 + 2^1661933 t)` beside `c = 1` share the weight in the power
/// `p = 2^20`. Their slopes are small differences of large products beyond the storage budget, which
/// leaves both weights undefined. The slope `-p 2^1661933 3^-p/2` of the third one does not cancel.
#[test]
fn weights_split_between_equal_centers_are_undefined_beyond_the_budget() {
    let overlap = overlap_covering(3, &[&[1, 2], &[0, 2], &[0, 1]]);
    let power = 1_u32 << 20;
    let one = native::<ArbPrec>(1.0);
    let three = native::<ArbPrec>(3.0);
    let scale = native::<ArbPrec>(2.0).pow(1_661_933);
    let equal = vec![three.clone(), three.clone() * &scale];
    let values = [equal.clone(), equal, vec![one, native(0.0)]];
    let weights = weights_of(&overlap, simple_n_deriv_shape(1), &values, power as usize);
    for weight in &weights[..2] {
        assert!(weight.iter().all(|value| value.is_nan()));
    }
    // Up to terms of the relative order `3^-p`.
    let value = three.pow(u64::from(power)).inv() * native(0.5);
    let slope = -value.clone() * native(f64::from(power)) * scale;
    assert_close(slope.into_ff64(), F(-0.6420883878428455 / 2.0), 1.0e-14);
    for (actual, expected) in weights[2].iter().zip([value, slope]) {
        let error = (actual.clone() - &expected) / &expected;
        assert!(error.abs() < native(1.0e-290));
    }
}

/// The exponents of the products exceed 64 bits without wrapping: the surfaces `2^(±2^29)` in the
/// power `2^34` have products `2^(±2^63)`, whose larger one takes everything.
#[test]
fn multichanneling_weights_hold_beyond_64_bit_exponents() {
    fn check<T: FloatLike>() {
        let one = native::<T>(1.0);
        let huge = native::<T>(2.0).pow(1 << 29);
        let tiny = one.clone() / &huge;
        let overlap = overlap_covering(2, &[&[1], &[0]]);
        for power in [1 << 34, 1 << 62] {
            for (values, expected) in [([&huge, &tiny], [1.0, 0.0]), ([&tiny, &huge], [0.0, 1.0])] {
                let values = values.map(F::clone).to_vec().into();
                for (group, expected) in expected.into_iter().enumerate() {
                    let weight = multichanneling_weight(&overlap, &values, group, power, &one);
                    assert_eq!(weight, native(expected));
                }
            }
        }
    }
    check::<SamplingFloat>();
    check::<ArbPrec>();
}

/// The certified binary64 weights are accurate to `1.2·10^-13` in every coefficient, but not
/// correctly rounded: along `[0, 1 + 20t, 1 + 20t, 1 + 21t]` with one omitted surface each, their
/// slopes `[-2/9, -2/9, 4/9]` add up to zero only within that bound, while the exact weights round
/// each slope once.
#[test]
fn certified_weights_are_accurate_rather_than_correctly_rounded() {
    let overlap = overlap_covering(4, &[&[0, 2, 3], &[0, 1, 3], &[0, 1, 2]]);
    let groups = &overlap.overlap_groups;
    let like = HyperDual::<F<f64>>::new(simple_n_deriv_shape(1));
    let shape = TaylorShape::new(&like);
    let values = [[0.0, 0.0], [1.0, 20.0], [1.0, 20.0], [1.0, 21.0]]
        .map(|values| HyperDual::from_values(simple_n_deriv_shape(1), values.map(F).to_vec()))
        .to_vec()
        .into();
    let mut sum = 0.0;
    for (group, slope) in [-2.0 / 9.0, -2.0 / 9.0, 4.0 / 9.0].into_iter().enumerate() {
        let certified = OverlapGroup::certified_weight(groups, group, &values, 2, &shape).unwrap();
        assert!((certified[1] - slope).abs() <= 1.2e-13 * slope.abs());
        sum += certified[1];
        let exact = OverlapGroup::exact_weight(groups, group, &values, 2, &shape).unwrap();
        assert_eq!(exact, [F(1.0 / 3.0), F(slope)]);
    }
    assert!(sum.abs() <= 1.2e-13);
}

/// Only the surfaces that matter need a finite value. Where all groups omit equally many surfaces,
/// the mean drops out, and a surface that every center covers has no influence. A single center
/// takes everything in any case.
#[test]
fn multichanneling_weights_ignore_surfaces_that_do_not_matter() {
    fn check<T: FloatLike>() {
        // The complements are {2} and {3}.
        let overlap = overlap_covering(4, &[&[0, 1, 3], &[0, 1, 2]]);
        let coefficients = |other: f64| [[0.0, 0.0], [-2.0, other], [0.25, 1.0], [1.25, 1.0]];
        for other in [f64::NAN, f64::INFINITY] {
            let values = coefficients(other).map(|values| values.map(native::<T>).to_vec());
            let weights = weights_of(&overlap, simple_n_deriv_shape(1), &values, 4);
            for (weight, [value, slope]) in weights.iter().zip([
                [1.0 / 626.0, 0.02041462095152548],
                [625.0 / 626.0, -0.02041462095152548],
            ]) {
                assert_close(weight[0].into_ff64(), F(value), 1.0e-15);
                assert_close(weight[1].into_ff64(), F(slope), 1.0e-15);
            }
            // Groups of different sizes take the mean of all surfaces.
            let unequal = overlap_covering(4, &[&[0, 1, 3], &[2]]);
            for weight in weights_of(&unequal, simple_n_deriv_shape(1), &values, 4) {
                assert!(weight.iter().all(|value| value.is_nan()));
            }
            let single = overlap_covering(4, &[&[0, 2, 3]]);
            for power in [0, 2] {
                assert_eq!(
                    weights_of(&single, simple_n_deriv_shape(1), &values, power),
                    [[1.0, 0.0].map(native::<T>).to_vec()]
                );
            }
        }
    }
    check::<f64>();
    check::<f128>();
    check::<ArbPrec>();
}

/// The weights take no odd powers. The values `[1, 1, -1, 1 + 2^-52]` would leave products of
/// opposite signs, whose sum is proportional to the difference of one and a root of the mean next
/// to one.
#[test]
#[should_panic(expected = "even power")]
fn multichanneling_weights_reject_odd_powers() {
    // The complements are {2} and {0, 1}.
    let overlap = overlap_covering(4, &[&[0, 1, 3], &[2, 3]]);
    let values = vec![F(1.0), F(1.0), F(-1.0), F(1.0 + f64::EPSILON)].into();
    multichanneling_weight(&overlap, &values, 0, 1, &F(1.0));
}

/// Values without a finite number have no weight, in any precision.
#[test]
fn multichanneling_weights_of_non_finite_values_are_undefined() {
    let overlap = overlap_covering(2, &[&[0], &[1]]);
    for value in [f64::NAN, f64::INFINITY] {
        let values = vec![F(1.0), F(value)].into();
        for group in 0..2 {
            assert!(multichanneling_weight(&overlap, &values, group, 2, &F(1.0)).is_nan());
        }
    }
}
