//! Acceptance fixtures reproducing Figures (a), (b) and 5 of the observable-sectored LU
//! threshold-subtraction note, and the selection of generated counterterms in the fragments of
//! large, crossing and merged cut families.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::FRAC_1_SQRT_2;

use itertools::Itertools;
use linnet::half_edge::NodeIndex;
use linnet::half_edge::involution::{EdgeIndex, EdgeVec, Hedge, Orientation};
use linnet::half_edge::subgraph::subset::SubSet;
use linnet::half_edge::subgraph::{ModifySubSet, SuBitGraph, SubGraphLike, SubSetOps};
use symbolica::domains::dual::HyperDual;
use typed_index_collections::{TiSlice, TiVec};

use super::boundary_guard::residue_sector_distribution;
use super::runtime::{CutGroupFamily, compatible_groups, warm_up_sectors};
use super::threshold_selection::{
    CutThresholdVariantSelection, RESIDUE_SIDES, ResidueSelection, ResidueThresholds,
    ThresholdTarget,
};
use super::*;
use crate::DependentMomentaConstructor;
use crate::cff::esurface::RaisedEsurfaceGroup;
use crate::cff::{Esurface, EsurfaceID, OrientationID};
use crate::graph::{FeynmanGraph, FinalizedCut, Graph, LmbIndex, LoopMomentumBasis};
use crate::initialisation::test_initialise;
use crate::momentum::ThreeMomentum;
use crate::momentum::sample::{MomentumSample, SubspaceData};
use crate::processes::threshold_counterterms::ThresholdCountertermSide;
use crate::processes::{CrossSection, CutGroup, CutGroupId, CutId};
use crate::settings::runtime::kinematic::KinematicsSettings;
use crate::subtraction::lu_counterterm::{
    LUVariantSubspaces, SectorCountertermWeight, ThresholdCountertermWeights,
};
use crate::utils::{ArbPrec, F, FloatLike, load_generic_model};

const DOUBLE_TRIANGLE: &str =
    include_str!("../../../../../tests/resources/graphs/paper_figure_b1_double_triangle.dot");
const FIGURE_B_FORWARD: &str =
    include_str!("../../../../../tests/resources/graphs/thresh_sub_lu_figure_b_forward.dot");
const EPEM_TTX_DOUBLE_TRIANGLE: &str = include_str!(
    "../../../../../tests/resources/graphs/observable_sectors/epem_a_ttx_double_triangle.dot"
);
const NNLO_LADDER: &str = include_str!(
    "../../../../../tests/resources/graphs/observable_sectors/epem_a_ttx_nnlo_ladder.dot"
);
const NNLO_SELF_ENERGY: &str = include_str!(
    "../../../../../tests/resources/graphs/observable_sectors/epem_a_ttx_nnlo_self_energy.dot"
);
/// Two crossed gluons, 8 and 9. Besides the cut `{2, 7}`, deleting either of the crossing cuts
/// `{2, 6, 9}` and `{3, 7, 8}` leaves a loop through the thresholds beyond them, and deleting
/// both leaves none.
const CROSSED_NNLO_LADDER: &str = r#"
digraph gamma_ttx_nnlo_crossed_ladder {
  projector = "spenso::g(spenso::mink(4,gammalooprs::hedge(0)),spenso::mink(4,gammalooprs::hedge(1)))"
  ext [style=invis]
  ext -> photon_left:0 [id=0 particle=a is_cut="1"]
  photon_right:1 -> ext [id=1 particle=a is_cut="1"]
  photon_left:2 -> upper_left:3 [id=2 particle=t]
  upper_left:4 -> upper_right:5 [id=3 particle=t]
  upper_right:6 -> photon_right:7 [id=4 particle=t]
  photon_right:8 -> lower_right:9 [id=5 particle=t]
  lower_right:10 -> lower_left:11 [id=6 particle=t]
  lower_left:12 -> photon_left:13 [id=7 particle=t lmb_id=2]
  upper_left:14 -> lower_right:15 [id=8 dir=none particle=g lmb_id=0]
  lower_left:16 -> upper_right:17 [id=9 dir=none particle=g lmb_id=1]
}
"#;
/// The planar three-gluon ladder: its 16 cuts cross one upper edge (2-5), one lower edge (6-9)
/// and the gluons (10-12) between them, in either direction.
const N3LO_LADDER: &str = r#"
digraph gamma_ttx_n3lo_ladder {
  projector = "spenso::g(spenso::mink(4,gammalooprs::hedge(0)),spenso::mink(4,gammalooprs::hedge(1)))"
  ext [style=invis]
  ext -> photon_left:0 [id=0 particle=a is_cut="1"]
  photon_right:1 -> ext [id=1 particle=a is_cut="1"]
  photon_left:2 -> g1_upper:3 [id=2 particle=t]
  g1_upper:4 -> g2_upper:5 [id=3 particle=t]
  g2_upper:6 -> g3_upper:7 [id=4 particle=t]
  g3_upper:8 -> photon_right:9 [id=5 particle=t]
  photon_right:10 -> g3_lower:11 [id=6 particle=t]
  g3_lower:12 -> g2_lower:13 [id=7 particle=t]
  g2_lower:14 -> g1_lower:15 [id=8 particle=t]
  g1_lower:16 -> photon_left:17 [id=9 particle=t lmb_id=3]
  g1_lower:18 -> g1_upper:19 [id=10 dir=none particle=g lmb_id=0]
  g2_lower:20 -> g2_upper:21 [id=11 dir=none particle=g lmb_id=1]
  g3_lower:22 -> g3_upper:23 [id=12 dir=none particle=g lmb_id=2]
}
"#;

fn cuts(positions: &[usize]) -> CutMask {
    positions.iter().copied().map(FamilyCutId).collect()
}

fn import(dot: &str) -> Graph {
    test_initialise().unwrap();
    let mut graphs = Graph::from_dot(dot, &load_generic_model("sm")).unwrap();
    assert_eq!(graphs.len(), 1);
    graphs.remove(0)
}

fn edge_ids(graph: &Graph, subgraph: &SuBitGraph) -> BTreeSet<usize> {
    graph
        .iter_edges_of(subgraph)
        .map(|(_, edge, _)| edge.0)
        .collect()
}

/// The initial-state vertex of a fixture: the one receiving the incoming photon, hedge 0.
fn initial_state(graph: &Graph) -> NodeIndex {
    graph.node_id(Hedge(0))
}

fn try_family(graph: &Graph, crossed_edges: &[&[usize]]) -> Result<CutFamily, CutFamilyError> {
    CutFamily::try_from_crossed_edges(
        &graph.underlying,
        initial_state(graph),
        crossed_edges
            .iter()
            .map(|edges| edges.iter().copied().map(EdgeIndex::from)),
    )
}

/// The family whose cuts cross exactly the listed DOT edge ids, given from left to right.
fn family(graph: &Graph, crossed_edges: &[&[usize]]) -> CutFamily {
    let family = try_family(graph, crossed_edges).unwrap();
    for cut in family.all_cuts().iter() {
        assert_eq!(
            family.input_position(cut),
            cut.0,
            "fixture cuts are listed in order"
        );
        assert_eq!(
            edge_ids(graph, family.cut_hedges(cut)),
            crossed_edges[cut.0]
                .iter()
                .copied()
                .collect::<BTreeSet<_>>()
        );
    }
    family
}

// ---------------------------------------------------------------------------------------------
// Figure (a): the NLO double triangle with a thrust-axis observable.
// ---------------------------------------------------------------------------------------------

/// Cuts 0 (`q qbar`, left), 1 (`q qbar g`) and 2 (`q qbar`, right) of the CFF term in which the
/// gluon (edge 6) is emitted by the quark: the quark carries `k` on edge 2 and `k - l` on edge 3.
const DOUBLE_TRIANGLE_CUTS: [&[usize]; 3] = [&[2, 5], &[3, 5, 6], &[3, 4]];

type Vector = [f64; 3];

fn sub(a: Vector, b: Vector) -> Vector {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn norm(a: Vector) -> f64 {
    a.iter()
        .map(|component| component * component)
        .sum::<f64>()
        .sqrt()
}

fn scale(a: Vector, factor: f64) -> Vector {
    a.map(|component| component * factor)
}

/// Final-state momenta of the three cuts for quark momentum `k` and gluon momentum `l`, with the
/// virtual photon at rest.
fn cut_momenta(k: Vector, l: Vector) -> [Vec<Vector>; 3] {
    let quark_after_emission = sub(k, l);
    [
        vec![k, scale(k, -1.0)],
        vec![quark_after_emission, scale(k, -1.0), l],
        vec![quark_after_emission, scale(quark_after_emission, -1.0)],
    ]
}

/// The thrust axis of massless momenta summing to zero: the largest partial sum over the
/// hemisphere assignments. For two partons it is their common axis, for three the direction of
/// the hardest parton.
fn thrust_axis(momenta: &[Vector]) -> Vector {
    (1..(1_usize << momenta.len()) - 1)
        .map(|hemisphere| {
            momenta
                .iter()
                .enumerate()
                .filter(|(position, _)| hemisphere & (1 << position) != 0)
                .fold([0.0; 3], |sum, (_, momentum)| {
                    sub(sum, scale(*momentum, -1.0))
                })
        })
        .max_by(|a, b| norm(*a).total_cmp(&norm(*b)))
        .expect("at least two partons")
}

/// `O_i = Theta(1/sqrt(2) - |cos theta_T|)` with `theta_T` the angle between the thrust axis and
/// the beam. Thrust axes are invariant under the LU rescaling, so the observable at the root
/// `t_i^* k` equals its value at `k`.
fn central_thrust(momenta: &[Vector]) -> bool {
    let axis = thrust_axis(momenta);
    axis[2].abs() / norm(axis) < FRAC_1_SQRT_2
}

fn sector(k: Vector, l: Vector) -> CutMask {
    CutMask::from_flags(
        cut_momenta(k, l)
            .iter()
            .map(|momenta| central_thrust(momenta)),
    )
}

const GLUON: Vector = [1.0, 0.0, 0.0];

fn slice_sector(kx: f64, kz: f64) -> CutMask {
    sector([kx, 0.0, kz], GLUON)
}

fn slice_grid() -> impl Iterator<Item = (f64, f64)> {
    // Offsets keep the grid off the exact sector boundaries.
    (0..151).flat_map(|i| {
        (0..141).map(move |j| {
            (
                -1.0 + 3.0 * (i as f64 + 0.37) / 151.0,
                -1.4 + 2.8 * (j as f64 + 0.41) / 141.0,
            )
        })
    })
}

/// Cut energies `E_i` of the three cuts at a common loop-momentum point.
fn cut_energies<T: FloatLike>(k: &ThreeMomentum<F<T>>, l: &ThreeMomentum<F<T>>) -> [F<T>; 3] {
    let quark_after_emission = (k - l).norm();
    let quark = k.norm();
    [
        &quark + &quark,
        &quark_after_emission + &quark + l.norm(),
        &quark_after_emission + &quark_after_emission,
    ]
}

fn three<T: FloatLike>(vector: Vector) -> ThreeMomentum<F<T>> {
    ThreeMomentum::new(
        F::from_f64(vector[0]),
        F::from_f64(vector[1]),
        F::from_f64(vector[2]),
    )
}

/// The E-surface values `eta_j = t_i^* E_j - Q` of every cut at the root `t_i^*` of cut `i`,
/// with `eta_i` set to its exact residue value zero.
fn etas_on_residue(
    k: Vector,
    l: Vector,
    residue: FamilyCutId,
    q: f64,
) -> TiVec<FamilyCutId, F<f64>> {
    let energies = cut_energies::<f64>(&three(k), &three(l)).map(|energy| energy.0);
    let root = q / energies[residue.0];
    energies
        .iter()
        .enumerate()
        .map(|(cut, energy)| {
            F(if cut == residue.0 {
                0.0
            } else {
                root * energy - q
            })
        })
        .collect()
}

#[test]
fn figure_a_double_triangle_topology_and_plans() {
    let graph = import(DOUBLE_TRIANGLE);
    let family = family(&graph, &DOUBLE_TRIANGLE_CUTS);
    let connectivity = family.ir_connectivity(&graph.underlying);
    assert_eq!(connectivity.neighbours(FamilyCutId(0)), cuts(&[1]));
    assert_eq!(connectivity.neighbours(FamilyCutId(1)), cuts(&[0, 2]));
    assert_eq!(connectivity.neighbours(FamilyCutId(2)), cuts(&[1]));
    // q -> q g, g qbar -> qbar, and the 2 -> 2 process between the two-particle cuts.
    let processes = |a, b| family.sub_processes(&graph.underlying, FamilyCutId(a), FamilyCutId(b));
    assert_eq!(
        processes(0, 1),
        [SubProcess {
            incoming: 1,
            outgoing: 2
        }]
    );
    assert_eq!(
        processes(1, 2),
        [SubProcess {
            incoming: 2,
            outgoing: 1
        }]
    );
    assert_eq!(
        processes(2, 0),
        [SubProcess {
            incoming: 2,
            outgoing: 2
        }]
    );

    let loops = |positions: &[usize]| {
        family
            .reduced_graph(&graph.underlying, cuts(positions))
            .loop_count()
    };
    assert_eq!(
        [loops(&[0]), loops(&[1]), loops(&[2]), loops(&[0, 1])],
        [1, 0, 1, 0]
    );

    let planner = SectorPlanner::new(connectivity);
    let blocks = |planner: &SectorPlanner, active: &[usize]| {
        planner
            .plan(cuts(active))
            .unwrap()
            .blocks()
            .iter()
            .map(|block| {
                let kept = block
                    .kept_masks
                    .iter()
                    .map(|mask| {
                        let components = mask
                            .components
                            .iter()
                            .map(|component| (component.cuts, component.remaining_thresholds))
                            .collect::<Vec<_>>();
                        (mask.kept, components)
                    })
                    .collect::<Vec<_>>();
                (block.cuts, kept)
            })
            .collect::<Vec<_>>()
    };
    assert_eq!(
        blocks(&planner, &[0, 1]),
        [(
            cuts(&[0, 1]),
            vec![
                (cuts(&[0]), vec![(cuts(&[0]), cuts(&[2]))]),
                (cuts(&[0, 1]), vec![(cuts(&[0, 1]), CutMask::EMPTY)]),
            ]
        )]
    );
    assert_eq!(
        blocks(&planner, &[1, 2]),
        [(
            cuts(&[1, 2]),
            vec![
                (cuts(&[2]), vec![(cuts(&[2]), cuts(&[0]))]),
                (cuts(&[1, 2]), vec![(cuts(&[1, 2]), CutMask::EMPTY)]),
            ]
        )]
    );
    assert_eq!(
        blocks(&planner, &[1]),
        [(
            cuts(&[1]),
            vec![(cuts(&[1]), vec![(cuts(&[1]), CutMask::EMPTY)])]
        )]
    );
    assert_eq!(
        blocks(&planner, &[0, 1, 2]),
        [(
            cuts(&[0, 1, 2]),
            vec![(cuts(&[0, 1, 2]), vec![(cuts(&[0, 1, 2]), CutMask::EMPTY)])]
        )]
    );
    assert!(blocks(&planner, &[]).is_empty());
    assert_eq!(
        planner
            .plan(cuts(&[1]))
            .unwrap()
            .channel_partners(FamilyCutId(1)),
        cuts(&[0, 2])
    );

    // Each remaining threshold crosses the one-particle-irreducible graph it is subtracted in.
    for active in [cuts(&[0, 1]), cuts(&[1, 2])] {
        for space in planner.plan(active).unwrap().subtraction_spaces() {
            let reduced = family.reduced_graph(&graph.underlying, space);
            assert_eq!(reduced.loop_count(), 1);
            let plan = planner.plan(active).unwrap();
            for component in plan
                .blocks()
                .iter()
                .flat_map(|block| &block.kept_masks)
                .flat_map(|mask| &mask.components)
            {
                if component.cuts == space {
                    assert!(
                        component
                            .remaining_thresholds
                            .is_subset(family.crossing_cuts(&reduced))
                    );
                }
            }
        }
    }
}

#[test]
fn figure_a_thrust_sectors_have_exact_boundaries_and_contain_their_pinches() {
    let observed = slice_grid()
        .map(|(kx, kz)| slice_sector(kx, kz))
        .collect::<BTreeSet<_>>();
    let expected = [
        cuts(&[]),
        cuts(&[1]),
        cuts(&[0, 1]),
        cuts(&[1, 2]),
        cuts(&[0, 1, 2]),
    ];
    assert_eq!(observed, BTreeSet::from(expected));

    for (kx, kz) in slice_grid() {
        let active = slice_sector(kx, kz);
        // The figure is symmetric under kz -> -kz.
        assert_eq!(active, slice_sector(kx, -kz));
        // Inside the gluon-hardest lens the thrust axis of cut 1 is the gluon's, along x.
        let k = [kx, 0.0, kz];
        let gluon_hardest = norm(GLUON) > norm(k) && norm(GLUON) > norm(sub(k, GLUON));
        if gluon_hardest {
            assert!(active.contains(FamilyCutId(1)));
        }
        if active == cuts(&[1]) {
            assert!(
                gluon_hardest,
                "the sector I = {{1}} lies inside the lens, not at {k:?}"
            );
        }
    }

    // On |kz| = |kx| (|kz| = |kx - |l||) the thrust axis of cut 0 (2) is at 45 degrees.
    let epsilon = 1e-9;
    for x in [-0.9, -0.35, 0.2, 0.75, 1.3, 1.95] {
        let inside = |offset: f64| slice_sector(x, x.abs() * (1.0 - offset));
        assert!(inside(epsilon).contains(FamilyCutId(0)));
        assert!(!inside(-epsilon).contains(FamilyCutId(0)));
        let right = |offset: f64| slice_sector(x, (x - 1.0).abs() * (1.0 - offset));
        assert!(right(epsilon).contains(FamilyCutId(2)));
        assert!(!right(-epsilon).contains(FamilyCutId(2)));
    }

    // The collinear pinches J = {0, 1} (kz = 0, kx > |l|) and J = {1, 2} (kz = 0, kx < 0) lie in
    // sectors containing J, and both thresholds of J vanish together there.
    let q = 3.0;
    for (kx, pinch) in [(1.2, [0, 1]), (1.7, [0, 1]), (-0.3, [1, 2]), (-0.8, [1, 2])] {
        assert!(cuts(&pinch).is_subset(slice_sector(kx, 0.0)));
        let etas = etas_on_residue([kx, 0.0, 0.0], GLUON, FamilyCutId(pinch[0]), q);
        assert!(etas[FamilyCutId(pinch[1])].0.abs() < 1e-12 * q);
        // Away from the pinch the partner threshold is not on shell.
        let etas = etas_on_residue([kx, 0.0, 0.05], GLUON, FamilyCutId(pinch[0]), q);
        assert!(etas[FamilyCutId(pinch[1])].0.abs() > 1e-6 * q);
    }
}

#[test]
fn figure_a_multi_channel_weights_are_finite_on_every_residue_of_every_sector() {
    let graph = import(DOUBLE_TRIANGLE);
    let family = family(&graph, &DOUBLE_TRIANGLE_CUTS);
    let planner = SectorPlanner::new(family.ir_connectivity(&graph.underlying));
    let q = 3.0;
    let q_squared = F(q * q);
    let mut evaluated_split_weights = 0;
    for (kx, kz) in slice_grid() {
        let k = [kx, 0.0, kz];
        let plan = planner.plan(slice_sector(kx, kz)).unwrap();
        for residue in plan.active().iter() {
            let etas = etas_on_residue(k, GLUON, residue, q);
            let weights = plan
                .channel_weights(&etas, &q_squared)
                .unwrap_or_else(|error| panic!("{error} at k = {k:?}, residue {}", residue.0));
            let block = plan
                .blocks()
                .iter()
                .find(|block| block.cuts.contains(residue))
                .unwrap();
            let mut total = 0.0;
            for mask in &block.kept_masks {
                let product = weights.product(block, mask.kept).0;
                assert!(product.is_finite());
                // On its own residue MC_{j,0} = 0: only kept masks holding j contribute (Eq. (7)).
                if !mask.kept.contains(residue) {
                    assert_eq!(product, 0.0);
                }
                total += product;
            }
            assert!(
                (total - 1.0).abs() < 1e-14,
                "Eq. (6) sums to {total} at k = {k:?}"
            );
            evaluated_split_weights += usize::from(!plan.channel_partners(residue).is_empty());
        }
    }
    assert!(evaluated_split_weights > 1000);
}

/// One point of the cut-0 residue in the sector I = {0, 1}, along a ray of the gluon loop of
/// `G^o_{0}` centred on the threshold of cut 2.
struct CutZeroThresholdRay {
    quark: Vector,
    direction: Vector,
    q: f64,
}

impl CutZeroThresholdRay {
    /// Loop momenta on the cut-0 residue: the rescaled quark momentum and the gluon at radius `r`
    /// from the centre `k*` of the cut-2 E-surface `2 |k* - l| = Q`.
    fn momenta<T: FloatLike>(&self, radius: &F<T>) -> (ThreeMomentum<F<T>>, ThreeMomentum<F<T>>) {
        let root = self.q / (2.0 * norm(self.quark));
        let quark = three::<T>(scale(self.quark, root));
        let gluon = quark.clone() + three::<T>(self.direction) * radius;
        (quark, gluon)
    }

    fn etas<T: FloatLike>(&self, radius: &F<T>) -> TiVec<FamilyCutId, F<T>> {
        let (quark, gluon) = self.momenta(radius);
        let q = F::<T>::from_f64(self.q);
        let mut etas = cut_energies(&quark, &gluon)
            .into_iter()
            .map(|energy| energy - &q)
            .collect::<TiVec<FamilyCutId, _>>();
        etas[FamilyCutId(0)] = q.zero();
        etas
    }

    /// The residue of cut 0 times the multi-channel product of the kept mask {0}, with the
    /// remaining threshold 2 as its only pole, minus the counterterm of that pole in the radial
    /// coordinate of `G^o_{0}`. All multi-channel factors use E-surface values at the current
    /// point: the integrand's own point, or the threshold point for the counterterm.
    fn subtracted<T: FloatLike>(&self, plan: &CutFamilySectorPlan, radius: &F<T>) -> (F<T>, F<T>) {
        let q_squared = F::<T>::from_f64(self.q * self.q);
        let [block] = plan.blocks() else {
            panic!("the sector {{0, 1}} has one IR block");
        };
        let multi_channel = |radius: &F<T>| {
            plan.channel_weights(&self.etas(radius), &q_squared)
                .unwrap()
                .product(block, cuts(&[0]))
        };
        let numerator = |radius: &F<T>| radius.one() + radius;
        let threshold_radius = F::<T>::from_f64(self.q / 2.0);
        let pole = self.etas(radius)[FamilyCutId(2)].clone();
        let integrand = multi_channel(radius) * numerator(radius) / &pole;
        // d eta_2 / d r = 2 along the ray.
        let counterterm = multi_channel(&threshold_radius) * numerator(&threshold_radius)
            / ((radius - &threshold_radius) * F::<T>::from_f64(2.0));
        (integrand.clone(), integrand - counterterm)
    }
}

#[test]
fn figure_a_threshold_counterterm_cancels_the_remaining_pole_in_common_reduced_space() {
    let graph = import(DOUBLE_TRIANGLE);
    let family = family(&graph, &DOUBLE_TRIANGLE_CUTS);
    let connectivity = family.ir_connectivity(&graph.underlying);
    let quark = [1.3, 0.0, 0.6];
    let ray = CutZeroThresholdRay {
        quark,
        direction: scale([0.3, 0.5, -0.81], 1.0 / norm([0.3, 0.5, -0.81])),
        q: 3.0,
    };
    // The threshold point lies in the sector {0, 1}, whose kept mask {0} subtracts cut 2 in the
    // one-loop G^o_{0}.
    let (_, gluon) = ray.momenta::<f64>(&F(ray.q / 2.0));
    let root = ray.q / (2.0 * norm(quark));
    let gluon = [gluon.px.0, gluon.py.0, gluon.pz.0].map(|component| component / root);
    assert_eq!(sector(quark, gluon), cuts(&[0, 1]));
    let plan = connectivity.sector_plan(cuts(&[0, 1]));
    let kept_zero = &plan.blocks()[0].kept_masks[0];
    assert_eq!(kept_zero.kept, cuts(&[0]));
    assert_eq!(kept_zero.components[0].remaining_thresholds, cuts(&[2]));
    let reduced = family.reduced_graph(&graph.underlying, cuts(&[0]));
    assert_eq!(reduced.loop_count(), 1);
    assert!(family.crosses(FamilyCutId(2), &reduced));

    let threshold = ray.q / 2.0;
    let mut previous_gap = f64::INFINITY;
    for step in [1e-2, 1e-3, 1e-4, 1e-5] {
        let (plain_above, above) = ray.subtracted(&plan, &F(threshold + step));
        let (_, below) = ray.subtracted(&plan, &F(threshold - step));
        // The unsubtracted residue diverges like 1 / step, the subtracted one stays finite.
        assert!(plain_above.0.abs() * step > 0.1);
        let gap = (above.0 - below.0).abs();
        assert!(
            gap < 10.0 * step,
            "subtracted residue jumps by {gap} at step {step}"
        );
        assert!(gap <= previous_gap);
        previous_gap = gap;
    }
    // The pole eta_2 is a difference of square roots, so near the threshold f64 loses about
    // eps / step^2 in the subtracted residue; Arb agrees within that bound and stays continuous
    // across the threshold far closer to it.
    for step in [1e-2, 1e-3, 1e-4] {
        let (_, low) = ray.subtracted(&plan, &F(threshold + step));
        let (_, high) = ray.subtracted(&plan, &F::<ArbPrec>::from_f64(threshold + step));
        let high = high.into_ff64().0;
        assert!(
            (low.0 - high).abs() < 1e-14 / (step * step),
            "f64 {} and Arb {high} differ at step {step}",
            low.0
        );
    }
    let arb = |radius: f64| {
        ray.subtracted(&plan, &F::<ArbPrec>::from_f64(radius))
            .1
            .into_ff64()
            .0
    };
    let close = 1e-8;
    assert!((arb(threshold + close) - arb(threshold - close)).abs() < 1e-6);
}

// ---------------------------------------------------------------------------------------------
// Figures (b) and 5: the nine-cut higher-order forward graph.
// ---------------------------------------------------------------------------------------------

/// Cuts 0..8 of Figure (b), listed by their crossed DOT edge ids.
const FIGURE_B_CUTS: [&[usize]; 9] = [
    &[2, 9],
    &[3, 9, 10],
    &[3, 9, 11, 12],
    &[3, 8, 12],
    &[4, 8, 12, 13],
    &[4, 7, 13],
    &[4, 6, 13, 14],
    &[4, 6, 15],
    &[5, 6],
];

#[test]
fn figure_b_sub_processes_and_ir_blocks() {
    let graph = import(FIGURE_B_FORWARD);
    let family = family(&graph, &FIGURE_B_CUTS);
    let processes = |a, b| {
        let mut processes = family.sub_processes(&graph.underlying, FamilyCutId(a), FamilyCutId(b));
        processes.sort();
        processes
    };
    let process = |incoming, outgoing| SubProcess { incoming, outgoing };
    // The processes annotated in Figure (b) between consecutive active cuts.
    assert_eq!(processes(0, 2), [process(1, 3)]);
    assert_eq!(processes(2, 3), [process(2, 1)]);
    assert_eq!(processes(3, 5), [process(1, 2), process(2, 1)]);
    assert_eq!(processes(5, 7), [process(2, 2)]);
    assert_eq!(processes(7, 8), [process(2, 1)]);
    // And those of Figure 5(b) around cut 6.
    assert_eq!(processes(4, 6), [process(2, 2)]);
    assert_eq!(processes(5, 6), [process(1, 2)]);
    assert_eq!(processes(6, 7), [process(2, 1)]);
    assert_eq!(processes(6, 8), [process(3, 1)]);

    let connectivity = family.ir_connectivity(&graph.underlying);
    let neighbours = (0..9)
        .map(|cut| connectivity.neighbours(FamilyCutId(cut)))
        .collect::<Vec<_>>();
    assert_eq!(
        neighbours,
        [
            cuts(&[1, 2]),
            cuts(&[0, 2]),
            cuts(&[0, 1, 3]),
            cuts(&[2, 4]),
            cuts(&[3, 5]),
            cuts(&[4, 6]),
            cuts(&[5, 7, 8]),
            cuts(&[6, 8]),
            cuts(&[6, 7]),
        ]
    );

    let active = cuts(&[0, 2, 3, 5, 7, 8]);
    assert_eq!(
        connectivity.blocks(active),
        [cuts(&[0, 2, 3]), cuts(&[5]), cuts(&[7, 8])]
    );
    let plan = connectivity.sector_plan(active);
    let partners = active
        .iter()
        .map(|cut| plan.channel_partners(cut))
        .collect::<Vec<_>>();
    assert_eq!(
        partners,
        [
            cuts(&[1]),
            cuts(&[1]),
            cuts(&[4]),
            cuts(&[4, 6]),
            cuts(&[6]),
            cuts(&[6])
        ]
    );

    // Dropping cut 2 fragments the first block into the IR-disconnected {0} and {3}.
    let first = &plan.blocks()[0];
    assert_eq!(first.always_kept, CutMask::EMPTY);
    assert_eq!(first.kept_masks.len(), 7);
    let fragmented = first
        .kept_masks
        .iter()
        .find(|mask| mask.kept == cuts(&[0, 3]))
        .unwrap();
    let fragments = fragmented
        .components
        .iter()
        .map(|component| (component.cuts, component.remaining_thresholds))
        .collect::<Vec<_>>();
    assert_eq!(
        fragments,
        [
            (cuts(&[0]), cuts(&[3, 5, 6, 7, 8])),
            (cuts(&[3]), cuts(&[0, 5, 6, 7, 8])),
        ]
    );
    let whole = first
        .kept_masks
        .iter()
        .find(|mask| mask.kept == cuts(&[0, 2, 3]))
        .unwrap();
    assert_eq!(whole.components.len(), 1);
    assert_eq!(
        whole.components[0].remaining_thresholds,
        cuts(&[5, 6, 7, 8])
    );
    for block in plan.blocks() {
        for mask in &block.kept_masks {
            for component in &mask.components {
                for cut in component.cuts.iter() {
                    assert!(
                        connectivity
                            .neighbours(cut)
                            .intersection(component.remaining_thresholds)
                            .is_empty()
                    );
                }
            }
        }
    }
}

#[test]
fn figure_5_reduced_graphs_and_partner_set_of_cut_6() {
    let graph = import(FIGURE_B_FORWARD);
    let family = family(&graph, &FIGURE_B_CUTS);

    // Figure 5(a): G_{I_1} keeps the bridges a-b (10) and d-g (7); G^o_{I_1} has two loops.
    let block = family.reduced_graph(&graph.underlying, cuts(&[0, 2, 3]));
    assert_eq!(edge_ids(&graph, block.bridges()), BTreeSet::from([7, 10]));
    assert_eq!(
        edge_ids(&graph, block.one_particle_irreducible()),
        BTreeSet::from([4, 5, 6, 13, 14, 15])
    );
    assert_eq!(block.loop_count(), 2);

    // Figure 5(b): in a sector with 6 active and 4, 5, 7, 8 inactive, J_6 = {5, 7, 8}.
    let connectivity = family.ir_connectivity(&graph.underlying);
    for active in [cuts(&[6]), cuts(&[0, 2, 3, 6]), cuts(&[1, 6])] {
        let plan = connectivity.sector_plan(active);
        assert_eq!(plan.channel_partners(FamilyCutId(6)), cuts(&[5, 7, 8]));
    }
    let six = family.reduced_graph(&graph.underlying, cuts(&[6]));
    assert_eq!(
        edge_ids(&graph, six.bridges()),
        BTreeSet::from([3, 5, 7, 15])
    );
    assert_eq!(six.loop_count(), 2);
    let crossing = family.crossing_cuts(&six);
    // Cut 4 crosses G^o_6 through edges b-d (12) and d-c (8); the partners do not cross it.
    assert!(family.crosses(FamilyCutId(4), &six));
    assert_eq!(
        edge_ids(
            &graph,
            &family
                .cut_hedges(FamilyCutId(4))
                .intersection(six.one_particle_irreducible())
        ),
        BTreeSet::from([8, 12])
    );
    assert!(crossing.intersection(cuts(&[5, 7, 8])).is_empty());
    // J_6 contains every inactive cut that does not cross G^o_6.
    let not_crossing = family
        .all_cuts()
        .difference(crossing)
        .difference(cuts(&[6]));
    assert!(not_crossing.is_subset(cuts(&[5, 7, 8])));
}

#[test]
fn malformed_cut_families_are_rejected() {
    let graph = import(DOUBLE_TRIANGLE);
    // The two three-particle cuts of the double triangle cross each other.
    assert_eq!(
        try_family(&graph, &[&[3, 5, 6], &[2, 4, 6]]),
        Err(CutFamilyError::NotCrossFree {
            first: 0,
            second: 1
        })
    );
    assert_eq!(
        try_family(&graph, &[&[2, 5], &[2, 5]]),
        Err(CutFamilyError::NotCrossFree {
            first: 0,
            second: 1
        })
    );
    assert_eq!(try_family(&graph, &[]), Err(CutFamilyError::Empty));
    assert_eq!(
        try_family(&graph, &[&[2, 5], &[2]]),
        Err(CutFamilyError::EdgeWithinSide { input: 1, edge: 2 })
    );
    assert_eq!(
        try_family(&graph, &[&[0, 2, 5]]),
        Err(CutFamilyError::NotInternalEdge { input: 0, edge: 0 })
    );

    let family = family(&graph, &DOUBLE_TRIANGLE_CUTS);
    // The cut universe holds the internal half-edges: all but the two external photon legs.
    let mut universe = graph.full_filter();
    universe.sub(Hedge(0));
    universe.sub(Hedge(1));
    let outer = family.initial_state_side(FamilyCutId(2));
    let inner_complement = universe.subtract(family.initial_state_side(FamilyCutId(0)));
    assert_eq!(
        CutFamily::try_new(
            &graph.underlying,
            [CutSides {
                left: outer,
                right: &inner_complement,
            }]
        ),
        Err(CutFamilyError::OverlappingSides { input: 0 })
    );

    // Input order does not matter.
    let reversed = try_family(&graph, &[&[3, 4], &[3, 5, 6], &[2, 5]]).unwrap();
    assert_eq!(reversed.input_position(FamilyCutId(0)), 2);
    assert_eq!(
        reversed.ir_connectivity(&graph.underlying),
        family.ir_connectivity(&graph.underlying)
    );
}

#[test]
fn poset_cut_family_handles_crossing_cuts_and_comparable_subsets() {
    let graph = import(DOUBLE_TRIANGLE);
    let upper = family(&graph, &[&[2, 5], &[3, 5, 6], &[3, 4]]);
    let lower = family(&graph, &[&[2, 5], &[2, 4, 6], &[3, 4]]);
    let mut universe = graph.full_filter();
    universe.sub(Hedge(0));
    universe.sub(Hedge(1));

    let diamond_lefts = [
        upper.initial_state_side(FamilyCutId(0)).clone(),
        upper.initial_state_side(FamilyCutId(1)).clone(),
        lower.initial_state_side(FamilyCutId(1)).clone(),
        upper.initial_state_side(FamilyCutId(2)).clone(),
    ];
    let diamond_rights = diamond_lefts
        .iter()
        .map(|left| universe.subtract(left))
        .collect::<Vec<_>>();
    let diamond_sides = diamond_lefts
        .iter()
        .zip(&diamond_rights)
        .map(|(left, right)| CutSides { left, right })
        .collect::<Vec<_>>();

    // Strict chain construction rejects crossing cuts, while poset construction accepts them.
    assert!(matches!(
        CutFamily::try_new(&graph.underlying, diamond_sides.iter().copied()),
        Err(CutFamilyError::NotCrossFree { .. })
    ));
    let poset = CutFamily::try_new_poset(&graph.underlying, diamond_sides.iter().copied()).unwrap();
    assert_eq!(poset.len(), 4);

    // Duplicate cuts are still rejected even in poset mode.
    assert!(matches!(
        CutFamily::try_new_poset(&graph.underlying, [diamond_sides[0], diamond_sides[0]],),
        Err(CutFamilyError::NotCrossFree {
            first: 0,
            second: 1
        })
    ));

    let c0 = FamilyCutId(0);
    let c1 = FamilyCutId(1);
    let c2 = FamilyCutId(2);
    let c3 = FamilyCutId(3);
    assert!(poset.precedes(c0, c1));
    assert!(poset.precedes(c0, c2));
    assert!(poset.precedes(c0, c3));
    assert!(poset.precedes(c1, c3));
    assert!(poset.precedes(c2, c3));
    assert!(!poset.precedes(c1, c2));
    assert!(!poset.precedes(c2, c1));
    assert!(!poset.are_comparable(c1, c2));

    assert_eq!(
        poset.comparable_subset(poset.all_cuts(), c1),
        cuts(&[0, 1, 3])
    );
    assert_eq!(
        poset.comparable_subset(poset.all_cuts(), c2),
        cuts(&[0, 2, 3])
    );

    let connectivity = poset.ir_connectivity(&graph.underlying);
    assert_eq!(connectivity.neighbours(c0), cuts(&[1, 2]));
    assert_eq!(connectivity.neighbours(c1), cuts(&[0, 3]));
    assert_eq!(connectivity.neighbours(c2), cuts(&[0, 3]));
    assert_eq!(connectivity.neighbours(c3), cuts(&[1, 2]));

    // When `component.cuts = {c0, c1}` contains `c1` which crosses threshold `c2`,
    // restricting only to cuts comparable with `c0` keeps `c1` and destroys `c2`'s loop,
    // whereas intersecting with cuts comparable to `c2` yields `{c0}` and preserves it.
    let comp_cuts = cuts(&[0, 1]);
    let pos_only = poset.comparable_subset(comp_cuts, c0);
    assert_eq!(pos_only, cuts(&[0, 1]));
    assert_eq!(
        poset
            .reduced_graph(&graph.underlying, pos_only)
            .loop_count(),
        0
    );
    let pos_and_thresh = poset.comparable_subset(pos_only, c2);
    assert_eq!(pos_and_thresh, cuts(&[0]));
    let reduced = poset.reduced_graph(&graph.underlying, pos_and_thresh);
    assert_eq!(reduced.loop_count(), 1);
    assert!(poset.crosses(c2, &reduced));
}

// ---------------------------------------------------------------------------------------------
// Boundary-guard expectations of sector weights.
// ---------------------------------------------------------------------------------------------

/// `w^{(I)}_{k,T}` of residue `position` in `plan` for the cut thresholds `thresholds`: the sum,
/// over the kept masks of its block whose component of `position` still subtracts every
/// threshold of `thresholds`, of the Eq. (5) channel products with `eta_position = 0`. An empty
/// `thresholds` gives the weight of the bare residue.
fn sector_weight(
    plan: &CutFamilySectorPlan,
    position: FamilyCutId,
    thresholds: CutMask,
    etas: &TiSlice<FamilyCutId, F<f64>>,
) -> f64 {
    let Some(block) = plan
        .blocks()
        .iter()
        .find(|block| block.cuts.contains(position))
    else {
        return 0.0;
    };
    let powers: TiVec<FamilyCutId, usize> = etas.iter().map(|_| 1).collect();
    let weights = plan
        .channel_weights_for_cuts_with_powers(
            block.cuts,
            [position].into_iter().collect(),
            etas,
            &powers,
            &F(1.0),
        )
        .unwrap();
    block
        .kept_masks
        .iter()
        .filter(|mask| mask.kept.contains(position))
        .filter(|mask| {
            mask.components
                .iter()
                .find(|component| component.cuts.contains(position))
                .is_some_and(|component| thresholds.is_subset(component.remaining_thresholds))
        })
        .map(|mask| weights.product(block, mask.kept).0)
        .sum()
}

/// `w^eff = sum_{I ∋ k} P^{(k)}_I w^{(I)}` of residue `position` for the memberships `u`.
fn expected_weight(
    planner: &SectorPlanner,
    position: FamilyCutId,
    thresholds: CutMask,
    memberships: &[f64],
    etas: &[f64],
) -> f64 {
    let memberships: TiVec<FamilyCutId, F<f64>> = memberships.iter().copied().map(F).collect();
    let etas: TiVec<FamilyCutId, F<f64>> = etas.iter().copied().map(F).collect();
    let distribution = residue_sector_distribution(position, &memberships).unwrap();
    let total = distribution
        .iter()
        .map(|(_, probability)| probability.0)
        .sum::<f64>();
    assert!(
        (total - 1.0).abs() < 1e-14,
        "the sectors of a residue partition unity, got {total}"
    );
    distribution
        .into_iter()
        .map(|(sector, probability)| {
            probability.0
                * sector_weight(&planner.plan(sector).unwrap(), position, thresholds, &etas)
        })
        .sum()
}

#[test]
fn bare_residue_weight_is_exactly_one_in_every_sector() {
    let double_triangle = import(DOUBLE_TRIANGLE);
    let figure_b = import(FIGURE_B_FORWARD);
    for (graph, crossed) in [
        (&double_triangle, &DOUBLE_TRIANGLE_CUTS[..]),
        (&figure_b, &FIGURE_B_CUTS[..]),
    ] {
        let family = family(graph, crossed);
        let planner = SectorPlanner::new(family.ir_connectivity(&graph.underlying));
        let all = family.all_cuts();
        for sector in all.supersets_within(CutMask::EMPTY) {
            let plan = planner.plan(sector).unwrap();
            for position in sector.iter() {
                // Generic E-surface values, with the residue's own cut on shell.
                let etas: TiVec<FamilyCutId, F<f64>> = all
                    .iter()
                    .map(|cut| {
                        if cut == position {
                            F(0.0)
                        } else {
                            F(0.05 + 0.13 * cut.0 as f64)
                        }
                    })
                    .collect();
                let weight = sector_weight(&plan, position, CutMask::EMPTY, &etas);
                assert!(
                    (weight - 1.0).abs() < 1e-14,
                    "residue {} of sector {sector} has bare weight {weight}",
                    position.0
                );
            }
        }
    }
}

#[test]
fn guarded_weights_are_crossing_symmetric_on_threshold_intersections() {
    // Figure (a): the two q q~ cuts 0 and 2 are thresholds of each other, linked by the IR
    // neighbour 1 that both share. On E_0 = E_2 = 0 the counterterm of 2 in the residue of 0 and
    // that of 0 in the residue of 2 carry the same weight whatever the memberships and eta_1,
    // across the bulk, the transition band and the guard of every cut.
    let graph = import(DOUBLE_TRIANGLE);
    let family = family(&graph, &DOUBLE_TRIANGLE_CUTS);
    let planner = SectorPlanner::new(family.ir_connectivity(&graph.underlying));
    let levels = [0.0, 0.35, 1.0];
    for &linking in &levels {
        for &first in &levels[1..] {
            for &last in &levels[1..] {
                for eta in [1e-6, 0.2, 3.0] {
                    let memberships = [first, linking, last];
                    let etas = [0.0, eta, 0.0];
                    let forward =
                        expected_weight(&planner, FamilyCutId(0), cuts(&[2]), &memberships, &etas);
                    let backward =
                        expected_weight(&planner, FamilyCutId(2), cuts(&[0]), &memberships, &etas);
                    println!(
                        "u = {memberships:?}, eta_1 = {eta:e}: w_02 = {forward:.15}, w_20 = \
                         {backward:.15}"
                    );
                    assert!(
                        (forward - backward).abs() < 1e-14,
                        "w_02 = {forward} and w_20 = {backward} differ for u = {memberships:?}, \
                         eta_1 = {eta}"
                    );
                }
            }
        }
    }
}

#[test]
fn twenty_cut_family_plans_lazily_and_covers_its_warm_up_sectors() {
    // A chain of 20 IR-connected cuts, beyond any eager or exhaustive treatment.
    let count = 20;
    let neighbours: TiVec<FamilyCutId, CutMask> = (0..count)
        .map(|cut: usize| {
            [cut.checked_sub(1), (cut + 1 < count).then_some(cut + 1)]
                .into_iter()
                .flatten()
                .map(FamilyCutId)
                .collect()
        })
        .collect();
    let connectivity = IrConnectivity::from_symmetric_neighbours(neighbours);
    let (sectors, complete) = warm_up_sectors(&connectivity, 2);
    assert!(!complete);
    let all = CutMask::all(count);
    let sectors: BTreeSet<CutMask> = sectors.into_iter().collect();
    assert!(sectors.contains(&CutMask::EMPTY) && sectors.contains(&all));
    for first in all.iter() {
        assert!(sectors.contains(&[first].into_iter().collect()));
        assert!(sectors.contains(&all.difference([first].into_iter().collect())));
        for second in all.iter().filter(|&second| second > first) {
            assert!(sectors.contains(&[first, second].into_iter().collect()));
        }
    }
    // The alternating sets are the maximal IR-independent sets of the chain.
    let even: CutMask = all.iter().filter(|cut| cut.0 % 2 == 0).collect();
    assert!(sectors.contains(&even));
    println!("{} warm-up sectors of 2^{count}", sectors.len());
    assert!(sectors.len() < 1 << 12);

    let planner = SectorPlanner::new(connectivity);
    for sector in [all, even, cuts(&[0, 1, 2, 7, 8, 19])] {
        let plan = planner.plan(sector).unwrap();
        for position in sector.iter() {
            let etas: TiVec<FamilyCutId, F<f64>> = all
                .iter()
                .map(|cut| {
                    F(if cut == position {
                        0.0
                    } else {
                        0.1 + 0.01 * cut.0 as f64
                    })
                })
                .collect();
            let weight = sector_weight(&plan, position, CutMask::EMPTY, &etas);
            assert!((weight - 1.0).abs() < 1e-13, "bare weight {weight}");
        }
    }

    // More than 16 transitional cuts make the guard expectation fail closed.
    let memberships: TiVec<FamilyCutId, F<f64>> = (0..count)
        .map(|cut| F(if cut == 0 { 1.0 } else { 0.5 }))
        .collect();
    assert!(matches!(
        residue_sector_distribution(FamilyCutId(0), &memberships),
        Err(BoundaryGuardError::TooManyTransitionalCuts { count: 19 })
    ));
}

#[test]
fn boundary_guard_bands_are_sharp_or_of_positive_width() {
    let parameters = |band| ObservableSectorParameters::try_new(500.0, band, Vec::new());
    for band in [[0.0, 0.0], [0.0, 0.02], [0.005, 0.02]] {
        assert_eq!(parameters(band).unwrap().boundary_guard, band);
    }
    for band in [
        [0.01, 0.01],
        [0.02, 0.005],
        [-0.01, 0.02],
        [0.0, f64::INFINITY],
        [f64::NAN, 0.02],
        [0.0, f64::NAN],
    ] {
        assert!(
            matches!(
                parameters(band),
                Err(ObservableSectorSetupError::InvalidBoundaryGuard { .. })
            ),
            "{band:?} is no boundary guard"
        );
    }
}

// ---------------------------------------------------------------------------------------------
// The generated counterterms selected by the fragments of a cut family.
// ---------------------------------------------------------------------------------------------

/// The cuts of a cross-section graph, grouped, with what the counterterm selection reads.
struct SelectionFixture {
    graph: Graph,
    lmbs: TiVec<LmbIndex, LoopMomentumBasis>,
    cuts: TiVec<CutId, FinalizedCut>,
    cut_esurfaces: TiVec<CutId, Esurface>,
    cut_groups: TiVec<CutGroupId, CutGroup>,
}

/// The runtime thresholds of one residue, by side.
#[derive(Clone, Default)]
struct GeneratedThresholds {
    esurfaces: [Vec<Esurface>; 2],
    subspaces: [Vec<SubspaceData>; 2],
}

impl SelectionFixture {
    /// Every cut of at least two edges, each in a group of its own except the cuts crossing the
    /// edges `merged`, which share one.
    fn new(dot: &str, merged: &[&[usize]]) -> Self {
        let mut cross_section =
            CrossSection::from_graph_list("selection".to_string(), vec![import(dot)]).unwrap();
        let mut supergraph = cross_section.supergraphs.remove(0);
        supergraph.build_lmbs().unwrap();
        let graph = supergraph.graph;
        let cuts: TiVec<CutId, FinalizedCut> = supergraph
            .finalized_cuts
            .into_iter()
            .filter(|cut| cut.cut.nedges(&graph) > 1)
            .collect();
        let cut_esurfaces: TiVec<CutId, Esurface> = cuts
            .iter()
            .map(|cut| {
                Esurface::new_from_cut_left(&graph.underlying, cut, Some(&graph.initial_state_cut))
                    .unwrap()
            })
            .collect();
        let is_merged = |cut: CutId| {
            let crossed = edge_ids(&graph, &cuts[cut].cut.as_subgraph());
            merged
                .iter()
                .any(|edges| edges.iter().copied().collect::<BTreeSet<_>>() == crossed)
        };
        let (shared, single): (Vec<CutId>, Vec<CutId>) =
            cuts.keys().partition(|&cut| is_merged(cut));
        assert_eq!(shared.len(), merged.len());
        let cut_groups = single
            .into_iter()
            .map(|cut| vec![cut])
            .chain((!shared.is_empty()).then_some(shared))
            .map(|cuts| CutGroup {
                related_esurface_group: RaisedEsurfaceGroup {
                    esurface_ids: cuts.iter().map(|cut| EsurfaceID::from(cut.0)).collect(),
                    max_occurence: cuts.len(),
                },
                cuts,
            })
            .collect();
        Self {
            lmbs: supergraph.derived_data.lmbs.unwrap(),
            graph,
            cuts,
            cut_esurfaces,
            cut_groups,
        }
    }

    /// The group of the cut crossing exactly `edges`.
    fn group(&self, edges: &[usize]) -> CutGroupId {
        let edges = edges.iter().copied().collect::<BTreeSet<_>>();
        self.cut_groups
            .iter_enumerated()
            .find(|(_, group)| {
                group
                    .cuts
                    .iter()
                    .any(|&cut| edge_ids(&self.graph, &self.cuts[cut].cut.as_subgraph()) == edges)
            })
            .map(|(group, _)| group)
            .unwrap()
    }

    /// The family of `groups` with every member cut.
    fn family(&self, groups: &[CutGroupId]) -> CutGroupFamily {
        let compatible = groups
            .iter()
            .map(|&group| (group, self.cut_groups[group].cuts.clone()))
            .collect_vec();
        CutGroupFamily::try_new(&self.graph, &self.cuts, &self.cut_groups, &compatible).unwrap()
    }

    /// The orientations in which every edge flows as in some cut that crosses it.
    fn orientations(&self) -> TiVec<OrientationID, EdgeVec<Orientation>> {
        let mut directions: BTreeMap<EdgeIndex, Vec<Orientation>> = BTreeMap::new();
        for cut in &self.cuts {
            for ((_, edge, _), (direction, _)) in self
                .graph
                .iter_edges_of(&cut.cut)
                .zip(cut.cut.iter_edges(&self.graph))
            {
                let known = directions.entry(edge).or_default();
                if !known.contains(&direction) {
                    known.push(direction);
                }
            }
        }
        self.graph
            .iter_edges()
            .map(|(_, edge, _)| {
                directions
                    .get(&edge)
                    .cloned()
                    .unwrap_or_else(|| vec![Orientation::Default])
            })
            .multi_cartesian_product()
            .map(|choice| self.graph.underlying.new_edgevec_from_iter(choice).unwrap())
            .collect()
    }

    /// The subspaces of the two sides of `cut_group` in a common loop-momentum basis.
    fn default_subspaces(&self, cut_group: CutGroupId) -> (SubspaceData, SubspaceData) {
        let cut = &self.cuts[self.cut_groups[cut_group].cuts[0]];
        self.lmbs
            .keys()
            .find_map(|lmb| {
                let side = |side: &SuBitGraph| {
                    SubspaceData::new_with_user_selected_lmb(
                        side.clone(),
                        lmb,
                        &self.graph,
                        &self.lmbs,
                    )
                    .ok()
                };
                let (left, right) = (side(&cut.left)?, side(&cut.right)?);
                left.is_mergable_with(&right, &self.lmbs)
                    .then_some((left, right))
            })
            .unwrap()
    }

    /// The thresholds that generation gives the residue of every group of `family`: for every
    /// cut threshold the default subspace of its side and the spaces of `family` beyond it.
    fn generate(&self, family: &CutGroupFamily) -> TiVec<CutGroupId, GeneratedThresholds> {
        let mut spaces = ObservableSectorSubtractionSpaces::for_cut_groups(
            &self.cut_groups,
            &self.cut_esurfaces,
        );
        spaces.plan_family(&self.graph, family);
        let mut generated: TiVec<CutGroupId, GeneratedThresholds> = self
            .cut_groups
            .iter()
            .map(|_| GeneratedThresholds::default())
            .collect();
        for (position, &group) in family.groups().iter_enumerated() {
            let (left, right) = self.default_subspaces(group);
            for (slot, (side, default)) in RESIDUE_SIDES.into_iter().zip([left, right]).enumerate()
            {
                for (threshold, &threshold_group) in family.groups().iter_enumerated() {
                    if !family.has_threshold(&self.graph, position, side, threshold) {
                        continue;
                    }
                    let esurface = &self.cut_esurfaces[self.cut_groups[threshold_group].cuts[0]];
                    let edges = esurface.energies.iter().copied().sorted().collect_vec();
                    let required = spaces
                        .required_subspaces(
                            &self.graph,
                            &self.lmbs,
                            group,
                            side,
                            &edges,
                            default.parent_lmb_index(),
                        )
                        .unwrap();
                    let signature = default.solve_signature(&self.lmbs);
                    let variants = required
                        .into_iter()
                        .map(|(_, subspace)| subspace)
                        .filter(|subspace| subspace.solve_signature(&self.lmbs) != signature);
                    for subspace in [default.clone()].into_iter().chain(variants) {
                        generated[group].esurfaces[slot].push(esurface.clone());
                        generated[group].subspaces[slot].push(subspace);
                    }
                }
            }
        }
        generated
    }

    /// The group whose E-surface crosses the edges of `esurface`.
    fn target(&self, esurface: &Esurface) -> ThresholdTarget {
        let edges = |surface: &Esurface| surface.energies.iter().copied().collect::<BTreeSet<_>>();
        self.cut_groups
            .iter_enumerated()
            .find(|(_, group)| edges(&self.cut_esurfaces[group.cuts[0]]) == edges(esurface))
            .map_or(ThresholdTarget::Other, |(group, _)| {
                ThresholdTarget::CutGroup(group)
            })
    }

    /// The counterterm candidates of the residue of `group`.
    fn candidates(&self, group: CutGroupId, generated: &GeneratedThresholds) -> ResidueThresholds {
        let defaults = self.default_subspaces(group);
        let variants = generated.variant_subspaces();
        ResidueThresholds::try_new(
            &self.graph,
            &self.lmbs,
            None,
            group,
            &generated.cut_group_thresholds(&defaults, &variants),
            |esurface| Some(self.target(esurface)),
        )
        .unwrap()
    }
}

impl GeneratedThresholds {
    fn variant_subspaces(&self) -> LUVariantSubspaces {
        let [left, right] = self.subspaces.clone();
        LUVariantSubspaces {
            left_variant_ids: TiVec::new(),
            right_variant_ids: TiVec::new(),
            left: left.into(),
            right: right.into(),
        }
    }

    fn cut_group_thresholds<'a>(
        &'a self,
        default_subspaces: &'a (SubspaceData, SubspaceData),
        variants: &'a LUVariantSubspaces,
    ) -> CutGroupThresholds<'a> {
        let [left, right] = &self.esurfaces;
        CutGroupThresholds {
            left,
            right,
            default_subspaces,
            variant_subspaces: Some(variants),
        }
    }
}

#[test]
fn merged_cuts_enclosing_a_threshold_are_a_typed_setup_error() {
    // The cuts before and after the self-energy share one E-surface, and {3, 7, 8} through the
    // self-energy lies to the right of the first and to the left of the second. The paired photons
    // form one edge, so the edges below are the DOT ids minus one.
    let fixture = SelectionFixture::new(NNLO_SELF_ENERGY, &[&[1, 6], &[3, 6]]);
    let graph = &fixture.graph;
    let groups = fixture.cut_groups.keys().collect_vec();
    let family = fixture.family(&groups);
    let position = |edges: &[usize]| {
        let group = fixture.group(edges);
        family
            .groups()
            .iter_enumerated()
            .find(|(_, other)| **other == group)
            .unwrap()
            .0
    };
    let [merged, enclosed, beyond] = [&[1, 6][..], &[2, 6, 7], &[4, 5]].map(position);
    for side in RESIDUE_SIDES {
        assert!(family.has_threshold(graph, merged, side, enclosed));
    }
    assert!(matches!(
        family.threshold_side(graph, merged, enclosed),
        Err(ObservableSectorSetupError::ThresholdOnBothSides { .. })
    ));
    assert_eq!(
        family.threshold_side(graph, merged, beyond).unwrap(),
        Some(ThresholdCountertermSide::Right)
    );
    assert_eq!(
        family.threshold_side(graph, beyond, merged).unwrap(),
        Some(ThresholdCountertermSide::Left)
    );
}

#[test]
fn non_cut_threshold_without_a_contained_subspace_fails_closed() {
    // The right t t~ cut is not selected, so its E-surface is a non-cut threshold of the left
    // residue, subtracted in the loop of edges 4, 5 and 7.
    let fixture = SelectionFixture::new(EPEM_TTX_DOUBLE_TRIANGLE, &[]);
    let (left, right) = (fixture.group(&[3, 6]), fixture.group(&[4, 5]));
    let emission = fixture.group(&[3, 5, 7]);
    let family = fixture.family(&[left, emission]);
    let position = |group| {
        family
            .groups()
            .iter_enumerated()
            .find(|(_, other)| **other == group)
            .unwrap()
            .0
    };
    let defaults = fixture.default_subspaces(left);
    let surfaces = [fixture.cut_esurfaces[fixture.cut_groups[right].cuts[0]].clone()];
    let residue = ResidueThresholds::try_new(
        &fixture.graph,
        &fixture.lmbs,
        None,
        left,
        &CutGroupThresholds {
            left: &[],
            right: &surfaces,
            default_subspaces: &defaults,
            variant_subspaces: None,
        },
        |_| Some(ThresholdTarget::Other),
    )
    .unwrap();
    let resolve = |fragment: CutMask| {
        ResidueSelection::resolve(
            &fixture.graph,
            &family,
            &family.ir_connectivity(&fixture.graph),
            &residue,
            fragment,
            position(left),
        )
    };
    let alone: CutMask = [position(left)].into_iter().collect();
    assert_eq!(
        resolve(alone).unwrap().others,
        BTreeSet::from([(ThresholdCountertermSide::Right, 0)])
    );
    // Deleting the cut {3, 5, 7} opens the loop, so no counterterm fits the fragment.
    let both = alone.union([position(emission)].into_iter().collect());
    assert!(matches!(
        resolve(both),
        Err(ObservableSectorSetupError::UnsupportedNonCutThreshold {
            side: ThresholdCountertermSide::Right,
            threshold: 0,
            fragment,
            ..
        }) if fragment == both
    ));
}

#[test]
fn distinct_deletions_cover_the_loops_of_every_deletion() {
    let fixture = SelectionFixture::new(NNLO_LADDER, &[]);
    let groups = fixture.cut_groups.keys().collect_vec();
    assert_eq!(groups.len(), 9);
    let family = fixture.family(&groups);
    let loops = |deleted: CutMask| {
        edge_ids(
            &fixture.graph,
            family
                .reduced_graph(&fixture.graph, deleted)
                .one_particle_irreducible(),
        )
    };
    for position in family.all_groups().iter() {
        let deletable = family.comparable_subset(family.all_groups(), position);
        let exhaustive: BTreeSet<_> = deletable
            .supersets_within([position].into_iter().collect())
            .map(loops)
            .collect();
        let distinct = family.distinct_deletions(deletable, position);
        assert!(distinct.iter().all(|deleted| deleted.contains(position)));
        assert_eq!(
            distinct.into_iter().map(loops).collect::<BTreeSet<_>>(),
            exhaustive
        );
    }
}

#[test]
fn split_branch_without_a_counterterm_fails_closed() {
    let fixture = SelectionFixture::new(CROSSED_NNLO_LADDER, &[]);
    let groups = fixture.cut_groups.keys().collect_vec();
    let family = fixture.family(&groups);
    let connectivity = family.ir_connectivity(&fixture.graph);
    let generated = fixture.generate(&family);
    let candidates: TiVec<CutGroupId, ResidueThresholds> = generated
        .iter_enumerated()
        .map(|(group, generated)| fixture.candidates(group, generated))
        .collect();
    let mut splits = 0;
    let mut rejected = 0;
    for fragment in family
        .all_groups()
        .supersets_within(CutMask::EMPTY)
        .filter(|&fragment| fragment.len() == 3 && connectivity.blocks(fragment).len() == 1)
    {
        for position in fragment.iter() {
            let group = family.groups()[position];
            let resolve = |residue: &ResidueThresholds| {
                ResidueSelection::resolve(
                    &fixture.graph,
                    &family,
                    &connectivity,
                    residue,
                    fragment,
                    position,
                )
            };
            for (&(side, threshold), selected) in &resolve(&candidates[group]).unwrap().cuts {
                let CutThresholdVariantSelection::Split(branches) = selected else {
                    continue;
                };
                splits += 1;
                let mut missing = generated[group].clone();
                let slot = usize::from(side == ThresholdCountertermSide::Right);
                missing.esurfaces[slot].remove(branches[1].threshold_id);
                missing.subspaces[slot].remove(branches[1].threshold_id);
                match resolve(&fixture.candidates(group, &missing)) {
                    Err(ObservableSectorSetupError::UnsupportedSubtractionSpace { .. }) => {
                        rejected += 1;
                    }
                    Err(error) => panic!("unexpected error {error}"),
                    // Another counterterm may fit the space of the branch, but none is dropped.
                    Ok(selection) => assert!(
                        matches!(
                            &selection.cuts[&(side, threshold)],
                            CutThresholdVariantSelection::Split(other)
                                if other.len() == branches.len()
                        ),
                        "a branch was dropped: {selection:?}"
                    ),
                }
            }
        }
    }
    println!("{splits} split selections, {rejected} of them without a counterterm for a branch");
    assert!(rejected > 0);
}

/// Places the events of exactly the cuts of one sector in the residue's bin, away from every
/// boundary.
struct FixedSector(CutMask);

impl FamilyClassifier<f64> for FixedSector {
    type Geometry = ();

    fn classify(
        &mut self,
        cuts: &TiSlice<FamilyCutId, CutId>,
        _point: &MomentumSample<f64>,
    ) -> Result<FamilyBoundaries<f64, ()>, SectorClassificationError> {
        Ok(cuts
            .keys()
            .map(|cut| CutBoundary {
                in_key: self.0.contains(cut),
                distances: Vec::new(),
                geometry: (),
            })
            .collect())
    }

    fn dual_distances(
        &mut self,
        _cut: CutId,
        _point: &MomentumSample<f64>,
        _geometry: &(),
        _active_indices: &[usize],
    ) -> Result<Vec<HyperDual<F<f64>>>, SectorClassificationError> {
        Ok(Vec::new())
    }
}

#[test]
fn sixteen_cut_family_resolves_intermediate_blocks_on_first_use() {
    let fixture = SelectionFixture::new(N3LO_LADDER, &[]);
    let graph = &fixture.graph;
    let groups = fixture.cut_groups.keys().collect_vec();
    assert_eq!(groups.len(), 16);
    let orientations = fixture.orientations();
    assert_eq!(orientations.len(), 8, "each gluon flows in two directions");

    // The evaluators sum the orientations, so the runtime plans one family of all cuts, in which
    // cuts of no common orientation are unrelated. Generation plans the same family.
    let compatibles = orientations
        .iter()
        .map(|orientation| {
            compatible_groups(
                graph,
                &fixture.cuts,
                &fixture.cut_groups,
                &groups,
                orientation,
            )
        })
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect_vec();
    let family =
        CutGroupFamily::try_new_unified(graph, &fixture.cuts, &fixture.cut_groups, &compatibles)
            .unwrap();
    let generated = fixture.generate(&family);
    let defaults: TiVec<CutGroupId, _> = groups
        .iter()
        .map(|&group| fixture.default_subspaces(group))
        .collect();
    let variants: TiVec<CutGroupId, _> = generated
        .iter()
        .map(GeneratedThresholds::variant_subspaces)
        .collect();
    let runtime = ObservableSectorRuntime::try_new(
        ObservableSectorGraph {
            graph,
            all_lmbs: &fixture.lmbs,
            cuts: &fixture.cuts,
            final_state_pdgs: &fixture
                .cuts
                .iter()
                .map(|_| vec![-6, 6])
                .collect::<TiVec<_, _>>(),
            cut_esurfaces: &fixture.cut_esurfaces,
            cut_groups: &fixture.cut_groups,
            active_cut_groups: &fixture.cuts.iter().map(|_| true).collect::<TiVec<_, _>>(),
            thresholds: generated
                .iter_enumerated()
                .map(|(group, generated)| {
                    generated.cut_group_thresholds(&defaults[group], &variants[group])
                })
                .collect(),
            metadata_registry: None,
            orientations: &orientations,
            orientation_filter: &SubSet::full(orientations.len()),
            selects_orientations: false,
        },
        ObservableSectorParameters::try_new(1000.0, [0.0, 0.0], Vec::new()).unwrap(),
    )
    .unwrap();
    assert!(
        runtime
            .plan_report()
            .contains("the others are validated on first use")
    );

    let kinematics: KinematicsSettings = toml::from_str(
        r#"
e_cm = 1000.0
[externals]
type = "constant"
[externals.data]
momenta = [[1000.0, 0.0, 0.0, 0.0]]
helicities = ["summed_averaged"]
"#,
    )
    .unwrap();
    let momenta = [
        [40.0, -70.0, 110.0],
        [-90.0, 30.0, 60.0],
        [50.0, 80.0, -20.0],
        [210.0, -130.0, 170.0],
    ];
    let point = MomentumSample::new(
        momenta.into_iter().map(three::<f64>).collect(),
        0,
        &kinematics.externals,
        0,
        F(1.0),
        DependentMomentaConstructor::CrossSection,
        None,
    )
    .unwrap();
    let masses = graph.get_real_mass_vector(&load_generic_model("sm"));
    let surfaces = EsurfaceValues {
        cut_esurfaces: &fixture.cut_esurfaces,
        lmb: &graph.loop_momentum_basis,
        masses: &masses,
    };

    // Warm-up covers the sectors of at most 4 cuts and their complements. No IR block of 5 to 11
    // cuts is among them.
    let connectivity = family.ir_connectivity(graph);
    let blocks = family
        .all_groups()
        .supersets_within(CutMask::EMPTY)
        .filter(|&block| (5..=11).contains(&block.len()) && connectivity.blocks(block).len() == 1)
        .collect_vec();
    let (warm_up, _) = warm_up_sectors(&connectivity, 4);
    assert!(!warm_up.iter().any(|sector| blocks.contains(sector)));
    let mut weighted = 0;
    let step = blocks.len() / 64;
    for &block in blocks.iter().step_by(step) {
        for position in block.iter() {
            let cut_group = family.groups()[position];
            let mut weights = GuardedSectorWeights {
                runtime: &runtime,
                graph,
                family: 0,
                cut_group,
                surfaces: &surfaces,
                classifier: FixedSector(block),
            };
            for (side, surfaces) in RESIDUE_SIDES
                .into_iter()
                .zip(&generated[cut_group].esurfaces)
            {
                for threshold in 0..surfaces.len() {
                    assert!(weights.is_subtracted(side, threshold));
                    match weights.weight(side, threshold, &point).unwrap() {
                        SectorCountertermWeight::Weighted(_) => weighted += 1,
                        SectorCountertermWeight::Skipped => {}
                        SectorCountertermWeight::NotANumber(error) => {
                            panic!(
                                "block {block}, cut {position:?}, {side:?} {threshold}: {error:?}"
                            )
                        }
                    }
                }
            }
        }
    }
    println!(
        "{} intermediate blocks, {weighted} weighted counterterms",
        blocks.len()
    );
    assert!(weighted > 0);
}
