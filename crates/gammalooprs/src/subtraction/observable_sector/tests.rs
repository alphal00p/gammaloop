//! Acceptance fixtures reproducing Figures (a), (b) and 5 of the observable-sectored LU
//! threshold-subtraction note.

use std::collections::BTreeSet;
use std::f64::consts::FRAC_1_SQRT_2;

use linnet::half_edge::NodeIndex;
use linnet::half_edge::involution::{EdgeIndex, Hedge};
use linnet::half_edge::subgraph::{ModifySubSet, OrientedCut, SuBitGraph, SubSetOps};
use typed_index_collections::TiVec;

use super::*;
use crate::graph::{FinalizedCut, Graph};
use crate::initialisation::test_initialise;
use crate::momentum::ThreeMomentum;
use crate::momentum::sample::SubspaceData;
use crate::processes::{CrossSectionGraph, CutId};
use crate::utils::{ArbPrec, F, FloatLike, load_generic_model};

const DOUBLE_TRIANGLE: &str =
    include_str!("../../../../../tests/resources/graphs/paper_figure_b1_double_triangle.dot");
const FIGURE_B_FORWARD: &str =
    include_str!("../../../../../tests/resources/graphs/thresh_sub_lu_figure_b_forward.dot");

fn cuts(positions: &[usize]) -> CutMask {
    positions.iter().copied().map(FamilyCutId).collect()
}

fn import(dot: &str) -> Graph {
    test_initialise().unwrap();
    let mut graphs = Graph::import_dot(dot, &load_generic_model("sm")).unwrap();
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

    let mut planner = SectorPlanner::new(connectivity);
    let blocks = |planner: &mut SectorPlanner, active: &[usize]| {
        planner
            .plan(cuts(active))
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
        blocks(&mut planner, &[0, 1]),
        [(
            cuts(&[0, 1]),
            vec![
                (cuts(&[0]), vec![(cuts(&[0]), cuts(&[2]))]),
                (cuts(&[0, 1]), vec![(cuts(&[0, 1]), CutMask::EMPTY)]),
            ]
        )]
    );
    assert_eq!(
        blocks(&mut planner, &[1, 2]),
        [(
            cuts(&[1, 2]),
            vec![
                (cuts(&[2]), vec![(cuts(&[2]), cuts(&[0]))]),
                (cuts(&[1, 2]), vec![(cuts(&[1, 2]), CutMask::EMPTY)]),
            ]
        )]
    );
    assert_eq!(
        blocks(&mut planner, &[1]),
        [(
            cuts(&[1]),
            vec![(cuts(&[1]), vec![(cuts(&[1]), CutMask::EMPTY)])]
        )]
    );
    assert_eq!(
        blocks(&mut planner, &[0, 1, 2]),
        [(
            cuts(&[0, 1, 2]),
            vec![(cuts(&[0, 1, 2]), vec![(cuts(&[0, 1, 2]), CutMask::EMPTY)])]
        )]
    );
    assert!(blocks(&mut planner, &[]).is_empty());
    assert_eq!(
        planner.plan(cuts(&[1])).channel_partners(FamilyCutId(1)),
        cuts(&[0, 2])
    );

    // Each remaining threshold crosses the one-particle-irreducible graph it is subtracted in.
    for active in [cuts(&[0, 1]), cuts(&[1, 2])] {
        for space in planner.plan(active).subtraction_spaces() {
            let reduced = family.reduced_graph(&graph.underlying, space);
            assert_eq!(reduced.loop_count(), 1);
            let plan = planner.plan(active);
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
    let mut planner = SectorPlanner::new(family.ir_connectivity(&graph.underlying));
    let q = 3.0;
    let q_squared = F(q * q);
    let mut evaluated_split_weights = 0;
    for (kx, kz) in slice_grid() {
        let k = [kx, 0.0, kz];
        let plan = planner.plan(slice_sector(kx, kz));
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
fn reduced_graphs_embed_as_threshold_subspaces_and_dot_variants() {
    let graph = import(FIGURE_B_FORWARD);
    let family = family(&graph, &FIGURE_B_CUTS);
    let mut cross_section = CrossSectionGraph::new(graph);
    cross_section.build_lmbs().unwrap();
    let graph = &cross_section.graph;
    let all_lmbs = cross_section.derived_data.lmbs.as_ref().unwrap();
    for (positions, loops) in [(&[0, 2, 3][..], 2), (&[6][..], 2), (&[0][..], 4)] {
        let reduced = family.reduced_graph(&graph.underlying, cuts(positions));
        assert_eq!(reduced.loop_count(), loops);
        let (parent, subspace) = all_lmbs
            .iter_enumerated()
            .find_map(|(parent, _)| {
                reduced
                    .subspace_data(graph, parent, all_lmbs)
                    .ok()
                    .map(|subspace| (parent, subspace))
            })
            .unwrap_or_else(|| panic!("no parent basis embeds G^o for cuts {positions:?}"));
        assert_eq!(subspace.loopcount(), loops);

        let variant = reduced
            .threshold_counterterm_variant(graph, parent, all_lmbs, Some(7))
            .unwrap();
        assert_eq!(variant.group_id, Some(7));
        let basis = variant.subspace.as_ref().unwrap();
        assert_eq!(basis.len(), loops);
        let resolved = SubspaceData::new_from_parent_basis_edges(
            basis,
            reduced.one_particle_irreducible(),
            parent,
            graph,
            all_lmbs,
        )
        .unwrap();
        assert!(resolved.has_equivalent_embedding(&subspace, all_lmbs));
    }
    // Deleting cuts 1, 4 and 7 leaves a forest: no loop can host a subtraction.
    let forest = family.reduced_graph(&graph.underlying, cuts(&[1, 4, 7]));
    assert_eq!(forest.loop_count(), 0);
    let (first_parent, _) = all_lmbs.iter_enumerated().next().unwrap();
    assert!(
        forest
            .threshold_counterterm_variant(graph, first_parent, all_lmbs, None)
            .is_err()
    );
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
fn cross_section_cuts_form_the_same_family() {
    let graph = import(DOUBLE_TRIANGLE);
    let reference = family(&graph, &DOUBLE_TRIANGLE_CUTS);
    let mut universe = graph.full_filter();
    universe.sub(Hedge(0));
    universe.sub(Hedge(1));
    let mut cross_section = CrossSectionGraph::new(graph);
    let underlying = &cross_section.graph.underlying;
    // Selected cuts in reverse order, built from the reference family's sides.
    let selected = reference
        .all_cuts()
        .iter()
        .collect::<Vec<_>>()
        .into_iter()
        .rev()
        .map(|cut| {
            let left = reference.initial_state_side(cut).clone();
            FinalizedCut {
                cut: OrientedCut::from_underlying_strict(
                    reference.cut_hedges(cut).intersection(&left),
                    underlying,
                )
                .unwrap(),
                right: universe.subtract(&left),
                left,
            }
        })
        .collect::<Vec<_>>();
    cross_section.cuts = selected.into();
    let family = CutFamily::from_cross_section_cuts(&cross_section, (0..3).map(CutId)).unwrap();
    assert_eq!(family.input_position(FamilyCutId(0)), 2);
    assert_eq!(
        family.ir_connectivity(&cross_section.graph.underlying),
        reference.ir_connectivity(&cross_section.graph.underlying)
    );
    assert!(CutFamily::from_cross_section_cuts(&cross_section, [CutId(3)]).is_err());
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
