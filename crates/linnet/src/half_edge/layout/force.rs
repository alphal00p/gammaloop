use cgmath::{EuclideanSpace, InnerSpace, Point2, Point3, Vector2, Vector3, Zero};

use crate::half_edge::involution::{EdgeIndex, EdgeVec, Flow, Hedge, HedgeVec};
use crate::half_edge::layout::rng::LayoutRng;
use crate::half_edge::layout::spring::{
    apply_edge_shift_with_groups, apply_route_point_shift, apply_vertex_shift_with_groups,
    binary_unit, directional_force_shift, mean_vector, Constraint, HasPointConstraint,
    LayoutPointIndex, LayoutState, PointConstraint, SpringChargeEnergy,
};
use crate::half_edge::nodestore::Topology;
use crate::half_edge::subgraph::SubSetLike;
use crate::half_edge::swap::Swap;
use crate::half_edge::{NodeIndex, NodeVec};
use rand::{Rng, SeedableRng};
use thiserror::Error;

/// Schedule fraction whose cooled step a drag keeps the rest of the layout at.
pub(super) const DRAG_WARMTH: f64 = 0.3;
/// Where the schedule resumes once a drag ends: a short, cool tail that lets the
/// neighborhood of the dropped point settle.
pub(super) const DRAG_RELEASE: f64 = 0.6;

// FIRE, the Fast Inertial Relaxation Engine (Bitzek et al., PRL 97, 170201, 2006),
// with the semi-implicit integrator of FIRE 2.0 (Guénolé et al., Comput. Mater.
// Sci. 175, 109584, 2020). The constants are the published defaults, except for
// a stronger starting mixing and a lower step ceiling: a drawing is watched
// while it settles, and both keep its points from overshooting visibly.
/// Velocity-to-force mixing right after a restart.
const FIRE_ALPHA_START: f64 = 0.2;
/// Decay of the mixing per accelerating iteration.
const FIRE_F_ALPHA: f64 = 0.99;
/// Growth of the time step per accelerating iteration.
const FIRE_F_INC: f64 = 1.1;
/// Shrinking of the time step when the motion turns uphill.
const FIRE_F_DEC: f64 = 0.5;
/// Downhill iterations after a restart before the time step may grow.
const FIRE_N_MIN: usize = 5;
/// Largest time step, relative to the cooled one.
pub(super) const FIRE_DT_MAX: f64 = 1.5;
/// Smallest time step, relative to the cooled one.
pub(super) const FIRE_DT_MIN: f64 = 0.02;
/// How many times the size fit may grow or shrink the start by
/// [`SIZE_FIT_FACTOR`] while it looks for the size the energy prefers.
const SIZE_FIT_BRACKET: usize = 8;
/// Growth of the start per bracketing step of the size fit.
const SIZE_FIT_FACTOR: f64 = 1.5;
/// Bisections of the bracketed size, each halving its logarithmic uncertainty.
const SIZE_FIT_BISECTIONS: usize = 12;
/// Newton steps that center the start. The centering pull is linear, so one
/// suffices unless other forces change with the position of the whole drawing.
const CENTERING_STEPS: usize = 3;
/// Most iterations that relax the starting depths before the plane moves.
const DEPTH_SETTLING_LIMIT: usize = 200;
/// Depth moves, relative to the natural length, below which starting depths
/// count as settled.
const DEPTH_SETTLING_TOL: f64 = 1e-3;
/// Variance across the line of free starting vertices, relative to the variance
/// along it, below which they count as collinear.
const COLLINEAR: f64 = 1e-6;

#[derive(Debug, Clone, Copy)]
pub struct ForceLayoutConfig {
    pub steps: usize,
    pub epochs: usize,
    pub step: f64,
    pub cool: f64,
    pub max_delta: f64,
    pub early_tol: f64,
    pub seed: u64,
    /// Initial multiplier of raw auxiliary depths (normally 1).
    pub depth_scale: f64,
    /// Fraction of the iteration budget used to collapse depth, in 0..=1 (normally 0.5).
    /// Zero starts planar; one still evaluates the final iteration on the exact plane.
    pub flattening_end: f64,
    /// Initial fraction of the final repulsion coefficients, in 0..=1 (normally 1).
    pub initial_repulsion: f64,
    /// Fraction of the iteration budget used to grow repulsion, in 0..=1 (normally 0.7).
    /// Zero starts with final repulsion; one still reaches it on the final iteration.
    pub repulsion_growth: f64,
}

impl ForceLayoutConfig {
    /// The step that FIRE starts from: `step`, at most the explicit-Euler
    /// stability limit `1 / k_spring` of the springs, beyond which a step only
    /// shakes the plane between the movement clamps. A step is a squared time
    /// step, so a point at rest first moves by the step times its force. A step
    /// that stays infinite moves nothing.
    fn start_step(self, k_spring: f64) -> f64 {
        let stable = if k_spring > 0.0 {
            1.0 / k_spring
        } else {
            f64::INFINITY
        };
        let step = self.step.max(0.0).min(stable);
        if step.is_finite() {
            step
        } else {
            0.0
        }
    }

    fn repulsion_scale(self, iteration: usize, total_iterations: usize) -> f64 {
        let finish = self.repulsion_growth * total_iterations.saturating_sub(1) as f64;
        if iteration as f64 >= finish || self.initial_repulsion == 1.0 {
            1.0
        } else {
            let u = iteration as f64 / finish;
            self.initial_repulsion + (1.0 - self.initial_repulsion) * u * u * (3.0 - 2.0 * u)
        }
    }
}

pub fn force_directed_layout<'a, E, V, H, N>(
    state: &mut LayoutState<'a, E, V, H, N>,
    energy: &SpringChargeEnergy,
    cfg: ForceLayoutConfig,
) where
    E: HasPointConstraint,
    V: HasPointConstraint,
    N: Topology + Clone,
{
    let mut session = ForceLayoutSession::new(state.clone(), *energy, cfg);
    session.run_to_end();
    *state = session.into_state();
}

/// A force solver that can be advanced without reinitializing its random state.
///
/// The session owns the layout state while borrowing the graph that state lays out.
/// Higher-level wrappers can use it for synchronous frame iterators.
pub struct ForceLayoutSession<'a, E, V, H, N>
where
    E: HasPointConstraint,
    V: HasPointConstraint,
    N: Topology + Clone,
{
    state: LayoutState<'a, E, V, H, N>,
    energy: SpringChargeEnergy,
    cfg: ForceLayoutConfig,
    workset: ForceWorkSet,
    forces: ForceBuffers,
    node_z: NodeVec<f64>,
    edge_z: EdgeVec<f64>,
    // Interior depths start on the plane and persist across streamed steps.
    route_z: HedgeVec<Vec<f64>>,
    z_bound: f64,
    iteration: usize,
    /// Fraction of the starting step the cooling schedule has reached.
    cooling: f64,
    fire: Fire,
    flattening_finish: f64,
    total_iterations: usize,
    done: bool,
    last_max_move: f64,
    // Interactive state. Untouched, the session runs exactly its schedule.
    drags: Vec<Drag>,
    held: NodeVec<bool>,
    // Once steered, the layout stays on the plane at full repulsion.
    planar: bool,
    budget: usize,
    // Nothing to move: no budget or no active points.
    idle: bool,
}

/// How a [`ForceLayoutSession`] places its start before the first step.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum StartPlacement {
    /// Scale and center a free start to the size the energy prefers.
    Fit,
    /// Keep the size and place of the start.
    Keep,
    /// Continue the start exactly as it is, on the plane: no jitter against
    /// symmetry, no fitting and no auxiliary depth. An earlier drawing resumes
    /// this way without moving before the first step.
    Warm,
}

/// A point that a force step moves: a vertex, an edge control point, or an
/// interior route point of a half-edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Site {
    Node(NodeIndex),
    Edge(EdgeIndex),
    Route(Hedge, usize),
}

/// A point pulled toward the pointer, each axis toward its coordinate if any.
#[derive(Debug, Clone, Copy)]
struct Drag {
    point: LayoutPointIndex,
    target: [Option<f64>; 2],
}

/// Why a vertex cannot be held in place or released; see
/// [`ForceLayoutSession::set_pinned`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub enum ForcePinError {
    #[error("vertex {0} is outside the graph")]
    OutOfBounds(usize),
    #[error("vertex {0} shares a coordinate with other points and cannot be held alone")]
    Grouped(usize),
}

#[derive(Debug, Clone)]
pub struct ForceLayoutSnapshot {
    pub vertex_points: NodeVec<Point2<f64>>,
    pub edge_points: EdgeVec<Point2<f64>>,
    pub route_points: HedgeVec<Vec<Point2<f64>>>,
    pub iteration: usize,
    pub done: bool,
    pub max_move: f64,
}

impl<'a, E, V, H, N> ForceLayoutSession<'a, E, V, H, N>
where
    E: HasPointConstraint,
    V: HasPointConstraint,
    N: Topology + Clone,
{
    pub fn new(
        state: LayoutState<'a, E, V, H, N>,
        energy: SpringChargeEnergy,
        cfg: ForceLayoutConfig,
    ) -> Self {
        Self::with_placement(state, energy, cfg, StartPlacement::Fit)
    }

    /// A session like [`Self::new`] whose start is placed by `placement`.
    /// [`StartPlacement::Keep`] suits a drawing that is already in shape, such
    /// as a basin of basin hopping, where fitting its size would cost several
    /// energy evaluations and move held vertices.
    /// A session that continues `state` exactly where it is, warm from schedule
    /// fraction `warm_u` as [`Self::reheat`] resumes a finished one. Unlike
    /// [`Self::new`], the start is neither jittered, nor fitted to the size the
    /// energy prefers, nor lifted off the plane, so the first frame is `state`.
    ///
    /// ```
    /// # use cgmath::Point2;
    /// # use linnet::half_edge::builder::HedgeGraphBuilder;
    /// # use linnet::half_edge::layout::force::{ForceLayoutConfig, ForceLayoutSession};
    /// # use linnet::half_edge::layout::spring::{ParamTuning, PointConstraint, SpringChargeEnergy};
    /// # use linnet::half_edge::{HedgeGraph, NodeIndex};
    /// let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
    /// let a = builder.add_node(PointConstraint::default());
    /// let b = builder.add_node(PointConstraint::default());
    /// builder.add_edge(a, b, PointConstraint::default(), false);
    /// let graph: HedgeGraph<_, _> = builder.build();
    /// let energy = SpringChargeEnergy::from_graph(2, 4.0, 4.0, ParamTuning::default());
    /// // A drawing far from the size the energy prefers.
    /// let start = vec![Point2::new(11.0, 13.0), Point2::new(15.0, 13.0)];
    /// let state = graph.new_layout_state(
    ///     start.clone().into(),
    ///     vec![Point2::new(13.0, 13.0)].into(),
    ///     energy.spring_length,
    ///     0.0,
    ///     false,
    /// );
    /// let cfg = ForceLayoutConfig {
    ///     steps: 20,
    ///     epochs: 4,
    ///     step: 0.5,
    ///     cool: 0.8,
    ///     max_delta: 0.4,
    ///     early_tol: 1e-6,
    ///     seed: 1,
    ///     depth_scale: 1.0,
    ///     flattening_end: 0.5,
    ///     initial_repulsion: 1.0,
    ///     repulsion_growth: 0.0,
    /// };
    /// let mut session = ForceLayoutSession::warm(state, energy, cfg, 0.5);
    /// assert_eq!(session.snapshot().vertex_points[NodeIndex(0)], start[0]);
    /// let frame = session.step(1);
    /// assert!(frame.max_move <= 0.4 * energy.spring_length + 1e-12);
    /// ```
    pub fn warm(
        state: LayoutState<'a, E, V, H, N>,
        energy: SpringChargeEnergy,
        cfg: ForceLayoutConfig,
        warm_u: f64,
    ) -> Self {
        let mut session = Self::with_placement(state, energy, cfg, StartPlacement::Warm);
        session.reheat(warm_u);
        session
    }

    pub(super) fn with_placement(
        mut state: LayoutState<'a, E, V, H, N>,
        energy: SpringChargeEnergy,
        cfg: ForceLayoutConfig,
        placement: StartPlacement,
    ) -> Self {
        assert!(cfg.depth_scale.is_finite() && cfg.depth_scale >= 0.0);
        assert!((0.0..=1.0).contains(&cfg.flattening_end));
        assert!((0.0..=1.0).contains(&cfg.initial_repulsion));
        assert!((0.0..=1.0).contains(&cfg.repulsion_growth));
        state.synchronize_grouped_coordinates();
        let mut rng = LayoutRng::seed_from_u64(cfg.seed);
        let workset = ForceWorkSet::new(&state);
        let total_iterations = cfg.steps.saturating_mul(cfg.epochs);
        let step_size = cfg.step.max(0.0);

        // Break perfect symmetry (e.g., all x=0) so radial forces can separate axes.
        // Directional forces need no jitter and must leave unconstrained axes unchanged.
        let radial_forces = [
            energy.k_spring,
            energy.c_vv,
            energy.dangling_charge,
            energy.dangling_centroid_charge,
            energy.c_ev,
            energy.c_ee_local,
            energy.c_center,
        ]
        .into_iter()
        .any(|strength| strength != 0.0)
            || energy.external_pull != 0.0 && !state.external_flows_are_mixed();
        // At most a spring length, however large the step: a longer jitter
        // would scatter the start beyond any spring's reach.
        let jitter = (1e-3 * energy.spring_length * step_size).min(energy.spring_length.abs());
        if placement != StartPlacement::Warm
            && total_iterations > 0
            && jitter.is_finite()
            && jitter > 0.0
            && radial_forces
        {
            spread_collinear_start(&mut state, &mut rng, &workset);
            apply_initial_jitter(&mut state, &mut rng, jitter, &workset);
        }
        let z_spread = 10.0 * energy.spring_length.abs();
        // Unspecified entries without a directly movable planar axis stay on the
        // layout plane instead of being stranded at random z. Explicit depths are
        // independent of XY constraints, and hard pins are never randomized.
        let node_z = init_node_z(
            &mut rng,
            &state.vertex_depths,
            z_spread,
            &workset.movable_node_depth,
        );
        let edge_z = init_edge_z(
            &mut rng,
            &state.edge_depths,
            z_spread,
            &workset.movable_edge_depth,
        );
        let route_z = state
            .graph
            .new_hedgevec(|h, _| vec![0.0; state.route_points[h].len()]);
        let z_bound = workset
            .active_nodes
            .iter()
            .map(|&node| &node_z[node])
            .chain(workset.active_edges.iter().map(|&edge| &edge_z[edge]))
            .fold(z_spread, |bound, z| bound.max(z.abs()));
        let no_active_points = workset.active_nodes.is_empty() && workset.active_edges.is_empty();

        let held = vec![false; node_z.len().0].into();
        let forces = ForceBuffers::new(&state);
        let fire = Fire::new(&state, cfg.start_step(energy.k_spring).sqrt());
        let mut session = Self {
            state,
            energy,
            cfg,
            workset,
            forces,
            node_z,
            edge_z,
            route_z,
            z_bound,
            iteration: 0,
            cooling: 1.0,
            fire,
            flattening_finish: cfg.flattening_end * total_iterations.saturating_sub(1) as f64,
            total_iterations,
            done: total_iterations == 0 || no_active_points,
            last_max_move: 0.0,
            drags: Vec::new(),
            held,
            planar: placement == StartPlacement::Warm,
            budget: total_iterations,
            idle: total_iterations == 0 || no_active_points,
        };
        if !session.idle && session.cooled_dt() > 0.0 {
            // A fixed axis gives the drawing its place and size.
            if placement == StartPlacement::Fit && radial_forces && !session.anchored() {
                session.fit_size();
                session.center_start();
            }
            if session.scale(0) != 0.0 {
                session.settle_depth();
            }
        }
        session
    }

    /// The depth multiplier of `iteration`: virtual depth breaks symmetry, but its
    /// separation disappears in the drawing. It collapses smoothly within the
    /// cooling schedule, leaving the remaining iterations to relax projected
    /// overlaps on the exact plane without a restart.
    fn scale(&self, iteration: usize) -> f64 {
        if self.planar || iteration as f64 >= self.flattening_finish {
            0.0
        } else {
            let u = iteration as f64 / self.flattening_finish;
            self.cfg.depth_scale * (1.0 - u).powi(2) * (1.0 + 2.0 * u)
        }
    }

    /// How far the schedule has brought the energy to its final form at the
    /// depth `scale` and `repulsion_scale`: 0 at the start, 1 once the depth is
    /// gone and the repulsion has grown in full.
    fn schedule_share(&self, scale: f64, repulsion_scale: f64) -> f64 {
        let depth = if self.cfg.depth_scale == 0.0 {
            1.0
        } else {
            1.0 - scale / self.cfg.depth_scale
        };
        let repulsion = if self.cfg.initial_repulsion == 1.0 {
            1.0
        } else {
            (repulsion_scale - self.cfg.initial_repulsion) / (1.0 - self.cfg.initial_repulsion)
        };
        depth.min(repulsion).clamp(0.0, 1.0)
    }

    /// The energy with every repulsive coefficient multiplied by
    /// `repulsion_scale`, while springs and pulling stay fixed.
    fn repelled_energy(&self, repulsion_scale: f64) -> SpringChargeEnergy {
        let mut energy = self.energy;
        energy.c_vv *= repulsion_scale;
        energy.c_ev *= repulsion_scale;
        energy.c_ee_local *= repulsion_scale;
        energy.dangling_charge *= repulsion_scale;
        energy.dangling_centroid_charge *= repulsion_scale;
        energy
    }

    /// Whether a fixed axis of an active point holds the drawing in place.
    fn anchored(&self) -> bool {
        let fixed = |constraints: &PointConstraint| {
            matches!(constraints.x, Constraint::Fixed) || matches!(constraints.y, Constraint::Fixed)
        };
        self.workset
            .active_nodes
            .iter()
            .any(|&node| fixed(self.state.graph[node].point_constraint()))
            || self
                .workset
                .active_edges
                .iter()
                .any(|&edge| fixed(self.state.graph[edge].point_constraint()))
    }

    /// Scale the freely movable points about their centroid to the size the
    /// planar energy prefers, where its forces neither push them apart nor pull
    /// them together on balance. A start at another size first rushes in or out
    /// as a whole while it takes its shape, then comes back part of the way. A
    /// start more than [`SIZE_FIT_BRACKET`] growths away from that size, an
    /// energy without one, or a start so far out that its centroid, a scaled
    /// position or the forces there overflow, keeps its size.
    fn fit_size(&mut self) {
        let points: Vec<_> = self
            .workset
            .movable_nodes
            .iter()
            .map(|&node| LayoutPointIndex::Node(node))
            .chain(
                self.workset
                    .movable_edges
                    .iter()
                    .map(|&edge| LayoutPointIndex::Edge(edge)),
            )
            .filter(|&point| {
                let constraints = match point {
                    LayoutPointIndex::Node(node) => self.state.graph[node].point_constraint(),
                    LayoutPointIndex::Edge(edge) => self.state.graph[edge].point_constraint(),
                };
                can_shift_axis(constraints.x, point) && can_shift_axis(constraints.y, point)
            })
            .collect();
        if points.len() < 2 {
            return;
        }
        let position = |state: &LayoutState<'a, E, V, H, N>, point| match point {
            LayoutPointIndex::Node(node) => state.vertex_points[node],
            LayoutPointIndex::Edge(edge) => state.edge_points[edge],
        };
        let centroid = Point2::from_vec(mean_vector(
            points
                .iter()
                .map(|&point| position(&self.state, point).to_vec()),
        ));
        let offsets: Vec<_> = points
            .iter()
            .map(|&point| position(&self.state, point) - centroid)
            .collect();
        if !offsets
            .iter()
            .all(|offset| offset.x.is_finite() && offset.y.is_finite())
        {
            return;
        }
        let energy = self.repelled_energy(self.cfg.repulsion_scale(0, self.total_iterations));
        // How strongly the forces push the points apart at `size` times their
        // starting offsets: minus the derivative of the energy along the scaling.
        // `None` where a scaled position, its shift or that push overflows; the
        // points then stay where they were when a scaled position overflows.
        let expansion = |session: &mut Self, size: f64| -> Option<f64> {
            let shifts = points
                .iter()
                .zip(&offsets)
                .map(|(&point, &offset)| {
                    let shift = centroid + offset * size - position(&session.state, point);
                    (shift.x.is_finite() && shift.y.is_finite()).then_some(shift)
                })
                .collect::<Option<Vec<_>>>()?;
            for (&point, &shift) in points.iter().zip(&shifts) {
                match point {
                    LayoutPointIndex::Node(node) => {
                        apply_vertex_shift_with_groups(&mut session.state, node, shift)
                    }
                    LayoutPointIndex::Edge(edge) => {
                        apply_edge_shift_with_groups(&mut session.state, edge, shift)
                    }
                };
            }
            session.forces.compute(
                &session.state,
                &energy,
                (&session.node_z, &session.edge_z, &session.route_z),
                0.0,
                &session.workset,
            );
            let push = points
                .iter()
                .zip(&offsets)
                .map(|(&point, offset)| {
                    let force = match point {
                        LayoutPointIndex::Node(node) => session.forces.vertices[node],
                        LayoutPointIndex::Edge(edge) => session.forces.edges[edge],
                    };
                    force.x * offset.x + force.y * offset.y
                })
                .sum::<f64>();
            push.is_finite().then_some(push)
        };
        // An overflowing push at the starting size leaves the points where they
        // start.
        let Some(outward) = expansion(self, 1.0).map(|push| push > 0.0) else {
            return;
        };
        let (mut small, mut large) = (1.0_f64, 1.0_f64);
        let mut bracketed = Some(false);
        for _ in 0..SIZE_FIT_BRACKET {
            bracketed = if outward {
                (small, large) = (large, large * SIZE_FIT_FACTOR);
                expansion(self, large).map(|push| push <= 0.0)
            } else {
                (small, large) = (small / SIZE_FIT_FACTOR, small);
                expansion(self, small).map(|push| push >= 0.0)
            };
            if bracketed != Some(false) {
                break;
            }
        }
        if bracketed != Some(true) {
            expansion(self, 1.0);
            return;
        }
        for _ in 0..SIZE_FIT_BISECTIONS {
            let size = (small * large).sqrt();
            match expansion(self, size) {
                Some(push) if push > 0.0 => small = size,
                Some(_) => large = size,
                None => {
                    expansion(self, 1.0);
                    return;
                }
            }
        }
        if expansion(self, (small * large).sqrt()).is_none() {
            expansion(self, 1.0);
        }
    }

    /// Move the whole start to where the centering pull balances every other
    /// force on it as a whole. Only that weak pull holds an unanchored drawing in
    /// place, so an off-center start drifts there as one, and an inertial solver
    /// would feed that drift into the drawing's own shape.
    fn center_start(&mut self) {
        let nodes = self.workset.active_nodes.len() as f64;
        if self.energy.c_center <= 0.0 || nodes == 0.0 {
            return;
        }
        let energy = self.repelled_energy(self.cfg.repulsion_scale(0, self.total_iterations));
        for _ in 0..CENTERING_STEPS {
            self.forces.compute(
                &self.state,
                &energy,
                (&self.node_z, &self.edge_z, &self.route_z),
                0.0,
                &self.workset,
            );
            // Forces between points cancel in the sum, and the centering pull on
            // every vertex grows by c_center per unit of shift.
            let net = self
                .workset
                .movable_nodes
                .iter()
                .map(|&node| self.forces.vertices[node])
                .chain(
                    self.workset
                        .movable_edges
                        .iter()
                        .map(|&edge| self.forces.edges[edge]),
                )
                .chain(
                    self.workset
                        .movable_routes
                        .iter()
                        .map(|&(hedge, point)| self.forces.routes[hedge][point]),
                )
                .fold(Vector2::zero(), |sum, force| {
                    sum + Vector2::new(force.x, force.y)
                });
            let shift = net / (self.energy.c_center * nodes);
            // Overflowing forces leave no balance to move to.
            if !(shift.x.is_finite() && shift.y.is_finite()) {
                return;
            }
            for &node in &self.workset.movable_nodes {
                let constraints = self.state.graph[node].point_constraint();
                let point = LayoutPointIndex::Node(node);
                let own = Vector2::new(
                    if can_shift_axis(constraints.x, point) {
                        shift.x
                    } else {
                        0.0
                    },
                    if can_shift_axis(constraints.y, point) {
                        shift.y
                    } else {
                        0.0
                    },
                );
                apply_vertex_shift_with_groups(&mut self.state, node, own);
            }
            for &edge in &self.workset.movable_edges {
                let constraints = self.state.graph[edge].point_constraint();
                let point = LayoutPointIndex::Edge(edge);
                let own = Vector2::new(
                    if can_shift_axis(constraints.x, point) {
                        shift.x
                    } else {
                        0.0
                    },
                    if can_shift_axis(constraints.y, point) {
                        shift.y
                    } else {
                        0.0
                    },
                );
                apply_edge_shift_with_groups(&mut self.state, edge, own);
            }
            for &(hedge, point) in &self.workset.movable_routes {
                apply_route_point_shift(&mut self.state, hedge, point, shift);
            }
        }
    }

    /// Relax the random starting depths while the plane holds still. They start
    /// up to ten natural lengths apart, so every spring would first pull the
    /// drawing together in the plane, only for repulsion to push it apart again
    /// as the depth collapses. Settled depths keep the random order that breaks
    /// symmetry, but only the separation that the springs accept. Interior route
    /// points stay on the plane, where they start.
    fn settle_depth(&mut self) {
        let scale = self.scale(0);
        let energy = self.repelled_energy(self.cfg.repulsion_scale(0, self.total_iterations));
        let tolerance = DEPTH_SETTLING_TOL * self.energy.spring_length;
        let cooled_dt = self.cooled_dt();
        for _ in 0..DEPTH_SETTLING_LIMIT {
            self.forces.compute(
                &self.state,
                &energy,
                (&self.node_z, &self.edge_z, &self.route_z),
                scale,
                &self.workset,
            );
            self.forces.keep_depth();
            self.fire.integrate(
                &self.forces,
                &self.workset,
                FIRE_DT_MIN * cooled_dt,
                FIRE_DT_MAX * cooled_dt,
            );
            if self.move_points(scale) < tolerance {
                break;
            }
        }
        self.fire.restart();
        self.fire.dt = cooled_dt;
    }

    pub fn step(&mut self, iterations: usize) -> ForceLayoutSnapshot {
        for _ in 0..iterations {
            if self.done {
                break;
            }
            self.advance();
        }
        self.snapshot()
    }

    /// Run the schedule to its end. A drag would outlast any budget, so this
    /// lets go of it first, as [`Self::clear_drag`] does.
    pub fn run_to_end(&mut self) {
        self.clear_drag();
        while !self.done {
            self.advance();
        }
    }

    pub fn snapshot(&self) -> ForceLayoutSnapshot {
        ForceLayoutSnapshot {
            vertex_points: self.state.vertex_points.clone(),
            edge_points: self.state.edge_points.clone(),
            route_points: self.state.route_points.clone(),
            iteration: self.iteration,
            done: self.done(),
            max_move: self.last_max_move,
        }
    }

    /// Whether further steps would change nothing: the schedule has ended and
    /// nothing is dragged. Dragging, releasing a drag and [`Self::reheat`]
    /// clear this at once, before the next [`Self::step`]. See the example on
    /// [`Self::set_drag_node`].
    #[must_use]
    pub fn done(&self) -> bool {
        self.done && self.drags.is_empty()
    }

    /// Pull vertex `node` toward `target` on the following steps, while the rest
    /// of the layout relaxes on the plane around it. Fixed axes stay, and a
    /// grouped axis moves its whole group. Unknown vertices and non-finite
    /// targets are ignored.
    ///
    /// ```
    /// # use cgmath::Point2;
    /// # use linnet::half_edge::builder::HedgeGraphBuilder;
    /// # use linnet::half_edge::layout::force::{ForceLayoutConfig, ForceLayoutSession};
    /// # use linnet::half_edge::layout::spring::{ParamTuning, PointConstraint, SpringChargeEnergy};
    /// # use linnet::half_edge::{HedgeGraph, NodeIndex};
    /// # let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
    /// # let a = builder.add_node(PointConstraint::default());
    /// # let b = builder.add_node(PointConstraint::default());
    /// # builder.add_edge(a, b, PointConstraint::default(), false);
    /// # let graph: HedgeGraph<_, _> = builder.build();
    /// # let energy = SpringChargeEnergy::from_graph(2, 4.0, 4.0, ParamTuning::default());
    /// # let state = graph.new_layout_state(
    /// #     vec![Point2::new(0.0, 0.0), Point2::new(1.0, 0.0)].into(),
    /// #     vec![Point2::new(0.5, 0.0)].into(),
    /// #     energy.spring_length,
    /// #     0.0,
    /// #     false,
    /// # );
    /// # let cfg = ForceLayoutConfig {
    /// #     steps: 20, epochs: 5, step: 0.05, cool: 0.85, max_delta: 1.0, early_tol: 1e-9,
    /// #     seed: 1, depth_scale: 0.0, flattening_end: 0.0, initial_repulsion: 1.0,
    /// #     repulsion_growth: 0.0,
    /// # };
    /// let mut session = ForceLayoutSession::new(state, energy, cfg);
    /// session.run_to_end();
    /// session.set_drag_node(NodeIndex(0), Point2::new(-3.0, 2.0));
    /// assert!(!session.done());
    /// let frame = session.step(40);
    /// assert!((frame.vertex_points[NodeIndex(0)] - Point2::new(-3.0, 2.0)).x.abs() < 1e-9);
    /// session.clear_drag();
    /// session.set_pinned(NodeIndex(0), true)?;
    /// session.run_to_end();
    /// assert!(session.is_pinned(NodeIndex(0)));
    /// assert_eq!(session.snapshot().vertex_points[NodeIndex(0)], Point2::new(-3.0, 2.0));
    /// session.clear_pins();
    /// session.reheat(0.25);
    /// assert!(!session.done());
    /// # Ok::<(), linnet::half_edge::layout::force::ForcePinError>(())
    /// ```
    pub fn set_drag_node(&mut self, node: NodeIndex, target: Point2<f64>) {
        if node.0 < self.state.vertex_points.len().0 {
            self.drag(vec![Drag {
                point: LayoutPointIndex::Node(node),
                target: [Some(target.x), Some(target.y)],
            }]);
        }
    }

    /// Pull the control point of `edge` toward `target`: the middle of an
    /// internal edge or the free tip of a dangling one. See [`Self::set_drag_node`].
    pub fn set_drag_edge(&mut self, edge: EdgeIndex, target: Point2<f64>) {
        if edge.0 < self.state.edge_points.len().0 {
            self.drag(vec![Drag {
                point: LayoutPointIndex::Edge(edge),
                target: [Some(target.x), Some(target.y)],
            }]);
        }
    }

    /// Pull the tips of two dangling edges, such as the copies of a leg glued
    /// across a seam, to heights `heights`, one for each edge, leaving their
    /// horizontal positions to the layout. See [`Self::set_drag_node`].
    pub fn set_drag_seam_pair(&mut self, edges: [EdgeIndex; 2], heights: [f64; 2]) {
        if edges
            .iter()
            .all(|edge| edge.0 < self.state.edge_points.len().0)
        {
            self.drag(
                edges
                    .into_iter()
                    .zip(heights)
                    .map(|(edge, y)| Drag {
                        point: LayoutPointIndex::Edge(edge),
                        target: [None, Some(y)],
                    })
                    .collect(),
            );
        }
    }

    fn drag(&mut self, drags: Vec<Drag>) {
        let finite = drags
            .iter()
            .flat_map(|drag| drag.target)
            .flatten()
            .all(f64::is_finite);
        if self.idle || !finite {
            return;
        }
        self.drags = drags;
        self.planar = true;
        self.done = false;
        self.keep_warm();
    }

    /// Let go of whatever is dragged, leaving a short, cool relaxation tail; see
    /// the example on [`Self::set_drag_node`].
    pub fn clear_drag(&mut self) {
        if !self.drags.is_empty() {
            self.drags.clear();
            self.reheat(DRAG_RELEASE);
        }
    }

    /// Hold `node` where it is, or release it. Unlike a fixed position from the
    /// graph, a held vertex can be released again; releasing does not resume a
    /// finished layout by itself, see [`Self::reheat`]. The example on
    /// [`Self::set_drag_node`] pins a dropped vertex.
    ///
    /// # Errors
    /// Fails for vertices outside the graph and for vertices that share a
    /// grouped coordinate, which the group, not the vertex, places.
    pub fn set_pinned(&mut self, node: NodeIndex, pinned: bool) -> Result<(), ForcePinError> {
        if node.0 >= self.held.len().0 {
            return Err(ForcePinError::OutOfBounds(node.0));
        }
        let constraints = self.state.graph[node].point_constraint();
        if [constraints.x, constraints.y]
            .into_iter()
            .any(|constraint| matches!(constraint, Constraint::Grouped(..)))
        {
            return Err(ForcePinError::Grouped(node.0));
        }
        self.held[node] = pinned;
        Ok(())
    }

    /// Move `node` to `target` at once and hold it there, as a drag to `target`
    /// followed by [`Self::set_pinned`] would. Fixed axes stay, and a non-finite
    /// target leaves the vertex where it is.
    ///
    /// # Errors
    /// Fails like [`Self::set_pinned`].
    pub fn hold_at(&mut self, node: NodeIndex, target: Point2<f64>) -> Result<(), ForcePinError> {
        self.set_pinned(node, true)?;
        if target.x.is_finite() && target.y.is_finite() {
            let shift = target - self.state.vertex_points[node];
            self.state
                .drag_constrained(LayoutPointIndex::Node(node), shift);
        }
        Ok(())
    }

    /// Whether `node` is held by [`Self::set_pinned`], as in the example on
    /// [`Self::set_drag_node`].
    #[must_use]
    pub fn is_pinned(&self, node: NodeIndex) -> bool {
        node.0 < self.held.len().0 && self.held[node]
    }

    /// Release every vertex held by [`Self::set_pinned`]; see the example on
    /// [`Self::set_drag_node`].
    pub fn clear_pins(&mut self) {
        for (_, held) in self.held.iter_mut() {
            *held = false;
        }
    }

    /// Resume the cooling schedule on the plane from fraction `warm_u` in
    /// `[0, 1)`: the step cools as it would have by then, and the rest of the
    /// iteration budget remains. The relaxation restarts from rest, so no
    /// momentum carries over into the new equilibrium. Depth is gone for good,
    /// so a finished layout moves into it without unfolding again. See the
    /// example on [`Self::set_drag_node`].
    pub fn reheat(&mut self, warm_u: f64) {
        if self.idle {
            return;
        }
        let warm_u = if warm_u.is_nan() {
            0.0
        } else {
            warm_u.clamp(0.0, 0.95)
        };
        self.planar = true;
        self.done = false;
        self.cooling = self.warm_cooling(warm_u);
        self.fire.restart();
        self.fire.dt = self.cooled_dt();
        let remaining = ((1.0 - warm_u) * self.budget as f64).ceil() as usize;
        self.total_iterations = self.iteration + remaining.max(1);
    }

    /// The fraction of the starting step the schedule cools to by `warm_u`.
    fn warm_cooling(&self, warm_u: f64) -> f64 {
        self.cfg.cool.max(0.0).powf(warm_u * self.cfg.epochs as f64)
    }

    /// The time step of the current cooling: the root of the cooled step.
    fn cooled_dt(&self) -> f64 {
        (self.cfg.start_step(self.energy.k_spring) * self.cooling).sqrt()
    }

    /// Keep a drag's surroundings at least as warm as [`DRAG_WARMTH`], so the
    /// layout follows the pointer instead of a cooled-down step.
    fn keep_warm(&mut self) {
        self.cooling = self.cooling.max(self.warm_cooling(DRAG_WARMTH));
        self.fire.dt = self.fire.dt.max(self.cooled_dt());
    }

    /// Move a dragged point toward its target by at most the movement clamp.
    /// Returns how far it moved.
    fn pull(&mut self, drag: Drag) -> f64 {
        let position = |state: &LayoutState<'a, E, V, H, N>| match drag.point {
            LayoutPointIndex::Node(node) => state.vertex_points[node],
            LayoutPointIndex::Edge(edge) => state.edge_points[edge],
        };
        let before = position(&self.state);
        let [x, y] = drag.target;
        let wanted = Vector3::new(
            x.map_or(0.0, |x| x - before.x),
            y.map_or(0.0, |y| y - before.y),
            0.0,
        );
        let shift = clamp_shift3(wanted, self.cfg.max_delta);
        self.state
            .drag_constrained(drag.point, Vector2::new(shift.x, shift.y));
        (position(&self.state) - before).magnitude()
    }

    pub fn into_state(mut self) -> LayoutState<'a, E, V, H, N> {
        for &idx in &self.workset.active_nodes {
            self.state.vertex_depths[idx] = Some(self.node_z[idx]);
        }
        for &idx in &self.workset.active_edges {
            self.state.edge_depths[idx] = Some(self.edge_z[idx]);
        }
        self.state
    }

    fn advance(&mut self) {
        let iteration = self.iteration;
        let scale = self.scale(iteration);
        // Continue from a compact layout to the final repulsion, without changing
        // coordinates, spring lengths, endpoint pull, or the cooling schedule.
        let repulsion_scale = if self.planar {
            1.0
        } else {
            self.cfg.repulsion_scale(iteration, self.total_iterations)
        };
        let energy = self.repelled_energy(repulsion_scale);
        self.forces.compute(
            &self.state,
            &energy,
            (&self.node_z, &self.edge_z, &self.route_z),
            scale,
            &self.workset,
        );
        if self.state.directional_force != 0.0 {
            for &idx in &self.workset.movable_nodes {
                let bias = directional_force_shift(
                    self.state.graph[idx].point_constraint(),
                    LayoutPointIndex::Node(idx),
                    self.state.vertex_points[idx],
                    self.state.directional_force,
                );
                self.forces.vertices[idx] += Vector3::new(bias.x, bias.y, 0.0);
            }
            for &idx in &self.workset.movable_edges {
                let bias = directional_force_shift(
                    self.state.graph[idx].point_constraint(),
                    LayoutPointIndex::Edge(idx),
                    self.state.edge_points[idx],
                    self.state.directional_force,
                );
                self.forces.edges[idx] += Vector3::new(bias.x, bias.y, 0.0);
            }
        }
        // Only the pointer moves a dragged axis: an ordinary force along it
        // could cancel the clamped pull and stall the point short of the
        // pointer, and momentum would carry it past. The force reaches the axis
        // through the point that carries it.
        for drag in &self.drags {
            let carriers = match drag.point {
                LayoutPointIndex::Node(node) => self.workset.node_targets[node],
                LayoutPointIndex::Edge(edge) => self.workset.edge_targets[edge],
            };
            for (axis, (target, carrier)) in drag.target.into_iter().zip(carriers).enumerate() {
                let (force, velocity) = match (target, carrier) {
                    (Some(_), Some(LayoutPointIndex::Node(node))) => {
                        (&mut self.forces.vertices[node], &mut self.fire.nodes[node])
                    }
                    (Some(_), Some(LayoutPointIndex::Edge(edge))) => {
                        (&mut self.forces.edges[edge], &mut self.fire.edges[edge])
                    }
                    _ => continue,
                };
                force[axis] = 0.0;
                velocity[axis] = 0.0;
            }
        }
        for &idx in &self.workset.movable_nodes {
            if self.held[idx] {
                self.forces.vertices[idx] = Vector3::zero();
                self.fire.nodes[idx] = Vector3::zero();
            }
        }
        // Momentum is only meaningful on a fixed energy: while the schedule still
        // collapses depth or grows repulsion, the minimum moves under the points
        // and full inertia would carry them past it. Until the energy is final,
        // the points keep only the share of their velocity that the schedule
        // has completed, at the cooled step: steepest descent at the start,
        // easing into the glide instead of lurching into it once the energy is
        // final.
        let cooled_dt = self.cooled_dt();
        if scale != 0.0 || repulsion_scale != 1.0 {
            self.fire.brake(self.schedule_share(scale, repulsion_scale));
            self.fire.dt = cooled_dt;
        }
        self.fire.integrate(
            &self.forces,
            &self.workset,
            FIRE_DT_MIN * cooled_dt,
            FIRE_DT_MAX * cooled_dt,
        );
        let mut max_move = self.move_points(scale);
        // The pointer has the last word over a dragged point's own forces.
        for index in 0..self.drags.len() {
            max_move = max_move.max(self.pull(self.drags[index]));
        }
        let dragging = !self.drags.is_empty();

        self.iteration += 1;
        let epoch_end = self.cfg.steps != 0 && self.iteration.is_multiple_of(self.cfg.steps);
        // A drag outlasts the budget; releasing it grants a new one.
        let budget_end = self.iteration >= self.total_iterations && !dragging;
        // A restarted point moves by less than its force would carry it, so the
        // forces, scaled by the cooled step, must be as small as the moves.
        let step = cooled_dt * cooled_dt;
        let stationary = step <= 0.0
            || max_move.max(step * self.forces.max_force(&self.workset)) < self.cfg.early_tol;
        // Continuous forces cannot easily exchange points sharing a constrained
        // line. Try the same discrete coordinate move as annealing once planar,
        // including before an apparent convergence or the final budgeted step.
        // Exchanges would make a dragged point jump away from the pointer.
        let swap_move = if scale == 0.0 && !dragging && (epoch_end || budget_end || stationary) {
            self.state
                .improve_constrained_lines(&energy, Some(&self.held))
        } else {
            0.0
        };
        // An exchange jumps points: their momentum belongs to the old order.
        if swap_move > 0.0 {
            self.fire.restart();
        }
        max_move = max_move.max(swap_move);
        self.last_max_move = max_move;
        // Even a zero/underflowed step must reach the final planar force settings.
        // An accepted exchange gets another chance to settle or improve ordering.
        if !dragging
            && (scale == 0.0 && repulsion_scale == 1.0 && stationary && swap_move == 0.0
                || budget_end)
        {
            self.done = true;
        }
        if epoch_end {
            self.cooling = (self.cooling * self.cfg.cool).max(0.0);
        }
        if dragging {
            self.keep_warm();
        }
    }

    /// Move every free point by its FIRE velocity over the current time step,
    /// in depth too while `scale` keeps it, and return the longest move.
    fn move_points(&mut self, scale: f64) -> f64 {
        let max_delta = self.cfg.max_delta;
        let dt = self.fire.dt;
        let mut max_move = 0.0_f64;
        for &idx in &self.workset.movable_nodes {
            if self.held[idx] {
                continue;
            }
            let depth = scale != 0.0 && self.workset.movable_node_depth[idx];
            let mut shift = Fire::shift(&mut self.fire.nodes[idx], dt, max_delta, depth);
            if depth {
                self.node_z[idx] = Fire::bound_depth(&mut shift, self.node_z[idx], self.z_bound);
            }
            apply_vertex_shift_with_groups(&mut self.state, idx, Vector2::new(shift.x, shift.y));
            max_move = max_move.max(shift.magnitude());
        }
        for &idx in &self.workset.movable_edges {
            let depth = scale != 0.0 && self.workset.movable_edge_depth[idx];
            let mut shift = Fire::shift(&mut self.fire.edges[idx], dt, max_delta, depth);
            if depth {
                self.edge_z[idx] = Fire::bound_depth(&mut shift, self.edge_z[idx], self.z_bound);
            }
            apply_edge_shift_with_groups(&mut self.state, idx, Vector2::new(shift.x, shift.y));
            max_move = max_move.max(shift.magnitude());
        }
        for &(hedge, point) in &self.workset.movable_routes {
            let depth = scale != 0.0 && !self.state.edge_depth_pins[self.state.graph[&hedge]];
            let velocity = &mut self.fire.routes[hedge][point];
            let mut shift = Fire::shift(velocity, dt, max_delta, depth);
            if depth {
                let z = &mut self.route_z[hedge][point];
                *z = Fire::bound_depth(&mut shift, *z, self.z_bound);
            }
            let before = self.state.route_points[hedge][point];
            apply_route_point_shift(
                &mut self.state,
                hedge,
                point,
                Vector2::new(shift.x, shift.y),
            );
            let delta = self.state.route_points[hedge][point] - before;
            max_move = max_move.max(Vector3::new(delta.x, delta.y, shift.z).magnitude());
        }
        max_move
    }
}

/// FIRE's inertial state: a velocity for every point a force step moves, the
/// adaptive time step, and how strongly velocities turn toward the forces.
///
/// Each iteration accelerates the points by their forces and mixes every
/// velocity a little toward its force direction. While the forces keep doing
/// work on the motion, the time step grows and the mixing fades, so the layout
/// glides downhill like a heavy ball; the moment the motion turns uphill, every
/// point stops and the step shrinks. Velocities are in plane units per unit
/// time, so a point starting from rest first moves by `dt²` times its force: the
/// step of steepest descent.
pub(super) struct Fire {
    nodes: NodeVec<Vector3<f64>>,
    edges: EdgeVec<Vector3<f64>>,
    routes: HedgeVec<Vec<Vector3<f64>>>,
    pub(super) dt: f64,
    alpha: f64,
    /// Accelerating iterations since the last restart.
    downhill: usize,
}

impl Fire {
    pub(super) fn new<E, V, H, N>(state: &LayoutState<'_, E, V, H, N>, dt: f64) -> Self
    where
        E: HasPointConstraint,
        V: HasPointConstraint,
        N: Topology + Clone,
    {
        Self {
            nodes: vec![Vector3::zero(); state.vertex_points.len().0].into(),
            edges: vec![Vector3::zero(); state.edge_points.len().0].into(),
            routes: state
                .graph
                .new_hedgevec(|h, _| vec![Vector3::zero(); state.route_points[h].len()]),
            dt,
            alpha: FIRE_ALPHA_START,
            downhill: 0,
        }
    }

    /// Stop every point and steer fully toward the forces again.
    pub(super) fn restart(&mut self) {
        for (_, velocity) in self.nodes.iter_mut() {
            *velocity = Vector3::zero();
        }
        for (_, velocity) in self.edges.iter_mut() {
            *velocity = Vector3::zero();
        }
        for (_, velocities) in self.routes.iter_mut() {
            velocities.fill(Vector3::zero());
        }
        self.alpha = FIRE_ALPHA_START;
        self.downhill = 0;
    }

    /// Stop after a step that turned uphill or was rejected, and shrink the
    /// time step, to no less than `floor`.
    pub(super) fn reject(&mut self, floor: f64) {
        self.dt = (self.dt * FIRE_F_DEC).max(floor);
        self.restart();
    }

    /// Keep the fraction `carry` of every point's velocity, and steer fully
    /// toward the forces again.
    pub(super) fn brake(&mut self, carry: f64) {
        for (_, velocity) in self.nodes.iter_mut() {
            *velocity *= carry;
        }
        for (_, velocity) in self.edges.iter_mut() {
            *velocity *= carry;
        }
        for (_, velocities) in self.routes.iter_mut() {
            for velocity in velocities {
                *velocity *= carry;
            }
        }
        self.alpha = FIRE_ALPHA_START;
        self.downhill = 0;
    }

    /// Visit the force and velocity of every point a step moves.
    fn for_each(
        &mut self,
        forces: &ForceBuffers,
        workset: &ForceWorkSet,
        mut visit: impl FnMut(Vector3<f64>, &mut Vector3<f64>),
    ) {
        for &node in &workset.movable_nodes {
            visit(forces.vertices[node], &mut self.nodes[node]);
        }
        for &edge in &workset.movable_edges {
            visit(forces.edges[edge], &mut self.edges[edge]);
        }
        for &(hedge, point) in &workset.movable_routes {
            visit(forces.routes[hedge][point], &mut self.routes[hedge][point]);
        }
    }

    /// The velocity of `site`.
    pub(super) fn velocity(&self, site: Site) -> Vector3<f64> {
        match site {
            Site::Node(node) => self.nodes[node],
            Site::Edge(edge) => self.edges[edge],
            Site::Route(hedge, index) => self.routes[hedge][index],
        }
    }

    pub(super) fn velocity_mut(&mut self, site: Site) -> &mut Vector3<f64> {
        match site {
            Site::Node(node) => &mut self.nodes[node],
            Site::Edge(edge) => &mut self.edges[edge],
            Site::Route(hedge, index) => &mut self.routes[hedge][index],
        }
    }

    /// Adapt the time step to the power the forces put into the current motion,
    /// within `floor..=ceiling`, then accelerate every point by its force
    /// (semi-implicit Euler) and turn its velocity toward it. The force solver
    /// keeps the time step between fixed fractions of the cooled one; a thermal
    /// solver raises the floor with its temperature.
    pub(super) fn integrate(
        &mut self,
        forces: &ForceBuffers,
        workset: &ForceWorkSet,
        floor: f64,
        ceiling: f64,
    ) {
        let (mut power, mut speed) = (0.0, 0.0);
        self.for_each(forces, workset, |force, velocity| {
            power += force.dot(*velocity);
            speed += velocity.magnitude2();
        });
        // A layout at rest has nothing to judge yet.
        if speed > 0.0 {
            if power > 0.0 {
                self.downhill += 1;
                if self.downhill > FIRE_N_MIN {
                    self.dt *= FIRE_F_INC;
                    self.alpha *= FIRE_F_ALPHA;
                }
            } else {
                self.reject(floor);
            }
        }
        self.dt = self.dt.max(floor.min(ceiling)).min(ceiling);

        let dt = self.dt;
        let (mut force_norm, mut speed_norm) = (0.0, 0.0);
        self.for_each(forces, workset, |force, velocity| {
            *velocity += force * dt;
            force_norm += force.magnitude2();
            speed_norm += velocity.magnitude2();
        });
        if force_norm > 0.0 {
            let alpha = self.alpha;
            let steer = alpha * (speed_norm / force_norm).sqrt();
            self.for_each(forces, workset, |force, velocity| {
                *velocity = *velocity * (1.0 - alpha) + force * steer;
            });
        }
    }

    /// The move of a point with `velocity` over the time step `dt`, at most
    /// `max_delta` long; a longer move slows the point down to the clamp.
    /// Without `depth`, the point stays in its plane. Depth keeps no momentum:
    /// it would carry points through each other's plane and swing their
    /// projections, so each step moves it by the current force alone.
    pub(super) fn shift(
        velocity: &mut Vector3<f64>,
        dt: f64,
        max_delta: f64,
        depth: bool,
    ) -> Vector3<f64> {
        if !depth {
            velocity.z = 0.0;
        }
        let mut shift = *velocity * dt;
        let length = shift.magnitude();
        if !length.is_finite() {
            // An overflowed move keeps only the direction of the motion, at
            // the clamp, and the point starts over from rest.
            let direction = unit_direction(*velocity);
            *velocity = Vector3::zero();
            return overflowed_shift(direction, max_delta);
        }
        if max_delta > 0.0 && length > max_delta {
            *velocity *= max_delta / length;
            shift *= max_delta / length;
        }
        velocity.z = 0.0;
        shift
    }

    /// The depth `z` moved by `shift.z` within `bound`; `shift.z` becomes the
    /// actual move.
    pub(super) fn bound_depth(shift: &mut Vector3<f64>, z: f64, bound: f64) -> f64 {
        let bounded = (z + shift.z).clamp(-bound, bound);
        shift.z = bounded - z;
        bounded
    }
}

/// The points of a layout that forces act on and move, fixed for a session.
pub(super) struct ForceWorkSet {
    pub(super) active_nodes: Vec<NodeIndex>,
    pub(super) active_edges: Vec<EdgeIndex>,
    /// Vertices that move along an axis they carry themselves, or in depth.
    pub(super) movable_nodes: Vec<NodeIndex>,
    pub(super) movable_edges: Vec<EdgeIndex>,
    pub(super) movable_routes: Vec<(Hedge, usize)>,
    pub(super) movable_node_depth: NodeVec<bool>,
    pub(super) movable_edge_depth: EdgeVec<bool>,
    force_nodes: Vec<NodeIndex>,
    force_node: NodeVec<bool>,
    force_edge: EdgeVec<bool>,
    /// The point that carries each planar axis of a vertex, if any.
    pub(super) node_targets: NodeVec<[Option<LayoutPointIndex>; 2]>,
    /// The point that carries each planar axis of an edge control point, if any.
    pub(super) edge_targets: EdgeVec<[Option<LayoutPointIndex>; 2]>,
    pub(super) incident_hedges: NodeVec<Vec<Hedge>>,
    dangling_edges: Vec<EdgeIndex>,
}

impl ForceWorkSet {
    pub(super) fn new<'a, E, V, H, N>(state: &LayoutState<'a, E, V, H, N>) -> Self
    where
        E: HasPointConstraint,
        V: HasPointConstraint,
        N: Topology + Clone,
    {
        let n = state.vertex_points.len().0;
        let m = state.edge_points.len().0;

        let active_nodes = state.active_nodes().collect::<Vec<_>>();
        let active_edges = state.active_edges().collect::<Vec<_>>();
        let mut movable_nodes = Vec::new();
        let mut movable_node_depth = NodeVec::with_capacity(n);
        let mut force_nodes = Vec::new();
        let mut force_node = NodeVec::with_capacity(n);
        let mut node_targets = NodeVec::with_capacity(n);
        for i in 0..n {
            let idx = NodeIndex(i);
            let active = state.node_is_active(idx);
            let constraints = state.graph[idx].point_constraint();
            let point = LayoutPointIndex::Node(idx);
            node_targets.push([
                constraints.x.force_target(point),
                constraints.y.force_target(point),
            ]);
            let movable = active && can_shift_directly(constraints, LayoutPointIndex::Node(idx));
            let movable_depth = active
                && !state.vertex_depth_pins[idx]
                && (movable || state.vertex_depths[idx].is_some());
            movable_node_depth.push(movable_depth);
            if movable || movable_depth {
                movable_nodes.push(idx);
            }
            let receives_force = active
                && (can_receive_force(constraints, LayoutPointIndex::Node(idx)) || movable_depth);
            if receives_force {
                force_nodes.push(idx);
            }
            force_node.push(receives_force);
        }

        let mut movable_edges = Vec::new();
        let mut movable_edge_depth = EdgeVec::with_capacity(m);
        let mut force_edge = EdgeVec::with_capacity(m);
        let mut edge_targets = EdgeVec::with_capacity(m);
        for i in 0..m {
            let idx = EdgeIndex(i);
            let active = state.edge_is_active(idx);
            let constraints = state.graph[idx].point_constraint();
            let point = LayoutPointIndex::Edge(idx);
            edge_targets.push([
                constraints.x.force_target(point),
                constraints.y.force_target(point),
            ]);
            let movable = active && can_shift_directly(constraints, LayoutPointIndex::Edge(idx));
            let movable_depth = active
                && !state.edge_depth_pins[idx]
                && (movable || state.edge_depths[idx].is_some());
            movable_edge_depth.push(movable_depth);
            if movable || movable_depth {
                movable_edges.push(idx);
            }
            let receives_force = active
                && (can_receive_force(constraints, LayoutPointIndex::Edge(idx)) || movable_depth);
            force_edge.push(receives_force);
        }

        let mut incident_hedges = NodeVec::with_capacity(n);
        for i in 0..n {
            let idx = NodeIndex(i);
            incident_hedges.push(
                state
                    .graph
                    .iter_crown(idx)
                    .filter(|&h| state.hedge_is_active(h))
                    .collect(),
            );
        }
        let mut movable_routes = Vec::new();
        for (hedge, points) in &state.route_points {
            let constraints = state.graph[state.graph[&hedge]].point_constraint();
            if state.hedge_is_active(hedge)
                && (!matches!(constraints.x, Constraint::Fixed)
                    || !matches!(constraints.y, Constraint::Fixed))
            {
                movable_routes.extend((0..points.len()).map(|i| (hedge, i)));
            }
        }

        let dangling_edges = state.ext.included_iter().map(|h| state.graph[&h]).collect();

        ForceWorkSet {
            active_nodes,
            active_edges,
            movable_nodes,
            movable_edges,
            movable_routes,
            movable_node_depth,
            movable_edge_depth,
            force_nodes,
            force_node,
            force_edge,
            node_targets,
            edge_targets,
            incident_hedges,
            dangling_edges,
        }
    }
}

fn can_shift_directly(constraints: &PointConstraint, index: LayoutPointIndex) -> bool {
    can_shift_axis(constraints.x, index) || can_shift_axis(constraints.y, index)
}

fn can_shift_axis(constraint: Constraint, index: LayoutPointIndex) -> bool {
    constraint.force_target(index) == Some(index)
}

fn can_receive_force(constraints: &PointConstraint, index: LayoutPointIndex) -> bool {
    constraints.x.force_target(index).is_some() || constraints.y.force_target(index).is_some()
}

/// The unit direction of `vector`, even where its length overflows. A zero
/// vector, or one with an infinite or `NaN` component, has none.
fn unit_direction(vector: Vector3<f64>) -> Option<Vector3<f64>> {
    let scaled = vector / vector.x.abs().max(vector.y.abs()).max(vector.z.abs());
    scaled.magnitude().is_finite().then(|| scaled.normalize())
}

/// The unit direction of the plane `vector`, even where its squared length
/// underflows or overflows. A zero vector, or one with an infinite or `NaN`
/// component, has none.
///
/// Wherever the squared length is a normal number this is
/// [`InnerSpace::normalize`] bit for bit; elsewhere it rescales by the larger
/// component first and takes the length with [`f64::hypot`].
pub(super) fn plane_unit_direction(vector: Vector2<f64>) -> Option<Vector2<f64>> {
    if vector.magnitude2().is_normal() {
        return Some(vector.normalize());
    }
    let largest = vector.x.abs().max(vector.y.abs());
    if !(vector.x.is_finite() && vector.y.is_finite() && largest > 0.0) {
        return None;
    }
    let scaled = vector / largest;
    Some(scaled / scaled.x.hypot(scaled.y))
}

/// The move that replaces one whose length overflowed: `max_delta` along
/// `direction`, or none without a direction or a finite positive clamp, so that
/// no move is ever non-finite.
fn overflowed_shift(direction: Option<Vector3<f64>>, max_delta: f64) -> Vector3<f64> {
    match direction {
        Some(unit) if max_delta > 0.0 && max_delta.is_finite() => unit * max_delta,
        _ => Vector3::zero(),
    }
}

/// `shift` at most `max_delta` long, unless `max_delta` is not positive; see
/// [`overflowed_shift`] for a shift whose length overflows.
fn clamp_shift3(shift: Vector3<f64>, max_delta: f64) -> Vector3<f64> {
    let mag = shift.magnitude();
    if !mag.is_finite() {
        return overflowed_shift(unit_direction(shift), max_delta);
    }
    if max_delta <= 0.0 {
        return shift;
    }

    if mag > max_delta {
        shift * (max_delta / mag)
    } else {
        shift
    }
}

fn apply_initial_jitter<'a, E, V, H, N>(
    state: &mut LayoutState<'a, E, V, H, N>,
    rng: &mut impl Rng,
    jitter: f64,
    workset: &ForceWorkSet,
) where
    E: HasPointConstraint,
    V: HasPointConstraint,
    N: Topology + Clone,
{
    for &idx in &workset.movable_nodes {
        let shift = Vector2::new(
            rng.gen_range(-jitter..=jitter),
            rng.gen_range(-jitter..=jitter),
        );
        if shift != Vector2::zero() {
            apply_vertex_shift_with_groups(state, idx, shift);
        }
    }

    for &idx in &workset.movable_edges {
        let shift = Vector2::new(
            rng.gen_range(-jitter..=jitter),
            rng.gen_range(-jitter..=jitter),
        );
        if shift != Vector2::zero() {
            apply_edge_shift_with_groups(state, idx, shift);
        }
    }
    for &(hedge, point) in &workset.movable_routes {
        let shift = Vector2::new(
            rng.gen_range(-jitter..=jitter),
            rng.gen_range(-jitter..=jitter),
        );
        apply_route_point_shift(state, hedge, point, shift);
    }
}

/// Spread free vertices that all start on one line across the plane, alternately
/// to either side by up to half their spread along it. Forces between points on
/// a line act along it, so otherwise only the jitter would lift them off, which
/// takes most of the schedule, and depth cannot help: it separates points along
/// neither planar axis. Vertices with a fixed or shared axis keep their start.
fn spread_collinear_start<'a, E, V, H, N>(
    state: &mut LayoutState<'a, E, V, H, N>,
    rng: &mut impl Rng,
    workset: &ForceWorkSet,
) where
    E: HasPointConstraint,
    V: HasPointConstraint,
    N: Topology + Clone,
{
    let free: Vec<_> = workset
        .movable_nodes
        .iter()
        .copied()
        .filter(|&node| {
            let constraints = state.graph[node].point_constraint();
            let point = LayoutPointIndex::Node(node);
            can_shift_axis(constraints.x, point) && can_shift_axis(constraints.y, point)
        })
        .collect();
    if free.len() < 3 {
        return;
    }
    let count = free.len() as f64;
    let mean = mean_vector(free.iter().map(|&node| state.vertex_points[node].to_vec()));
    // The covariance of offsets in a binary unit of the largest one, whose
    // squares cannot overflow however far out the vertices lie, and which
    // rescales every rounding exactly.
    let largest = free
        .iter()
        .map(|&node| {
            let offset = state.vertex_points[node].to_vec() - mean;
            offset.x.abs().max(offset.y.abs())
        })
        .fold(0.0, f64::max);
    if !largest.is_finite() {
        return;
    }
    let unit = binary_unit(largest);
    let (mut xx, mut xy, mut yy) = (0.0, 0.0, 0.0);
    for &node in &free {
        let offset = (state.vertex_points[node].to_vec() - mean) / unit;
        xx += offset.x * offset.x;
        xy += offset.x * offset.y;
        yy += offset.y * offset.y;
    }
    // Principal variances of the free vertices, from their 2x2 covariance.
    let half_trace = 0.5 * (xx + yy) / count;
    let root = ((0.5 * (xx - yy) / count).powi(2) + (xy / count).powi(2)).sqrt();
    let (along_variance, across_variance) = (half_trace + root, half_trace - root);
    if along_variance <= 0.0 || across_variance > COLLINEAR * along_variance {
        return;
    }
    // The principal axis keeps its direction where its components are so small
    // that their squares underflow, and falls back to the wider coordinate axis
    // where it has none.
    let wider_axis = if xx >= yy {
        Vector2::unit_x()
    } else {
        Vector2::unit_y()
    };
    let along = if xy != 0.0 {
        plane_unit_direction(Vector2::new(along_variance * count - yy, xy)).unwrap_or(wider_axis)
    } else {
        wider_axis
    };
    let across = Vector2::new(-along.y, along.x) * (0.5 * unit * along_variance.sqrt());
    if !(across.x.is_finite() && across.y.is_finite()) {
        return;
    }
    let mut order: Vec<_> = free
        .into_iter()
        .map(|node| ((state.vertex_points[node].to_vec() - mean).dot(along), node))
        .collect();
    order.sort_by(|(a, _), (b, _)| a.total_cmp(b));
    for (index, (_, node)) in order.into_iter().enumerate() {
        let side = if index % 2 == 0 { 1.0 } else { -1.0 };
        let shift = across * (side * rng.gen_range(0.5..=1.0));
        apply_vertex_shift_with_groups(state, node, shift);
    }
}

type ProjectedEdgeChargeSample = (Option<(Hedge, usize)>, Point3<f64>, f64);

/// The analytic generalized forces of the smooth [`SpringChargeEnergy`]
/// (without the crossing penalty) on the lifted positions `(x, y, scale * z)`
/// of a layout, with reusable scratch storage.
///
/// At `scale = 0` the forces are the negative planar energy gradient; depth
/// components follow the chain rule of the effective depth. A grouped axis is
/// one degree of freedom, whose force is the sum over its group at the point
/// that carries it.
pub(super) struct ForceBuffers {
    vertices: NodeVec<Vector3<f64>>,
    edges: EdgeVec<Vector3<f64>>,
    routes: HedgeVec<Vec<Vector3<f64>>>,
    samples: EdgeVec<Vec<ProjectedEdgeChargeSample>>,
    half_routes: HedgeVec<Vec<Point3<f64>>>,
    projected_vertices: NodeVec<Vector3<f64>>,
    projected_edges: EdgeVec<Vector3<f64>>,
    node_points: NodeVec<Point3<f64>>,
    edge_points: EdgeVec<Point3<f64>>,
}

impl ForceBuffers {
    pub(super) fn new<E, V, H, N>(state: &LayoutState<'_, E, V, H, N>) -> Self
    where
        E: HasPointConstraint,
        V: HasPointConstraint,
        N: Topology + Clone,
    {
        let nodes = state.vertex_points.len().0;
        let edges = state.edge_points.len().0;
        Self {
            vertices: vec![Vector3::zero(); nodes].into(),
            edges: vec![Vector3::zero(); edges].into(),
            routes: state
                .graph
                .new_hedgevec(|h, _| vec![Vector3::zero(); state.route_points[h].len()]),
            samples: state.graph.new_edgevec(|_, edge, _| {
                state
                    .edge_charge_samples(edge)
                    .into_iter()
                    .map(|(address, _, weight)| (address, Point3::origin(), weight))
                    .collect()
            }),
            half_routes: state
                .graph
                .new_hedgevec(|h, _| vec![Point3::origin(); state.route_points[h].len() + 2]),
            projected_vertices: vec![Vector3::zero(); nodes].into(),
            projected_edges: vec![Vector3::zero(); edges].into(),
            node_points: vec![Point3::origin(); nodes].into(),
            edge_points: vec![Point3::origin(); edges].into(),
        }
    }

    /// Keep only the depth forces of vertices and edge control points, so a step
    /// moves them in depth alone and leaves the plane and route points still.
    fn keep_depth(&mut self) {
        for (_, force) in self.vertices.iter_mut() {
            *force = Vector3::new(0.0, 0.0, force.z);
        }
        for (_, force) in self.edges.iter_mut() {
            *force = Vector3::new(0.0, 0.0, force.z);
        }
        for (_, forces) in self.routes.iter_mut() {
            forces.fill(Vector3::zero());
        }
    }

    /// The force on `site`.
    pub(super) fn at(&self, site: Site) -> Vector3<f64> {
        match site {
            Site::Node(node) => self.vertices[node],
            Site::Edge(edge) => self.edges[edge],
            Site::Route(hedge, index) => self.routes[hedge][index],
        }
    }

    pub(super) fn at_mut(&mut self, site: Site) -> &mut Vector3<f64> {
        match site {
            Site::Node(node) => &mut self.vertices[node],
            Site::Edge(edge) => &mut self.edges[edge],
            Site::Route(hedge, index) => &mut self.routes[hedge][index],
        }
    }

    /// The largest force on any point a step moves.
    pub(super) fn max_force(&self, workset: &ForceWorkSet) -> f64 {
        workset
            .movable_nodes
            .iter()
            .map(|&node| self.vertices[node].magnitude())
            .chain(
                workset
                    .movable_edges
                    .iter()
                    .map(|&edge| self.edges[edge].magnitude()),
            )
            .chain(
                workset
                    .movable_routes
                    .iter()
                    .map(|&(hedge, point)| self.routes[hedge][point].magnitude()),
            )
            .fold(0.0, f64::max)
    }

    /// Compute the forces of `energy` on `state`, lifted by the raw `depths`
    /// of its vertices, edge control points and route points times `scale`.
    pub(super) fn compute<'a, E, V, H, N>(
        &mut self,
        state: &LayoutState<'a, E, V, H, N>,
        energy: &SpringChargeEnergy,
        depths: (&NodeVec<f64>, &EdgeVec<f64>, &HedgeVec<Vec<f64>>),
        scale: f64,
        workset: &ForceWorkSet,
    ) where
        E: HasPointConstraint,
        V: HasPointConstraint,
        N: Topology + Clone,
    {
        let (node_z, edge_z, route_z) = depths;
        for &node in &workset.active_nodes {
            self.node_points[node] =
                point3_from_point(state.vertex_points[node], node_z[node], scale);
        }
        for &edge in &workset.active_edges {
            self.edge_points[edge] =
                point3_from_point(state.edge_points[edge], edge_z[edge], scale);
        }
        // The session keeps topology and route counts fixed. Cache sample weights
        // once, and reuse projected path and force storage at every iteration.
        for &edge in &workset.active_edges {
            for (address, point, _) in &mut self.samples[edge] {
                *point = address.map_or(self.edge_points[edge], |(h, i)| {
                    point3_from_point(state.route_points[h][i], route_z[h][i], scale)
                });
            }
        }
        for &node in &workset.active_nodes {
            for &hedge in &workset.incident_hedges[node] {
                let points = &mut self.half_routes[hedge];
                points[0] = self.node_points[node];
                for (i, &point) in state.route_points[hedge].iter().enumerate() {
                    points[i + 1] = point3_from_point(point, route_z[hedge][i], scale);
                }
                let last = points.len() - 1;
                points[last] = self.edge_points[state.graph[&hedge]];
            }
        }
        let samples = &self.samples;
        let forces_v = &mut self.vertices;
        let forces_e = &mut self.edges;
        let forces_r = &mut self.routes;
        for (_, forces) in forces_r.iter_mut() {
            forces.fill(Vector3::zero());
        }
        for (_, force) in forces_v.iter_mut() {
            *force = Vector3::zero();
        }
        for (_, force) in forces_e.iter_mut() {
            *force = Vector3::zero();
        }

        // Vertex-vertex repulsion. Fixed vertices still act as static sources, but
        // we only accumulate forces that can reach a planar or raw-depth degree of freedom.
        for (i, &ni) in workset.active_nodes.iter().enumerate() {
            let pi = self.node_points[ni];
            for &nj in &workset.active_nodes[i + 1..] {
                if !workset.force_node[ni] && !workset.force_node[nj] {
                    continue;
                }
                let pj = self.node_points[nj];
                let d = pi - pj;
                let dist = d.magnitude();
                if dist <= 1e-9 {
                    continue;
                }
                let dir = d / dist;
                let fmag = 0.5 * energy.c_vv / (dist + energy.eps).powi(2);
                let f = dir * fmag;
                // Lower-index reactions arrive before this node's own pairs,
                // retaining the original neighbor order in every sum.
                if workset.force_node[ni] {
                    forces_v[ni] += f;
                }
                if workset.force_node[nj] {
                    forces_v[nj] -= f;
                }
            }
        }

        // Each physical edge keeps one unit of charge, distributed over its anchor
        // and interior samples. Refining a route therefore does not multiply charge.
        if energy.c_ev != 0.0 {
            for &ni in &workset.active_nodes {
                let pi = self.node_points[ni];
                for &ei in &workset.active_edges {
                    for &(address, pe, weight) in &samples[ei] {
                        let d = pi - pe;
                        let dist = d.magnitude();
                        if dist <= 1e-9 {
                            continue;
                        }
                        let f = d / dist * (weight * energy.c_ev / (dist + energy.eps).powi(2));
                        if workset.force_node[ni] {
                            forces_v[ni] += f;
                        }
                        match address {
                            None if workset.force_edge[ei] => forces_e[ei] -= f,
                            Some((h, i)) => forces_r[h][i] -= f,
                            _ => {}
                        }
                    }
                }
            }
        }

        // One spring per incidence uses the whole half-route length. Its chain
        // gradient acts on every segment without adding springs when points are added.
        for &ni in &workset.active_nodes {
            for &hedge in &workset.incident_hedges[ni] {
                let ei = state.graph[&hedge];
                let points = &self.half_routes[hedge];
                let length: f64 = points.windows(2).map(|p| (p[0] - p[1]).magnitude()).sum();
                let rest = SpringChargeEnergy::edge_spring_length(state, ei, energy.spring_length);
                let tension = energy.k_spring * (rest - length);
                for (i, pair) in points.windows(2).enumerate() {
                    let d = pair[0] - pair[1];
                    let dist = d.magnitude();
                    if dist <= 1e-9 {
                        continue;
                    }
                    let f = d / dist * tension;
                    if i == 0 {
                        if workset.force_node[ni] {
                            forces_v[ni] += f;
                        }
                    } else {
                        forces_r[hedge][i - 1] += f;
                    }
                    if i + 2 == points.len() {
                        if workset.force_edge[ei] {
                            forces_e[ei] -= f;
                        }
                    } else {
                        forces_r[hedge][i] -= f;
                    }
                }
            }
            let hedges = &workset.incident_hedges[ni];
            for a in 0..hedges.len() {
                for b in (a + 1)..hedges.len() {
                    let ea = state.graph[&hedges[a]];
                    let eb = state.graph[&hedges[b]];
                    if ea == eb {
                        continue;
                    }
                    for &(address_a, pa, weight_a) in &samples[ea] {
                        for &(address_b, pb, weight_b) in &samples[eb] {
                            let d = pa - pb;
                            let dist = d.magnitude();
                            if dist <= 1e-9 {
                                continue;
                            }
                            let f = d / dist
                                * (weight_a * weight_b * energy.c_ee_local
                                    / (dist + energy.eps).powi(2));
                            match address_a {
                                None if workset.force_edge[ea] => forces_e[ea] += f,
                                Some((h, i)) => forces_r[h][i] += f,
                                _ => {}
                            }
                            match address_b {
                                None if workset.force_edge[eb] => forces_e[eb] -= f,
                                Some((h, i)) => forces_r[h][i] -= f,
                                _ => {}
                            }
                        }
                    }
                }
            }
        }

        // Dangling edge repulsion.
        if energy.dangling_charge != 0.0 {
            let ext_edges = &workset.dangling_edges;

            for i in 0..ext_edges.len() {
                for j in (i + 1)..ext_edges.len() {
                    let ei = ext_edges[i];
                    let ej = ext_edges[j];
                    if !workset.force_edge[ei] && !workset.force_edge[ej] {
                        continue;
                    }
                    let pi = self.edge_points[ei];
                    let pj = self.edge_points[ej];
                    let d = pi - pj;
                    let dist = d.magnitude();
                    if dist <= 1e-9 {
                        continue;
                    }
                    let dir = d / dist;
                    let fmag = 0.5 * energy.dangling_charge / (dist + energy.eps).powi(2);
                    let f = dir * fmag;
                    if workset.force_edge[ei] {
                        forces_e[ei] += f;
                    }
                    if workset.force_edge[ej] {
                        forces_e[ej] -= f;
                    }
                }
            }
        }

        // Pull mixed external flows horizontally with constant, topology-normalized
        // force. A bottleneck-load baseline prevents narrow connections from being
        // overstretched by their external leg count; shared X groups add the spring
        // demand needed to clear distributed attachments.
        // A single external flow instead pulls radially outward. Neither mode imposes
        // a target extent, so springs along a long chain can each stretch. Sharing the
        // opposite reaction over active nodes prevents translational drift. This term
        // is planar, so auxiliary depth cannot reduce pressure on visible endpoints.
        if (energy.dangling_centroid_charge != 0.0 || energy.external_pull != 0.0)
            && !workset.active_nodes.is_empty()
        {
            let centroid = mean_vector(
                workset
                    .active_nodes
                    .iter()
                    .map(|&node| state.vertex_points[node].to_vec()),
            );
            let horizontal = state.external_flows_are_mixed();
            let mut reaction = Vector2::zero();
            for hedge in state.ext.included_iter() {
                let ei = state.graph[&hedge];
                let d = state.edge_points[ei].to_vec() - centroid;
                let dist = d.magnitude();
                let mut force = if dist > 1e-9 && energy.dangling_centroid_charge != 0.0 {
                    d / dist * (energy.dangling_centroid_charge / (dist + energy.eps).powi(2))
                } else {
                    Vector2::zero()
                };
                if horizontal {
                    force.x += energy.external_pull_strength(state.external_pull_topology[ei])
                        * match state.graph.flow(hedge) {
                            Flow::Source => 1.0,
                            Flow::Sink => -1.0,
                        };
                } else if dist > 1e-9 {
                    force +=
                        d / dist * energy.external_pull_strength(state.external_pull_topology[ei]);
                }
                if workset.force_edge[ei] {
                    forces_e[ei] += Vector3::new(force.x, force.y, 0.0);
                }
                reaction += force;
            }
            reaction /= workset.active_nodes.len() as f64;
            for &ni in &workset.force_nodes {
                forces_v[ni] -= Vector3::new(reaction.x, reaction.y, 0.0);
            }
        }

        // Center gravity (if enabled).
        if energy.c_center != 0.0 {
            for &ni in &workset.force_nodes {
                forces_v[ni] += center_gravity_force(self.node_points[ni], energy.c_center);
            }
        }

        // Chain rule for effective z = scale * raw z. Mask pins before the movement
        // clamp so a forbidden depth force cannot consume the planar movement budget.
        for (ni, force) in forces_v.iter_mut() {
            force.z = if scale != 0.0 && workset.movable_node_depth[ni] {
                force.z * scale
            } else {
                0.0
            };
        }
        for (ei, force) in forces_e.iter_mut() {
            force.z = if scale != 0.0 && workset.movable_edge_depth[ei] {
                force.z * scale
            } else {
                0.0
            };
        }

        for (hedge, forces) in forces_r.iter_mut() {
            let edge = state.graph[&hedge];
            let constraints = state.graph[edge].point_constraint();
            let active = state.hedge_is_active(hedge);
            for force in forces {
                if !active || matches!(constraints.x, Constraint::Fixed) {
                    force.x = 0.0;
                }
                if !active || matches!(constraints.y, Constraint::Fixed) {
                    force.y = 0.0;
                }
                force.z = if active
                    && scale != 0.0
                    && !state.edge_depth_pins[edge]
                    && (!matches!(constraints.x, Constraint::Fixed)
                        || !matches!(constraints.y, Constraint::Fixed))
                {
                    force.z * scale
                } else {
                    0.0
                };
            }
        }

        // A grouped axis is one shared degree of freedom. Its generalized force is
        // the sum of every dependent point's force along that axis.
        project_grouped_forces(
            workset,
            forces_v,
            forces_e,
            &mut self.projected_vertices,
            &mut self.projected_edges,
        );
    }
}

fn project_grouped_forces(
    workset: &ForceWorkSet,
    forces_v: &mut NodeVec<Vector3<f64>>,
    forces_e: &mut EdgeVec<Vector3<f64>>,
    projected_v: &mut NodeVec<Vector3<f64>>,
    projected_e: &mut EdgeVec<Vector3<f64>>,
) {
    for (node, force) in projected_v.iter_mut() {
        *force = Vector3::new(0.0, 0.0, forces_v[node].z);
    }
    for (edge, force) in projected_e.iter_mut() {
        *force = Vector3::new(0.0, 0.0, forces_e[edge].z);
    }

    let mut add = |target: LayoutPointIndex, x: Option<f64>, y: Option<f64>| {
        let force = match target {
            LayoutPointIndex::Node(index) => &mut projected_v[index],
            LayoutPointIndex::Edge(index) => &mut projected_e[index],
        };
        force.x += x.unwrap_or(0.0);
        force.y += y.unwrap_or(0.0);
    };

    for (index, targets) in &workset.node_targets {
        if let Some(target) = targets[0] {
            add(target, Some(forces_v[index].x), None);
        }
        if let Some(target) = targets[1] {
            add(target, None, Some(forces_v[index].y));
        }
    }
    for (index, targets) in &workset.edge_targets {
        if let Some(target) = targets[0] {
            add(target, Some(forces_e[index].x), None);
        }
        if let Some(target) = targets[1] {
            add(target, None, Some(forces_e[index].y));
        }
    }

    std::mem::swap(forces_v, projected_v);
    std::mem::swap(forces_e, projected_e);
}

fn point3_from_point(p: Point2<f64>, z: f64, scale: f64) -> Point3<f64> {
    Point3::new(p.x, p.y, if scale == 0.0 { 0.0 } else { scale * z })
}

fn center_gravity_force(point: Point3<f64>, c_center: f64) -> Vector3<f64> {
    (Point3::origin() - point) * c_center
}

/// `spread` as a half-width that `gen_range` can sample: non-negative, zero for
/// `NaN`, and at most a quarter of the largest finite float, since sampling
/// scales the whole width up slightly.
fn sample_half_width(spread: f64) -> f64 {
    if spread.is_nan() {
        0.0
    } else {
        spread.abs().min(f64::MAX / 4.0)
    }
}

/// Raw starting depths of the vertices: explicit depths where given, random
/// ones within `±spread` for the other vertices whose depth moves, in index
/// order, and the plane for the rest.
pub(super) fn init_node_z(
    rng: &mut impl Rng,
    depths: &NodeVec<Option<f64>>,
    spread: f64,
    movable: &NodeVec<bool>,
) -> NodeVec<f64> {
    let spread = sample_half_width(spread);
    let mut out = NodeVec::with_capacity(depths.len().0);
    for (idx, z) in depths.iter() {
        out.push(z.unwrap_or_else(|| {
            if movable[idx] {
                rng.gen_range(-spread..=spread)
            } else {
                0.0
            }
        }));
    }
    out
}

/// Raw starting depths of the edge control points, as [`init_node_z`].
pub(super) fn init_edge_z(
    rng: &mut impl Rng,
    depths: &EdgeVec<Option<f64>>,
    spread: f64,
    movable: &EdgeVec<bool>,
) -> EdgeVec<f64> {
    let spread = sample_half_width(spread);
    let mut out = EdgeVec::with_capacity(depths.len().0);
    for (idx, z) in depths.iter() {
        out.push(z.unwrap_or_else(|| {
            if movable[idx] {
                rng.gen_range(-spread..=spread)
            } else {
                0.0
            }
        }));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::half_edge::builder::HedgeGraphBuilder;
    use crate::half_edge::involution::{Flow, HedgePair};
    use crate::half_edge::layout::simulatedanneale::Energy;
    use crate::half_edge::layout::spring::{ParamTuning, ShiftDirection};
    use crate::half_edge::layout::test::PendingIdentification;
    use crate::half_edge::subgraph::{ModifySubSet, SuBitGraph};
    use crate::half_edge::HedgeGraph;

    /// A plane direction survives components whose squares underflow or
    /// overflow, and matches `normalize` bit for bit elsewhere.
    #[test]
    fn plane_unit_direction_survives_extreme_lengths() {
        assert_eq!(
            plane_unit_direction(Vector2::new(0.0, 5.88e-201)),
            Some(Vector2::unit_y())
        );
        assert_eq!(
            plane_unit_direction(Vector2::new(-f64::MIN_POSITIVE * 1e-10, 0.0)),
            Some(-Vector2::unit_x())
        );
        let huge = plane_unit_direction(Vector2::new(3e200, 4e200)).unwrap();
        assert!(
            (huge - Vector2::new(0.6, 0.8)).magnitude() < 1e-15,
            "{huge:?}"
        );
        let tiny = plane_unit_direction(Vector2::new(3e-200, -4e-200)).unwrap();
        assert!(
            (tiny - Vector2::new(0.6, -0.8)).magnitude() < 1e-15,
            "{tiny:?}"
        );
        let widest = plane_unit_direction(Vector2::new(f64::MAX, -f64::MAX)).unwrap();
        assert!(
            (widest - Vector2::new(1.0, -1.0) / 2f64.sqrt()).magnitude() < 1e-15,
            "{widest:?}"
        );
        for vector in [Vector2::new(0.3, -1.7), Vector2::new(1e-150, 2e-150)] {
            assert_eq!(plane_unit_direction(vector), Some(vector.normalize()));
        }
        for vector in [
            Vector2::zero(),
            Vector2::new(f64::INFINITY, 0.0),
            Vector2::new(f64::NAN, 1.0),
        ] {
            assert_eq!(plane_unit_direction(vector), None, "{vector:?}");
        }
    }

    type LayoutForces = (
        NodeVec<Vector3<f64>>,
        EdgeVec<Vector3<f64>>,
        HedgeVec<Vec<Vector3<f64>>>,
    );

    fn compute_forces<'a, E, V, H, N>(
        state: &LayoutState<'a, E, V, H, N>,
        energy: &SpringChargeEnergy,
        node_z: &NodeVec<f64>,
        edge_z: &EdgeVec<f64>,
        route_z: &HedgeVec<Vec<f64>>,
        scale: f64,
        workset: &ForceWorkSet,
    ) -> LayoutForces
    where
        E: HasPointConstraint,
        V: HasPointConstraint,
        N: Topology + Clone,
    {
        let mut buffers = ForceBuffers::new(state);
        buffers.compute(state, energy, (node_z, edge_z, route_z), scale, workset);
        (buffers.vertices, buffers.edges, buffers.routes)
    }

    #[test]
    fn routed_spring_depth_force_uses_effective_depth_chain_rule() {
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        let node = builder.add_node(PointConstraint::default());
        builder.add_external_edge(node, PointConstraint::default(), false, Flow::Source);
        let graph: HedgeGraph<_, _> = builder.build();
        let mut state = graph.new_layout_state(
            vec![Point2::new(-1.0, 0.0)].into(),
            vec![Point2::new(2.0, 0.0)].into(),
            1.0,
            0.0,
            false,
        );
        state.route_points[Hedge(0)] = vec![Point2::new(0.5, 1.0)];
        let energy = SpringChargeEnergy {
            k_spring: 1.3,
            ..SpringChargeEnergy::from_graph(
                1,
                2.0,
                2.0,
                ParamTuning {
                    beta: 0.0,
                    ..ParamTuning::default()
                },
            )
        };
        let scale = 0.4;
        let raw_depth = 0.3;
        let rest =
            SpringChargeEnergy::edge_spring_length(&state, EdgeIndex(0), energy.spring_length);
        let potential = |depth| {
            let a = point3_from_point(state.vertex_points[node], 2.0, scale);
            let p = point3_from_point(state.route_points[Hedge(0)][0], depth, scale);
            let b = point3_from_point(state.edge_points[EdgeIndex(0)], -1.0, scale);
            0.5 * energy.k_spring * ((a - p).magnitude() + (p - b).magnitude() - rest).powi(2)
        };
        let gradient = (potential(raw_depth + 1e-5) - potential(raw_depth - 1e-5)) / 2e-5;
        let forces = compute_forces(
            &state,
            &energy,
            &vec![2.0].into(),
            &vec![-1.0].into(),
            &vec![vec![raw_depth]].into(),
            scale,
            &ForceWorkSet::new(&state),
        );
        assert!(gradient.abs() > 1e-3);
        assert!((forces.2[Hedge(0)][0].z + gradient).abs() < 1e-8);
        state.edge_depth_pins[EdgeIndex(0)] = true;
        let pinned = compute_forces(
            &state,
            &energy,
            &vec![2.0].into(),
            &vec![-1.0].into(),
            &vec![vec![raw_depth]].into(),
            scale,
            &ForceWorkSet::new(&state),
        );
        assert_eq!(pinned.2[Hedge(0)][0].z, 0.0);
        assert_eq!(pinned.2[Hedge(0)][0].x, forces.2[Hedge(0)][0].x);
        assert_eq!(pinned.2[Hedge(0)][0].y, forces.2[Hedge(0)][0].y);
    }

    #[test]
    fn routed_forces_match_every_planar_energy_gradient() {
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        let a = builder.add_node(PointConstraint::default());
        let b = builder.add_node(PointConstraint::default());
        builder.add_edge(a, b, PointConstraint::default(), false);
        builder.add_edge(a, b, PointConstraint::default(), false);
        builder.add_edge(a, a, PointConstraint::default(), false);
        builder.add_external_edge(a, PointConstraint::default(), false, Flow::Sink);
        builder.add_external_edge(b, PointConstraint::default(), false, Flow::Source);
        let graph: HedgeGraph<_, _> = builder.build();
        let mut state = graph.new_layout_state(
            vec![Point2::new(-2.0, 0.5), Point2::new(3.0, -0.4)].into(),
            vec![
                Point2::new(0.2, 2.0),
                Point2::new(0.7, -2.0),
                Point2::new(-4.0, 3.0),
                Point2::new(-5.0, -1.0),
                Point2::new(5.0, 1.0),
            ]
            .into(),
            1.0,
            0.0,
            false,
        );
        for (hedge, points) in state.route_points.iter_mut() {
            let node = graph.node_id(hedge);
            let anchor = state.edge_points[graph[&hedge]];
            let vertex = state.vertex_points[node];
            // Distinct routed self-loop incidences, with unequal sample counts.
            for i in 0..1 + hedge.0 % 2 {
                let t = (i + 1) as f64 / (2 + hedge.0 % 2) as f64;
                points.push(
                    vertex + (anchor - vertex) * t + Vector2::new(0.13 * hedge.0 as f64, 0.27),
                );
            }
        }
        let zero = SpringChargeEnergy {
            spring_length: 1.3,
            k_spring: 0.0,
            c_vv: 0.0,
            dangling_charge: 0.0,
            dangling_centroid_charge: 0.0,
            external_pull: 0.0,
            external_pull_balance: 1.0,
            external_pull_attachment: 1.0,
            c_ev: 0.0,
            c_ee_local: 0.0,
            c_center: 0.0,
            crossing_penalty: 0.0,
            eps: 0.01,
        };
        for (term, energy) in [
            SpringChargeEnergy {
                k_spring: 0.9,
                ..zero
            },
            SpringChargeEnergy { c_vv: 0.8, ..zero },
            SpringChargeEnergy { c_ev: 0.7, ..zero },
            SpringChargeEnergy {
                c_ee_local: 0.6,
                ..zero
            },
            SpringChargeEnergy {
                dangling_charge: 0.5,
                dangling_centroid_charge: 0.4,
                external_pull: 0.3,
                ..zero
            },
        ]
        .into_iter()
        .enumerate()
        {
            let (fv, fe, fr) = compute_forces(
                &state,
                &energy,
                &vec![0.0; 2].into(),
                &vec![0.0; 5].into(),
                &graph.new_hedgevec(|h, _| vec![0.0; state.route_points[h].len()]),
                0.0,
                &ForceWorkSet::new(&state),
            );
            let total = fv
                .iter()
                .map(|(_, f)| *f)
                .chain(fe.iter().map(|(_, f)| *f))
                .chain(fr.iter().flat_map(|(_, fs)| fs.iter().copied()))
                .fold(Vector3::zero(), |a, b| a + b);
            assert!(
                total.magnitude() < 1e-10,
                "internal forces must balance: term {term}"
            );
            for axis in 0..2 {
                for (node, force) in &fv {
                    let mut plus = state.clone();
                    let mut minus = state.clone();
                    plus.vertex_points[node][axis] += 1e-5;
                    minus.vertex_points[node][axis] -= 1e-5;
                    let gradient =
                        (energy.energy(None, &plus) - energy.energy(None, &minus)) / 2e-5;
                    assert!(
                        (gradient + force[axis]).abs() < 1e-6,
                        "node {node:?}, term {term}: {gradient} / {force:?}"
                    );
                }
                for (edge, force) in &fe {
                    let mut plus = state.clone();
                    let mut minus = state.clone();
                    plus.edge_points[edge][axis] += 1e-5;
                    minus.edge_points[edge][axis] -= 1e-5;
                    let gradient =
                        (energy.energy(None, &plus) - energy.energy(None, &minus)) / 2e-5;
                    assert!(
                        (gradient + force[axis]).abs() < 1e-6,
                        "edge {edge:?}, term {term}: {gradient} / {force:?}"
                    );
                }
                for (hedge, forces) in &fr {
                    for (i, force) in forces.iter().enumerate() {
                        let mut plus = state.clone();
                        let mut minus = state.clone();
                        plus.route_points[hedge][i][axis] += 1e-5;
                        minus.route_points[hedge][i][axis] -= 1e-5;
                        let gradient =
                            (energy.energy(None, &plus) - energy.energy(None, &minus)) / 2e-5;
                        assert!(
                            (gradient + force[axis]).abs() < 1e-6,
                            "route {hedge:?}/{i}, term {term}: {gradient} / {force:?}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn routed_spring_refinement_keeps_endpoint_forces_and_stiffness() {
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        let node = builder.add_node(PointConstraint::default());
        builder.add_external_edge(node, PointConstraint::default(), false, Flow::Source);
        let graph: HedgeGraph<_, _> = builder.build();
        let mut state = graph.new_layout_state(
            vec![Point2::origin()].into(),
            vec![Point2::new(6.0, 0.0)].into(),
            1.0,
            0.0,
            false,
        );
        let energy = SpringChargeEnergy {
            k_spring: 2.0,
            ..SpringChargeEnergy::from_graph(
                1,
                2.0,
                2.0,
                ParamTuning {
                    beta: 0.0,
                    ..ParamTuning::default()
                },
            )
        };
        let baseline_energy = energy.energy(None, &state);
        let baseline = compute_forces(
            &state,
            &energy,
            &vec![0.0].into(),
            &vec![0.0].into(),
            &vec![vec![]].into(),
            0.0,
            &ForceWorkSet::new(&state),
        );
        for count in [1, 3, 7] {
            state.route_points[Hedge(0)] = (1..=count)
                .map(|i| Point2::new(6.0 * i as f64 / (count + 1) as f64, 0.0))
                .collect();
            let forces = compute_forces(
                &state,
                &energy,
                &vec![0.0].into(),
                &vec![0.0].into(),
                &vec![vec![0.0; count]].into(),
                0.0,
                &ForceWorkSet::new(&state),
            );
            assert_eq!(energy.energy(None, &state), baseline_energy);
            assert_eq!(forces.0, baseline.0);
            assert_eq!(forces.1, baseline.1);
            assert!(forces.2[Hedge(0)].iter().all(|f| *f == Vector3::zero()));
        }
    }

    #[test]
    fn routed_sessions_preserve_fixed_axes_inactive_halves_and_streaming() {
        let rail = PointConstraint {
            x: Constraint::Fixed,
            y: Constraint::Free,
        };
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        let a = builder.add_node(PointConstraint::default());
        let b = builder.add_node(PointConstraint::default());
        builder.add_edge(a, b, rail, false);
        let graph: HedgeGraph<_, _> = builder.build();
        let mut state = graph.new_layout_state(
            vec![Point2::new(-2.0, 0.0), Point2::new(2.0, 0.0)].into(),
            vec![Point2::new(0.0, 0.3)].into(),
            1.0,
            0.0,
            false,
        );
        state.route_points[Hedge(0)] = vec![Point2::new(-1.0, 1.0), Point2::new(-0.4, 1.5)];
        state.route_points[Hedge(1)] = vec![Point2::new(1.0, -1.0)];
        let mut selection = graph.empty_subgraph::<SuBitGraph>();
        selection.add(Hedge(0));
        let state = state.with_active_subgraph(selection);
        let energy = SpringChargeEnergy::from_graph(2, 2.0, 2.0, ParamTuning::default());
        let cfg = ForceLayoutConfig {
            steps: 13,
            epochs: 2,
            step: 0.02,
            cool: 0.8,
            max_delta: 0.1,
            early_tol: 0.0,
            seed: 41,
            depth_scale: 0.4,
            flattening_end: 0.5,
            initial_repulsion: 0.2,
            repulsion_growth: 0.7,
        };
        let mut streamed = ForceLayoutSession::new(state.clone(), energy, cfg);
        let initial = streamed.step(0);
        assert_eq!(initial.route_points[Hedge(1)], state.route_points[Hedge(1)]);
        assert!(streamed.route_z[Hedge(0)].iter().all(|z| *z == 0.0));
        for _ in 0..5 {
            streamed.step(2);
        }
        assert!(streamed.route_z[Hedge(0)].iter().any(|z| *z != 0.0));
        streamed.run_to_end();
        let mut batch = ForceLayoutSession::new(state.clone(), energy, cfg);
        batch.run_to_end();
        let actual = streamed.snapshot();
        let expected = batch.snapshot();
        assert_eq!(actual.vertex_points, expected.vertex_points);
        assert_eq!(actual.edge_points, expected.edge_points);
        assert_eq!(actual.route_points, expected.route_points);
        assert_eq!(actual.route_points[Hedge(1)], state.route_points[Hedge(1)]);
        assert_eq!(actual.vertex_points[b], state.vertex_points[b]);
        assert_ne!(
            actual.route_points[Hedge(0)],
            initial.route_points[Hedge(0)]
        );
        for (before, after) in state.route_points[Hedge(0)]
            .iter()
            .zip(&actual.route_points[Hedge(0)])
        {
            assert_eq!(before.x, after.x);
        }
        assert_eq!(
            actual.edge_points[EdgeIndex(0)].x,
            state.edge_points[EdgeIndex(0)].x
        );
    }

    #[test]
    fn constrained_line_swaps_precede_stopping_and_preserve_streamed_execution() {
        let fixed = PointConstraint {
            x: Constraint::Fixed,
            y: Constraint::Fixed,
        };
        let rail = PointConstraint {
            x: Constraint::Fixed,
            y: Constraint::Free,
        };
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        let a = builder.add_node(fixed);
        let b = builder.add_node(fixed);
        builder.add_external_edge(a, rail, false, Flow::Source);
        builder.add_external_edge(b, rail, false, Flow::Source);
        let graph: HedgeGraph<_, _> = builder.build();
        let mut state = graph.new_layout_state(
            vec![Point2::new(-1.0, -2.0), Point2::new(-1.0, 2.0)].into(),
            vec![Point2::new(1.0, 2.0), Point2::new(1.0, -2.0)].into(),
            1.0,
            0.0,
            true,
        );
        state.vertex_depths = vec![Some(3.0), Some(-4.0)].into();
        state.edge_depths = vec![Some(5.0), Some(-6.0)].into();
        let energy = SpringChargeEnergy {
            k_spring: 0.0,
            crossing_penalty: 2.0,
            ..SpringChargeEnergy::from_graph(
                2,
                2.0,
                2.0,
                ParamTuning {
                    beta: 0.0,
                    ..ParamTuning::default()
                },
            )
        };
        let cfg = ForceLayoutConfig {
            steps: 100,
            epochs: 2,
            step: 0.0,
            cool: 1.0,
            max_delta: 0.2,
            early_tol: 1e-6,
            seed: 7,
            depth_scale: 0.0,
            flattening_end: 0.0,
            initial_repulsion: 1.0,
            repulsion_growth: 0.7,
        };
        let initial_energy = energy.energy(None, &state);
        let mut streamed = ForceLayoutSession::new(state.clone(), energy, cfg);
        let unchanged = streamed.step(0);
        assert_eq!(unchanged.edge_points, state.edge_points);
        let reordered = streamed.step(1);
        assert_eq!(reordered.iteration, 1);
        assert_eq!(reordered.max_move, 4.0);
        assert!(!reordered.done);
        assert_eq!(
            reordered.edge_points,
            vec![Point2::new(1.0, -2.0), Point2::new(1.0, 2.0)].into()
        );
        let settled = streamed.step(1);
        assert!(settled.done);
        assert_eq!(settled.iteration, 2);
        assert_eq!(settled.max_move, 0.0);
        let mut batch = ForceLayoutSession::new(state.clone(), energy, cfg);
        batch.run_to_end();
        assert_eq!(batch.snapshot().vertex_points, settled.vertex_points);
        assert_eq!(batch.snapshot().edge_points, settled.edge_points);
        let out = streamed.into_state();
        let mut full = out.clone();
        full.incremental = false;
        assert!(energy.energy(None, &full) < initial_energy);
        assert_eq!(out.vertex_depths, state.vertex_depths);
        assert_eq!(out.edge_depths, state.edge_depths);
        // Final-budget steps still attempt an exchange, while a zero budget
        // remains an identity operation and never initializes a discrete move.
        let mut last = ForceLayoutSession::new(
            state.clone(),
            energy,
            ForceLayoutConfig {
                steps: 1,
                epochs: 1,
                ..cfg
            },
        );
        last.run_to_end();
        assert_eq!(last.snapshot().edge_points, out.edge_points);
        assert_eq!(last.snapshot().max_move, 4.0);
        let mut zero =
            ForceLayoutSession::new(state.clone(), energy, ForceLayoutConfig { steps: 0, ..cfg });
        zero.run_to_end();
        assert_eq!(zero.snapshot().edge_points, state.edge_points);
        assert_eq!(zero.snapshot().iteration, 0);
    }

    #[test]
    fn external_pull_balance_matches_energy_and_is_translation_invariant() {
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        let a = builder.add_node(PointConstraint::default());
        let b = builder.add_node(PointConstraint::default());
        builder.add_edge(a, b, PointConstraint::default(), false);
        for _ in 0..2 {
            builder.add_external_edge(a, PointConstraint::default(), false, Flow::Sink);
        }
        for _ in 0..3 {
            builder.add_external_edge(b, PointConstraint::default(), false, Flow::Source);
        }
        let graph: HedgeGraph<_, _> = builder.build();
        let original = graph.new_layout_state(
            vec![Point2::new(-1.0, -2.0), Point2::new(3.0, 2.0)].into(),
            vec![
                Point2::new(1.0, 1.0),
                Point2::new(-4.0, -1.0),
                Point2::new(-3.0, 2.0),
                Point2::new(6.0, -3.0),
                Point2::new(5.0, 1.0),
                Point2::new(4.0, 4.0),
            ]
            .into(),
            1.0,
            0.0,
            true,
        );
        let node_z = vec![0.0; 2].into();
        let edge_z = vec![0.0; 6].into();
        for (balance, incoming, outgoing, reaction) in [
            (0.0, -6.0, 6.0, -3.0),
            (
                0.5,
                -6.0 * 0.5_f64.sqrt(),
                6.0 * (1.0_f64 / 3.0).sqrt(),
                6.0 * 0.5_f64.sqrt() - 9.0 * (1.0_f64 / 3.0).sqrt(),
            ),
            (1.0, -3.0, 2.0, 0.0),
            (2.0, -1.5, 2.0 / 3.0, 0.5),
            (
                2.5,
                -1.5 * 0.5_f64.sqrt(),
                (2.0 / 3.0) * (1.0_f64 / 3.0).sqrt(),
                1.5 * 0.5_f64.sqrt() - (1.0_f64 / 3.0).sqrt(),
            ),
        ] {
            for centroid_charge in [0.0, 1.7] {
                let energy = SpringChargeEnergy {
                    k_spring: 0.0,
                    external_pull: 6.0,
                    external_pull_balance: balance,
                    dangling_centroid_charge: centroid_charge,
                    ..SpringChargeEnergy::from_graph(
                        2,
                        2.0,
                        2.0,
                        ParamTuning {
                            beta: 0.0,
                            ..ParamTuning::default()
                        },
                    )
                };
                let original_energy = energy.energy(None, &original);
                for translation in [Vector2::zero(), Vector2::new(-53.0, 18.0)] {
                    let mut state = original.clone();
                    for (_, point) in state.vertex_points.iter_mut() {
                        *point += translation;
                    }
                    for (_, point) in state.edge_points.iter_mut() {
                        *point += translation;
                    }
                    assert!((energy.energy(None, &state) - original_energy).abs() < 1e-10);
                    let (forces_v, forces_e, _) = compute_forces(
                        &state,
                        &energy,
                        &node_z,
                        &edge_z,
                        &state
                            .graph
                            .new_hedgevec(|h, _| vec![0.0; state.route_points[h].len()]),
                        0.0,
                        &ForceWorkSet::new(&state),
                    );
                    let total = forces_v
                        .iter()
                        .map(|(_, f)| f)
                        .chain(forces_e.iter().map(|(_, f)| f))
                        .fold(Vector3::zero(), |sum, f| sum + f);
                    assert!(total.magnitude() < 1e-12);
                    if centroid_charge == 0.0 {
                        let expected_force = |force: Vector3<f64>, x| {
                            let expected = Vector3::new(x, 0.0, 0.0);
                            if balance == 0.0 || balance == 1.0 {
                                assert_eq!(force, expected);
                            } else {
                                assert!((force - expected).magnitude() < 1e-12);
                            }
                        };
                        for (_, force) in &forces_v {
                            expected_force(*force, reaction);
                        }
                        for i in 1..3 {
                            expected_force(forces_e[EdgeIndex(i)], incoming);
                        }
                        for i in 3..6 {
                            expected_force(forces_e[EdgeIndex(i)], outgoing);
                        }
                    }
                    for (index, force) in forces_v
                        .iter()
                        .map(|(i, f)| (LayoutPointIndex::Node(i), f))
                        .chain(forces_e.iter().map(|(i, f)| (LayoutPointIndex::Edge(i), f)))
                    {
                        for axis in 0..2 {
                            let mut plus = state.clone();
                            let mut minus = state.clone();
                            for (sample, offset) in [(&mut plus, 1e-4), (&mut minus, -1e-4)] {
                                match index {
                                    LayoutPointIndex::Node(i) => {
                                        sample.vertex_points[i][axis] += offset;
                                        sample.changed_nodes.add(i);
                                    }
                                    LayoutPointIndex::Edge(i) => {
                                        sample.edge_points[i][axis] += offset;
                                        sample.changed_edges.add(i);
                                    }
                                }
                            }
                            let plus_energy = energy.energy(None, &plus);
                            let gradient = (plus_energy - energy.energy(None, &minus)) / 2e-4;
                            assert!((force[axis] + gradient).abs() < 1e-7);
                            let incremental = energy.energy(Some((&state, original_energy)), &plus);
                            assert!((incremental - plus_energy).abs() < 1e-10);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn distributed_attachment_gain_matches_shared_coordinate_energy_gradient() {
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        let nodes = (0..3)
            .map(|_| builder.add_node(PointConstraint::default()))
            .collect::<Vec<_>>();
        for i in 0..2 {
            builder.add_edge(nodes[i], nodes[i + 1], PointConstraint::default(), false);
        }
        for _ in 0..2 {
            builder.add_external_edge(nodes[0], PointConstraint::default(), false, Flow::Sink);
        }
        for owner in [1, 1, 2, 2] {
            builder.add_external_edge(
                nodes[owner],
                PointConstraint {
                    x: Constraint::Grouped(
                        LayoutPointIndex::Edge(EdgeIndex(4)),
                        ShiftDirection::Any,
                    ),
                    y: Constraint::Free,
                },
                false,
                Flow::Source,
            );
        }
        let graph: HedgeGraph<_, _> = builder.build();
        let state = graph.new_layout_state(
            vec![
                Point2::new(0.0, 0.0),
                Point2::new(1.0, 0.0),
                Point2::new(2.0, 0.0),
            ]
            .into(),
            vec![
                Point2::new(0.5, 0.0),
                Point2::new(1.5, 0.0),
                Point2::new(-1.0, -1.0),
                Point2::new(-1.0, 1.0),
                Point2::new(3.0, -2.0),
                Point2::new(3.0, -1.0),
                Point2::new(3.0, 1.0),
                Point2::new(3.0, 2.0),
            ]
            .into(),
            1.0,
            0.0,
            true,
        );
        for attachment in [0.0, 1.0, 16.0] {
            for balance in [0.0, 0.25, 1.0, 2.0] {
                let energy = SpringChargeEnergy {
                    k_spring: 0.0,
                    external_pull: 2.0,
                    external_pull_balance: balance,
                    external_pull_attachment: attachment,
                    ..SpringChargeEnergy::from_graph(
                        3,
                        4.0,
                        4.0,
                        ParamTuning {
                            beta: 0.0,
                            ..ParamTuning::default()
                        },
                    )
                };
                let (forces_v, forces_e, _) = compute_forces(
                    &state,
                    &energy,
                    &vec![0.0; 3].into(),
                    &vec![0.0; 8].into(),
                    &graph.new_hedgevec(|_, _| Vec::new()),
                    0.0,
                    &ForceWorkSet::new(&state),
                );
                let expected = 8.0 * (0.25 + attachment * 0.25).powf(balance);
                assert!((forces_e[EdgeIndex(4)].x - expected).abs() < 1e-12);
                for edge in 5..8 {
                    assert_eq!(forces_e[EdgeIndex(edge)].x, 0.0);
                }
                let total = forces_v
                    .iter()
                    .map(|(_, f)| f.x)
                    .chain(forces_e.iter().map(|(_, f)| f.x))
                    .sum::<f64>();
                assert!(total.abs() < 1e-12);
                let mut plus = state.clone();
                let mut minus = state.clone();
                for edge in 4..8 {
                    plus.edge_points[EdgeIndex(edge)].x += 1e-4;
                    minus.edge_points[EdgeIndex(edge)].x -= 1e-4;
                    plus.changed_edges.add(EdgeIndex(edge));
                }
                let reference = energy.energy(None, &state);
                let plus_energy = energy.energy(None, &plus);
                let gradient = (plus_energy - energy.energy(None, &minus)) / 2e-4;
                assert!((forces_e[EdgeIndex(4)].x + gradient).abs() < 1e-7);
                assert!(
                    (energy.energy(Some((&state, reference)), &plus) - plus_energy).abs() < 1e-10
                );
            }
        }
    }

    #[test]
    fn external_pull_balance_leaves_radial_and_single_leg_series_forces_unchanged() {
        for length in [1, 4] {
            for last_flow in [Flow::Sink, Flow::Source] {
                let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
                let nodes = (0..=length)
                    .map(|_| builder.add_node(PointConstraint::default()))
                    .collect::<Vec<_>>();
                for i in 0..length {
                    builder.add_edge(nodes[i], nodes[i + 1], PointConstraint::default(), false);
                }
                builder.add_external_edge(nodes[0], PointConstraint::default(), false, Flow::Sink);
                builder.add_external_edge(
                    nodes[length],
                    PointConstraint::default(),
                    false,
                    last_flow,
                );
                let graph: HedgeGraph<_, _> = builder.build();
                let state = graph.new_layout_state(
                    (0..=length)
                        .map(|i| Point2::new(i as f64, 0.0))
                        .collect::<Vec<_>>()
                        .into(),
                    (0..length + 2)
                        .map(|i| Point2::new(i as f64 - 1.0, 2.0))
                        .collect::<Vec<_>>()
                        .into(),
                    1.0,
                    0.0,
                    false,
                );
                let mut energy = SpringChargeEnergy {
                    k_spring: 0.0,
                    external_pull: 5.0,
                    external_pull_balance: 0.0,
                    ..SpringChargeEnergy::from_graph(
                        length + 1,
                        4.0,
                        4.0,
                        ParamTuning {
                            beta: 0.0,
                            ..ParamTuning::default()
                        },
                    )
                };
                let node_z = vec![0.0; length + 1].into();
                let edge_z = vec![0.0; length + 2].into();
                let workset = ForceWorkSet::new(&state);
                let baseline = compute_forces(
                    &state,
                    &energy,
                    &node_z,
                    &edge_z,
                    &state
                        .graph
                        .new_hedgevec(|h, _| vec![0.0; state.route_points[h].len()]),
                    0.0,
                    &workset,
                );
                let baseline_energy = energy.energy(None, &state);
                for balance in [0.5, 1.0, 2.0, 2.5] {
                    energy.external_pull_balance = balance;
                    for attachment in [0.0, 1.0, 16.0, f64::MAX] {
                        energy.external_pull_attachment = attachment;
                        let forces = compute_forces(
                            &state,
                            &energy,
                            &node_z,
                            &edge_z,
                            &state
                                .graph
                                .new_hedgevec(|h, _| vec![0.0; state.route_points[h].len()]),
                            0.0,
                            &workset,
                        );
                        assert!((energy.energy(None, &state) - baseline_energy).abs() < 1e-10);
                        for (i, force) in &forces.0 {
                            assert!((*force - baseline.0[i]).magnitude() < 1e-12);
                        }
                        for (i, force) in &forces.1 {
                            assert!((*force - baseline.1[i]).magnitude() < 1e-12);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn normalized_pull_preserves_pins_and_streamed_execution() {
        let fixed = PointConstraint {
            x: Constraint::Fixed,
            y: Constraint::Fixed,
        };
        let free = PointConstraint::default();
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        let a = builder.add_node(fixed);
        let b = builder.add_node(free);
        builder.add_edge(a, b, free, false);
        builder.add_external_edge(a, fixed, false, Flow::Sink);
        builder.add_external_edge(a, free, false, Flow::Sink);
        for _ in 0..3 {
            builder.add_external_edge(b, free, false, Flow::Source);
        }
        let graph: HedgeGraph<_, _> = builder.build();
        let state = graph.new_layout_state(
            vec![Point2::new(-1.0, -2.0), Point2::new(3.0, 2.0)].into(),
            vec![
                Point2::new(1.0, 1.0),
                Point2::new(-4.0, -1.0),
                Point2::new(-3.0, 2.0),
                Point2::new(6.0, -3.0),
                Point2::new(5.0, 1.0),
                Point2::new(4.0, 4.0),
            ]
            .into(),
            1.0,
            0.0,
            false,
        );
        let energy = SpringChargeEnergy::from_graph(
            2,
            4.0,
            4.0,
            ParamTuning {
                external_pull: 1.0,
                ..ParamTuning::default()
            },
        );
        let cfg = ForceLayoutConfig {
            steps: 13,
            epochs: 3,
            step: 0.02,
            cool: 0.85,
            max_delta: 0.1,
            early_tol: 0.0,
            seed: 17,
            depth_scale: 1.0,
            flattening_end: 0.5,
            initial_repulsion: 0.15,
            repulsion_growth: 0.7,
        };
        let mut batch = ForceLayoutSession::new(state.clone(), energy, cfg);
        batch.run_to_end();
        let mut streamed = ForceLayoutSession::new(state.clone(), energy, cfg);
        for amount in [1, 7, 0, 3, 11] {
            streamed.step(amount);
        }
        streamed.run_to_end();
        let batch = batch.into_state();
        let streamed = streamed.into_state();
        assert_eq!(streamed.vertex_points, batch.vertex_points);
        assert_eq!(streamed.edge_points, batch.edge_points);
        assert_eq!(streamed.vertex_depths, batch.vertex_depths);
        assert_eq!(streamed.edge_depths, batch.edge_depths);
        assert_eq!(
            streamed.external_pull_topology,
            state.external_pull_topology
        );
        assert_eq!(streamed.vertex_points[a], state.vertex_points[a]);
        assert_eq!(
            streamed.edge_points[EdgeIndex(1)],
            state.edge_points[EdgeIndex(1)]
        );
        assert_eq!(state.external_pull_topology[EdgeIndex(1)].load_share, 0.5);
        assert_eq!(state.external_pull_topology[EdgeIndex(2)].load_share, 0.5);
        for i in 3..6 {
            assert_eq!(
                state.external_pull_topology[EdgeIndex(i)].load_share,
                1.0 / 3.0
            );
        }
    }

    #[test]
    fn same_direction_external_pull_is_radial_balanced_and_matches_energy() {
        for flow in [Flow::Source, Flow::Sink] {
            let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
            let a = builder.add_node(PointConstraint::default());
            let b = builder.add_node(PointConstraint::default());
            builder.add_external_edge(a, PointConstraint::default(), false, flow);
            builder.add_external_edge(b, PointConstraint::default(), false, flow);
            let graph: HedgeGraph<_, _> = builder.build();
            let energy = SpringChargeEnergy {
                k_spring: 0.0,
                external_pull: 5.0,
                ..SpringChargeEnergy::from_graph(
                    2,
                    2.0,
                    2.0,
                    ParamTuning {
                        beta: 0.0,
                        ..ParamTuning::default()
                    },
                )
            };
            let mut state = graph.new_layout_state(
                vec![Point2::new(-1.0, -2.0), Point2::new(1.0, 2.0)].into(),
                vec![Point2::new(3.0, 4.0), Point2::new(-12.0, 5.0)].into(),
                1.0,
                0.0,
                false,
            );
            let workset = ForceWorkSet::new(&state);
            let (forces_v, forces_e, _) = compute_forces(
                &state,
                &energy,
                &vec![0.0; 2].into(),
                &vec![0.0; 2].into(),
                &state
                    .graph
                    .new_hedgevec(|h, _| vec![0.0; state.route_points[h].len()]),
                0.0,
                &workset,
            );
            assert!((forces_e[EdgeIndex(0)] - Vector3::new(3.0, 4.0, 0.0)).magnitude() < 1e-12);
            assert!((forces_e[EdgeIndex(1)].magnitude() - 5.0).abs() < 1e-12);
            let total = forces_v
                .iter()
                .map(|(_, force)| force)
                .chain(forces_e.iter().map(|(_, force)| force))
                .fold(Vector3::zero(), |sum, force| sum + force);
            assert!(total.magnitude() < 1e-12);
            assert_eq!(energy.energy(None, &state), -90.0);
            for (index, force) in forces_v
                .iter()
                .map(|(i, f)| (LayoutPointIndex::Node(i), f))
                .chain(forces_e.iter().map(|(i, f)| (LayoutPointIndex::Edge(i), f)))
            {
                for axis in 0..2 {
                    let mut plus = state.clone();
                    let mut minus = state.clone();
                    for (sample, shift) in [(&mut plus, 1e-5), (&mut minus, -1e-5)] {
                        let point = match index {
                            LayoutPointIndex::Node(i) => &mut sample.vertex_points[i],
                            LayoutPointIndex::Edge(i) => &mut sample.edge_points[i],
                        };
                        point[axis] += shift;
                    }
                    let gradient =
                        (energy.energy(None, &plus) - energy.energy(None, &minus)) / 2e-5;
                    assert!((force[axis] + gradient).abs() < 1e-8);
                }
            }
            // Increasing distance and changing only rest lengths cannot change the pull.
            state.edge_points[EdgeIndex(0)] = Point2::new(30.0, 40.0);
            state.edge_spring_length_scales = vec![10.0, 0.1].into();
            let (_, stretched, _) = compute_forces(
                &state,
                &energy,
                &vec![0.0; 2].into(),
                &vec![0.0; 2].into(),
                &state
                    .graph
                    .new_hedgevec(|h, _| vec![0.0; state.route_points[h].len()]),
                0.0,
                &workset,
            );
            assert!((stretched[EdgeIndex(0)] - forces_e[EdgeIndex(0)]).magnitude() < 1e-12);
        }
    }

    #[test]
    fn repulsion_continuation_is_smooth_monotone_and_reaches_final_settings() {
        let cfg = ForceLayoutConfig {
            steps: 1001,
            epochs: 1,
            step: 0.1,
            cool: 1.0,
            max_delta: 0.0,
            early_tol: 0.0,
            seed: 7,
            depth_scale: 0.0,
            flattening_end: 0.0,
            initial_repulsion: 0.15,
            repulsion_growth: 0.7,
        };
        assert_eq!(cfg.repulsion_scale(0, 1001), 0.15);
        assert_eq!(cfg.repulsion_scale(700, 1001), 1.0);
        assert_eq!(cfg.repulsion_scale(1000, 1001), 1.0);
        assert!((cfg.repulsion_scale(350, 1001) - 0.575).abs() < 1e-12);
        let mut previous = 0.15;
        for iteration in 0..=1000 {
            let scale = cfg.repulsion_scale(iteration, 1001);
            assert!(scale >= previous && scale <= 1.0);
            previous = scale;
        }
        // Smoothstep has zero slope at both joins to constant settings.
        assert!(cfg.repulsion_scale(1, 1001) - 0.15 < 1e-5);
        assert!(1.0 - cfg.repulsion_scale(699, 1001) < 1e-5);
        for total in [0_usize, 1, 11] {
            assert_eq!(cfg.repulsion_scale(total.saturating_sub(1), total), 1.0);
            for iteration in 0..total {
                assert_eq!(
                    ForceLayoutConfig {
                        initial_repulsion: 1.0,
                        ..cfg
                    }
                    .repulsion_scale(iteration, total),
                    1.0
                );
                assert_eq!(
                    ForceLayoutConfig {
                        repulsion_growth: 0.0,
                        ..cfg
                    }
                    .repulsion_scale(iteration, total),
                    1.0
                );
            }
        }
    }

    #[test]
    fn repulsion_continuation_preserves_session_coordinates_and_default_trajectory() {
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        let a = builder.add_node(PointConstraint::default());
        let b = builder.add_node(PointConstraint::default());
        builder.add_edge(a, b, PointConstraint::default(), false);
        builder.add_external_edge(a, PointConstraint::default(), false, Flow::Sink);
        builder.add_external_edge(b, PointConstraint::default(), false, Flow::Source);
        let graph: HedgeGraph<_, _> = builder.build();
        let state = graph.new_layout_state(
            vec![Point2::new(-1.0, -0.5), Point2::new(1.0, 0.5)].into(),
            vec![
                Point2::new(0.0, 0.5),
                Point2::new(-2.0, -1.0),
                Point2::new(2.0, 1.0),
            ]
            .into(),
            1.0,
            0.0,
            false,
        );
        let energy = SpringChargeEnergy::from_graph(
            2,
            2.0,
            2.0,
            ParamTuning {
                gamma_dangling_centroid: 1.0,
                external_pull: 0.5,
                ..ParamTuning::default()
            },
        );
        let cfg = ForceLayoutConfig {
            steps: 11,
            epochs: 1,
            step: 0.02,
            cool: 1.0,
            max_delta: 0.1,
            early_tol: 0.0,
            seed: 7,
            depth_scale: 0.0,
            flattening_end: 0.0,
            initial_repulsion: 0.15,
            repulsion_growth: 0.7,
        };
        let mut session = ForceLayoutSession::new(state.clone(), energy, cfg);
        let initial = session.snapshot();
        let unchanged = session.step(0);
        assert_eq!(unchanged.vertex_points, initial.vertex_points);
        assert_eq!(unchanged.edge_points, initial.edge_points);
        // The first continuation step equals the same ordinary solver with all
        // repulsive coefficients reduced, while springs and pulling stay fixed.
        let mut compact = energy;
        compact.c_vv *= cfg.initial_repulsion;
        compact.c_ev *= cfg.initial_repulsion;
        compact.c_ee_local *= cfg.initial_repulsion;
        compact.dangling_charge *= cfg.initial_repulsion;
        compact.dangling_centroid_charge *= cfg.initial_repulsion;
        let mut fixed = ForceLayoutSession::new(
            state.clone(),
            compact,
            ForceLayoutConfig {
                initial_repulsion: 1.0,
                ..cfg
            },
        );
        let first = session.step(1);
        let expected = fixed.step(1);
        assert_eq!(first.vertex_points, expected.vertex_points);
        assert_eq!(first.edge_points, expected.edge_points);
        session.step(3);
        session.run_to_end();
        let mut continuous = ForceLayoutSession::new(state.clone(), energy, cfg);
        continuous.run_to_end();
        assert_eq!(
            session.snapshot().vertex_points,
            continuous.snapshot().vertex_points
        );
        assert_eq!(
            session.snapshot().edge_points,
            continuous.snapshot().edge_points
        );
        for initial_repulsion in [0.0, 0.15, 1.0] {
            let base_cfg = ForceLayoutConfig {
                initial_repulsion,
                repulsion_growth: 0.0,
                ..cfg
            };
            let mut instant = ForceLayoutSession::new(state.clone(), energy, base_cfg);
            let mut default = ForceLayoutSession::new(
                state.clone(),
                energy,
                ForceLayoutConfig {
                    initial_repulsion: 1.0,
                    ..cfg
                },
            );
            instant.run_to_end();
            default.run_to_end();
            assert_eq!(
                instant.snapshot().vertex_points,
                default.snapshot().vertex_points
            );
            assert_eq!(
                instant.snapshot().edge_points,
                default.snapshot().edge_points
            );
        }
        // A frozen or apparently converged compact state is not a final solution.
        for (depth_scale, flattening_end, expected_iterations) in [(0.0, 0.0, 8), (1.0, 0.9, 10)] {
            let mut frozen = ForceLayoutSession::new(
                state.clone(),
                energy,
                ForceLayoutConfig {
                    step: 0.0,
                    early_tol: f64::MAX,
                    depth_scale,
                    flattening_end,
                    ..cfg
                },
            );
            frozen.run_to_end();
            assert_eq!(frozen.snapshot().iteration, expected_iterations);
            assert_eq!(frozen.snapshot().vertex_points, state.vertex_points);
            assert_eq!(frozen.snapshot().edge_points, state.edge_points);
        }
    }

    #[test]
    fn external_pull_is_constant_horizontal_balanced_and_matches_energy() {
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        let a = builder.add_node(PointConstraint::default());
        let b = builder.add_node(PointConstraint::default());
        builder.add_external_edge(a, PointConstraint::default(), false, Flow::Source);
        builder.add_external_edge(b, PointConstraint::default(), false, Flow::Sink);
        let graph: HedgeGraph<_, _> = builder.build();
        let energy = SpringChargeEnergy {
            k_spring: 0.0,
            ..SpringChargeEnergy::from_graph(
                2,
                2.0,
                4.0,
                ParamTuning {
                    beta: 0.0,
                    external_pull: 3.0,
                    ..ParamTuning::default()
                },
            )
        };
        for translation in [-137.0, 0.0, 213.0] {
            let state = graph.new_layout_state(
                vec![
                    Point2::new(99.0 + translation, -2.0),
                    Point2::new(101.0 + translation, 2.0),
                ]
                .into(),
                vec![
                    Point2::new(100.0 + translation, 0.0),
                    Point2::new(104.0 + translation, 7.0),
                ]
                .into(),
                1.0,
                0.0,
                false,
            );
            assert!((energy.energy(None, &state) - 24.0).abs() < 1e-10);
            let workset = ForceWorkSet::new(&state);
            for scale in [0.0, 1.0] {
                let (forces_v, forces_e, _) = compute_forces(
                    &state,
                    &energy,
                    &vec![100.0, -20.0].into(),
                    &vec![-50.0, 70.0].into(),
                    &state
                        .graph
                        .new_hedgevec(|h, _| vec![0.0; state.route_points[h].len()]),
                    scale,
                    &workset,
                );
                // One endpoint starts at the centroid; the incoming one starts on the wrong side.
                assert_eq!(forces_e[EdgeIndex(0)], Vector3::new(6.0, 0.0, 0.0));
                assert_eq!(forces_e[EdgeIndex(1)], Vector3::new(-6.0, 0.0, 0.0));
                for (_, force) in &forces_v {
                    assert_eq!(*force, Vector3::zero());
                }
                for i in 0..4 {
                    let mut plus = state.clone();
                    let mut minus = state.clone();
                    let h = 1e-4;
                    let force = if i < 2 {
                        plus.vertex_points[NodeIndex(i)].x += h;
                        minus.vertex_points[NodeIndex(i)].x -= h;
                        forces_v[NodeIndex(i)].x
                    } else {
                        plus.edge_points[EdgeIndex(i - 2)].x += h;
                        minus.edge_points[EdgeIndex(i - 2)].x -= h;
                        forces_e[EdgeIndex(i - 2)].x
                    };
                    let gradient =
                        (energy.energy(None, &plus) - energy.energy(None, &minus)) / (2.0 * h);
                    assert!((force + gradient).abs() < 1e-7);
                }
            }
        }
    }

    #[test]
    fn isolated_half_edge_radial_pull_matches_energy_and_ignores_complement() {
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        let a = builder.add_node(PointConstraint::default());
        let b = builder.add_node(PointConstraint::default());
        builder.add_edge(a, b, PointConstraint::default(), false);
        let graph: HedgeGraph<_, _> = builder.build();
        let HedgePair::Paired { source, sink } = graph.iter_edges().next().unwrap().0 else {
            panic!("expected paired edge");
        };
        let energy = SpringChargeEnergy {
            k_spring: 0.0,
            ..SpringChargeEnergy::from_graph(
                1,
                1.0,
                1.0,
                ParamTuning {
                    beta: 0.0,
                    external_pull: 3.0,
                    ..ParamTuning::default()
                },
            )
        };
        for hedge in [source, sink] {
            let selected_node = graph.node_id(hedge);
            let mut selected = graph.empty_subgraph::<SuBitGraph>();
            selected.add(hedge);
            let mut positions: NodeVec<_> = vec![Point2::new(1000.0, -2000.0); 2].into();
            positions[selected_node] = Point2::new(10.0, 2.0);
            let state = graph
                .new_layout_state(
                    positions,
                    vec![Point2::new(14.0, 3.0)].into(),
                    1.0,
                    0.0,
                    false,
                )
                .with_active_subgraph(selected);
            let workset = ForceWorkSet::new(&state);
            let (forces_v, forces_e, _) = compute_forces(
                &state,
                &energy,
                &vec![0.0; 2].into(),
                &vec![0.0].into(),
                &state
                    .graph
                    .new_hedgevec(|h, _| vec![0.0; state.route_points[h].len()]),
                0.0,
                &workset,
            );
            // A single exposed half-edge has no incoming/outgoing partition.
            assert!(
                (forces_e[EdgeIndex(0)]
                    - Vector3::new(12.0 / 17.0_f64.sqrt(), 3.0 / 17.0_f64.sqrt(), 0.0))
                .magnitude()
                    < 1e-12
            );
            assert_eq!(forces_v[selected_node], -forces_e[EdgeIndex(0)]);
            for i in 0..3 {
                let mut plus = state.clone();
                let mut minus = state.clone();
                let h = 1e-4;
                let force = if i < 2 {
                    plus.vertex_points[NodeIndex(i)].x += h;
                    minus.vertex_points[NodeIndex(i)].x -= h;
                    forces_v[NodeIndex(i)].x
                } else {
                    plus.edge_points[EdgeIndex(0)].x += h;
                    minus.edge_points[EdgeIndex(0)].x -= h;
                    forces_e[EdgeIndex(0)].x
                };
                let gradient =
                    (energy.energy(None, &plus) - energy.energy(None, &minus)) / (2.0 * h);
                assert!((force + gradient).abs() < 1e-7);
            }
        }
    }

    #[test]
    fn external_pull_respects_pins_and_preserves_free_y() {
        let fixed = PointConstraint {
            x: Constraint::Fixed,
            y: Constraint::Fixed,
        };
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        let node = builder.add_node(fixed);
        builder.add_external_edge(node, fixed, false, Flow::Sink);
        builder.add_external_edge(node, PointConstraint::default(), false, Flow::Source);
        let graph: HedgeGraph<_, _> = builder.build();
        let mut state = graph.new_layout_state(
            vec![Point2::new(20.0, 30.0)].into(),
            vec![Point2::new(25.0, 35.0), Point2::new(15.0, 32.0)].into(),
            1.0,
            0.0,
            false,
        );
        let energy = SpringChargeEnergy {
            k_spring: 0.0,
            ..SpringChargeEnergy::from_graph(
                1,
                1.0,
                1.0,
                ParamTuning {
                    beta: 0.0,
                    external_pull: 3.0,
                    ..ParamTuning::default()
                },
            )
        };
        force_directed_layout(
            &mut state,
            &energy,
            ForceLayoutConfig {
                steps: 100,
                epochs: 1,
                step: 0.1,
                cool: 1.0,
                max_delta: 0.5,
                early_tol: 0.0,
                seed: 42,
                depth_scale: 0.0,
                flattening_end: 0.0,
                initial_repulsion: 1.0,
                repulsion_growth: 0.7,
            },
        );
        assert_eq!(state.vertex_points[NodeIndex(0)], Point2::new(20.0, 30.0));
        assert_eq!(state.edge_points[EdgeIndex(0)], Point2::new(25.0, 35.0));
        // Every iteration moves the free leg at least the first step, 0.1 * 3, and
        // at most the clamp, 0.5, as the constant pull accelerates it.
        let x = state.edge_points[EdgeIndex(1)].x;
        assert!((45.0 - 1e-9..=65.0 + 1e-9).contains(&x), "{x}");
        assert_eq!(state.edge_points[EdgeIndex(1)].y, 32.0);
    }

    #[test]
    fn edge_spring_length_scales_change_forces_consistently_with_energy() {
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        let a = builder.add_node(PointConstraint::default());
        let b = builder.add_node(PointConstraint::default());
        builder.add_edge(a, b, PointConstraint::default(), false);
        builder.add_external_edge(a, PointConstraint::default(), false, Flow::Source);
        builder.add_external_edge(b, PointConstraint::default(), false, Flow::Sink);
        let graph: HedgeGraph<_, _> = builder.build();
        let mut state = graph.new_layout_state(
            vec![Point2::origin(), Point2::new(3.0, 4.0)].into(),
            vec![
                Point2::new(0.0, 4.0),
                Point2::new(4.0, 0.0),
                Point2::new(3.0, 8.0),
            ]
            .into(),
            1.0,
            0.0,
            false,
        );
        let energy = SpringChargeEnergy {
            spring_length: 3.0,
            k_spring: 2.0,
            c_vv: 0.0,
            dangling_charge: 0.0,
            dangling_centroid_charge: 0.0,
            external_pull: 0.0,
            external_pull_balance: 1.0,
            external_pull_attachment: 1.0,
            c_ev: 0.0,
            c_ee_local: 0.0,
            c_center: 0.0,
            crossing_penalty: 0.0,
            eps: 1e-4,
        };
        let workset = ForceWorkSet::new(&state);
        let node_z = vec![0.0; 2].into();
        let edge_z = vec![0.0; 3].into();
        let mut buffers = ForceBuffers::new(&state);
        for (scales, expected_energy, node_forces, edge_forces) in [
            (
                [1.0, 1.0, 1.0],
                9.0,
                [Vector3::new(-4.0, 2.0, 0.0), Vector3::new(0.0, -4.0, 0.0)],
                [
                    Vector3::new(0.0, -2.0, 0.0),
                    Vector3::new(4.0, 0.0, 0.0),
                    Vector3::new(0.0, 4.0, 0.0),
                ],
            ),
            (
                [0.5, 1.0, 1.0],
                16.5,
                [Vector3::new(-4.0, 5.0, 0.0), Vector3::new(-3.0, -4.0, 0.0)],
                [
                    Vector3::new(3.0, -5.0, 0.0),
                    Vector3::new(4.0, 0.0, 0.0),
                    Vector3::new(0.0, 4.0, 0.0),
                ],
            ),
            (
                [0.5, 2.0, 1.0],
                76.5,
                [Vector3::new(-16.0, 5.0, 0.0), Vector3::new(-3.0, -4.0, 0.0)],
                [
                    Vector3::new(3.0, -5.0, 0.0),
                    Vector3::new(16.0, 0.0, 0.0),
                    Vector3::new(0.0, 4.0, 0.0),
                ],
            ),
        ] {
            state.edge_spring_length_scales = scales.to_vec().into();
            assert_eq!(energy.energy(None, &state), expected_energy);
            buffers.compute(
                &state,
                &energy,
                (
                    &node_z,
                    &edge_z,
                    &state
                        .graph
                        .new_hedgevec(|h, _| vec![0.0; state.route_points[h].len()]),
                ),
                0.0,
                &workset,
            );
            let forces_v = &buffers.vertices;
            let forces_e = &buffers.edges;
            assert_eq!(*forces_v, node_forces.to_vec().into());
            assert_eq!(*forces_e, edge_forces.to_vec().into());

            for (index, force) in forces_v
                .iter()
                .map(|(i, f)| (LayoutPointIndex::Node(i), f))
                .chain(forces_e.iter().map(|(i, f)| (LayoutPointIndex::Edge(i), f)))
            {
                for axis in 0..2 {
                    let h = 1e-5;
                    let mut plus = state.clone();
                    let mut minus = state.clone();
                    for (sample, offset) in [(&mut plus, h), (&mut minus, -h)] {
                        let point = match index {
                            LayoutPointIndex::Node(i) => &mut sample.vertex_points[i],
                            LayoutPointIndex::Edge(i) => &mut sample.edge_points[i],
                        };
                        point[axis] += offset;
                    }
                    let gradient =
                        (energy.energy(None, &plus) - energy.energy(None, &minus)) / (2.0 * h);
                    assert!((force[axis] + gradient).abs() < 1e-8);
                }
            }
        }
    }

    #[test]
    fn edge_spring_length_scales_do_not_change_other_energy_or_forces() {
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        let a = builder.add_node(PointConstraint::default());
        let b = builder.add_node(PointConstraint::default());
        builder.add_edge(a, b, PointConstraint::default(), false);
        builder.add_external_edge(a, PointConstraint::default(), false, Flow::Source);
        builder.add_external_edge(b, PointConstraint::default(), false, Flow::Sink);
        let graph: HedgeGraph<_, _> = builder.build();
        let mut state = graph.new_layout_state(
            vec![Point2::origin(), Point2::new(3.0, 4.0)].into(),
            vec![
                Point2::new(0.0, 4.0),
                Point2::new(4.0, 0.0),
                Point2::new(3.0, 8.0),
            ]
            .into(),
            1.0,
            0.0,
            false,
        );
        let mut energy = SpringChargeEnergy::from_graph(
            2,
            6.0,
            8.0,
            ParamTuning {
                k_spring: 0.0,
                gamma_dangling_centroid: 1.0,
                crossing_penalty: 2.0,
                ..ParamTuning::default()
            },
        );
        let workset = ForceWorkSet::new(&state);
        energy.external_pull = 2.0;
        let node_z = vec![1.0, -2.0].into();
        let edge_z = vec![3.0, 4.0, -5.0].into();
        let baseline_energy = energy.energy(None, &state);
        let baseline_forces = compute_forces(
            &state,
            &energy,
            &node_z,
            &edge_z,
            &state
                .graph
                .new_hedgevec(|h, _| vec![0.0; state.route_points[h].len()]),
            0.25,
            &workset,
        );
        assert!(baseline_energy > 0.0);
        state.edge_spring_length_scales = vec![0.5, 2.0, 3.0].into();
        assert_eq!(energy.energy(None, &state), baseline_energy);
        assert_eq!(
            compute_forces(
                &state,
                &energy,
                &node_z,
                &edge_z,
                &state
                    .graph
                    .new_hedgevec(|h, _| vec![0.0; state.route_points[h].len()]),
                0.25,
                &workset
            ),
            baseline_forces
        );
    }

    #[test]
    fn auxiliary_depth_seeds_and_pins_are_independent_of_xy() {
        let fixed = PointConstraint {
            x: Constraint::Fixed,
            y: Constraint::Fixed,
        };
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        for _ in 0..3 {
            let node = builder.add_node(fixed);
            builder.add_external_edge(node, fixed, false, Flow::Source);
        }
        let graph: HedgeGraph<_, _> = builder.build();
        let mut state = graph.new_layout_state(
            vec![Point2::origin(); 3].into(),
            vec![Point2::origin(); 3].into(),
            1.0,
            0.0,
            false,
        );
        assert_eq!(state.vertex_depths, vec![None; 3].into());
        assert_eq!(state.edge_depths, vec![None; 3].into());
        assert_eq!(state.vertex_depth_pins, vec![false; 3].into());
        assert_eq!(state.edge_depth_pins, vec![false; 3].into());
        state.vertex_depths = vec![Some(1000.0), Some(2.0), None].into();
        state.edge_depths = vec![Some(-1000.0), Some(-2.0), None].into();
        state.vertex_depth_pins[NodeIndex(0)] = true;
        state.edge_depth_pins[EdgeIndex(0)] = true;
        let original = state.clone();
        assert_eq!(original.vertex_depths, state.vertex_depths);
        assert_eq!(original.edge_depths, state.edge_depths);
        assert_eq!(original.vertex_depth_pins, state.vertex_depth_pins);
        assert_eq!(original.edge_depth_pins, state.edge_depth_pins);
        let workset = ForceWorkSet::new(&state);
        assert_eq!(workset.movable_nodes, vec![NodeIndex(1)]);
        assert_eq!(workset.movable_edges, vec![EdgeIndex(1)]);
        assert_eq!(workset.force_nodes, vec![NodeIndex(1)]);
        assert!(!workset.force_edge[EdgeIndex(0)]);
        assert!(workset.force_edge[EdgeIndex(1)]);
        assert!(!workset.force_edge[EdgeIndex(2)]);
        let energy = SpringChargeEnergy {
            spring_length: 1.0,
            k_spring: 1.0,
            c_vv: 0.0,
            dangling_charge: 0.0,
            dangling_centroid_charge: 0.0,
            external_pull: 0.0,
            external_pull_balance: 1.0,
            external_pull_attachment: 1.0,
            c_ev: 0.0,
            c_ee_local: 0.0,
            c_center: 0.0,
            crossing_penalty: 0.0,
            eps: 1e-4,
        };
        force_directed_layout(
            &mut state,
            &energy,
            ForceLayoutConfig {
                steps: 4,
                epochs: 2,
                step: 0.1,
                cool: 0.9,
                max_delta: 0.2,
                early_tol: 1e-6,
                seed: 2,
                depth_scale: 1.0,
                flattening_end: 0.5,
                initial_repulsion: 1.0,
                repulsion_growth: 0.7,
            },
        );
        assert_eq!(state.vertex_points, original.vertex_points);
        assert_eq!(state.edge_points, original.edge_points);
        assert_eq!(state.vertex_depths[NodeIndex(0)], Some(1000.0));
        assert_eq!(state.edge_depths[EdgeIndex(0)], Some(-1000.0));
        assert_ne!(state.vertex_depths[NodeIndex(1)], Some(2.0));
        assert_ne!(state.edge_depths[EdgeIndex(1)], Some(-2.0));
        assert_eq!(state.vertex_depths[NodeIndex(2)], Some(0.0));
        assert_eq!(state.edge_depths[EdgeIndex(2)], Some(0.0));
    }

    #[test]
    fn free_auxiliary_depths_are_bounded_by_spread_and_supplied_magnitudes() {
        let fixed = PointConstraint {
            x: Constraint::Fixed,
            y: Constraint::Fixed,
        };
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        for _ in 0..2 {
            let node = builder.add_node(fixed);
            builder.add_external_edge(node, fixed, false, Flow::Source);
        }
        let graph: HedgeGraph<_, _> = builder.build();
        let energy = SpringChargeEnergy {
            spring_length: 1.0,
            k_spring: 0.0,
            c_vv: 0.0,
            dangling_charge: 0.0,
            dangling_centroid_charge: 0.0,
            external_pull: 0.0,
            external_pull_balance: 1.0,
            external_pull_attachment: 1.0,
            c_ev: 1e8,
            c_ee_local: 0.0,
            c_center: 0.0,
            crossing_penalty: 0.0,
            eps: 1e-4,
        };
        for (seed, bound) in [(1.0, 10.0), (50.0, 50.0)] {
            let mut state = graph.new_layout_state(
                vec![Point2::origin(); 2].into(),
                vec![Point2::origin(); 2].into(),
                1.0,
                0.0,
                false,
            );
            state.vertex_depths = vec![Some(seed), Some(-seed)].into();
            state.edge_depths = vec![Some(seed), Some(-seed)].into();
            force_directed_layout(
                &mut state,
                &energy,
                ForceLayoutConfig {
                    steps: 10,
                    epochs: 1,
                    step: 100.0,
                    cool: 1.0,
                    max_delta: 0.0,
                    early_tol: 0.0,
                    seed: 2,
                    depth_scale: 1.0,
                    flattening_end: 0.5,
                    initial_repulsion: 1.0,
                    repulsion_growth: 0.7,
                },
            );
            assert_eq!(state.vertex_depths, vec![Some(bound), Some(-bound)].into());
            assert_eq!(state.edge_depths, vec![Some(bound), Some(-bound)].into());
            assert_eq!(state.vertex_points, vec![Point2::origin(); 2].into());
            assert_eq!(state.edge_points, vec![Point2::origin(); 2].into());
        }
    }

    #[test]
    fn effective_depth_forces_obey_chain_rule_and_mask_pins_before_clamping() {
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        let node = builder.add_node(PointConstraint::default());
        builder.add_external_edge(node, PointConstraint::default(), false, Flow::Source);
        let graph: HedgeGraph<_, _> = builder.build();
        let mut state = graph.new_layout_state(
            vec![Point2::origin()].into(),
            vec![Point2::new(3.0, 0.0)].into(),
            1.0,
            0.0,
            false,
        );
        let energy = SpringChargeEnergy {
            spring_length: 1.0,
            k_spring: 2.0,
            c_vv: 0.0,
            dangling_charge: 0.0,
            dangling_centroid_charge: 0.0,
            external_pull: 0.0,
            external_pull_balance: 1.0,
            external_pull_attachment: 1.0,
            c_ev: 0.0,
            c_ee_local: 0.0,
            c_center: 0.5,
            crossing_penalty: 0.0,
            eps: 1e-4,
        };
        let node_z = vec![2.0].into();
        let edge_z = vec![-6.0].into();
        let edge = EdgeIndex(0);
        for pinned in [false, true] {
            state.vertex_depth_pins[node] = pinned;
            state.edge_depth_pins[edge] = pinned;
            let workset = ForceWorkSet::new(&state);
            let (forces_v, forces_e, _) = compute_forces(
                &state,
                &energy,
                &node_z,
                &edge_z,
                &state
                    .graph
                    .new_hedgevec(|h, _| vec![0.0; state.route_points[h].len()]),
                0.5,
                &workset,
            );
            let expected_v = Vector3::new(3.6, 0.0, if pinned { 0.0 } else { -2.65 });
            let expected_e = Vector3::new(-3.6, 0.0, if pinned { 0.0 } else { 2.4 });
            assert!((forces_v[node] - expected_v).magnitude() < 1e-12);
            assert!((forces_e[edge] - expected_e).magnitude() < 1e-12);
            if pinned {
                assert!((clamp_shift3(forces_v[node], 0.2).x - 0.2).abs() < 1e-12);
                assert!((clamp_shift3(forces_e[edge], 0.2).x + 0.2).abs() < 1e-12);
            }
            let (planar_v, planar_e, _) = compute_forces(
                &state,
                &energy,
                &node_z,
                &edge_z,
                &state
                    .graph
                    .new_hedgevec(|h, _| vec![0.0; state.route_points[h].len()]),
                0.0,
                &workset,
            );
            assert_eq!(planar_v[node], Vector3::new(2.0, 0.0, 0.0));
            assert_eq!(planar_e[edge], Vector3::new(-2.0, 0.0, 0.0));
        }
        assert_eq!(point3_from_point(Point2::origin(), 1000.0, 0.0).z, 0.0);

        state.vertex_depth_pins[node] = false;
        state.edge_depth_pins[edge] = false;
        let energy = SpringChargeEnergy {
            k_spring: 0.0,
            c_center: 0.0,
            dangling_centroid_charge: 125.0,
            external_pull: 0.0,
            eps: 0.0,
            ..energy
        };
        let workset = ForceWorkSet::new(&state);
        for scale in [0.0, 0.5, 1.0, 2.0] {
            let (forces_v, forces_e, _) = compute_forces(
                &state,
                &energy,
                &node_z,
                &edge_z,
                &state
                    .graph
                    .new_hedgevec(|h, _| vec![0.0; state.route_points[h].len()]),
                scale,
                &workset,
            );
            assert_eq!(forces_v[node], Vector3::new(-125.0 / 9.0, 0.0, 0.0));
            assert_eq!(forces_e[edge], Vector3::new(125.0 / 9.0, 0.0, 0.0));
        }
    }

    #[test]
    fn depth_schedule_uses_total_budget_without_early_stop_or_cooling_restart() {
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        let node = builder.add_node(PointConstraint::default());
        let graph: HedgeGraph<_, _> = builder.build();
        let energy = SpringChargeEnergy {
            spring_length: 1.0,
            k_spring: 0.0,
            c_vv: 0.0,
            dangling_charge: 0.0,
            dangling_centroid_charge: 0.0,
            external_pull: 0.0,
            external_pull_balance: 1.0,
            external_pull_attachment: 1.0,
            c_ev: 0.0,
            c_ee_local: 0.0,
            c_center: 1.0,
            crossing_penalty: 0.0,
            eps: 1e-4,
        };
        for (steps, epochs, flattening_end, scales) in [
            (0, 5, 0.5, &[][..]),
            (5, 0, 0.5, &[][..]),
            (1, 1, 0.5, &[0.0][..]),
            (1, 5, 0.5, &[1.0, 0.5, 0.0, 0.0, 0.0][..]),
            (5, 1, 0.5, &[1.0, 0.5, 0.0, 0.0, 0.0][..]),
            (1, 5, 1.0, &[1.0, 0.84375, 0.5, 0.15625, 0.0][..]),
            (1, 5, 0.0, &[0.0; 5][..]),
        ] {
            for depth_scale in [0.0, 1.0, 2.0] {
                for cool in [0.0, 0.5, 1.0, -1.0] {
                    for early_tol in [0.0, f64::MAX] {
                        let mut state = graph.new_layout_state(
                            vec![Point2::new(1.0, 2.0)].into(),
                            vec![].into(),
                            1.0,
                            0.0,
                            false,
                        );
                        state.vertex_depths[node] = Some(2.0);
                        let cfg = ForceLayoutConfig {
                            steps,
                            epochs,
                            step: 0.1,
                            cool,
                            max_delta: 0.0,
                            early_tol,
                            seed: 2,
                            depth_scale,
                            flattening_end,
                            initial_repulsion: 1.0,
                            repulsion_growth: 0.7,
                        };
                        let mut session = ForceLayoutSession::new(state, energy, cfg);
                        let mut step = cfg.step;
                        let mut velocity = Vector3::zero();
                        let mut iterations = 0;
                        for (iteration, scale) in scales.iter().enumerate() {
                            let scale = scale * depth_scale;
                            let point = session.state.vertex_points[node];
                            let raw_z = session.node_z[node];
                            let frame = session.step(1);
                            iterations += 1;
                            // While the depth flattens, the point keeps the share of
                            // its plane velocity that the flattening has completed,
                            // speeds up by its force over the cooled time step, and
                            // turns toward that force by the starting mixing. Depth
                            // moves without momentum.
                            if scale != 0.0 {
                                let dt = step.sqrt();
                                let force =
                                    Vector3::new(-point.x, -point.y, -raw_z * scale * scale);
                                velocity = velocity * (1.0 - scale / depth_scale) + force * dt;
                                if force.magnitude2() > 0.0 {
                                    velocity = velocity * (1.0 - FIRE_ALPHA_START)
                                        + force.normalize()
                                            * (FIRE_ALPHA_START * velocity.magnitude());
                                }
                                let expected = point + velocity.truncate() * dt;
                                assert!(
                                    (frame.vertex_points[node] - expected).magnitude() < 1e-12,
                                    "{cfg:?}"
                                );
                                let expected_z = raw_z + velocity.z * dt;
                                velocity.z = 0.0;
                                assert!(
                                    (session.node_z[node] - expected_z).abs() < 1e-12,
                                    "{cfg:?}"
                                );
                            }
                            if scale == 0.0 && (early_tol > 0.0 || step <= 0.0) {
                                break;
                            }
                            if (iteration + 1) % steps == 0 {
                                step = (step * cool).max(0.0);
                            }
                        }
                        assert!(session.done(), "{cfg:?}");
                        assert_eq!(session.snapshot().iteration, iterations, "{cfg:?}");
                    }
                }
            }
        }
    }

    #[test]
    fn center_gravity_force_points_toward_origin() {
        let force = center_gravity_force(Point3::new(2.0, -3.0, 4.0), 0.5);

        assert_eq!(force, Vector3::new(-1.0, 1.5, -2.0));
    }

    #[test]
    fn depth_collapse_restores_visible_spring_length() {
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        let node = builder.add_node(PointConstraint {
            x: Constraint::Fixed,
            y: Constraint::Fixed,
        });
        builder.add_external_edge(
            node,
            PointConstraint {
                x: Constraint::Fixed,
                y: Constraint::Free,
            },
            false,
            Flow::Source,
        );
        let graph: HedgeGraph<_, _> = builder.build();
        let energy = SpringChargeEnergy::from_graph(
            1,
            1.0,
            1.0,
            ParamTuning {
                beta: 0.0,
                ..ParamTuning::default()
            },
        );
        for depth_scale in [0.0, 0.05, 1.0, 2.0] {
            let mut state = graph.new_layout_state(
                vec![Point2::origin()].into(),
                vec![Point2::new(0.0, 0.1)].into(),
                0.2,
                0.0,
                false,
            );
            force_directed_layout(
                &mut state,
                &energy,
                ForceLayoutConfig {
                    steps: 100,
                    epochs: 30,
                    step: 0.1,
                    cool: 0.95,
                    max_delta: 0.2,
                    early_tol: 1e-6,
                    seed: 2,
                    depth_scale,
                    flattening_end: 0.5,
                    initial_repulsion: 1.0,
                    repulsion_growth: 0.7,
                },
            );
            let endpoint = state.edge_points[EdgeIndex(0)];
            assert_eq!(state.vertex_points[node], Point2::origin());
            assert_eq!(endpoint.x, 0.0);
            assert!((endpoint.y.abs() - 2.0 * energy.spring_length).abs() < 1e-4);
        }
    }

    /// Overflowing depth spreads and moves stay finite instead of panicking or
    /// spreading a `NaN`.
    #[test]
    fn overflowing_spreads_and_moves_stay_finite() {
        let mut rng = LayoutRng::seed_from_u64(7);
        for spread in [f64::INFINITY, f64::MAX, f64::NAN, -3.0] {
            let node_z = init_node_z(
                &mut rng,
                &vec![None; 3].into(),
                spread,
                &vec![true; 3].into(),
            );
            let edge_z = init_edge_z(
                &mut rng,
                &vec![None; 3].into(),
                spread,
                &vec![true; 3].into(),
            );
            assert!(node_z.iter().all(|(_, z)| z.is_finite()));
            assert!(edge_z.iter().all(|(_, z)| z.is_finite()));
        }
        let huge = Vector3::new(f64::MAX, -f64::MAX, 0.0);
        let clamped = clamp_shift3(huge, 0.5);
        assert!((clamped.magnitude() - 0.5).abs() < 1e-12 && clamped.x > 0.0 && clamped.y < 0.0);
        for shift in [
            Vector3::new(f64::INFINITY, 0.0, 0.0),
            Vector3::new(f64::NAN, 1.0, 0.0),
        ] {
            assert_eq!(clamp_shift3(shift, 0.5), Vector3::zero());
        }
        assert_eq!(clamp_shift3(huge, 0.0), Vector3::zero());
        let mut velocity = Vector3::new(1e300, 1e300, 0.0);
        let shift = Fire::shift(&mut velocity, 1e10, 0.5, false);
        assert!((shift.magnitude() - 0.5).abs() < 1e-12);
        assert_eq!(velocity, Vector3::zero());
    }

    #[test]
    fn constrained_points_start_on_virtual_layout_plane() {
        let mut rng = LayoutRng::seed_from_u64(7);
        // Unspecified entries without a directly movable planar axis stay on the
        // layout plane instead of being stranded at random z. Explicit depths are
        // independent of XY constraints, and hard pins are never randomized.
        let node_z = init_node_z(
            &mut rng,
            &vec![None, None, None, Some(30.0), Some(-40.0)].into(),
            10.0,
            &vec![false, true, false, false, true].into(),
        );
        let edge_z = init_edge_z(
            &mut rng,
            &vec![None, None, None, Some(-30.0), Some(40.0)].into(),
            10.0,
            &vec![false, false, true, true, false].into(),
        );

        assert_eq!(node_z[NodeIndex(0)], 0.0);
        assert_ne!(node_z[NodeIndex(1)], 0.0);
        assert_eq!(node_z[NodeIndex(2)], 0.0);
        assert_eq!(edge_z[EdgeIndex(0)], 0.0);
        assert_eq!(edge_z[EdgeIndex(1)], 0.0);
        assert_ne!(edge_z[EdgeIndex(2)], 0.0);
        assert_eq!(node_z[NodeIndex(3)], 30.0);
        assert_eq!(node_z[NodeIndex(4)], -40.0);
        assert_eq!(edge_z[EdgeIndex(3)], -30.0);
        assert_eq!(edge_z[EdgeIndex(4)], 40.0);
    }

    /// Drags move grouped members through their reference, pins refuse grouped
    /// vertices, and a reheated session resumes on the plane at full repulsion.
    #[test]
    fn steered_sessions_drag_groups_hold_pins_and_resume_planar() {
        let reference = LayoutPointIndex::Node(NodeIndex(0));
        let column = PointConstraint {
            x: Constraint::Grouped(reference, ShiftDirection::Any),
            y: Constraint::Free,
        };
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        let a = builder.add_node(column);
        let b = builder.add_node(column);
        let c = builder.add_node(PointConstraint::default());
        builder.add_edge(a, b, PointConstraint::default(), false);
        builder.add_edge(b, c, PointConstraint::default(), false);
        builder.add_edge(c, a, PointConstraint::default(), false);
        let graph: HedgeGraph<_, _> = builder.build();
        let state = graph.new_layout_state(
            vec![
                Point2::new(0.0, 0.0),
                Point2::new(0.0, 2.0),
                Point2::new(2.0, 1.0),
            ]
            .into(),
            vec![
                Point2::new(0.0, 1.0),
                Point2::new(1.0, 1.5),
                Point2::new(1.0, 0.5),
            ]
            .into(),
            1.0,
            0.0,
            false,
        );
        let energy = SpringChargeEnergy::from_graph(3, 4.0, 4.0, ParamTuning::default());
        let cfg = ForceLayoutConfig {
            steps: 20,
            epochs: 10,
            step: 0.8,
            cool: 0.85,
            max_delta: 0.5,
            early_tol: 0.0,
            seed: 3,
            depth_scale: 1.0,
            flattening_end: 0.5,
            initial_repulsion: 1.0,
            repulsion_growth: 0.0,
        };
        let mut session = ForceLayoutSession::new(state, energy, cfg);
        session.step(10);
        assert!(!session.planar && session.node_z[c] != 0.0);

        // The member pulls its whole column, and the pointer outlasts the budget.
        session.set_drag_node(b, Point2::new(-3.0, 4.0));
        let frame = session.step(400);
        assert!(!frame.done && session.planar);
        assert_eq!(frame.vertex_points[b], Point2::new(-3.0, 4.0));
        assert_eq!(frame.vertex_points[a].x, -3.0);
        // Steered steps are stable on the plane: the clamp is no longer hit.
        assert!(session.cfg.start_step(energy.k_spring) * session.cooling <= 1.0 / energy.k_spring);
        session.clear_drag();
        assert!(!session.done());

        assert_eq!(session.set_pinned(a, true), Err(ForcePinError::Grouped(0)));
        assert_eq!(
            session.set_pinned(NodeIndex(9), true),
            Err(ForcePinError::OutOfBounds(9))
        );
        session.set_pinned(c, true).unwrap();
        let held = session.snapshot().vertex_points[c];
        session.run_to_end();
        assert!(session.done() && session.is_pinned(c));
        assert_eq!(session.snapshot().vertex_points[c], held);

        session.clear_pins();
        assert!(!session.is_pinned(c));
        let before = session.snapshot();
        session.reheat(0.25);
        assert!(!session.done());
        let after = session.step(1);
        assert_eq!(after.iteration, before.iteration + 1);
        assert!(!after.done);
        session.run_to_end();
        assert!(session.done());
    }

    /// Running to the end lets go of a drag, which would otherwise hold the
    /// schedule open forever.
    #[test]
    fn running_to_the_end_lets_go_of_a_drag() {
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        let a = builder.add_node(PointConstraint::default());
        let b = builder.add_node(PointConstraint::default());
        builder.add_edge(a, b, PointConstraint::default(), false);
        let graph: HedgeGraph<_, _> = builder.build();
        let state = graph.new_layout_state(
            vec![Point2::new(0.0, 0.0), Point2::new(2.0, 0.0)].into(),
            vec![Point2::new(1.0, 0.0)].into(),
            1.0,
            0.0,
            false,
        );
        let energy = SpringChargeEnergy::from_graph(2, 4.0, 4.0, ParamTuning::default());
        let cfg = ForceLayoutConfig {
            steps: 20,
            epochs: 2,
            step: 0.8,
            cool: 0.85,
            max_delta: 0.5,
            early_tol: 0.0,
            seed: 3,
            depth_scale: 0.0,
            flattening_end: 0.5,
            initial_repulsion: 1.0,
            repulsion_growth: 0.0,
        };
        let mut session = ForceLayoutSession::new(state, energy, cfg);
        session.set_drag_node(b, Point2::new(5.0, 1.0));
        assert!(!session.step(100).done, "a drag outlasts the schedule");
        session.set_drag_node(b, Point2::new(5.0, 1.0));
        session.run_to_end();
        assert!(session.done() && session.drags.is_empty());
    }

    #[test]
    fn cross_kind_group_forces_are_summed_at_reference() {
        let reference = LayoutPointIndex::Node(NodeIndex(0));
        let grouped_node = PointConstraint {
            x: Constraint::Grouped(reference, ShiftDirection::Any),
            y: Constraint::Free,
        };
        let grouped_edge = PointConstraint {
            x: Constraint::Grouped(reference, ShiftDirection::Any),
            y: Constraint::Fixed,
        };
        let fixed = PointConstraint {
            x: Constraint::Fixed,
            y: Constraint::Fixed,
        };
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        let a = builder.add_node(grouped_node);
        let b = builder.add_node(fixed);
        builder.add_edge(a, b, grouped_edge, false);
        let graph: HedgeGraph<_, _> = builder.build();

        assert!(can_shift_directly(&grouped_node, reference));
        assert!(!can_shift_directly(
            &grouped_edge,
            LayoutPointIndex::Edge(EdgeIndex(0)),
        ));
        assert!(can_receive_force(
            &grouped_edge,
            LayoutPointIndex::Edge(EdgeIndex(0)),
        ));

        let mut node_points = NodeVec::new();
        node_points.push(Point2::origin());
        node_points.push(Point2::origin());
        let mut edge_points = EdgeVec::new();
        edge_points.push(Point2::origin());
        let mut state = graph.new_layout_state(node_points, edge_points, 1.0, 0.0, false);

        let mut forces_v = NodeVec::new();
        forces_v.push(Vector3::new(1.0, 10.0, 100.0));
        forces_v.push(Vector3::new(2.0, 20.0, 200.0));
        let mut forces_e = EdgeVec::new();
        forces_e.push(Vector3::new(3.0, 30.0, 300.0));

        let mut buffers = ForceBuffers::new(&state);
        project_grouped_forces(
            &ForceWorkSet::new(&state),
            &mut forces_v,
            &mut forces_e,
            &mut buffers.projected_vertices,
            &mut buffers.projected_edges,
        );

        assert_eq!(forces_v[NodeIndex(0)], Vector3::new(4.0, 10.0, 100.0));
        assert_eq!(forces_v[NodeIndex(1)], Vector3::new(0.0, 0.0, 200.0));
        assert_eq!(forces_e[EdgeIndex(0)], Vector3::new(0.0, 0.0, 300.0));

        state.vertex_points[b] = Point2::new(4.0, 0.0);
        state.edge_points[EdgeIndex(0)] = Point2::new(0.0, 2.0);
        state.vertex_depths = vec![Some(3.0), Some(-3.0)].into();
        state.vertex_depth_pins = vec![true; 2].into();
        state.edge_depths[EdgeIndex(0)] = Some(5.0);
        let workset = ForceWorkSet::new(&state);
        assert_eq!(workset.movable_edges, vec![EdgeIndex(0)]);
        assert!(workset.movable_edge_depth[EdgeIndex(0)]);
        let energy = SpringChargeEnergy::from_graph(
            2,
            1.0,
            1.0,
            ParamTuning {
                beta: 0.0,
                ..ParamTuning::default()
            },
        );
        force_directed_layout(
            &mut state,
            &energy,
            ForceLayoutConfig {
                steps: 2,
                epochs: 1,
                step: 0.1,
                cool: 1.0,
                max_delta: 0.2,
                early_tol: 0.0,
                seed: 2,
                depth_scale: 1.0,
                flattening_end: 0.5,
                initial_repulsion: 1.0,
                repulsion_growth: 0.7,
            },
        );
        assert_eq!(state.vertex_points[a].x, state.edge_points[EdgeIndex(0)].x);
        assert_ne!(state.vertex_points[a].x, 0.0);
        assert_eq!(state.vertex_points[b], Point2::new(4.0, 0.0));
        assert_eq!(state.edge_points[EdgeIndex(0)].y, 2.0);
        assert_eq!(state.vertex_depths, vec![Some(3.0), Some(-3.0)].into());
        assert_ne!(state.edge_depths[EdgeIndex(0)], Some(5.0));
    }

    /// Nodes absorbed by pending identifications are no layout points: the
    /// live nodes move as in the compacted copy, the absorbed point stays.
    #[test]
    fn force_layout_skips_nodes_absorbed_by_pending_identifications() {
        let fixture = PendingIdentification::new();
        let energy = SpringChargeEnergy::from_graph(
            fixture.graph.n_live(),
            4.0,
            4.0,
            ParamTuning {
                gamma_dangling_centroid: 1.0,
                external_pull: 0.5,
                ..ParamTuning::default()
            },
        );
        let cfg = ForceLayoutConfig {
            steps: 15,
            epochs: 2,
            step: 0.05,
            cool: 0.9,
            max_delta: 0.2,
            early_tol: 0.0,
            seed: 3,
            depth_scale: 1.0,
            flattening_end: 0.5,
            initial_repulsion: 0.5,
            repulsion_growth: 0.7,
        };
        let [pending, compacted] = fixture.states().map(|mut state| {
            force_directed_layout(&mut state, &energy, cfg);
            state
        });
        let [initial, _] = fixture.states();
        let absorbed = fixture.absorbed;
        assert_eq!(
            pending.vertex_points[absorbed],
            initial.vertex_points[absorbed]
        );
        assert_ne!(pending.vertex_points, initial.vertex_points);
        assert_eq!(
            fixture.compact(&pending.vertex_points),
            compacted.vertex_points
        );
        assert_eq!(pending.vertex_depths[absorbed], None);
        assert_eq!(
            fixture.compact(&pending.vertex_depths),
            compacted.vertex_depths
        );
        assert_eq!(pending.edge_points, compacted.edge_points);
    }

    /// A free start on one line opens across the plane at once, at the size and
    /// in the place where its forces balance as a whole, and the inertial solver
    /// then settles it well before its budget, without bouncing back and forth.
    #[test]
    fn free_line_starts_open_centered_and_settle_early() {
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        let nodes: Vec<_> = (0..5)
            .map(|_| builder.add_node(PointConstraint::default()))
            .collect();
        for (index, &node) in nodes.iter().enumerate() {
            let next = nodes[(index + 1) % nodes.len()];
            builder.add_edge(node, next, PointConstraint::default(), false);
        }
        let graph: HedgeGraph<_, _> = builder.build();
        let line = |offset: f64| -> Vec<_> {
            (0..5)
                .map(|index| Point2::new(40.0 + 6.0 * (index as f64 + offset), 40.0))
                .collect()
        };
        let state = graph.new_layout_state(line(0.0).into(), line(0.5).into(), 1.0, 0.0, false);
        let energy = SpringChargeEnergy::from_graph(5, 4.0, 4.0, ParamTuning::default());
        let cfg = ForceLayoutConfig {
            steps: 100,
            epochs: 30,
            step: 0.05,
            cool: 0.85,
            max_delta: 0.4 * energy.spring_length,
            early_tol: 1e-6 * energy.spring_length,
            seed: 1,
            depth_scale: 1.0,
            flattening_end: 0.5,
            initial_repulsion: 1.0,
            repulsion_growth: 0.7,
        };
        let mut session = ForceLayoutSession::new(state, energy, cfg);

        let start = session.snapshot().vertex_points;
        let center = start
            .iter()
            .fold(Vector2::zero(), |sum, (_, point)| sum + point.to_vec())
            / 5.0;
        let (mut across, mut along) = (0.0_f64, 0.0_f64);
        for (_, point) in start.iter() {
            along = along.max((point.x - center.x).abs());
            across = across.max((point.y - center.y).abs());
        }
        assert!(across > 0.1 * along, "{start:?}");
        // The centering pull balances at the origin, and a pentagon of springs
        // is far smaller than the line it started as.
        assert!(
            center.magnitude() < 0.1 * energy.spring_length,
            "{center:?}"
        );
        assert!(along < 3.0 * energy.spring_length, "{start:?}");

        let mut last = start;
        let mut step = [Vector2::zero(); 5];
        while !session.done() {
            let frame = session.step(1);
            for (index, (node, point)) in frame.vertex_points.iter().enumerate() {
                let moved = *point - last[node];
                assert!(
                    frame.iteration <= 50
                        || moved.magnitude() <= 1e-2
                        || moved.dot(step[index])
                            >= -0.5 * moved.magnitude() * step[index].magnitude(),
                    "iteration {}",
                    frame.iteration
                );
                step[index] = moved;
            }
            last = frame.vertex_points;
        }
        // Flat after 1500 iterations, it stops long before its budget of 3000.
        let iteration = session.snapshot().iteration;
        assert!(iteration < 2400, "{iteration}");
    }

    /// The pentagon of [`free_line_starts_open_centered_and_settle_early`] on
    /// its far line: vertices on the line, edge points half a slot along it.
    struct FarPentagon {
        graph: HedgeGraph<PointConstraint, PointConstraint>,
        vertices: Vec<Point2<f64>>,
        edges: Vec<Point2<f64>>,
        energy: SpringChargeEnergy,
    }

    /// The [`FarPentagon`], with an energy of `tuning`.
    fn far_pentagon(tuning: ParamTuning) -> FarPentagon {
        let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
        let nodes: Vec<_> = (0..5)
            .map(|_| builder.add_node(PointConstraint::default()))
            .collect();
        for (index, &node) in nodes.iter().enumerate() {
            let next = nodes[(index + 1) % nodes.len()];
            builder.add_edge(node, next, PointConstraint::default(), false);
        }
        let line = |offset: f64| -> Vec<_> {
            (0..5)
                .map(|index| Point2::new(40.0 + 6.0 * (index as f64 + offset), 40.0 + index as f64))
                .collect()
        };
        let energy = SpringChargeEnergy::from_graph(5, 4.0, 4.0, tuning);
        FarPentagon {
            graph: builder.build(),
            vertices: line(0.0),
            edges: line(0.5),
            energy,
        }
    }

    fn far_config(energy: &SpringChargeEnergy, step: f64) -> ForceLayoutConfig {
        ForceLayoutConfig {
            steps: 100,
            epochs: 30,
            step,
            cool: 0.85,
            max_delta: 0.4 * energy.spring_length,
            early_tol: 1e-6 * energy.spring_length,
            seed: 1,
            depth_scale: 1.0,
            flattening_end: 0.5,
            initial_repulsion: 1.0,
            repulsion_growth: 0.7,
        }
    }

    /// A warm session continues exactly where its state is, on the plane: where
    /// a fresh session fits and centers the far line first, the warm one shows
    /// it unchanged and then moves within the clamp.
    #[test]
    fn warm_sessions_start_exactly_at_their_state() {
        let FarPentagon {
            graph,
            vertices,
            edges,
            energy,
        } = far_pentagon(ParamTuning::default());
        let cfg = far_config(&energy, 0.05);
        let state = graph.new_layout_state(
            vertices.clone().into(),
            edges.clone().into(),
            1.0,
            0.0,
            false,
        );
        let fresh = ForceLayoutSession::new(state.clone(), energy, cfg).snapshot();
        assert_ne!(fresh.vertex_points[NodeIndex(0)], vertices[0]);

        let mut session = ForceLayoutSession::warm(state, energy, cfg, 0.55);
        let first = session.snapshot();
        assert_eq!(first.iteration, 0);
        assert!(!first.done && session.planar);
        assert_eq!(
            first
                .vertex_points
                .iter()
                .map(|(_, point)| *point)
                .collect::<Vec<_>>(),
            vertices
        );
        assert_eq!(
            first
                .edge_points
                .iter()
                .map(|(_, point)| *point)
                .collect::<Vec<_>>(),
            edges
        );
        let frame = session.step(1);
        assert!(frame.max_move <= cfg.max_delta + 1e-12);
        for (node, point) in frame.vertex_points.iter() {
            assert!((*point - first.vertex_points[node]).magnitude() <= cfg.max_delta + 1e-12);
        }
    }

    /// An infinite or undefined step neither panics in the jitter nor spreads
    /// to the coordinates, with or without springs to bound it.
    #[test]
    fn unusable_steps_keep_the_drawing_finite() {
        for k_spring in [ParamTuning::default().k_spring, 0.0] {
            let FarPentagon {
                graph,
                vertices,
                edges,
                energy,
            } = far_pentagon(ParamTuning {
                k_spring,
                ..ParamTuning::default()
            });
            for step in [f64::INFINITY, f64::NAN] {
                let state = graph.new_layout_state(
                    vertices.clone().into(),
                    edges.clone().into(),
                    1.0,
                    0.0,
                    false,
                );
                let mut session = ForceLayoutSession::new(state, energy, far_config(&energy, step));
                let frame = session.step(50);
                assert!(
                    (frame.vertex_points.iter().map(|(_, point)| point))
                        .chain(frame.edge_points.iter().map(|(_, point)| point))
                        .all(|point| point.x.is_finite() && point.y.is_finite()),
                    "k_spring {k_spring}, step {step}"
                );
            }
        }
    }
}
