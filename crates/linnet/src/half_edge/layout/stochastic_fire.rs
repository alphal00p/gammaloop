//! Stochastic FIRE: annealed Langevin FIRE with a Metropolis gate on crossings.
//!
//! A single inertial loop relaxes [`SpringChargeEnergy`] like the
//! [`ForceLayoutSession`](crate::half_edge::layout::force::ForceLayoutSession)
//! solver, with FIRE 2.0 mixing, an adaptive time step and the same virtual
//! depth collapse. Three stochastic ingredients ride on that loop and vanish
//! together as it cools, so the very same loop freezes into a deterministic
//! FIRE descent without switching solvers:
//!
//! - thermal Langevin kicks of size `sqrt(2 T dt)` on every movable axis, at a
//!   temperature `T` that decays smoothly to zero before the end of the
//!   schedule;
//! - a Metropolis gate that accepts a step creating `n` edge crossings only
//!   with probability `exp(-n * crossing_penalty / T)`, and so rejects them
//!   outright once cold;
//! - Metropolis crossing-escape moves that swap the endpoints of a crossing
//!   pair of edges, reflect one across the other, or place one at the
//!   barycenter of its neighbors; a move that removes crossings is briefly
//!   relaxed before it is judged, as in basin hopping. The deterministic
//!   exchanges on constrained lines of the force solver run alongside.
//!
//! The kicks carry no net translation or rotation, and while the energy is
//! invariant under rotating the whole drawing the velocities lose that motion
//! too, so the drawing settles instead of drifting. The lowest planar energy
//! seen while hot is restored when the temperature reaches zero, if it beats
//! the state the cooling arrived at; the cold tail then relaxes it to
//! equilibrium.
//!
//! ```
//! use cgmath::Point2;
//! use linnet::half_edge::builder::HedgeGraphBuilder;
//! use linnet::half_edge::layout::spring::{ParamTuning, PointConstraint, SpringChargeEnergy};
//! use linnet::half_edge::layout::stochastic_fire::{
//!     stochastic_fire_layout, StochasticFireConfig, StochasticFireSession,
//! };
//! use linnet::half_edge::HedgeGraph;
//!
//! // A four-cycle drawn as a bow tie: its first and third edges cross.
//! let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
//! let nodes: Vec<_> = (0..4).map(|_| builder.add_node(PointConstraint::default())).collect();
//! for i in 0..4 {
//!     builder.add_edge(nodes[i], nodes[(i + 1) % 4], PointConstraint::default(), false);
//! }
//! let graph: HedgeGraph<_, _> = builder.build();
//! let corners = [(0.0, 0.0), (1.0, 0.9), (1.1, 0.0), (0.0, 1.0)].map(|(x, y)| Point2::new(x, y));
//! let anchors = (0..4).map(|i| corners[i] + (corners[(i + 1) % 4] - corners[i]) * 0.5);
//! let tune = ParamTuning { crossing_penalty: 1.0, ..ParamTuning::default() };
//! let energy = SpringChargeEnergy::from_graph(4, 2.0, 2.0, tune);
//! let mut state = graph.new_layout_state(
//!     corners.to_vec().into(),
//!     anchors.collect::<Vec<_>>().into(),
//!     energy.spring_length,
//!     0.0,
//!     false,
//! );
//! let cfg = StochasticFireConfig::default();
//! let mut session = StochasticFireSession::new(state.clone(), energy, cfg);
//! assert_eq!(session.snapshot().crossings, 1);
//! session.run_to_end();
//! let frame = session.snapshot();
//! assert!(frame.done && frame.crossings == 0 && frame.temperature == 0.0);
//!
//! // The same run in one call.
//! stochastic_fire_layout(&mut state, &energy, cfg);
//! assert_eq!(state.vertex_points, frame.vertex_points);
//! ```

use std::f64::consts::TAU;

use cgmath::{EuclideanSpace, InnerSpace, Point2, Vector2, Vector3, Zero};
use rand::{Rng, SeedableRng};

use crate::half_edge::involution::{EdgeIndex, EdgeVec, HedgeVec};
use crate::half_edge::layout::force::{
    init_edge_z, init_node_z, plane_unit_direction, Fire, ForceBuffers, ForcePinError,
    ForceWorkSet, Site, DRAG_RELEASE, DRAG_WARMTH, FIRE_DT_MAX, FIRE_DT_MIN,
};
use crate::half_edge::layout::rng::{random_index, LayoutRng};
use crate::half_edge::layout::simulatedanneale::{Energy, MAX_TEMPERATURE};
use crate::half_edge::layout::spring::{
    apply_edge_shift_with_groups, apply_route_point_shift, apply_vertex_shift_with_groups,
    crossing_pairs, directional_force_shift, mean_vector, Constraint, HasPointConstraint,
    LayoutPointIndex, LayoutState, PointConstraint, SpringChargeEnergy,
};
use crate::half_edge::nodestore::Topology;
use crate::half_edge::swap::Swap;
use crate::half_edge::{NodeIndex, NodeVec};

// The forces, the FIRE 2.0 integrator, its constants and the drag schedule are
// those of the deterministic force solver.

/// Share of the schedule after the depth collapse over which the temperature
/// tapers to zero; the rest is a cold FIRE tail.
const THERMAL_SHARE: f64 = 0.3;
/// Iterations between rounds of crossing-escape proposals.
const ESCAPE_PERIOD: usize = 5;
/// Crossing-escape proposals per round.
const ESCAPE_PROPOSALS: usize = 4;
/// Steepest-descent steps that relax an escape proposal which removes crossings
/// before the Metropolis test judges it.
const QUENCH_STEPS: usize = 12;
/// Iterations over which a reheated layout warms up to its temperature.
const REHEAT_RAMP: usize = 10;
/// Lengths below which an edge counts as collapsed to a point.
const COINCIDENT: f64 = 1e-9;

/// The schedule of a [`StochasticFireSession`].
///
/// The defaults suit a drawing whose natural edge length is about one; scale
/// `max_delta` and `early_tol` with [`SpringChargeEnergy::spring_length`]
/// otherwise. See the module example.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StochasticFireConfig {
    /// Iterations per epoch; constrained-line exchanges run at epoch ends.
    pub steps: usize,
    /// Epochs in the budget of `steps * epochs` iterations.
    pub epochs: usize,
    /// Starting squared time step, at most the spring stability limit `1 / k_spring`.
    pub step: f64,
    /// Cooling of the squared time step and of the temperature per epoch, in 0..=1.
    pub cool: f64,
    /// Starting temperature in units of the squared natural spring length,
    /// heating to at most `1e6`.
    pub temp: f64,
    /// Longest move of a point per iteration, in plane units; zero disables the clamp.
    pub max_delta: f64,
    /// Moves and force steps below which a cold layout counts as settled.
    pub early_tol: f64,
    /// Seed of the thermal kicks, the Metropolis draws and the starting depths.
    pub seed: u64,
    /// Initial multiplier of raw auxiliary depths (default 1).
    pub depth_scale: f64,
    /// Fraction of the iteration budget used to collapse depth, in 0..=1 (default 0.4).
    /// Zero starts planar; one still evaluates the final iteration on the exact plane.
    pub flattening_end: f64,
}

impl Default for StochasticFireConfig {
    fn default() -> Self {
        Self {
            steps: 60,
            epochs: 10,
            step: 0.5,
            cool: 0.8,
            temp: 0.1,
            max_delta: 0.4,
            early_tol: 1e-6,
            seed: 0,
            depth_scale: 1.0,
            flattening_end: 0.4,
        }
    }
}

impl StochasticFireConfig {
    /// The step FIRE starts from: `step`, at most the explicit-Euler stability
    /// limit `1 / k_spring` of the springs. A step that stays infinite moves nothing.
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

    /// The fraction of the starting step and temperature left at schedule fraction `u`.
    fn cooling(self, u: f64) -> f64 {
        self.cool.max(0.0).powf(u * self.epochs as f64)
    }

    /// The schedule fraction at which the temperature reaches zero.
    fn thermal_end(self) -> f64 {
        self.flattening_end + THERMAL_SHARE * (1.0 - self.flattening_end)
    }

    /// The temperature at schedule fraction `u`: the cooled starting temperature,
    /// tapered smoothly to zero, with vanishing slope, at [`Self::thermal_end`].
    fn temperature(self, peak: f64, u: f64) -> f64 {
        let end = self.thermal_end();
        if peak <= 0.0 || u >= end {
            return 0.0;
        }
        let x = u / end;
        peak * self.cooling(u) * (1.0 - x * x * (3.0 - 2.0 * x))
    }
}

/// Lay out `state` with a [`StochasticFireSession`] run to its end; see the
/// module example.
pub fn stochastic_fire_layout<'a, E, V, H, N>(
    state: &mut LayoutState<'a, E, V, H, N>,
    energy: &SpringChargeEnergy,
    cfg: StochasticFireConfig,
) where
    E: HasPointConstraint,
    V: HasPointConstraint,
    N: Topology + Clone,
{
    let mut session = StochasticFireSession::new(state.clone(), *energy, cfg);
    session.run_to_end();
    *state = session.into_state();
}

/// One frame of a [`StochasticFireSession`]; see the example on
/// [`StochasticFireSession::set_drag_node`].
#[derive(Debug, Clone, PartialEq)]
pub struct StochasticFireSnapshot {
    pub vertex_points: NodeVec<Point2<f64>>,
    pub edge_points: EdgeVec<Point2<f64>>,
    pub route_points: HedgeVec<Vec<Point2<f64>>>,
    pub iteration: usize,
    pub done: bool,
    /// Longest move of the last iteration.
    pub max_move: f64,
    /// Temperature of the next iteration.
    pub temperature: f64,
    /// Planar [`SpringChargeEnergy`], crossing penalties included.
    pub energy: f64,
    /// Pairs of crossing edges, as the crossing penalty counts them.
    pub crossings: usize,
}

/// An annealed Langevin FIRE solver that can be advanced frame by frame and
/// steered like a
/// [`ForceLayoutSession`](crate::half_edge::layout::force::ForceLayoutSession).
///
/// The session owns the layout state while borrowing the graph it lays out.
/// See the module documentation for the algorithm.
pub struct StochasticFireSession<'a, E, V, H, N>
where
    E: HasPointConstraint,
    V: HasPointConstraint,
    N: Topology + Clone,
{
    state: LayoutState<'a, E, V, H, N>,
    energy: SpringChargeEnergy,
    cfg: StochasticFireConfig,
    workset: ForceWorkSet,
    movers: Movers,
    forces: ForceBuffers,
    fire: Fire,
    depths: Depths,
    rng: LayoutRng,
    /// The starting temperature.
    peak_temperature: f64,
    iteration: usize,
    total_iterations: usize,
    /// The budget a reheat grants a fraction of.
    budget: usize,
    /// The iteration at which the schedule stood at fraction `origin_u`.
    origin: usize,
    origin_u: f64,
    /// Whether the temperature ramps up from the origin, after a reheat.
    ramp: bool,
    /// Crossings of the current state, if known.
    crossings: Option<usize>,
    /// The lowest planar energy seen while hot, until the temperature reaches zero.
    best: Option<Best>,
    frozen: bool,
    done: bool,
    last_max_move: f64,
    drags: Vec<Drag>,
    held: NodeVec<bool>,
    // Once steered, the layout stays on the plane.
    planar: bool,
    // Nothing to move: no budget or no active points.
    idle: bool,
}

/// A point pulled toward the pointer, each axis toward its coordinate if any.
#[derive(Debug, Clone, Copy)]
struct Drag {
    point: LayoutPointIndex,
    target: [Option<f64>; 2],
}

/// The positions a rejected step or the best state restores.
#[derive(Debug, Clone)]
struct Frame {
    vertex_points: NodeVec<Point2<f64>>,
    edge_points: EdgeVec<Point2<f64>>,
    route_points: HedgeVec<Vec<Point2<f64>>>,
    depths: Depths,
}

#[derive(Debug, Clone)]
struct Best {
    frame: Frame,
    energy: f64,
}

impl<'a, E, V, H, N> StochasticFireSession<'a, E, V, H, N>
where
    E: HasPointConstraint,
    V: HasPointConstraint,
    N: Topology + Clone,
{
    /// Start a session on `state`; see the module example.
    ///
    /// # Panics
    /// Panics unless `depth_scale` and `temp` are finite and non-negative and
    /// `flattening_end` lies in `0..=1`.
    pub fn new(
        mut state: LayoutState<'a, E, V, H, N>,
        energy: SpringChargeEnergy,
        cfg: StochasticFireConfig,
    ) -> Self {
        assert!(cfg.depth_scale.is_finite() && cfg.depth_scale >= 0.0);
        assert!(cfg.temp.is_finite() && cfg.temp >= 0.0);
        assert!((0.0..=1.0).contains(&cfg.flattening_end));
        state.synchronize_grouped_coordinates();
        let mut rng = LayoutRng::seed_from_u64(cfg.seed);
        let workset = ForceWorkSet::new(&state);
        let movers = Movers::new(&state, &workset);
        let depths = Depths::new(
            &state,
            &workset,
            &mut rng,
            10.0 * energy.spring_length.abs(),
        );
        let total_iterations = cfg.steps.saturating_mul(cfg.epochs);
        let idle = total_iterations == 0 || movers.list.is_empty();
        let held = vec![false; state.vertex_points.len().0].into();
        Self {
            forces: ForceBuffers::new(&state),
            fire: Fire::new(&state, cfg.start_step(energy.k_spring).sqrt()),
            peak_temperature: cfg.temp.min(MAX_TEMPERATURE) * energy.spring_length.powi(2),
            state,
            energy,
            cfg,
            workset,
            movers,
            depths,
            rng,
            iteration: 0,
            total_iterations,
            budget: total_iterations,
            origin: 0,
            origin_u: 0.0,
            ramp: false,
            crossings: None,
            best: None,
            frozen: false,
            done: idle,
            last_max_move: 0.0,
            drags: Vec::new(),
            held,
            planar: false,
            idle,
        }
    }

    /// Advance by up to `iterations` iterations and return the frame reached;
    /// see the example on [`Self::set_drag_node`].
    pub fn step(&mut self, iterations: usize) -> StochasticFireSnapshot {
        for _ in 0..iterations {
            if self.done() {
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
        while !self.done() {
            self.advance();
        }
    }

    /// The current frame; see the example on [`Self::set_drag_node`].
    pub fn snapshot(&self) -> StochasticFireSnapshot {
        StochasticFireSnapshot {
            vertex_points: self.state.vertex_points.clone(),
            edge_points: self.state.edge_points.clone(),
            route_points: self.state.route_points.clone(),
            iteration: self.iteration,
            done: self.done(),
            max_move: self.last_max_move,
            temperature: self.temperature(),
            energy: self.energy.energy(None, &self.state),
            crossings: self
                .crossings
                .unwrap_or_else(|| crossing_pairs(&self.state).len()),
        }
    }

    /// Whether further steps would change nothing: the schedule has ended and
    /// nothing is dragged. Dragging, releasing a drag and [`Self::reheat`]
    /// clear this at once. See the example on [`Self::set_drag_node`].
    #[must_use]
    pub fn done(&self) -> bool {
        self.done && self.drags.is_empty()
    }

    /// Pull vertex `node` toward `target` on the following steps, while the rest
    /// of the layout relaxes on the plane around it without thermal kicks. Fixed
    /// axes stay, and a grouped axis moves its whole group. Unknown vertices and
    /// non-finite targets are ignored.
    ///
    /// ```
    /// # use cgmath::{InnerSpace, Point2};
    /// # use linnet::half_edge::builder::HedgeGraphBuilder;
    /// # use linnet::half_edge::layout::force::ForcePinError;
    /// # use linnet::half_edge::layout::spring::{ParamTuning, PointConstraint, SpringChargeEnergy};
    /// # use linnet::half_edge::layout::stochastic_fire::{
    /// #     StochasticFireConfig, StochasticFireSession,
    /// # };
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
    /// let cfg = StochasticFireConfig { steps: 20, epochs: 5, seed: 1, ..Default::default() };
    /// let mut session = StochasticFireSession::new(state, energy, cfg);
    /// assert!(session.snapshot().temperature > 0.0);
    /// session.run_to_end();
    /// assert!(session.done() && session.snapshot().temperature == 0.0);
    /// session.set_drag_node(NodeIndex(0), Point2::new(-3.0, 2.0));
    /// assert!(!session.done());
    /// let frame = session.step(40);
    /// let dropped = Point2::new(-3.0, 2.0);
    /// assert!((frame.vertex_points[NodeIndex(0)] - dropped).magnitude() < 1e-9);
    /// assert_eq!(frame.temperature, 0.0);
    /// session.clear_drag();
    /// session.set_pinned(NodeIndex(0), true)?;
    /// session.run_to_end();
    /// assert!(session.is_pinned(NodeIndex(0)));
    /// assert!((session.snapshot().vertex_points[NodeIndex(0)] - dropped).magnitude() < 1e-9);
    /// session.clear_pins();
    /// session.reheat(0.25);
    /// assert!(!session.done());
    /// let layout = session.into_state();
    /// assert!(layout.vertex_depths[NodeIndex(0)].is_some());
    /// # Ok::<(), ForcePinError>(())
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
        // A state remembered before the user steered would undo the steering.
        self.best = None;
        self.planar = true;
        self.done = false;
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
    /// finished layout by itself, see [`Self::reheat`]. A held vertex receives
    /// no thermal kicks and takes no part in escape moves. See the example on
    /// [`Self::set_drag_node`].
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
        if pinned {
            // A state remembered before the pin may hold the vertex elsewhere.
            self.best = None;
        }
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
            self.crossings = None;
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

    /// Resume the schedule on the plane from fraction `warm_u` in `[0, 1)`: the
    /// step and the temperature are cooled as they would have been by then, and
    /// the rest of the iteration budget remains. The temperature ramps up over a
    /// few iterations instead of shaking the layout at once, so `reheat(0.0)`
    /// warms a finished layout gently to the starting temperature while
    /// `reheat(0.6)` only relaxes it cold. The relaxation restarts from rest.
    /// See the example on [`Self::set_drag_node`].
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
        self.origin = self.iteration;
        self.origin_u = warm_u;
        self.ramp = true;
        self.frozen = false;
        self.best = None;
        let remaining = ((1.0 - warm_u) * self.budget as f64).ceil() as usize;
        self.total_iterations = self.iteration + remaining.max(1);
        self.fire.restart();
        self.fire.dt = self.cooled_dt(self.progress());
    }

    /// The layout state, with the final raw depths of the active points.
    pub fn into_state(mut self) -> LayoutState<'a, E, V, H, N> {
        for &node in &self.workset.active_nodes {
            self.state.vertex_depths[node] = Some(self.depths.nodes[node]);
        }
        for &edge in &self.workset.active_edges {
            self.state.edge_depths[edge] = Some(self.depths.edges[edge]);
        }
        self.state
    }

    /// The schedule fraction of the current iteration, reaching one on the
    /// final budgeted iteration. A single budgeted iteration is that final one.
    fn progress(&self) -> f64 {
        let span = self
            .total_iterations
            .saturating_sub(1)
            .saturating_sub(self.origin);
        if span == 0 {
            return 1.0;
        }
        let run = self.iteration.saturating_sub(self.origin) as f64 / span as f64;
        (self.origin_u + (1.0 - self.origin_u) * run).min(1.0)
    }

    /// The depth multiplier at schedule fraction `u`: virtual depth breaks
    /// symmetry and lets points pass each other, then collapses smoothly.
    fn depth_scale(&self, u: f64) -> f64 {
        if self.planar || u >= self.cfg.flattening_end {
            0.0
        } else {
            let v = u / self.cfg.flattening_end;
            self.cfg.depth_scale * (1.0 - v).powi(2) * (1.0 + 2.0 * v)
        }
    }

    /// The temperature of the next iteration: zero while dragging.
    fn temperature(&self) -> f64 {
        if !self.drags.is_empty() || self.idle {
            return 0.0;
        }
        let temperature = self.cfg.temperature(self.peak_temperature, self.progress());
        if self.ramp {
            let warmed = (self.iteration - self.origin + 1) as f64 / REHEAT_RAMP as f64;
            temperature * warmed.min(1.0)
        } else {
            temperature
        }
    }

    /// The time step of the cooling at schedule fraction `u`, kept warm while dragging.
    fn cooled_dt(&self, u: f64) -> f64 {
        let mut cooling = self.cfg.cooling(u);
        if !self.drags.is_empty() {
            cooling = cooling.max(self.cfg.cooling(DRAG_WARMTH));
        }
        (self.cfg.start_step(self.energy.k_spring) * cooling).sqrt()
    }

    fn frame(&self) -> Frame {
        Frame {
            vertex_points: self.state.vertex_points.clone(),
            edge_points: self.state.edge_points.clone(),
            route_points: self.state.route_points.clone(),
            depths: self.depths.clone(),
        }
    }

    fn restore(&mut self, frame: Frame) {
        self.state.vertex_points = frame.vertex_points;
        self.state.edge_points = frame.edge_points;
        self.state.route_points = frame.route_points;
        self.depths = frame.depths;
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
        let wanted = Vector2::new(
            x.map_or(0.0, |x| x - before.x),
            y.map_or(0.0, |y| y - before.y),
        );
        let length = wanted.magnitude();
        let shift = if self.cfg.max_delta > 0.0 && length > self.cfg.max_delta {
            wanted * (self.cfg.max_delta / length)
        } else {
            wanted
        };
        self.state.drag_constrained(drag.point, shift);
        (position(&self.state) - before).magnitude()
    }

    fn advance(&mut self) {
        let u = self.progress();
        let scale = self.depth_scale(u);
        let dragging = !self.drags.is_empty();
        let temperature = self.temperature();
        let mut max_move = 0.0_f64;
        // The temperature has just reached zero: return to the best hot state if
        // the cooling ended up worse, and let the cold tail settle it.
        if temperature == 0.0 && scale == 0.0 && !dragging && !self.frozen {
            self.frozen = true;
            if let Some(best) = self.best.take() {
                if best.energy < self.energy.energy(None, &self.state) {
                    max_move = self.displacement_to(&best.frame);
                    self.restore(best.frame);
                    self.crossings = None;
                    self.fire.restart();
                }
            }
        }

        let cooled_dt = self.cooled_dt(u);
        self.forces.compute(
            &self.state,
            &self.energy,
            self.depths.raw(),
            scale,
            &self.workset,
        );
        self.add_directional_bias();
        self.release_steered_axes();
        // While the depth collapses, the minimum moves under the points; keep
        // only the share of momentum the collapse has completed.
        if scale != 0.0 {
            self.fire.brake(1.0 - scale / self.cfg.depth_scale);
            self.fire.dt = cooled_dt;
        }
        // Thermal kicks make the power test noisy; shrinking the step at every
        // noisy reversal would freeze the exploration, so the step floor rises
        // to the cooled step with the temperature.
        let heat = if self.peak_temperature > 0.0 {
            temperature / self.peak_temperature
        } else {
            0.0
        };
        let floor = cooled_dt * (FIRE_DT_MIN + (1.0 - FIRE_DT_MIN) * heat);
        self.fire
            .integrate(&self.forces, &self.workset, floor, FIRE_DT_MAX * cooled_dt);
        if temperature > 0.0 {
            self.kick(temperature);
        }
        if self.symmetric() {
            self.stop_rigid_motion();
        }

        let gate = scale == 0.0 && !dragging && self.energy.crossing_penalty > 0.0;
        let before = gate.then(|| {
            let crossings = self
                .crossings
                .unwrap_or_else(|| crossing_pairs(&self.state).len());
            (self.frame(), crossings)
        });
        let mut moved = self.move_points(scale);
        self.crossings = None;
        let mut rejected = false;
        if let Some((frame, crossings_before)) = before {
            let crossings = crossing_pairs(&self.state).len();
            let gain = crossings.saturating_sub(crossings_before) as f64;
            let cost = gain * self.energy.crossing_penalty;
            if cost > 0.0 && !self.metropolis(cost, temperature) {
                self.restore(frame);
                self.fire.reject(floor);
                self.crossings = Some(crossings_before);
                moved = 0.0;
                rejected = true;
            } else {
                self.crossings = Some(crossings);
            }
        }
        max_move = max_move.max(moved);
        // The pointer has the last word over a dragged point's own forces.
        for index in 0..self.drags.len() {
            max_move = max_move.max(self.pull(self.drags[index]));
            self.crossings = None;
        }

        if temperature > 0.0 && scale == 0.0 && !dragging && !rejected {
            self.remember_best();
        }

        self.iteration += 1;
        let epoch_end = self.cfg.steps != 0 && self.iteration.is_multiple_of(self.cfg.steps);
        let budget_end = self.iteration >= self.total_iterations && !dragging;
        let step = cooled_dt * cooled_dt;
        // A step the cold gate rejects at the smallest time step repeats
        // exactly: the drawing rests against a crossing it may not make.
        let blocked = rejected && self.fire.dt <= floor;
        let stationary = temperature == 0.0
            && (blocked
                || step <= 0.0
                || max_move.max(step * self.forces.max_force(&self.workset)) < self.cfg.early_tol);
        let escape_move = if !dragging
            && !budget_end
            && (self.iteration.is_multiple_of(ESCAPE_PERIOD) || stationary)
        {
            self.escape(temperature, step)
        } else {
            0.0
        };
        // Continuous forces cannot easily exchange points sharing a constrained
        // line; try the same discrete exchanges as the force solver once planar.
        let swap_move = if scale == 0.0 && !dragging && (epoch_end || budget_end || stationary) {
            self.exchange_on_lines(temperature)
        } else {
            0.0
        };
        // A discrete move jumps points: their momentum belongs to the old order.
        if escape_move > 0.0 || swap_move > 0.0 {
            self.fire.restart();
            self.crossings = None;
        }
        self.last_max_move = max_move.max(escape_move).max(swap_move);
        if !dragging
            && (scale == 0.0 && stationary && escape_move == 0.0 && swap_move == 0.0 || budget_end)
        {
            self.done = true;
        }
    }

    /// Exchange points on constrained lines as the force solver does, through
    /// the crossing gate of a step: an exchange lowers the energy, but crossings
    /// it adds pass only the Metropolis test at `temperature`, never a cold one.
    /// Returns the longest move of a kept exchange.
    fn exchange_on_lines(&mut self, temperature: f64) -> f64 {
        let gate = self.energy.crossing_penalty > 0.0;
        let before = gate.then(|| {
            let crossings = self
                .crossings
                .unwrap_or_else(|| crossing_pairs(&self.state).len());
            (self.frame(), crossings)
        });
        let moved = self
            .state
            .improve_constrained_lines(&self.energy, Some(&self.held));
        if moved == 0.0 {
            return 0.0;
        }
        self.crossings = None;
        if let Some((frame, crossings_before)) = before {
            let crossings = crossing_pairs(&self.state).len();
            let gain = crossings.saturating_sub(crossings_before) as f64;
            if !self.metropolis(gain * self.energy.crossing_penalty, temperature) {
                self.restore(frame);
                self.crossings = Some(crossings_before);
                return 0.0;
            }
            self.crossings = Some(crossings);
        }
        moved
    }

    /// Whether to accept an increase of the energy by `cost` at `temperature`.
    fn metropolis(&mut self, cost: f64, temperature: f64) -> bool {
        cost <= 0.0 || temperature > 0.0 && self.rng.gen::<f64>() < (-cost / temperature).exp()
    }

    /// The longest move of a vertex or edge control point from here to `frame`.
    fn displacement_to(&self, frame: &Frame) -> f64 {
        self.workset
            .active_nodes
            .iter()
            .map(|&node| (self.state.vertex_points[node] - frame.vertex_points[node]).magnitude())
            .chain(
                self.workset.active_edges.iter().map(|&edge| {
                    (self.state.edge_points[edge] - frame.edge_points[edge]).magnitude()
                }),
            )
            .fold(0.0, f64::max)
    }

    fn remember_best(&mut self) {
        let energy = self.energy.energy(None, &self.state);
        if energy.is_finite() && self.best.as_ref().is_none_or(|best| energy < best.energy) {
            self.best = Some(Best {
                frame: self.frame(),
                energy,
            });
        }
    }

    fn add_directional_bias(&mut self) {
        let strength = self.state.directional_force;
        if strength == 0.0 {
            return;
        }
        for mover in &self.movers.list {
            let (constraints, point, position) = match mover.site {
                Site::Node(node) => (
                    self.state.graph[node].point_constraint(),
                    LayoutPointIndex::Node(node),
                    self.state.vertex_points[node],
                ),
                Site::Edge(edge) => (
                    self.state.graph[edge].point_constraint(),
                    LayoutPointIndex::Edge(edge),
                    self.state.edge_points[edge],
                ),
                Site::Route(..) => continue,
            };
            let bias = directional_force_shift(constraints, point, position, strength);
            *self.forces.at_mut(mover.site) += Vector3::new(bias.x, bias.y, 0.0);
        }
    }

    /// Only the pointer moves a dragged axis, and nothing moves a held vertex.
    fn release_steered_axes(&mut self) {
        for drag in &self.drags {
            let carriers = match drag.point {
                LayoutPointIndex::Node(node) => self.workset.node_targets[node],
                LayoutPointIndex::Edge(edge) => self.workset.edge_targets[edge],
            };
            for (axis, (target, carrier)) in drag.target.into_iter().zip(carriers).enumerate() {
                let site = match (target, carrier) {
                    (Some(_), Some(LayoutPointIndex::Node(node))) => Site::Node(node),
                    (Some(_), Some(LayoutPointIndex::Edge(edge))) => Site::Edge(edge),
                    _ => continue,
                };
                self.forces.at_mut(site)[axis] = 0.0;
                self.fire.velocity_mut(site)[axis] = 0.0;
            }
        }
        for mover in &self.movers.list {
            if let Site::Node(node) = mover.site {
                if self.held[node] {
                    *self.forces.at_mut(mover.site) = Vector3::zero();
                    *self.fire.velocity_mut(mover.site) = Vector3::zero();
                }
            }
        }
    }

    /// Add a Gaussian momentum kick of deviation `sqrt(2 T dt)` to every planar
    /// axis a point carries. A grouped axis is carried by its reference alone,
    /// so the whole group moves with one kick; fixed axes and held vertices get
    /// none and draw nothing.
    ///
    /// The kicks of points free on both axes carry no net translation or
    /// rotation: a free drawing would otherwise random-walk as a whole, against
    /// a centering pull far weaker than its springs, and the cold tail would
    /// spend its budget walking back instead of settling its shape.
    fn kick(&mut self, temperature: f64) {
        let sigma = (2.0 * temperature * self.fire.dt).sqrt();
        let mut kicks: Vec<(Mover, Vector2<f64>)> = self
            .movers
            .list
            .iter()
            .filter(|mover| {
                !matches!(mover.site, Site::Node(node) if self.held[node])
                    && mover.axes != [false; 2]
            })
            .map(|&mover| (mover, gaussian_pair(&mut self.rng) * sigma))
            .collect();
        let (indices, positions): (Vec<_>, Vec<_>) = kicks
            .iter()
            .enumerate()
            .filter(|(_, (mover, _))| mover.axes == [true; 2])
            .map(|(index, (mover, _))| (index, self.position(mover.site).to_vec()))
            .unzip();
        let mut rigid: Vec<_> = indices.iter().map(|&index| kicks[index].1).collect();
        remove_rigid_motion(&positions, &mut rigid, None);
        for (index, kick) in indices.into_iter().zip(rigid) {
            kicks[index].1 = kick;
        }
        for (mover, kick) in kicks {
            let velocity = self.fire.velocity_mut(mover.site);
            for (axis, carried) in mover.axes.into_iter().enumerate() {
                if carried {
                    velocity[axis] += kick[axis];
                }
            }
        }
    }

    fn position(&self, site: Site) -> Point2<f64> {
        match site {
            Site::Node(node) => self.state.vertex_points[node],
            Site::Edge(edge) => self.state.edge_points[edge],
            Site::Route(hedge, index) => self.state.route_points[hedge][index],
        }
    }

    /// Whether the energy is invariant under rotations of the whole drawing,
    /// and under translations too without a centering pull: every point is
    /// free, and nothing steers or pulls in a fixed direction.
    fn symmetric(&self) -> bool {
        self.movers.free
            && self.drags.is_empty()
            && !self.held.iter().any(|(_, &held)| held)
            && self.state.directional_force == 0.0
            && (self.energy.external_pull == 0.0 || !self.state.external_flows_are_mixed())
    }

    /// Remove the motion along the exact symmetries of the energy: rotation
    /// about the centering origin, or rotation and translation without one.
    /// The forces never change these momenta, but inertia would carry them
    /// on forever and keep a settled drawing turning.
    fn stop_rigid_motion(&mut self) {
        let positions: Vec<_> = self
            .movers
            .list
            .iter()
            .map(|mover| self.position(mover.site).to_vec())
            .collect();
        let mut velocities: Vec<_> = self
            .movers
            .list
            .iter()
            .map(|mover| self.fire.velocity(mover.site).truncate())
            .collect();
        let pivot = (self.energy.c_center != 0.0).then(Vector2::zero);
        remove_rigid_motion(&positions, &mut velocities, pivot);
        for (mover, planar) in self.movers.list.iter().zip(velocities) {
            let velocity = self.fire.velocity_mut(mover.site);
            velocity.x = planar.x;
            velocity.y = planar.y;
        }
    }

    /// Move every point by its velocity over the current time step, in depth too
    /// while `scale` keeps it, and return the longest move.
    fn move_points(&mut self, scale: f64) -> f64 {
        let max_delta = self.cfg.max_delta;
        let dt = self.fire.dt;
        let bound = self.depths.bound;
        let mut max_move = 0.0_f64;
        for mover in &self.movers.list {
            if matches!(mover.site, Site::Node(node) if self.held[node]) {
                continue;
            }
            let depth = scale != 0.0 && mover.depth;
            let mut shift = Fire::shift(self.fire.velocity_mut(mover.site), dt, max_delta, depth);
            if depth {
                let z = self.depths.at_mut(mover.site);
                *z = Fire::bound_depth(&mut shift, *z, bound);
            }
            let planar = Vector2::new(shift.x, shift.y);
            let moved = match mover.site {
                Site::Node(node) => {
                    apply_vertex_shift_with_groups(&mut self.state, node, planar);
                    shift.magnitude()
                }
                Site::Edge(edge) => {
                    apply_edge_shift_with_groups(&mut self.state, edge, planar);
                    shift.magnitude()
                }
                Site::Route(hedge, index) => {
                    let before = self.state.route_points[hedge][index];
                    apply_route_point_shift(&mut self.state, hedge, index, planar);
                    let delta = self.state.route_points[hedge][index] - before;
                    Vector3::new(delta.x, delta.y, shift.z).magnitude()
                }
            };
            max_move = max_move.max(moved);
        }
        max_move
    }

    /// Propose up to [`ESCAPE_PROPOSALS`] crossing-escape moves and accept each
    /// by the Metropolis rule on the planar energy, crossing penalties included.
    /// A proposal that removes crossings first relaxes for [`QUENCH_STEPS`]
    /// steps of size `step`, as in basin hopping: a vertex moved inside a face
    /// starts out cramped, and would lose against the tangle it undoes before
    /// it could unfold. Returns the longest move of an accepted proposal.
    fn escape(&mut self, temperature: f64, step: f64) -> f64 {
        let mut current = self.energy.energy(None, &self.state);
        if !current.is_finite() {
            return 0.0;
        }
        let mut longest = 0.0_f64;
        for _ in 0..ESCAPE_PROPOSALS {
            let pairs = crossing_pairs(&self.state);
            self.crossings = Some(pairs.len());
            if pairs.is_empty() {
                break;
            }
            let pair = pairs[random_index(&mut self.rng, pairs.len())];
            let Some(shifts) = self.escape_shifts(pair) else {
                continue;
            };
            let mut proposal = self.state.clone();
            let mut moved = carry_vertices(&mut proposal, &shifts);
            if moved == 0.0 {
                continue;
            }
            if crossing_pairs(&proposal).len() < pairs.len() {
                moved += self.quench(&mut proposal, step);
            }
            let next = self.energy.energy(None, &proposal);
            let tolerance = 1e-12 * (1.0 + current.abs().max(next.abs()));
            let accepted = next.is_finite()
                && (next < current - tolerance
                    || temperature > 0.0 && self.metropolis(next - current, temperature));
            if accepted {
                self.state = proposal;
                self.crossings = None;
                current = next;
                longest = longest.max(moved);
            }
        }
        longest
    }

    /// Relax `state` by [`QUENCH_STEPS`] clamped steepest-descent steps of size
    /// `step` on the plane; held vertices stay. Returns a bound on the longest move.
    fn quench(&self, state: &mut LayoutState<'a, E, V, H, N>, step: f64) -> f64 {
        let mut field = ForceBuffers::new(state);
        let mut travelled = 0.0;
        for _ in 0..QUENCH_STEPS {
            field.compute(state, &self.energy, self.depths.raw(), 0.0, &self.workset);
            let mut longest = 0.0_f64;
            for mover in &self.movers.list {
                if matches!(mover.site, Site::Node(node) if self.held[node]) {
                    continue;
                }
                let mut shift = field.at(mover.site).truncate() * step;
                let length = shift.magnitude();
                if self.cfg.max_delta > 0.0 && length > self.cfg.max_delta {
                    shift *= self.cfg.max_delta / length;
                }
                match mover.site {
                    Site::Node(node) => apply_vertex_shift_with_groups(state, node, shift),
                    Site::Edge(edge) => apply_edge_shift_with_groups(state, edge, shift),
                    Site::Route(hedge, index) => {
                        apply_route_point_shift(state, hedge, index, shift)
                    }
                };
                longest = longest.max(shift.magnitude());
            }
            travelled += longest;
        }
        travelled
    }

    /// A random local move that may undo the crossing of `pair`: exchange an
    /// endpoint of one edge with an endpoint of the other, reflect an endpoint of
    /// one across the line of the other, or move an endpoint to the barycenter of
    /// its neighbors, as a Tutte embedding would place it. Only active, unheld
    /// vertices with two free axes take part.
    fn escape_shifts(
        &mut self,
        pair: (EdgeIndex, EdgeIndex),
    ) -> Option<Vec<(NodeIndex, Vector2<f64>)>> {
        let ends = |edge| -> Vec<NodeIndex> {
            let mut nodes: Vec<_> = self
                .state
                .edge_route_hedges(edge)
                .into_iter()
                .map(|hedge| self.state.graph.node_id(hedge))
                .collect();
            nodes.dedup();
            nodes
        };
        let free = |node: &NodeIndex| {
            let constraints = self.state.graph[*node].point_constraint();
            !self.held[*node]
                && matches!(constraints.x, Constraint::Free)
                && matches!(constraints.y, Constraint::Free)
        };
        let (first, second) = (ends(pair.0), ends(pair.1));
        let mut moves = Vec::new();
        for &a in first.iter().filter(|node| free(node)) {
            for &b in second.iter().filter(|node| free(node)) {
                if a != b {
                    let shift = self.state.vertex_points[b] - self.state.vertex_points[a];
                    moves.push(vec![(a, shift), (b, -shift)]);
                }
            }
        }
        for (movable, mirror) in [(&first, pair.1), (&second, pair.0)] {
            let Some((start, direction)) = self.edge_line(mirror) else {
                continue;
            };
            for &node in movable.iter().filter(|node| free(node)) {
                let offset = self.state.vertex_points[node] - start;
                let across = offset - direction * offset.dot(direction);
                moves.push(vec![(node, -2.0 * across)]);
            }
        }
        for &node in first.iter().chain(&second).filter(|node| free(node)) {
            let mut neighbors: Vec<_> = self.workset.incident_hedges[node]
                .iter()
                .flat_map(|&hedge| self.state.edge_route_hedges(self.state.graph[&hedge]))
                .map(|hedge| self.state.graph.node_id(hedge))
                .filter(|&neighbor| neighbor != node)
                .collect();
            neighbors.sort();
            neighbors.dedup();
            if neighbors.len() >= 2 {
                let barycenter = mean_vector(
                    neighbors
                        .iter()
                        .map(|&neighbor| self.state.vertex_points[neighbor].to_vec()),
                );
                moves.push(vec![(
                    node,
                    barycenter - self.state.vertex_points[node].to_vec(),
                )]);
            }
        }
        (!moves.is_empty()).then(|| moves.swap_remove(random_index(&mut self.rng, moves.len())))
    }

    /// The start of the drawn path of `edge` and its unit direction toward the
    /// end, if the ends are apart. The direction survives chords whose squared
    /// length overflows or underflows.
    fn edge_line(&self, edge: EdgeIndex) -> Option<(Point2<f64>, Vector2<f64>)> {
        let hedges = self.state.edge_route_hedges(edge);
        let start = self.state.vertex_points[self.state.graph.node_id(*hedges.first()?)];
        let end = match hedges.as_slice() {
            [_, last] => self.state.vertex_points[self.state.graph.node_id(*last)],
            _ => self.state.edge_points[edge],
        };
        let chord = end - start;
        if chord.magnitude() <= COINCIDENT {
            return None;
        }
        plane_unit_direction(chord).map(|direction| (start, direction))
    }
}

/// Shift vertices by `shifts`, carrying the control points and bends of their
/// edges along: an edge control point moves by the mean shift of its ends, and
/// a bend blends its vertex's shift into its control point's along the route.
/// Returns the longest vertex move.
fn carry_vertices<E, V, H, N>(
    state: &mut LayoutState<'_, E, V, H, N>,
    shifts: &[(NodeIndex, Vector2<f64>)],
) -> f64
where
    E: HasPointConstraint,
    V: HasPointConstraint,
    N: Topology + Clone,
{
    let shift_of = |node: NodeIndex| {
        shifts
            .iter()
            .filter(|(moved, _)| *moved == node)
            .fold(Vector2::zero(), |sum, (_, shift)| sum + shift)
    };
    let mut edges: Vec<EdgeIndex> = shifts
        .iter()
        .flat_map(|&(node, _)| {
            state
                .graph
                .iter_crown(node)
                .filter(|&hedge| state.hedge_is_active(hedge))
                .map(|hedge| state.graph[&hedge])
                .collect::<Vec<_>>()
        })
        .collect();
    edges.sort();
    edges.dedup();
    let mut longest = 0.0_f64;
    for &(node, shift) in shifts {
        apply_vertex_shift_with_groups(state, node, shift);
        longest = longest.max(shift.magnitude());
    }
    for edge in edges {
        let hedges = state.edge_route_hedges(edge);
        let anchor = hedges.iter().fold(Vector2::zero(), |sum, &hedge| {
            sum + shift_of(state.graph.node_id(hedge))
        }) / hedges.len() as f64;
        apply_edge_shift_with_groups(state, edge, anchor);
        for hedge in hedges {
            let own = shift_of(state.graph.node_id(hedge));
            let count = state.route_points[hedge].len();
            for index in 0..count {
                let t = (index + 1) as f64 / (count + 1) as f64;
                apply_route_point_shift(state, hedge, index, own * (1.0 - t) + anchor * t);
            }
        }
    }
    longest
}

/// Remove from `vectors`, attached at `positions`, their rigid rotation about
/// `pivot`, or their mean and their rotation about the centroid without one.
fn remove_rigid_motion(
    positions: &[Vector2<f64>],
    vectors: &mut [Vector2<f64>],
    pivot: Option<Vector2<f64>>,
) {
    if positions.len() < 2 {
        return;
    }
    let (center, drift) = match pivot {
        Some(pivot) => (pivot, Vector2::zero()),
        None => (
            mean_vector(positions.iter().copied()),
            mean_vector(vectors.iter().copied()),
        ),
    };
    let (mut torque, mut inertia) = (0.0, 0.0);
    for (position, vector) in positions.iter().zip(vectors.iter()) {
        let (arm, vector) = (position - center, vector - drift);
        torque += arm.x * vector.y - arm.y * vector.x;
        inertia += arm.magnitude2();
    }
    // Arms too long to square leave no rotation to measure.
    let spin = if inertia > 0.0 && inertia.is_finite() && torque.is_finite() {
        torque / inertia
    } else {
        0.0
    };
    for (position, vector) in positions.iter().zip(vectors.iter_mut()) {
        let arm = position - center;
        *vector -= drift + Vector2::new(-arm.y, arm.x) * spin;
    }
}

/// Two independent standard normal deviates, by the Box–Muller transform.
fn gaussian_pair(rng: &mut LayoutRng) -> Vector2<f64> {
    let radius = (-2.0 * (1.0 - rng.gen::<f64>()).ln()).sqrt();
    let angle = TAU * rng.gen::<f64>();
    Vector2::new(radius * angle.cos(), radius * angle.sin())
}

/// A moving point, the planar axes it carries, and whether its depth moves.
#[derive(Debug, Clone, Copy)]
struct Mover {
    site: Site,
    axes: [bool; 2],
    depth: bool,
}

/// The points a session moves, in the order of the force solver's work set.
struct Movers {
    list: Vec<Mover>,
    /// Whether every active vertex and edge control point is free on both axes.
    free: bool,
}

impl Movers {
    fn new<E, V, H, N>(state: &LayoutState<'_, E, V, H, N>, workset: &ForceWorkSet) -> Self
    where
        E: HasPointConstraint,
        V: HasPointConstraint,
        N: Topology + Clone,
    {
        let carried = |targets: [Option<LayoutPointIndex>; 2], point: LayoutPointIndex| {
            targets.map(|carrier| carrier == Some(point))
        };
        let nodes = workset.movable_nodes.iter().map(|&node| Mover {
            site: Site::Node(node),
            axes: carried(workset.node_targets[node], LayoutPointIndex::Node(node)),
            depth: workset.movable_node_depth[node],
        });
        let edges = workset.movable_edges.iter().map(|&edge| Mover {
            site: Site::Edge(edge),
            axes: carried(workset.edge_targets[edge], LayoutPointIndex::Edge(edge)),
            depth: workset.movable_edge_depth[edge],
        });
        // Bends follow fixed axes of their edge; grouped axes refer only to its anchor.
        let routes = workset.movable_routes.iter().map(|&(hedge, index)| {
            let edge = state.graph[&hedge];
            let constraints = state.graph[edge].point_constraint();
            Mover {
                site: Site::Route(hedge, index),
                axes: [constraints.x, constraints.y]
                    .map(|constraint| !matches!(constraint, Constraint::Fixed)),
                depth: !state.edge_depth_pins[edge],
            }
        });
        let both_free = |constraints: &PointConstraint| {
            matches!(
                (constraints.x, constraints.y),
                (Constraint::Free, Constraint::Free)
            )
        };
        let free = workset
            .active_nodes
            .iter()
            .all(|&node| both_free(state.graph[node].point_constraint()))
            && workset
                .active_edges
                .iter()
                .all(|&edge| both_free(state.graph[edge].point_constraint()));
        Self {
            list: nodes.chain(edges).chain(routes).collect(),
            free,
        }
    }
}

/// Raw auxiliary depths of every point, within `±bound`.
#[derive(Debug, Clone)]
struct Depths {
    nodes: NodeVec<f64>,
    edges: EdgeVec<f64>,
    routes: HedgeVec<Vec<f64>>,
    bound: f64,
}

impl Depths {
    /// The starting depths of the force solver: explicit depths where given,
    /// random ones within `±spread` for the other points whose depth moves, and
    /// the plane for the rest. Bends start on the plane.
    fn new<E, V, H, N>(
        state: &LayoutState<'_, E, V, H, N>,
        workset: &ForceWorkSet,
        rng: &mut LayoutRng,
        spread: f64,
    ) -> Self
    where
        N: Topology,
    {
        let nodes = init_node_z(
            rng,
            &state.vertex_depths,
            spread,
            &workset.movable_node_depth,
        );
        let edges = init_edge_z(rng, &state.edge_depths, spread, &workset.movable_edge_depth);
        let bound = workset
            .active_nodes
            .iter()
            .map(|&node| nodes[node].abs())
            .chain(workset.active_edges.iter().map(|&edge| edges[edge].abs()))
            .fold(spread, f64::max);
        Self {
            nodes,
            edges,
            routes: state
                .graph
                .new_hedgevec(|hedge, _| vec![0.0; state.route_points[hedge].len()]),
            bound,
        }
    }

    /// The raw depths of vertices, edge control points and bends, as the force
    /// kernel lifts them.
    fn raw(&self) -> (&NodeVec<f64>, &EdgeVec<f64>, &HedgeVec<Vec<f64>>) {
        (&self.nodes, &self.edges, &self.routes)
    }

    fn at_mut(&mut self, site: Site) -> &mut f64 {
        match site {
            Site::Node(node) => &mut self.nodes[node],
            Site::Edge(edge) => &mut self.edges[edge],
            Site::Route(hedge, index) => &mut self.routes[hedge][index],
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::half_edge::builder::HedgeGraphBuilder;
    use crate::half_edge::involution::{Flow, Hedge};
    use crate::half_edge::layout::spring::{ParamTuning, ShiftDirection};
    use crate::half_edge::layout::test::PendingIdentification;
    use crate::half_edge::nodestore::NodeForest;
    use crate::half_edge::{HedgeGraph, NoData};

    type Graph = HedgeGraph<PointConstraint, PointConstraint>;
    type State<'a> = LayoutState<'a, PointConstraint, PointConstraint, NoData, NodeForest>;

    fn graph(
        constraints: &[PointConstraint],
        edges: &[(usize, usize)],
        dangling: &[(usize, Flow)],
    ) -> Graph {
        let mut builder = HedgeGraphBuilder::new();
        let nodes: Vec<_> = constraints
            .iter()
            .map(|&constraint| builder.add_node(constraint))
            .collect();
        for &(a, b) in edges {
            builder.add_edge(nodes[a], nodes[b], PointConstraint::default(), false);
        }
        for &(node, flow) in dangling {
            builder.add_external_edge(nodes[node], PointConstraint::default(), false, flow);
        }
        builder.build()
    }

    /// Vertices at `points`, internal anchors halfway between their ends and
    /// dangling tips beside their vertex.
    fn layout<'a>(graph: &'a Graph, points: &[(f64, f64)]) -> State<'a> {
        let vertices: NodeVec<_> = points.iter().map(|&(x, y)| Point2::new(x, y)).collect();
        let anchors = vec![Point2::origin(); graph.n_edges()].into();
        let mut state = graph.new_layout_state(vertices, anchors, 1.0, 0.0, false);
        for edge in 0..graph.n_edges() {
            let edge = EdgeIndex(edge);
            let ends: Vec<_> = state
                .edge_route_hedges(edge)
                .into_iter()
                .map(|hedge| state.vertex_points[graph.node_id(hedge)])
                .collect();
            state.edge_points[edge] = match ends.as_slice() {
                [a, b] => a.midpoint(*b),
                [a] => *a + Vector2::new(0.4, 0.3),
                _ => unreachable!("every test edge has an end"),
            };
        }
        state.synchronize_grouped_coordinates();
        state
    }

    /// The default energy for `nodes` vertices in a 2 x 2 box: a natural
    /// length near one for four vertices.
    fn energy(nodes: usize, crossing_penalty: f64) -> SpringChargeEnergy {
        SpringChargeEnergy::from_graph(
            nodes,
            2.0,
            2.0,
            ParamTuning {
                crossing_penalty,
                ..ParamTuning::default()
            },
        )
    }

    fn config(seed: u64) -> StochasticFireConfig {
        StochasticFireConfig {
            seed,
            ..StochasticFireConfig::default()
        }
    }

    /// A four-cycle drawn as a bow tie.
    fn bow_tie() -> (Graph, [(f64, f64); 4]) {
        let graph = graph(&free(4), &[(0, 1), (1, 2), (2, 3), (3, 0)], &[]);
        (graph, [(0.0, 0.0), (1.0, 0.9), (1.1, 0.0), (0.0, 1.0)])
    }

    /// Two boxes sharing a side, with the outer side of one box twisted.
    fn twisted_double_box() -> (Graph, [(f64, f64); 6]) {
        let graph = graph(
            &free(6),
            &[(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5)],
            &[(0, Flow::Sink), (5, Flow::Source)],
        );
        let points = [
            (0.0, 1.0),
            (1.0, 1.0),
            (2.0, -0.1),
            (0.0, 0.0),
            (1.0, 0.0),
            (2.1, 1.0),
        ];
        (graph, points)
    }

    fn free(count: usize) -> Vec<PointConstraint> {
        vec![PointConstraint::default(); count]
    }

    fn session<'a>(
        state: State<'a>,
        energy: SpringChargeEnergy,
        cfg: StochasticFireConfig,
    ) -> StochasticFireSession<'a, PointConstraint, PointConstraint, NoData, NodeForest> {
        StochasticFireSession::new(state, energy, cfg)
    }

    #[test]
    fn forces_are_the_planar_energy_gradient_gathered_at_group_carriers() {
        let column = PointConstraint {
            x: Constraint::Grouped(LayoutPointIndex::Node(NodeIndex(0)), ShiftDirection::Any),
            y: Constraint::Free,
        };
        let mut constraints = free(4);
        constraints[0] = column;
        constraints[1] = column;
        let graph = graph(
            &constraints,
            &[(0, 1), (1, 2), (2, 0), (2, 3)],
            &[(0, Flow::Sink), (3, Flow::Source)],
        );
        let mut state = layout(&graph, &[(0.1, -0.2), (0.4, 1.1), (1.3, 0.5), (2.2, 0.1)]);
        state.route_points[Hedge(4)] = vec![Point2::new(1.1, 0.9), Point2::new(0.8, 0.6)];
        let energy = SpringChargeEnergy::from_graph(
            4,
            2.0,
            2.0,
            ParamTuning {
                external_pull: 0.5,
                gamma_dangling_centroid: 0.2,
                ..ParamTuning::default()
            },
        );
        let workset = ForceWorkSet::new(&state);
        let movers = Movers::new(&state, &workset);
        let depths = Depths::new(&state, &workset, &mut LayoutRng::seed_from_u64(1), 1.0);
        let mut forces = ForceBuffers::new(&state);
        forces.compute(&state, &energy, depths.raw(), 0.0, &workset);

        let h = 1e-6;
        let probe = |site: Site, axis: usize, step: f64| {
            let mut probe = state.clone();
            let mut shift = Vector2::zero();
            shift[axis] = step;
            match site {
                Site::Node(node) => apply_vertex_shift_with_groups(&mut probe, node, shift),
                Site::Edge(edge) => apply_edge_shift_with_groups(&mut probe, edge, shift),
                Site::Route(hedge, index) => {
                    apply_route_point_shift(&mut probe, hedge, index, shift)
                }
            };
            energy.energy(None, &probe)
        };
        let mut checked = 0;
        for mover in &movers.list {
            for axis in (0..2).filter(|&axis| mover.axes[axis]) {
                let gradient =
                    (probe(mover.site, axis, h) - probe(mover.site, axis, -h)) / (2.0 * h);
                let force = forces.at(mover.site)[axis];
                assert!(
                    (force + gradient).abs() < 1e-5 * (1.0 + gradient.abs()),
                    "{mover:?} axis {axis}: force {force} against gradient {gradient}"
                );
                checked += 1;
            }
        }
        // Grouped node 1 carries only y; node 0 carries the column's x.
        assert_eq!(movers.list[1].axes, [false, true]);
        assert!(checked > 20, "{checked} coordinates");
    }

    #[test]
    fn crossing_pairs_count_like_the_crossing_penalty() {
        let graph = graph(
            &free(5),
            &[
                (0, 1),
                (1, 2),
                (2, 3),
                (3, 0),
                (0, 2),
                (1, 3),
                (4, 4),
                (4, 0),
            ],
            &[(2, Flow::Sink)],
        );
        let mut state = layout(
            &graph,
            &[(0.0, 0.0), (1.0, 0.9), (1.1, 0.0), (0.0, 1.0), (0.5, 0.4)],
        );
        state.route_points[Hedge(12)] = vec![Point2::new(0.9, 0.7), Point2::new(0.2, 0.6)];
        let counter = SpringChargeEnergy {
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
            c_center: 0.0,
            crossing_penalty: 1.0,
            eps: 1.0,
        };
        let count = crossing_pairs(&state).len();
        assert!(count >= 3, "{count} crossings");
        assert_eq!(count as f64, counter.energy(None, &state));
    }

    #[test]
    fn twisted_planar_graphs_untangle_and_settle_within_the_budget() {
        let (cycle, cycle_points) = bow_tie();
        let (double_box, box_points) = twisted_double_box();
        let cases = [
            (layout(&cycle, &cycle_points), energy(4, 1.0)),
            (layout(&double_box, &box_points), energy(6, 1.0)),
        ];
        for (state, energy) in cases {
            assert!(!crossing_pairs(&state).is_empty());
            for seed in 0..6 {
                let mut session = session(state.clone(), energy, config(seed));
                session.run_to_end();
                let frame = session.snapshot();
                assert_eq!(frame.crossings, 0, "seed {seed}");
                assert!(
                    frame.done && frame.iteration <= 600,
                    "seed {seed}: {}",
                    frame.iteration
                );
                assert!(frame.energy.is_finite());
            }
        }
    }

    #[test]
    fn temperature_cools_smoothly_and_the_cold_tail_settles_without_oscillation() {
        let (graph, points) = bow_tie();
        let state = layout(&graph, &points);
        let cfg = config(2);
        let budget = cfg.steps * cfg.epochs;
        let mut session = session(state, energy(4, 1.0), cfg);
        let mut temperatures = vec![session.snapshot().temperature];
        let (mut moves, mut energies) = (Vec::new(), Vec::new());
        while !session.done() {
            let frame = session.step(1);
            temperatures.push(frame.temperature);
            moves.push((frame.temperature, frame.max_move));
            energies.push(frame.energy);
        }
        assert!(temperatures[0] > 0.0);
        assert!(temperatures.windows(2).all(|pair| pair[1] <= pair[0]));
        let cold = temperatures.iter().position(|&t| t == 0.0).unwrap();
        assert!(cold < budget * 9 / 10, "cold at {cold}");
        // The last hot steps are already small: the noise fades out, it does not stop.
        let hot: Vec<_> = moves.iter().filter(|(t, _)| *t > 0.0).collect();
        assert!(hot.last().unwrap().0 < 1e-3 * temperatures[0]);
        let frame = session.snapshot();
        assert!(
            frame.iteration < budget,
            "settled early at {}",
            frame.iteration
        );
        assert!(frame.max_move < cfg.early_tol);
        let tail: Vec<_> = moves.iter().rev().take(40).map(|(_, step)| *step).collect();
        assert!(tail.iter().all(|&step| step < 1e-2), "{tail:?}");
        // The cold tail glides down without climbing back.
        let settled = energies[energies.len() - 1];
        let tail = &energies[energies.len() - 40..];
        assert!(tail
            .iter()
            .all(|&energy| (energy - settled).abs() < 1e-4 * settled));
        assert!(tail.windows(2).all(|pair| pair[1] <= pair[0] + 1e-12));
        assert_eq!(frame.crossings, 0);
    }

    #[test]
    fn a_cold_gate_never_adds_crossings() {
        let (graph, points) = twisted_double_box();
        let state = layout(&graph, &points);
        let cfg = StochasticFireConfig {
            temp: 0.0,
            depth_scale: 0.0,
            flattening_end: 0.0,
            ..config(4)
        };
        let mut session = session(state, energy(6, 50.0), cfg);
        let mut crossings = session.snapshot().crossings;
        while !session.done() {
            let frame = session.step(1);
            assert!(
                frame.crossings <= crossings,
                "{} after {crossings}",
                frame.crossings
            );
            assert_eq!(frame.temperature, 0.0);
            crossings = frame.crossings;
        }
        assert_eq!(crossings, 0);
    }

    /// An exchange on a constrained line that lowers the energy but crosses two
    /// edges must pass the same crossing gate as a step: a cold one never.
    #[test]
    fn cold_line_exchanges_never_add_crossings() {
        let line = PointConstraint {
            x: Constraint::Free,
            y: Constraint::Fixed,
        };
        let pinned = PointConstraint {
            x: Constraint::Fixed,
            y: Constraint::Fixed,
        };
        let mut builder = HedgeGraphBuilder::new();
        let nodes: Vec<_> = [line, line, pinned, pinned]
            .into_iter()
            .map(|constraint| builder.add_node(constraint))
            .collect();
        builder.add_edge(nodes[0], nodes[2], pinned, false);
        builder.add_edge(nodes[1], nodes[3], pinned, false);
        let graph: Graph = builder.build();
        let mut state = layout(&graph, &[(-1.0, 0.0), (1.0, 0.0), (-1.0, 2.0), (1.0, 2.0)]);
        state.edge_points[EdgeIndex(0)] = Point2::new(-3.9, 1.3);
        state.edge_points[EdgeIndex(1)] = Point2::new(-4.7, 6.2);
        let energy = energy(4, 1.0);
        let mut exchanged = state.clone();
        assert!(exchanged.improve_constrained_lines(&energy, None) > 0.0);
        assert!(energy.energy(None, &exchanged) < energy.energy(None, &state));
        assert_eq!(crossing_pairs(&exchanged).len(), 1);

        let cfg = StochasticFireConfig {
            steps: 1,
            epochs: 1,
            step: 0.025,
            temp: 0.0,
            depth_scale: 0.0,
            ..config(0)
        };
        let frame = session(state, energy, cfg).step(1);
        assert!(frame.done);
        assert_eq!(frame.crossings, 0);
        assert!(frame.vertex_points[NodeIndex(0)].x < frame.vertex_points[NodeIndex(1)].x);
    }

    /// A budget of one iteration runs it as the final one: cold and on the
    /// plane, so neither kicks nor random depths make it depend on the seed.
    #[test]
    fn a_single_iteration_is_the_final_cold_one() {
        let (graph, points) = bow_tie();
        let state = layout(&graph, &points);
        let run = |seed| {
            let cfg = StochasticFireConfig {
                steps: 1,
                epochs: 1,
                temp: 0.5,
                ..config(seed)
            };
            let mut session = session(state.clone(), energy(4, 1.0), cfg);
            assert_eq!(session.snapshot().temperature, 0.0);
            let frame = session.step(1);
            assert!(frame.done);
            frame.vertex_points
        };
        assert_eq!(run(1), run(2));
    }

    /// A temperature whose product with the squared spring length overflows,
    /// or a step without bound, still leaves every coordinate finite.
    #[test]
    fn extreme_temperatures_and_steps_stay_finite() {
        let (graph, points) = bow_tie();
        let state = layout(&graph, &points);
        for (temp, step) in [(1e308, 0.5), (0.1, f64::INFINITY), (0.1, f64::NAN)] {
            let cfg = StochasticFireConfig {
                temp,
                step,
                ..config(1)
            };
            let mut session = session(state.clone(), energy(4, 1.0), cfg);
            let frame = session.step(80);
            assert!(frame.temperature.is_finite(), "temp {temp}, step {step}");
            assert!(
                (frame.vertex_points.iter().map(|(_, point)| point))
                    .chain(frame.edge_points.iter().map(|(_, point)| point))
                    .all(|point| point.x.is_finite() && point.y.is_finite()),
                "temp {temp}, step {step}"
            );
        }
    }

    #[test]
    fn collinear_starts_unfold_into_the_plane() {
        let ring: Vec<_> = (0..6).map(|i| (i, (i + 1) % 6)).collect();
        let graph = graph(&free(6), &ring, &[]);
        let points: Vec<_> = (0..6).map(|i| (0.3 * i as f64, 0.0)).collect();
        let mut state = layout(&graph, &points);
        stochastic_fire_layout(&mut state, &energy(6, 1.0), config(5));
        let spread = |axis: usize| {
            let values: Vec<_> = state.vertex_points.iter().map(|(_, p)| p[axis]).collect();
            let mean = values.iter().sum::<f64>() / 6.0;
            values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / 6.0
        };
        assert!(
            spread(0) > 0.05 && spread(1) > 0.05,
            "{} {}",
            spread(0),
            spread(1)
        );
        assert_eq!(crossing_pairs(&state).len(), 0);
    }

    #[test]
    fn fixed_and_grouped_axes_hold_under_thermal_kicks() {
        let reference = LayoutPointIndex::Node(NodeIndex(1));
        let column = PointConstraint {
            x: Constraint::Grouped(reference, ShiftDirection::Any),
            y: Constraint::Free,
        };
        let pinned = PointConstraint {
            x: Constraint::Fixed,
            y: Constraint::Fixed,
        };
        let graph = graph(
            &[pinned, column, column, PointConstraint::default()],
            &[(0, 1), (1, 2), (2, 3), (3, 0)],
            &[],
        );
        let state = layout(&graph, &[(0.0, 0.0), (1.0, 0.2), (1.3, 1.0), (0.1, 1.1)]);
        let cfg = StochasticFireConfig {
            temp: 0.2,
            ..config(6)
        };
        let mut session = session(state, energy(4, 1.0), cfg);
        let mut kicked = false;
        while !session.done() {
            let frame = session.step(1);
            assert_eq!(frame.vertex_points[NodeIndex(0)], Point2::new(0.0, 0.0));
            assert_eq!(
                frame.vertex_points[NodeIndex(1)].x,
                frame.vertex_points[NodeIndex(2)].x
            );
            kicked |= frame.temperature > 0.0 && frame.max_move > 0.0;
        }
        assert!(kicked);
    }

    #[test]
    fn steering_drags_quietly_holds_pins_and_reheats_gently() {
        let (graph, points) = bow_tie();
        let state = layout(&graph, &points);
        let mut session = session(state, energy(4, 1.0), config(7));
        session.step(20);
        let (a, b) = (NodeIndex(0), NodeIndex(1));
        session.set_drag_node(a, Point2::new(-3.0, 2.0));
        let frame = session.step(400);
        assert!(!frame.done, "a drag outlasts the schedule");
        assert_eq!(frame.temperature, 0.0);
        assert!((frame.vertex_points[a] - Point2::new(-3.0, 2.0)).magnitude() < 1e-9);
        session.clear_drag();
        assert!(!session.done());

        session.set_pinned(b, true).unwrap();
        let held = session.snapshot().vertex_points[b];
        session.run_to_end();
        assert!(session.done() && session.is_pinned(b));
        assert_eq!(session.snapshot().vertex_points[b], held);
        assert_eq!(
            session.set_pinned(NodeIndex(9), true),
            Err(ForcePinError::OutOfBounds(9))
        );
        session.hold_at(b, Point2::new(4.0, 4.0)).unwrap();
        assert!((session.snapshot().vertex_points[b] - Point2::new(4.0, 4.0)).magnitude() < 1e-12);
        session.clear_pins();
        assert!(!session.is_pinned(b));

        session.reheat(0.0);
        assert!(!session.done());
        let warming: Vec<_> = (1..REHEAT_RAMP)
            .map(|_| session.step(1).temperature)
            .collect();
        assert!(warming[0] > 0.0 && warming.windows(2).all(|pair| pair[1] > pair[0]));
        session.reheat(0.6);
        assert!(session.snapshot().temperature < 1e-2 * warming[REHEAT_RAMP - 2]);

        session.set_drag_edge(EdgeIndex(0), Point2::new(1.0, -2.0));
        assert!(!session.done());
        session.run_to_end();
        assert!(session.done() && session.drags.is_empty());
    }

    #[test]
    fn runs_are_determined_by_the_seed() {
        let (graph, points) = twisted_double_box();
        let state = layout(&graph, &points);
        let run = |seed| {
            let mut session = session(state.clone(), energy(6, 1.0), config(seed));
            session.step(150);
            session.snapshot()
        };
        assert_eq!(run(3), run(3));
        assert_ne!(run(3).vertex_points, run(4).vertex_points);
    }

    #[test]
    fn stochastic_fire_skips_nodes_absorbed_by_pending_identifications() {
        let fixture = PendingIdentification::new();
        let energy = SpringChargeEnergy::from_graph(
            fixture.graph.n_live(),
            4.0,
            4.0,
            ParamTuning {
                gamma_dangling_centroid: 1.0,
                external_pull: 0.5,
                crossing_penalty: 1.0,
                ..ParamTuning::default()
            },
        );
        let cfg = StochasticFireConfig {
            steps: 15,
            epochs: 4,
            ..config(3)
        };
        let [pending, compacted] = fixture.states().map(|mut state| {
            stochastic_fire_layout(&mut state, &energy, cfg);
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
}
