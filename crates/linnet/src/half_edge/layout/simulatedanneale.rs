//! Stochastic layout optimizers: plain simulated annealing ([`anneal`]) and
//! basin hopping ([`BasinHoppingSession`]), which anneals over relaxed spring
//! basins instead of raw coordinates.

use cgmath::{InnerSpace, MetricSpace, Point2, Vector2};
use rand::{Rng, SeedableRng};
use serde::{Deserialize, Serialize};

use crate::half_edge::involution::{EdgeIndex, EdgeVec, HedgeVec};
use crate::half_edge::layout::force::{
    ForceLayoutConfig, ForceLayoutSession, ForcePinError, StartPlacement,
};
use crate::half_edge::layout::rng::{random_index, LayoutRng};
use crate::half_edge::layout::spring::{
    apply_edge_shift_with_groups, apply_vertex_shift_with_groups, crossing_pairs, Constraint,
    HasPointConstraint, LayoutPointIndex, LayoutState, PointConstraint, SpringChargeEnergy,
};
use crate::half_edge::nodestore::Topology;
use crate::half_edge::swap::Swap;
use crate::half_edge::{NodeIndex, NodeVec};
use crate::parser::GlobalData;

// ---------- Traits ----------
pub trait Energy<S> {
    /// Return the absolute energy of `next`.
    /// When a previous state/energy is provided, implementations may reuse or update it
    /// instead of recomputing from scratch.
    fn energy(&self, prev: Option<(&S, f64)>, next: &S) -> f64;

    /// Called once a proposal is accepted so implementations can clear or update caches.
    fn on_accept(&self, _state: &mut S) {}
}

pub trait Neighbor<S> {
    /// Prepare the initial state before it is scored and stored as the best state.
    fn prepare(&self, _state: &mut S) {}

    /// Propose a new state from `s` given step scale and temperature.
    fn propose(&self, s: &S, rng: &mut impl Rng, step: f64, temp: f64) -> S;
}

pub trait Schedule {
    /// Called at the start of each epoch. May mutate step & temp. Return `false` to stop.
    fn begin_epoch(
        &mut self,
        epoch: usize,
        last_accept_ratio: f64,
        step: &mut f64,
        temp: &mut f64,
    ) -> bool;
    /// Number of Metropolis steps per epoch.
    fn steps_per_epoch(&self) -> usize;
    /// Total max epochs budget (upper bound; you can early stop in begin_epoch).
    fn max_epochs(&self) -> usize;
}

pub struct SAConfig {
    pub seed: u64,
    pub temp: f64,
    pub step: f64,
}

pub struct SAStats {
    pub best_energy: f64,
    pub total_steps: usize,
    pub epochs_run: usize,
    pub last_accept_ratio: f64,
    pub last_temp: f64,
    pub last_step: f64,
}

pub fn anneal<S: Clone, N: Neighbor<S>, E: Energy<S>, Sch: Schedule, R: SeedableRng + Rng>(
    init: S,
    mut cfg: SAConfig,
    neigh: &N,
    energy: &E,
    sched: &mut Sch,
) -> (S, SAStats) {
    let mut rng = R::seed_from_u64(cfg.seed);
    let mut cur = init;
    neigh.prepare(&mut cur);
    let mut current_energy = energy.energy(None, &cur);

    let mut best = cur.clone();
    let mut best_energy = current_energy;

    let mut total_steps = 0usize;
    let mut last_accept_ratio = 0.0;

    for ep in 0..sched.max_epochs() {
        if !sched.begin_epoch(ep, last_accept_ratio, &mut cfg.step, &mut cfg.temp) {
            return (
                best,
                SAStats {
                    best_energy,
                    total_steps,
                    epochs_run: ep,
                    last_accept_ratio,
                    last_temp: cfg.temp,
                    last_step: cfg.step,
                },
            );
        }

        let steps = sched.steps_per_epoch();
        let mut accepted = 0usize;

        for _ in 0..steps {
            total_steps += 1;
            let cand = neigh.propose(&cur, &mut rng, cfg.step, cfg.temp);
            let candidate_energy = energy.energy(Some((&cur, current_energy)), &cand);
            let delta = candidate_energy - current_energy;

            let accept = delta <= 0.0 || rng.gen::<f64>() < (-delta / cfg.temp).exp();
            if accept {
                let mut accepted_state = cand;
                energy.on_accept(&mut accepted_state);
                cur = accepted_state;
                current_energy = candidate_energy;
                accepted += 1;
                if candidate_energy < best_energy {
                    best_energy = candidate_energy;
                    best = cur.clone();
                }
            }
        }

        last_accept_ratio = accepted as f64 / steps as f64;
    }

    (
        best,
        SAStats {
            best_energy,
            total_steps,
            epochs_run: sched.max_epochs(),
            last_accept_ratio,
            last_temp: cfg.temp,
            last_step: cfg.step,
        },
    )
}

#[derive(Debug, Serialize, Deserialize, Clone, Copy)]
pub struct GeoSchedule {
    pub steps: usize,      // e.g. 200
    pub epochs: usize,     // e.g. 8
    pub cool: f64,         // e.g. 0.85
    pub accept_floor: f64, // e.g. 0.15
    pub step_shrink: f64,  // e.g. 0.7
    pub early_tol: f64,    // e.g. 1e-6 (relative best improvement)
    _prev_best: Option<f64>,
}

impl GeoSchedule {
    pub fn add_to_global(&self, global_data: &mut GlobalData) {
        global_data
            .statements
            .insert("steps".to_string(), self.steps.to_string());
        global_data
            .statements
            .insert("epochs".to_string(), self.epochs.to_string());
        global_data
            .statements
            .insert("cool".to_string(), self.cool.to_string());
        global_data
            .statements
            .insert("accept_floor".to_string(), self.accept_floor.to_string());
        global_data
            .statements
            .insert("step_shrink".to_string(), self.step_shrink.to_string());
        global_data
            .statements
            .insert("early_tol".to_string(), self.early_tol.to_string());
    }

    pub fn parse(global_data: &GlobalData) -> Self {
        let steps = global_data
            .statements
            .get("steps")
            .and_then(|s| s.parse().ok())
            .unwrap_or(200);
        let epochs = global_data
            .statements
            .get("epochs")
            .and_then(|s| s.parse().ok())
            .unwrap_or(8);
        let cool = global_data
            .statements
            .get("cool")
            .and_then(|s| s.parse().ok())
            .unwrap_or(0.85);
        let accept_floor = global_data
            .statements
            .get("accept_floor")
            .and_then(|s| s.parse().ok())
            .unwrap_or(0.15);
        let step_shrink = global_data
            .statements
            .get("step_shrink")
            .and_then(|s| s.parse().ok())
            .unwrap_or(0.7);
        let early_tol = global_data
            .statements
            .get("early_tol")
            .and_then(|s| s.parse().ok())
            .unwrap_or(1e-6);
        Self::new(steps, epochs, cool, accept_floor, step_shrink, early_tol)
    }

    pub fn new(
        steps: usize,
        epochs: usize,
        cool: f64,
        accept_floor: f64,
        step_shrink: f64,
        early_tol: f64,
    ) -> Self {
        Self {
            steps,
            epochs,
            cool,
            accept_floor,
            step_shrink,
            early_tol,
            _prev_best: None,
        }
    }
}

impl Default for GeoSchedule {
    fn default() -> Self {
        Self::new(200, 8, 0.85, 0.15, 0.7, 1e-6)
    }
}

impl Schedule for GeoSchedule {
    fn begin_epoch(
        &mut self,
        epoch: usize,
        last_accept: f64,
        step: &mut f64,
        temp: &mut f64,
    ) -> bool {
        if epoch > 0 {
            *temp *= self.cool;
            if last_accept < self.accept_floor {
                *step *= self.step_shrink;
            }
            // Early-stop hook: caller can feed best energy back by resetting prev_best, or ignore.
        }
        epoch < self.epochs
    }
    fn steps_per_epoch(&self) -> usize {
        self.steps
    }
    fn max_epochs(&self) -> usize {
        self.epochs
    }
}

// ---------- Basin hopping ----------

/// Temperature, relative to the starting one, below which a run counts as cold
/// and may stop early once its best basin stops improving.
const COLD_FRACTION: f64 = 0.1;
/// Hops over which the acceptance ratio steers the kick size.
const ADAPT_WINDOW: usize = 8;
/// Acceptance ratio below which kicks shrink by [`STEP_SHRINK`].
const ACCEPT_LOW: f64 = 0.2;
/// Acceptance ratio above which kicks grow by [`STEP_GROW`].
const ACCEPT_HIGH: f64 = 0.6;
const STEP_SHRINK: f64 = 0.8;
const STEP_GROW: f64 = 1.1;
/// Bounds of the adapted kick size, relative to its cooled schedule value.
const STEP_MIN: f64 = 0.05;
const STEP_MAX: f64 = 2.0;
/// Relaxation budget of the first and of the final basin, in bursts.
const SETTLE_BURSTS: usize = 4;
/// Moves, relative to the natural length, below which a burst counts as settled.
const RELAX_TOL: f64 = 1e-4;
/// Cooling of the FIRE time step per burst.
const RELAX_COOL: f64 = 0.85;
/// Bursts in the schedule of the relaxation that follows a drag.
const DRAG_BURSTS: usize = 4;
/// Probability of a crossing-escaping move while edges cross.
const CROSSING_MOVE: f64 = 0.7;
/// Probability of exchanging two points on a constrained line otherwise.
const LINE_MOVE: f64 = 0.15;
/// Share of crossing-escaping moves that take the best escape of one crossing;
/// the rest reorder constrained lines.
const ESCAPE_SHARE: f64 = 0.8;
/// Points whose constrained coordinates differ by at most this share a line.
const LINE_TOL: f64 = 1e-9;
/// A thermal kick displaces up to one in this many movable vertices.
const KICK_SHARE: usize = 3;
/// Highest temperature, in units of `L²`, that a schedule heats to. Far above any
/// useful one, it keeps thermal noise finite where `temp * L²` would overflow.
pub(super) const MAX_TEMPERATURE: f64 = 1e6;
/// Largest thermal kick, in units of `L`, for the same reason.
const MAX_KICK: f64 = 1e3;

/// Settings of [`BasinHoppingSession`].
///
/// Lengths are in units of the natural spring length `L` of the
/// [`SpringChargeEnergy`] and temperatures in units of `L²`, the scale of a
/// stretched spring and of a [`SpringChargeEnergy::crossing_penalty`], so the
/// same settings suit any viewport. The defaults are calibrated on small
/// Feynman graphs with a crossing penalty of a few `L²`. See the example on
/// [`BasinHoppingSession::new`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct BasinHoppingConfig {
    /// Metropolis hops between relaxed basins in the schedule.
    pub hops: usize,
    /// FIRE iterations that relax every candidate onto the floor of its basin.
    pub relax_steps: usize,
    /// Starting temperature of the Metropolis test, in units of `L²`, at most `1e6`.
    pub temp: f64,
    /// Factor that cools the temperature after every hop, in `(0, 1]`.
    pub cool: f64,
    /// Starting size of thermal kicks, in units of `L`, at most `1e3`. Kicks
    /// cool with the square root of the temperature and adapt to the acceptance
    /// ratio.
    pub step: f64,
    /// Largest move of a point per FIRE iteration, in units of `L`.
    pub max_delta: f64,
    /// Relative decrease of the best energy that a hop must reach to count as
    /// an improvement for early stopping.
    pub early_tol: f64,
    /// Hops without improvement after which a cold run stops early.
    pub patience: usize,
    /// Squared starting time step of FIRE, as [`ForceLayoutConfig::step`].
    pub fire_step: f64,
    /// Seed of every random choice; equal seeds give equal runs.
    pub seed: u64,
}

impl Default for BasinHoppingConfig {
    fn default() -> Self {
        Self {
            hops: 48,
            relax_steps: 25,
            temp: 0.5,
            cool: 0.92,
            step: 0.6,
            max_delta: 0.4,
            early_tol: 1e-4,
            patience: 12,
            fire_step: 0.8,
            seed: 0,
        }
    }
}

/// One streamed frame of a [`BasinHoppingSession`], in the style of
/// [`ForceLayoutSnapshot`](crate::half_edge::layout::force::ForceLayoutSnapshot):
/// the current basin while the schedule runs and the best one once it is done.
/// See the example on [`BasinHoppingSession::new`].
#[derive(Debug, Clone)]
pub struct BasinHoppingSnapshot {
    /// Vertex positions of the drawn basin.
    pub vertex_points: NodeVec<Point2<f64>>,
    /// Edge control points of the drawn basin.
    pub edge_points: EdgeVec<Point2<f64>>,
    /// Interior route points of the drawn basin.
    pub route_points: HedgeVec<Vec<Point2<f64>>>,
    /// Hops run so far.
    pub hop: usize,
    /// Whether further steps would change nothing; see [`BasinHoppingSession::done`].
    pub done: bool,
    /// Longest move of a point since the previous frame.
    pub max_move: f64,
    /// Exact energy of the drawn basin, crossings included.
    pub energy: f64,
    /// Lowest energy of any basin seen since the last steering.
    pub best_energy: f64,
    /// Hops whose candidate basin the Metropolis test accepted.
    pub accepted_hops: usize,
}

/// Lay out `state` by basin hopping to the end of the schedule, leaving the
/// best basin in `state`. See [`BasinHoppingSession`].
pub fn basin_hopping_layout<'a, E, V, H, N>(
    state: &mut LayoutState<'a, E, V, H, N>,
    energy: &SpringChargeEnergy,
    cfg: BasinHoppingConfig,
) where
    E: HasPointConstraint,
    V: HasPointConstraint,
    N: Topology + Clone,
{
    let mut session = BasinHoppingSession::new(state.clone(), *energy, cfg);
    session.run_to_end();
    *state = session.into_state();
}

/// Basin hopping: simulated annealing over relaxed spring basins.
///
/// Plain [`anneal`] spends most proposals relaxing springs one coordinate at a
/// time. Here every Metropolis step instead perturbs the current basin, relaxes
/// the candidate with a short FIRE burst of a [`ForceLayoutSession`] onto the
/// floor of its own basin, and only then compares the exact
/// [`SpringChargeEnergy`] of both floors, crossing penalty included. The
/// perturbations aim at what relaxation cannot undo on its own. While edges
/// cross, they mostly pick one crossing, try every exchange and reflection of
/// its endpoints and the straightening of both edges, and keep the try that
/// leaves the fewest crossings. They also reorder points on constrained lines,
/// and otherwise kick vertices thermally, by a size that cools with the
/// temperature and adapts to the acceptance ratio.
///
/// Fixed and grouped coordinates keep their constraints, vertices held by
/// [`Self::set_pinned`] never move, and vertices absorbed by pending
/// identifications take no part. The session can be streamed with
/// [`Self::step`] and steered like a [`ForceLayoutSession`]: a drag pauses the
/// hops and relaxes smoothly around the pointer.
pub struct BasinHoppingSession<'a, E, V, H, N>
where
    E: HasPointConstraint,
    V: HasPointConstraint,
    N: Topology + Clone,
{
    energy: SpringChargeEnergy,
    cfg: BasinHoppingConfig,
    rng: LayoutRng,
    current: LayoutState<'a, E, V, H, N>,
    current_energy: f64,
    best: LayoutState<'a, E, V, H, N>,
    best_energy: f64,
    /// Absolute temperature and kick size of the next hop.
    temp: f64,
    step: f64,
    /// Kick size adaptation from the acceptance ratio, relative to the schedule.
    step_gain: f64,
    hop: usize,
    end_hop: usize,
    accepted_hops: usize,
    window_accepted: usize,
    window_hops: usize,
    stale_hops: usize,
    last_max_move: f64,
    held: NodeVec<bool>,
    /// Live relaxation while steered; hops pause until it settles.
    relaxer: Option<ForceLayoutSession<'a, E, V, H, N>>,
    finished: bool,
    /// Nothing to move.
    idle: bool,
}

impl<'a, E, V, H, N> BasinHoppingSession<'a, E, V, H, N>
where
    E: HasPointConstraint,
    V: HasPointConstraint,
    N: Topology + Clone,
{
    /// Start a session on `state`, first relaxing it onto the floor of its own
    /// basin so that the first hop compares relaxed energies. A schedule
    /// without hops leaves `state` as it is.
    ///
    /// The example untangles a crossed square drawing of a four-cycle, then
    /// drags a vertex, holds it, and resumes the schedule.
    ///
    /// ```
    /// # use cgmath::Point2;
    /// # use linnet::half_edge::builder::HedgeGraphBuilder;
    /// # use linnet::half_edge::layout::simulatedanneale::{BasinHoppingConfig, BasinHoppingSession};
    /// # use linnet::half_edge::layout::spring::{ParamTuning, PointConstraint, SpringChargeEnergy};
    /// # use linnet::half_edge::{HedgeGraph, NodeIndex};
    /// let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
    /// let nodes: Vec<_> = (0..4).map(|_| builder.add_node(PointConstraint::default())).collect();
    /// for i in 0..4 {
    ///     builder.add_edge(nodes[i], nodes[(i + 1) % 4], PointConstraint::default(), false);
    /// }
    /// let graph: HedgeGraph<_, _> = builder.build();
    /// let tuning = ParamTuning { crossing_penalty: 2.0, ..ParamTuning::default() };
    /// let energy = SpringChargeEnergy::from_graph(4, 4.0, 4.0, tuning);
    /// // A bow tie: the cycle 0-1-2-3 drawn across itself.
    /// let corners = [(0.0, 0.0), (2.0, 2.0), (2.0, 0.0), (0.0, 2.0)];
    /// let vertices = corners.map(|(x, y)| Point2::new(x, y));
    /// let midpoints = (0..4).map(|i| {
    ///     let (a, b) = (vertices[i], vertices[(i + 1) % 4]);
    ///     Point2::new(0.5 * (a.x + b.x), 0.5 * (a.y + b.y) + 0.1)
    /// });
    /// let state = graph.new_layout_state(
    ///     vertices.to_vec().into(),
    ///     midpoints.collect::<Vec<_>>().into(),
    ///     energy.spring_length,
    ///     0.0,
    ///     false,
    /// );
    /// let cfg = BasinHoppingConfig { hops: 16, seed: 7, ..BasinHoppingConfig::default() };
    /// let mut session = BasinHoppingSession::new(state, energy, cfg);
    /// let first = session.snapshot();
    /// while !session.done() {
    ///     let frame = session.step(1); // stream each basin
    ///     assert!(frame.best_energy <= first.best_energy);
    /// }
    /// assert_eq!(session.crossings(), 0);
    ///
    /// session.set_drag_node(NodeIndex(0), Point2::new(-3.0, 1.0));
    /// let frame = session.step(8);
    /// assert!((frame.vertex_points[NodeIndex(0)] - Point2::new(-3.0, 1.0)).x.abs() < 1e-9);
    /// session.clear_drag();
    /// session.set_pinned(NodeIndex(0), true)?;
    /// session.reheat(0.5);
    /// session.run_to_end();
    /// let layout = session.into_state();
    /// assert_eq!(layout.vertex_points[NodeIndex(0)], frame.vertex_points[NodeIndex(0)]);
    /// # Ok::<(), linnet::half_edge::layout::force::ForcePinError>(())
    /// ```
    pub fn new(
        state: LayoutState<'a, E, V, H, N>,
        energy: SpringChargeEnergy,
        cfg: BasinHoppingConfig,
    ) -> Self {
        let mut session = Self::unrelaxed(state, energy, cfg);
        if !session.finished {
            let seed = session.rng.gen();
            // Only the start may be far from the size the energy prefers.
            let relaxed = session.relax(
                session.current.clone(),
                SETTLE_BURSTS * cfg.relax_steps,
                seed,
                StartPlacement::Fit,
            );
            session.current = relaxed;
        }
        session.rebase();
        session
    }

    /// A session that continues `state` exactly where it is, warm from
    /// schedule fraction `warm_u` as [`Self::reheat`] resumes a finished one.
    /// Unlike [`Self::new`], the start is not relaxed before the first frame,
    /// which is `state`: the first steps relax it on the plane, as after a drag,
    /// and then the remaining hops run.
    ///
    /// ```
    /// # use cgmath::Point2;
    /// # use linnet::half_edge::builder::HedgeGraphBuilder;
    /// # use linnet::half_edge::layout::simulatedanneale::{BasinHoppingConfig, BasinHoppingSession};
    /// # use linnet::half_edge::layout::spring::{ParamTuning, PointConstraint, SpringChargeEnergy};
    /// # use linnet::half_edge::{HedgeGraph, NodeIndex};
    /// let mut builder = HedgeGraphBuilder::<PointConstraint, PointConstraint>::new();
    /// let a = builder.add_node(PointConstraint::default());
    /// let b = builder.add_node(PointConstraint::default());
    /// builder.add_edge(a, b, PointConstraint::default(), false);
    /// let graph: HedgeGraph<_, _> = builder.build();
    /// let energy = SpringChargeEnergy::from_graph(2, 4.0, 4.0, ParamTuning::default());
    /// let start = vec![Point2::new(11.0, 13.0), Point2::new(15.0, 13.0)];
    /// let state = graph.new_layout_state(
    ///     start.clone().into(),
    ///     vec![Point2::new(13.0, 13.0)].into(),
    ///     energy.spring_length,
    ///     0.0,
    ///     false,
    /// );
    /// let cfg = BasinHoppingConfig { hops: 8, seed: 3, ..BasinHoppingConfig::default() };
    /// let mut session = BasinHoppingSession::warm(state, energy, cfg, 0.5);
    /// assert_eq!(session.snapshot().vertex_points[NodeIndex(0)], start[0]);
    /// session.run_to_end();
    /// assert!(session.done());
    /// ```
    pub fn warm(
        state: LayoutState<'a, E, V, H, N>,
        energy: SpringChargeEnergy,
        cfg: BasinHoppingConfig,
        warm_u: f64,
    ) -> Self {
        let mut session = Self::unrelaxed(state, energy, cfg);
        session.rebase();
        session.reheat(warm_u);
        if !session.finished {
            let seed = session.rng.gen();
            let relax = session.relax_config(cfg.relax_steps, SETTLE_BURSTS, seed);
            let start = session.current.clone();
            session.relaxer = Some(session.held_session(start, relax, StartPlacement::Warm));
        }
        session
    }

    /// A session on `state` as it is, before any relaxation; its basins are
    /// not yet measured, see [`Self::rebase`].
    fn unrelaxed(
        mut state: LayoutState<'a, E, V, H, N>,
        energy: SpringChargeEnergy,
        cfg: BasinHoppingConfig,
    ) -> Self {
        state.synchronize_grouped_coordinates();
        state.clear_changes();
        let held: NodeVec<bool> = vec![false; state.vertex_points.len().0].into();
        let idle = state.active_nodes().next().is_none() && state.active_edges().next().is_none();
        let (temp, step) = peak_heat(&cfg, &energy);
        Self {
            energy,
            cfg,
            rng: LayoutRng::seed_from_u64(cfg.seed),
            current: state.clone(),
            current_energy: 0.0,
            best: state,
            best_energy: 0.0,
            temp,
            step,
            step_gain: 1.0,
            hop: 0,
            end_hop: cfg.hops,
            accepted_hops: 0,
            window_accepted: 0,
            window_hops: 0,
            stale_hops: 0,
            last_max_move: 0.0,
            held,
            relaxer: None,
            finished: idle || cfg.hops == 0,
            idle,
        }
    }

    /// Run up to `hops` hops, or relax a steered layout for as many bursts, and
    /// return the resulting frame. See the example on [`Self::new`].
    pub fn step(&mut self, hops: usize) -> BasinHoppingSnapshot {
        for _ in 0..hops {
            if self.done() {
                break;
            }
            if self.relaxer.is_some() {
                self.advance_relaxer();
            } else {
                self.advance_hop();
            }
        }
        self.snapshot()
    }

    /// Run the schedule to its end, letting go of any drag first, as
    /// [`Self::clear_drag`] does. See the example on [`Self::new`].
    pub fn run_to_end(&mut self) {
        self.clear_drag();
        while !self.done() {
            self.step(1);
        }
    }

    /// The current frame. See the example on [`Self::new`].
    #[must_use]
    pub fn snapshot(&self) -> BasinHoppingSnapshot {
        BasinHoppingSnapshot {
            vertex_points: self.current.vertex_points.clone(),
            edge_points: self.current.edge_points.clone(),
            route_points: self.current.route_points.clone(),
            hop: self.hop,
            done: self.done(),
            max_move: self.last_max_move,
            energy: self.current_energy,
            best_energy: self.best_energy,
            accepted_hops: self.accepted_hops,
        }
    }

    /// Whether further steps would change nothing: the schedule has ended and
    /// no steered relaxation is under way. Dragging and [`Self::reheat`] clear
    /// this at once. See the example on [`Self::new`].
    #[must_use]
    pub fn done(&self) -> bool {
        self.finished && self.relaxer.is_none()
    }

    /// Pairs of edges that cross in the current basin, counted as the
    /// [`SpringChargeEnergy::crossing_penalty`] counts them. See the example on
    /// [`Self::new`].
    #[must_use]
    pub fn crossings(&self) -> usize {
        crossing_pairs(&self.current).len()
    }

    /// Pull vertex `node` toward `target` on the following steps while the rest
    /// of the layout relaxes around it, as
    /// [`ForceLayoutSession::set_drag_node`] does. Hops pause until the drag
    /// is released and the layout has settled; the dragged layout becomes the
    /// best basin, so it is never replaced by a random jump. See the example on
    /// [`Self::new`].
    pub fn set_drag_node(&mut self, node: NodeIndex, target: Point2<f64>) {
        let known = node.0 < self.current.vertex_points.len().0;
        if !known || !(target.x.is_finite() && target.y.is_finite()) {
            return;
        }
        if let Some(relaxer) = self.steer() {
            relaxer.set_drag_node(node, target);
        }
    }

    /// Pull the control point of `edge` toward `target`; see
    /// [`ForceLayoutSession::set_drag_edge`] and [`Self::set_drag_node`].
    pub fn set_drag_edge(&mut self, edge: EdgeIndex, target: Point2<f64>) {
        let known = edge.0 < self.current.edge_points.len().0;
        if !known || !(target.x.is_finite() && target.y.is_finite()) {
            return;
        }
        if let Some(relaxer) = self.steer() {
            relaxer.set_drag_edge(edge, target);
        }
    }

    /// Pull the tips of two dangling edges to heights `heights`; see
    /// [`ForceLayoutSession::set_drag_seam_pair`] and [`Self::set_drag_node`].
    pub fn set_drag_seam_pair(&mut self, edges: [EdgeIndex; 2], heights: [f64; 2]) {
        let known = edges
            .iter()
            .all(|edge| edge.0 < self.current.edge_points.len().0);
        if !known || !heights.iter().all(|height| height.is_finite()) {
            return;
        }
        if let Some(relaxer) = self.steer() {
            relaxer.set_drag_seam_pair(edges, heights);
        }
    }

    /// Let go of whatever is dragged. The layout settles in a short, cool
    /// relaxation tail, after which any remaining hops resume. See the example
    /// on [`Self::new`].
    pub fn clear_drag(&mut self) {
        if let Some(relaxer) = &mut self.relaxer {
            relaxer.clear_drag();
        }
    }

    /// Hold `node` where it is in the current basin, or release it. Holding
    /// makes the current basin the best one, so the result keeps the vertex
    /// where it is held. See the example on [`Self::new`].
    ///
    /// # Errors
    /// Fails like [`ForceLayoutSession::set_pinned`]: for vertices outside the
    /// graph and for vertices that share a grouped coordinate.
    pub fn set_pinned(&mut self, node: NodeIndex, pinned: bool) -> Result<(), ForcePinError> {
        if node.0 >= self.held.len().0 {
            return Err(ForcePinError::OutOfBounds(node.0));
        }
        let constraints = self.current.graph[node].point_constraint();
        if [constraints.x, constraints.y]
            .into_iter()
            .any(|constraint| matches!(constraint, Constraint::Grouped(..)))
        {
            return Err(ForcePinError::Grouped(node.0));
        }
        self.held[node] = pinned;
        if let Some(relaxer) = &mut self.relaxer {
            relaxer
                .set_pinned(node, pinned)
                .expect("the relaxer lays out the same graph, which accepted the pin");
        }
        if pinned {
            self.rebase();
        }
        Ok(())
    }

    /// Move `node` to `target` at once and hold it there. Fixed axes stay, and
    /// a non-finite target leaves the vertex where it is. See
    /// [`Self::set_pinned`].
    ///
    /// # Errors
    /// Fails like [`Self::set_pinned`].
    pub fn hold_at(&mut self, node: NodeIndex, target: Point2<f64>) -> Result<(), ForcePinError> {
        self.set_pinned(node, true)?;
        if target.x.is_finite() && target.y.is_finite() {
            let shift = target - self.current.vertex_points[node];
            self.current
                .drag_constrained(LayoutPointIndex::Node(node), shift);
            self.current.clear_changes();
            if let Some(relaxer) = &mut self.relaxer {
                relaxer
                    .hold_at(node, target)
                    .expect("the relaxer lays out the same graph, which accepted the pin");
            }
            self.rebase();
        }
        Ok(())
    }

    /// Whether `node` is held by [`Self::set_pinned`].
    #[must_use]
    pub fn is_pinned(&self, node: NodeIndex) -> bool {
        node.0 < self.held.len().0 && self.held[node]
    }

    /// Release every vertex held by [`Self::set_pinned`].
    pub fn clear_pins(&mut self) {
        for (_, held) in self.held.iter_mut() {
            *held = false;
        }
        if let Some(relaxer) = &mut self.relaxer {
            relaxer.clear_pins();
        }
    }

    /// Resume the schedule from fraction `warm_u` in `[0, 1)`: temperature and
    /// kicks cool as they would have by then, and that share of the hop budget
    /// remains. The best basin carries over, and a schedule without hops stays
    /// finished. See the example on [`Self::new`].
    pub fn reheat(&mut self, warm_u: f64) {
        // Without hops in the budget, there is no share of it to grant.
        if self.idle || self.cfg.hops == 0 {
            return;
        }
        let warm_u = if warm_u.is_nan() {
            0.0
        } else {
            warm_u.clamp(0.0, 0.95)
        };
        let cooled = self
            .cfg
            .cool
            .clamp(0.0, 1.0)
            .powf(warm_u * self.cfg.hops as f64);
        let (temp, step) = peak_heat(&self.cfg, &self.energy);
        self.temp = temp * cooled;
        self.step = step * cooled.sqrt();
        self.step_gain = 1.0;
        self.window_accepted = 0;
        self.window_hops = 0;
        self.stale_hops = 0;
        let remaining = ((1.0 - warm_u) * self.cfg.hops as f64).ceil() as usize;
        self.end_hop = self.hop + remaining.max(1);
        self.finished = false;
    }

    /// The best basin found, cleanly relaxed once the schedule has ended. See
    /// the example on [`Self::new`].
    pub fn into_state(self) -> LayoutState<'a, E, V, H, N> {
        self.best
    }

    /// One Metropolis hop between relaxed basins.
    fn advance_hop(&mut self) {
        let before = self.current.clone();
        let mut candidate = self.current.clone();
        self.perturb(&mut candidate);
        let seed = self.rng.gen();
        let candidate = self.relax(candidate, self.cfg.relax_steps, seed, StartPlacement::Keep);
        let candidate_energy = self.energy.energy(None, &candidate);
        let delta = candidate_energy - self.current_energy;
        let accept = candidate_energy.is_finite()
            && (delta <= 0.0
                || self.temp > 0.0 && self.rng.gen::<f64>() < (-delta / self.temp).exp());
        if accept {
            self.current = candidate;
            self.current_energy = candidate_energy;
            self.accepted_hops += 1;
            self.window_accepted += 1;
        }
        let improvement = self.best_energy - self.current_energy;
        if improvement > 0.0 {
            self.best = self.current.clone();
            self.best_energy = self.current_energy;
        }
        if improvement > self.cfg.early_tol * self.best_energy.abs() {
            self.stale_hops = 0;
        } else {
            self.stale_hops += 1;
        }

        self.hop += 1;
        self.window_hops += 1;
        if self.window_hops == ADAPT_WINDOW {
            let ratio = self.window_accepted as f64 / ADAPT_WINDOW as f64;
            if ratio < ACCEPT_LOW {
                self.step_gain *= STEP_SHRINK;
            } else if ratio > ACCEPT_HIGH {
                self.step_gain *= STEP_GROW;
            }
            self.step_gain = self.step_gain.clamp(STEP_MIN, STEP_MAX);
            self.window_accepted = 0;
            self.window_hops = 0;
        }
        let cool = self.cfg.cool.clamp(0.0, 1.0);
        self.temp *= cool;
        self.step *= cool.sqrt();

        let cold = self.temp <= COLD_FRACTION * peak_heat(&self.cfg, &self.energy).0;
        let stalled = cold && self.stale_hops >= self.cfg.patience;
        // A crossing costs far more than a cold hop can win elsewhere: keep looking.
        if self.hop >= self.end_hop || stalled && crossing_pairs(&self.best).is_empty() {
            self.finish();
        }
        self.last_max_move = max_move(&before, &self.current);
    }

    /// End the schedule on the best basin, polished by a longer relaxation.
    fn finish(&mut self) {
        let seed = self.rng.gen();
        let polished = self.relax(
            self.best.clone(),
            SETTLE_BURSTS * self.cfg.relax_steps,
            seed,
            StartPlacement::Keep,
        );
        let polished_energy = self.energy.energy(None, &polished);
        if polished_energy <= self.best_energy {
            self.best = polished;
            self.best_energy = polished_energy;
        }
        self.current = self.best.clone();
        self.current_energy = self.best_energy;
        self.finished = true;
    }

    /// Advance a steered relaxation by one burst and adopt its layout as both
    /// the current and the best basin.
    fn advance_relaxer(&mut self) {
        let Some(relaxer) = &mut self.relaxer else {
            return;
        };
        let frame = relaxer.step(self.cfg.relax_steps.max(1));
        let settled = relaxer.done();
        let before = self.current.clone();
        self.current.vertex_points = frame.vertex_points;
        self.current.edge_points = frame.edge_points;
        self.current.route_points = frame.route_points;
        restore_held(&self.held, &mut self.current, &before);
        self.rebase();
        self.last_max_move = max_move(&before, &self.current);
        if settled {
            self.relaxer = None;
        }
    }

    /// The live relaxation that steering acts on, started from the current
    /// basin with the held vertices held. `None` while there is nothing to move.
    fn steer(&mut self) -> Option<&mut ForceLayoutSession<'a, E, V, H, N>> {
        if self.idle {
            return None;
        }
        if self.relaxer.is_none() {
            let seed = self.rng.gen();
            let cfg = self.relax_config(self.cfg.relax_steps, DRAG_BURSTS, seed);
            let relaxer = self.held_session(self.current.clone(), cfg, StartPlacement::Keep);
            self.relaxer = Some(relaxer);
        }
        self.relaxer.as_mut()
    }

    /// Make the current basin the reference: the best basin restarts from it.
    fn rebase(&mut self) {
        self.current_energy = self.energy.energy(None, &self.current);
        self.best = self.current.clone();
        self.best_energy = self.current_energy;
        self.stale_hops = 0;
    }

    /// FIRE settings of a planar relaxation of `steps` iterations per burst.
    fn relax_config(&self, steps: usize, bursts: usize, seed: u64) -> ForceLayoutConfig {
        let length = self.energy.spring_length.abs();
        ForceLayoutConfig {
            steps,
            epochs: bursts,
            step: self.cfg.fire_step,
            cool: RELAX_COOL,
            max_delta: self.cfg.max_delta * length,
            early_tol: RELAX_TOL * length,
            seed,
            depth_scale: 0.0,
            flattening_end: 0.0,
            initial_repulsion: 1.0,
            repulsion_growth: 0.0,
        }
    }

    /// A force session on `state`, placed by `placement`, whose held vertices
    /// stay where they are in it.
    fn held_session(
        &self,
        state: LayoutState<'a, E, V, H, N>,
        cfg: ForceLayoutConfig,
        placement: StartPlacement,
    ) -> ForceLayoutSession<'a, E, V, H, N> {
        let anchors: Vec<_> = self
            .held
            .iter()
            .filter(|(_, &held)| held)
            .map(|(node, _)| (node, state.vertex_points[node]))
            .collect();
        let mut session = ForceLayoutSession::with_placement(state, self.energy, cfg, placement);
        // The start may be jittered against symmetry, or fitted as a whole;
        // held vertices return to where they were.
        for (node, point) in anchors {
            session
                .hold_at(node, point)
                .expect("held vertices were validated by set_pinned");
        }
        session
    }

    /// Relax `state`, placed by `placement`, onto the floor of its basin with
    /// `iterations` FIRE steps. A basin keeps its size and place: only a start
    /// that has never been relaxed is fitted to the size the energy prefers.
    fn relax(
        &self,
        state: LayoutState<'a, E, V, H, N>,
        iterations: usize,
        seed: u64,
        placement: StartPlacement,
    ) -> LayoutState<'a, E, V, H, N> {
        let template = state.clone();
        let cfg = self.relax_config(iterations, 1, seed);
        let mut session = self.held_session(state, cfg, placement);
        session.run_to_end();
        let mut relaxed = session.into_state();
        // The relaxation is planar: its auxiliary depths carry no information.
        relaxed.vertex_depths = template.vertex_depths.clone();
        relaxed.edge_depths = template.edge_depths.clone();
        restore_held(&self.held, &mut relaxed, &template);
        relaxed
    }

    /// Perturb `state` into a candidate of a neighboring basin.
    fn perturb(&mut self, state: &mut LayoutState<'a, E, V, H, N>) {
        let crossings = crossing_pairs(state);
        let roll = self.rng.gen::<f64>();
        let moved = if !crossings.is_empty() && roll < CROSSING_MOVE {
            let (first, second) = crossings[random_index(&mut self.rng, crossings.len())];
            if roll < ESCAPE_SHARE * CROSSING_MOVE {
                match escape_crossing(state, &self.held, &self.energy, [first, second]) {
                    Some(escaped) => {
                        *state = escaped;
                        true
                    }
                    None => false,
                }
            } else {
                exchange_on_line(state, &mut self.rng, &self.held)
            }
        } else if crossings.is_empty() && roll < LINE_MOVE {
            exchange_on_line(state, &mut self.rng, &self.held)
        } else {
            false
        };
        if !moved {
            let step = self.step * self.step_gain;
            thermal_kick(state, &mut self.rng, &self.held, step);
        }
    }
}

/// The starting temperature and kick size of `cfg` in plane units, capped at
/// [`MAX_TEMPERATURE`] and [`MAX_KICK`] so that thermal noise stays finite.
fn peak_heat(cfg: &BasinHoppingConfig, energy: &SpringChargeEnergy) -> (f64, f64) {
    let length = energy.spring_length.abs();
    (
        capped(cfg.temp, MAX_TEMPERATURE) * length * length,
        capped(cfg.step, MAX_KICK) * length,
    )
}

/// `value` limited to `0..=cap`, reading `NaN` as zero, where `clamp` would
/// keep it.
fn capped(value: f64, cap: f64) -> f64 {
    if value > 0.0 {
        value.min(cap)
    } else {
        0.0
    }
}

/// Put `held` vertices back exactly where `reference` has them: a force
/// session returns them there only up to rounding after placing its start.
fn restore_held<'a, E, V, H, N>(
    held: &NodeVec<bool>,
    state: &mut LayoutState<'a, E, V, H, N>,
    reference: &LayoutState<'a, E, V, H, N>,
) where
    E: HasPointConstraint,
    V: HasPointConstraint,
    N: Topology + Clone,
{
    for (node, &held) in held.iter() {
        if held {
            state.vertex_points[node] = reference.vertex_points[node];
        }
    }
    state.synchronize_grouped_coordinates();
    state.clear_changes();
}

/// A point on a constrained line and its position.
type LineMember = (LayoutPointIndex, Point2<f64>);

/// The vertices `edge` is incident to in the active layout.
fn edge_vertices<'a, E, V, H, N>(
    state: &LayoutState<'a, E, V, H, N>,
    edge: EdgeIndex,
) -> Vec<NodeIndex>
where
    N: Topology + Clone,
{
    let mut vertices: Vec<_> = state
        .edge_route_hedges(edge)
        .into_iter()
        .map(|hedge| state.graph.node_id(hedge))
        .collect();
    vertices.dedup();
    vertices
}

/// Whether a step can move `point` along at least one axis by itself.
fn shiftable(constraints: &PointConstraint, point: LayoutPointIndex) -> bool {
    [constraints.x, constraints.y]
        .into_iter()
        .any(|constraint| match constraint {
            Constraint::Free => true,
            Constraint::Grouped(reference, _) => reference == point,
            Constraint::Fixed => false,
        })
}

/// Active vertices that a perturbation may move.
fn movable_vertices<'a, E, V, H, N>(
    state: &LayoutState<'a, E, V, H, N>,
    held: &NodeVec<bool>,
) -> Vec<NodeIndex>
where
    E: HasPointConstraint,
    V: HasPointConstraint,
    N: Topology + Clone,
{
    state
        .active_nodes()
        .filter(|&node| {
            !held[node]
                && shiftable(
                    state.graph[node].point_constraint(),
                    LayoutPointIndex::Node(node),
                )
        })
        .collect()
}

/// Shift vertex `node` within its constraints, carrying the control points of
/// its edges along: fully where the edge hangs from `node` alone, halfway
/// where it ends elsewhere. Returns whether anything moved.
fn shift_vertex<'a, E, V, H, N>(
    state: &mut LayoutState<'a, E, V, H, N>,
    node: NodeIndex,
    shift: Vector2<f64>,
) -> bool
where
    E: HasPointConstraint,
    V: HasPointConstraint,
    N: Topology + Clone,
{
    let before = state.vertex_points[node];
    if !apply_vertex_shift_with_groups(state, node, shift) {
        return false;
    }
    let moved = state.vertex_points[node] - before;
    let mut edges: Vec<_> = state
        .graph
        .iter_crown(node)
        .filter(|&hedge| state.hedge_is_active(hedge))
        .map(|hedge| state.graph[&hedge])
        .collect();
    edges.sort_unstable();
    edges.dedup();
    for edge in edges {
        let share = if edge_vertices(state, edge) == [node] {
            1.0
        } else {
            0.5
        };
        apply_edge_shift_with_groups(state, edge, moved * share);
    }
    true
}

/// The most promising way out of the crossing of `edges`: every exchange of an
/// endpoint of one edge with an endpoint of the other, every reflection of an
/// endpoint of one edge across the line of the other, and straightening both,
/// ranked by the crossings they leave, then by their unrelaxed energy. `None`
/// when no such move changes anything.
fn escape_crossing<'a, E, V, H, N>(
    state: &LayoutState<'a, E, V, H, N>,
    held: &NodeVec<bool>,
    energy: &SpringChargeEnergy,
    edges: [EdgeIndex; 2],
) -> Option<LayoutState<'a, E, V, H, N>>
where
    E: HasPointConstraint,
    V: HasPointConstraint,
    N: Topology + Clone,
{
    let movable = movable_vertices(state, held);
    let vertices = edges.map(|edge| edge_vertices(state, edge));
    // Movable endpoints of edge `side` that the other edge does not share.
    let own = |side: usize| -> Vec<NodeIndex> {
        vertices[side]
            .iter()
            .copied()
            .filter(|node| !vertices[1 - side].contains(node) && movable.contains(node))
            .collect()
    };
    let mut candidates = Vec::new();
    for &u in &own(0) {
        for &v in &own(1) {
            let mut candidate = state.clone();
            let shift = state.vertex_points[v] - state.vertex_points[u];
            let moved_u = shift_vertex(&mut candidate, u, shift);
            let moved_v = shift_vertex(&mut candidate, v, -shift);
            if moved_u || moved_v {
                candidates.push(candidate);
            }
        }
    }
    for side in 0..2 {
        let Some((a, b)) = edge_span(state, edges[1 - side]) else {
            continue;
        };
        for node in own(side) {
            let p = state.vertex_points[node];
            let axis = b - a;
            let foot = a + axis * ((p - a).dot(axis) / axis.magnitude2());
            let mut candidate = state.clone();
            if shift_vertex(&mut candidate, node, (foot - p) * 2.0) {
                candidates.push(candidate);
            }
        }
    }
    let mut candidate = state.clone();
    if straighten_edges(&mut candidate, edges) {
        candidates.push(candidate);
    }
    candidates
        .into_iter()
        .map(|candidate| {
            let crossings = crossing_pairs(&candidate).len();
            (crossings, energy.energy(None, &candidate), candidate)
        })
        .min_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)))
        .map(|(_, _, candidate)| candidate)
}

/// The straight line `edge` spans: between its two vertices, or from its
/// vertex to the tip of a dangling edge. `None` for self-loops and for edges
/// collapsed to a point.
fn edge_span<'a, E, V, H, N>(
    state: &LayoutState<'a, E, V, H, N>,
    edge: EdgeIndex,
) -> Option<(Point2<f64>, Point2<f64>)>
where
    N: Topology + Clone,
{
    let (a, b) = match state.edge_route_hedges(edge)[..] {
        [source, sink] => (
            state.vertex_points[state.graph.node_id(source)],
            state.vertex_points[state.graph.node_id(sink)],
        ),
        [hedge] => (
            state.vertex_points[state.graph.node_id(hedge)],
            state.edge_points[edge],
        ),
        _ => return None,
    };
    ((b - a).magnitude2() > f64::MIN_POSITIVE).then_some((a, b))
}

/// Move the control points of `edges` to the middle of their two vertices,
/// pulling a bent edge back across whatever it wraps around.
fn straighten_edges<'a, E, V, H, N>(
    state: &mut LayoutState<'a, E, V, H, N>,
    edges: [EdgeIndex; 2],
) -> bool
where
    E: HasPointConstraint,
    V: HasPointConstraint,
    N: Topology + Clone,
{
    let mut moved = false;
    for edge in edges {
        if let [a, b] = edge_vertices(state, edge)[..] {
            let (a, b) = (state.vertex_points[a], state.vertex_points[b]);
            let middle = a + (b - a) * 0.5;
            moved |= apply_edge_shift_with_groups(state, edge, middle - state.edge_points[edge]);
        }
    }
    moved
}

/// Exchange the free coordinates of two points on a common constrained line,
/// such as two vertices sharing a fixed height. Group references and held
/// vertices stay.
fn exchange_on_line<'a, E, V, H, N>(
    state: &mut LayoutState<'a, E, V, H, N>,
    rng: &mut impl Rng,
    held: &NodeVec<bool>,
) -> bool
where
    E: HasPointConstraint,
    V: HasPointConstraint,
    N: Topology + Clone,
{
    let points: Vec<_> = state
        .active_nodes()
        .filter(|&node| !held[node])
        .map(|node| {
            (
                LayoutPointIndex::Node(node),
                *state.graph[node].point_constraint(),
                state.vertex_points[node],
            )
        })
        .chain(state.active_edges().map(|edge| {
            (
                LayoutPointIndex::Edge(edge),
                *state.graph[edge].point_constraint(),
                state.edge_points[edge],
            )
        }))
        .collect();
    let references: Vec<_> = points
        .iter()
        .flat_map(|(_, constraints, _)| [constraints.x, constraints.y])
        .filter_map(|constraint| match constraint {
            Constraint::Grouped(reference, _) => Some(reference),
            _ => None,
        })
        .collect();
    // Lines along x (fixed y) and along y (fixed x), as (axis, members).
    let mut lines: Vec<(usize, Vec<LineMember>)> = Vec::new();
    for axis in 0..2 {
        let mut members: Vec<_> = points
            .iter()
            .filter(|(point, constraints, position)| {
                let (free, fixed) = if axis == 0 {
                    (constraints.x, constraints.y)
                } else {
                    (constraints.y, constraints.x)
                };
                matches!(free, Constraint::Free)
                    && !matches!(fixed, Constraint::Free)
                    && !references.contains(point)
                    && position.x.is_finite()
                    && position.y.is_finite()
            })
            .map(|&(point, _, position)| (point, position))
            .collect();
        members.sort_by(|a, b| a.1[1 - axis].total_cmp(&b.1[1 - axis]));
        for line in members.chunk_by(|a, b| (a.1[1 - axis] - b.1[1 - axis]).abs() <= LINE_TOL) {
            if line.len() >= 2 {
                lines.push((axis, line.to_vec()));
            }
        }
    }
    if lines.is_empty() {
        return false;
    }
    let (axis, line) = &lines[random_index(rng, lines.len())];
    let first = random_index(rng, line.len());
    let mut second = random_index(rng, line.len() - 1);
    if second >= first {
        second += 1;
    }
    let (a, pa) = line[first];
    let (b, pb) = line[second];
    let mut shift = Vector2::new(0.0, 0.0);
    shift[*axis] = pb[*axis] - pa[*axis];
    if shift[*axis] == 0.0 {
        return false;
    }
    let mut moved = false;
    for (point, shift) in [(a, shift), (b, -shift)] {
        moved |= match point {
            LayoutPointIndex::Node(node) => apply_vertex_shift_with_groups(state, node, shift),
            LayoutPointIndex::Edge(edge) => apply_edge_shift_with_groups(state, edge, shift),
        };
    }
    moved
}

/// Kick a few random vertices, or one edge control point, by up to `step`
/// along each axis.
fn thermal_kick<'a, E, V, H, N>(
    state: &mut LayoutState<'a, E, V, H, N>,
    rng: &mut impl Rng,
    held: &NodeVec<bool>,
    step: f64,
) -> bool
where
    E: HasPointConstraint,
    V: HasPointConstraint,
    N: Topology + Clone,
{
    let vertices = movable_vertices(state, held);
    let edges: Vec<_> = state
        .active_edges()
        .filter(|&edge| {
            shiftable(
                state.graph[edge].point_constraint(),
                LayoutPointIndex::Edge(edge),
            )
        })
        .collect();
    if !vertices.is_empty() && (edges.is_empty() || rng.gen_bool(0.75)) {
        let count = 1 + random_index(rng, (vertices.len() / KICK_SHARE).max(1));
        let mut moved = false;
        for _ in 0..count {
            let node = vertices[random_index(rng, vertices.len())];
            let shift = kick(rng, step);
            moved |= shift_vertex(state, node, shift);
        }
        moved
    } else if !edges.is_empty() {
        let edge = edges[random_index(rng, edges.len())];
        let shift = kick(rng, step);
        apply_edge_shift_with_groups(state, edge, shift)
    } else {
        false
    }
}

/// Longest distance any active point moved between two layouts of a graph.
fn max_move<'a, E, V, H, N>(
    before: &LayoutState<'a, E, V, H, N>,
    after: &LayoutState<'a, E, V, H, N>,
) -> f64
where
    N: Topology + Clone,
{
    after
        .active_nodes()
        .map(|node| after.vertex_points[node].distance(before.vertex_points[node]))
        .chain(
            after
                .active_edges()
                .map(|edge| after.edge_points[edge].distance(before.edge_points[edge])),
        )
        .chain(after.route_points.iter().flat_map(|(hedge, points)| {
            points
                .iter()
                .zip(&before.route_points[hedge])
                .map(|(a, b)| a.distance(*b))
        }))
        .fold(0.0, f64::max)
}

/// A random shift of up to `step` along each axis.
fn kick(rng: &mut impl Rng, step: f64) -> Vector2<f64> {
    let mut sample = || (2.0 * rng.gen::<f64>() - 1.0) * step;
    Vector2::new(sample(), sample())
}

#[cfg(test)]
mod tests {
    use std::time::Instant;

    use rand::rngs::SmallRng;

    use super::*;
    use crate::half_edge::builder::HedgeGraphBuilder;
    use crate::half_edge::involution::HedgePair;
    use crate::half_edge::layout::spring::{ParamTuning, PinnedLayoutNeighbor, ShiftDirection};
    use crate::half_edge::layout::test::PendingIdentification;
    use crate::half_edge::nodestore::NodeForest;
    use crate::half_edge::{HedgeGraph, NoData};

    type Graph = HedgeGraph<PointConstraint, PointConstraint>;
    type State<'a> = LayoutState<'a, PointConstraint, PointConstraint, NoData, NodeForest>;

    /// A ladder with `rungs` rungs (two give the double box), whose vertices
    /// take `constraints` by index: the top row first, then the bottom row.
    fn ladder(rungs: usize, constraints: impl Fn(usize) -> PointConstraint) -> Graph {
        let mut builder = HedgeGraphBuilder::new();
        let nodes: Vec<_> = (0..2 * (rungs + 1))
            .map(|i| builder.add_node(constraints(i)))
            .collect();
        let (top, bottom) = nodes.split_at(rungs + 1);
        for row in [top, bottom] {
            for pair in row.windows(2) {
                builder.add_edge(pair[0], pair[1], PointConstraint::default(), false);
            }
        }
        for (&a, &b) in top.iter().zip(bottom) {
            builder.add_edge(a, b, PointConstraint::default(), false);
        }
        builder.build()
    }

    fn crossing_energy(graph: &Graph) -> SpringChargeEnergy {
        SpringChargeEnergy::from_graph(
            graph.n_live(),
            4.0,
            4.0,
            ParamTuning {
                crossing_penalty: 2.0,
                ..ParamTuning::default()
            },
        )
    }

    /// The ladder drawn with its bottom row reversed, so that its rungs cross;
    /// edge points sit just off the straight midpoints.
    fn twisted<'a>(graph: &'a Graph, energy: &SpringChargeEnergy) -> State<'a> {
        let rungs = graph.n_live() / 2 - 1;
        let length = energy.spring_length;
        let vertices: NodeVec<_> = (0..graph.n_live())
            .map(|i| {
                let (column, row) = if i <= rungs {
                    (i, 1.0)
                } else {
                    (2 * rungs + 1 - i, 0.0)
                };
                Point2::new(column as f64 * length, row * length)
            })
            .collect();
        let edges: EdgeVec<_> = (0..graph.n_edges())
            .map(|i| {
                let hedges = &graph[&EdgeIndex(i)].1;
                let [a, b] = match *hedges {
                    HedgePair::Paired { source, sink } => {
                        [source, sink].map(|hedge| vertices[graph.node_id(hedge)])
                    }
                    _ => unreachable!("ladders have no external edges"),
                };
                Point2::new(
                    0.5 * (a.x + b.x) + 0.03 * (i + 1) as f64 * length,
                    0.5 * (a.y + b.y) + 0.02 * length,
                )
            })
            .collect();
        graph.new_layout_state(vertices, edges, 0.5, 0.0, false)
    }

    fn total_energy(energy: &SpringChargeEnergy, state: &State<'_>) -> f64 {
        energy.energy(None, state)
    }

    /// Plain annealing with the GammaLoop drawing defaults: 100 proposals in
    /// each of 30 epochs.
    fn plain_anneal<'a>(state: State<'a>, energy: &SpringChargeEnergy, seed: u64) -> State<'a> {
        let length = energy.spring_length;
        let mut schedule = GeoSchedule::new(100, 30, 0.85, 0.15, 0.7, 1e-6);
        let cfg = SAConfig {
            seed,
            temp: 0.3 * length * length,
            step: 0.81 * length,
        };
        anneal::<_, _, _, _, SmallRng>(state, cfg, &PinnedLayoutNeighbor, energy, &mut schedule).0
    }

    /// Twisted ladders cross; basin hopping removes every crossing and ends
    /// strictly below plain annealing, from fewer, though costlier, moves.
    #[test]
    fn basin_hopping_untangles_twisted_ladders_below_plain_annealing() {
        for rungs in [1, 2, 3] {
            let graph = ladder(rungs, |_| PointConstraint::default());
            let energy = crossing_energy(&graph);
            let start = twisted(&graph, &energy);
            assert!(
                !crossing_pairs(&start).is_empty(),
                "the start must be tangled"
            );
            for seed in 1..=4 {
                let clock = Instant::now();
                let annealed = plain_anneal(start.clone(), &energy, seed);
                let anneal_time = clock.elapsed();

                let cfg = BasinHoppingConfig {
                    seed,
                    ..BasinHoppingConfig::default()
                };
                let clock = Instant::now();
                let mut session = BasinHoppingSession::new(start.clone(), energy, cfg);
                session.run_to_end();
                let hops = session.snapshot().hop;
                let hopped = session.into_state();
                let hop_time = clock.elapsed();

                let (annealed_energy, hopped_energy) = (
                    total_energy(&energy, &annealed),
                    total_energy(&energy, &hopped),
                );
                println!(
                    "rungs {rungs} seed {seed}: anneal E={annealed_energy:.4} crossings={} \
                     (3000 proposals, {anneal_time:?}); basin hopping E={hopped_energy:.4} \
                     crossings={} ({hops} hops, {hop_time:?})",
                    crossing_pairs(&annealed).len(),
                    crossing_pairs(&hopped).len(),
                );
                assert_eq!(crossing_pairs(&hopped).len(), 0);
                assert!(hopped_energy < annealed_energy);
                assert!(hops <= cfg.hops);
            }
        }
    }

    /// Hops only ever improve the best basin, which every frame reports, and
    /// the finished session draws it.
    #[test]
    fn streamed_frames_track_the_best_basin() {
        let graph = ladder(2, |_| PointConstraint::default());
        let energy = crossing_energy(&graph);
        let mut session = BasinHoppingSession::new(
            twisted(&graph, &energy),
            energy,
            BasinHoppingConfig::default(),
        );
        let mut best = session.snapshot().best_energy;
        let mut hop = 0;
        while !session.done() {
            let frame = session.step(1);
            assert!(frame.best_energy <= best);
            assert!(frame.energy >= frame.best_energy || frame.done);
            assert_eq!(frame.hop, hop + 1);
            best = frame.best_energy;
            hop = frame.hop;
        }
        let last = session.snapshot();
        assert!(last.done && last.accepted_hops > 0 && last.accepted_hops <= last.hop);
        assert_eq!(last.energy, last.best_energy);
        assert_eq!(
            session.step(5).hop,
            last.hop,
            "a finished session stays put"
        );
        let points = last.vertex_points.clone();
        assert_eq!(session.into_state().vertex_points, points);
    }

    /// Equal seeds give equal runs.
    #[test]
    fn runs_are_reproducible_by_seed() {
        let graph = ladder(2, |_| PointConstraint::default());
        let energy = crossing_energy(&graph);
        let run = |seed| {
            let mut state = twisted(&graph, &energy);
            basin_hopping_layout(
                &mut state,
                &energy,
                BasinHoppingConfig {
                    seed,
                    hops: 12,
                    ..BasinHoppingConfig::default()
                },
            );
            (state.vertex_points, state.edge_points)
        };
        assert_eq!(run(4), run(4));
        assert_ne!(run(4), run(5));
    }

    /// Fixed axes never move, grouped axes keep their group together, and the
    /// constrained line still lets its members trade places.
    #[test]
    fn fixed_and_grouped_constraints_hold() {
        let baseline = LayoutPointIndex::Node(NodeIndex(3));
        let graph = ladder(2, |i| match i {
            0 => PointConstraint {
                x: Constraint::Fixed,
                y: Constraint::Fixed,
            },
            2 => PointConstraint {
                x: Constraint::Fixed,
                y: Constraint::Free,
            },
            3 => PointConstraint {
                x: Constraint::Free,
                y: Constraint::Fixed,
            },
            4 | 5 => PointConstraint {
                x: Constraint::Free,
                y: Constraint::Grouped(baseline, ShiftDirection::Any),
            },
            _ => PointConstraint::default(),
        });
        let energy = crossing_energy(&graph);
        let start = twisted(&graph, &energy);
        let mut session =
            BasinHoppingSession::new(start.clone(), energy, BasinHoppingConfig::default());
        session.run_to_end();
        let end = session.into_state();
        assert_eq!(
            end.vertex_points[NodeIndex(0)],
            start.vertex_points[NodeIndex(0)]
        );
        assert_eq!(
            end.vertex_points[NodeIndex(2)].x,
            start.vertex_points[NodeIndex(2)].x
        );
        let y = start.vertex_points[NodeIndex(3)].y;
        for node in [3, 4, 5] {
            assert_eq!(end.vertex_points[NodeIndex(node)].y, y);
        }
        assert_eq!(crossing_pairs(&end).len(), 0);
    }

    /// Held vertices stay through hops, drags and the final polish; pins of
    /// grouped or unknown vertices are refused.
    #[test]
    fn pins_hold_through_hops_and_drags() {
        let reference = LayoutPointIndex::Node(NodeIndex(0));
        let graph = ladder(2, |i| match i {
            1 => PointConstraint {
                x: Constraint::Grouped(reference, ShiftDirection::Any),
                y: Constraint::Free,
            },
            _ => PointConstraint::default(),
        });
        let energy = crossing_energy(&graph);
        let mut session = BasinHoppingSession::new(
            twisted(&graph, &energy),
            energy,
            BasinHoppingConfig::default(),
        );
        assert_eq!(
            session.set_pinned(NodeIndex(1), true),
            Err(ForcePinError::Grouped(1))
        );
        assert_eq!(
            session.set_pinned(NodeIndex(9), true),
            Err(ForcePinError::OutOfBounds(9))
        );

        let held = NodeIndex(4);
        let target = Point2::new(-1.0, 3.0);
        session.hold_at(held, target).unwrap();
        assert!(session.is_pinned(held));
        let held_point = session.snapshot().vertex_points[held];
        assert!((held_point - target).magnitude() < 1e-12);
        session.step(10);
        assert_eq!(session.snapshot().vertex_points[held], held_point);
        session.set_drag_node(NodeIndex(5), Point2::new(4.0, -2.0));
        session.step(3);
        assert_eq!(session.snapshot().vertex_points[held], held_point);
        session.run_to_end();
        assert!(session.done());
        let end = session.snapshot();
        assert_eq!(end.vertex_points[held], held_point);

        session.clear_pins();
        assert!(!session.is_pinned(held));
        session.set_pinned(held, true).unwrap();
        session.set_pinned(held, false).unwrap();
        assert!(!session.is_pinned(held));
    }

    /// A drag pauses the hops, follows the pointer without random jumps, makes
    /// the dragged layout the best basin, and running to the end lets go.
    #[test]
    fn drags_relax_smoothly_and_run_to_end_lets_go() {
        let graph = ladder(2, |_| PointConstraint::default());
        let energy = crossing_energy(&graph);
        let cfg = BasinHoppingConfig {
            hops: 20,
            ..BasinHoppingConfig::default()
        };
        let mut session = BasinHoppingSession::new(twisted(&graph, &energy), energy, cfg);
        session.step(4);
        let hop = session.snapshot().hop;

        let node = NodeIndex(2);
        let target = Point2::new(6.0, -1.0);
        session.set_drag_node(node, target);
        assert!(!session.done());
        let mut previous = session.snapshot();
        for _ in 0..12 {
            let frame = session.step(1);
            assert_eq!(frame.hop, hop, "hops pause while dragging");
            assert_eq!(frame.energy, frame.best_energy);
            // Moves stay within the FIRE clamp of a burst: nothing teleports.
            let limit = cfg.relax_steps as f64 * cfg.max_delta * energy.spring_length + 1e-9;
            assert!(frame.max_move <= limit);
            previous = frame;
        }
        assert_eq!(previous.vertex_points[node], target);

        session.set_drag_edge(EdgeIndex(0), Point2::new(0.0, 5.0));
        session.step(2);
        session.set_drag_seam_pair([EdgeIndex(0), EdgeIndex(1)], [1.0, -1.0]);
        session.step(2);
        session.set_drag_node(node, target);
        session.run_to_end();
        assert!(session.done());
        let finished = session.snapshot().hop;
        assert!(finished <= cfg.hops);

        // A drag after the end relaxes without hopping again, and the settled
        // layout after the release is the result.
        let pointer = Point2::new(-5.0, 5.0);
        session.set_drag_node(node, pointer);
        assert_eq!(session.step(12).vertex_points[node], pointer);
        session.clear_drag();
        while !session.done() {
            assert_eq!(session.step(1).hop, finished);
        }
        let settled = session.snapshot();
        assert_eq!(settled.energy, settled.best_energy);
        assert_eq!(session.into_state().vertex_points, settled.vertex_points);
    }

    /// Reheating resumes a cooled share of the schedule from the best basin.
    #[test]
    fn reheat_resumes_a_finished_schedule() {
        let graph = ladder(1, |_| PointConstraint::default());
        let energy = crossing_energy(&graph);
        let cfg = BasinHoppingConfig {
            hops: 10,
            ..BasinHoppingConfig::default()
        };
        let mut session = BasinHoppingSession::new(twisted(&graph, &energy), energy, cfg);
        session.run_to_end();
        let before = session.snapshot();
        session.reheat(0.5);
        assert!(!session.done());
        let frame = session.step(1);
        assert_eq!(frame.hop, before.hop + 1);
        assert!(frame.best_energy <= before.best_energy);
        session.run_to_end();
        let after = session.snapshot();
        assert!(after.done && after.hop <= before.hop + 5);
        assert!(after.best_energy <= before.best_energy);
    }

    /// Without hops in the budget there is nothing to resume: a reheat leaves
    /// the session finished where it is.
    #[test]
    fn reheat_keeps_a_zero_hop_budget() {
        let graph = ladder(1, |_| PointConstraint::default());
        let energy = crossing_energy(&graph);
        let cfg = BasinHoppingConfig {
            hops: 0,
            ..BasinHoppingConfig::default()
        };
        let state = twisted(&graph, &energy);
        let mut session = BasinHoppingSession::new(state.clone(), energy, cfg);
        assert!(session.done());
        session.reheat(0.0);
        assert!(session.done());
        let frame = session.step(5);
        assert_eq!(frame.hop, 0);
        assert_eq!(frame.vertex_points, state.vertex_points);
    }

    /// Drags of unknown points or toward non-finite targets are ignored: they
    /// neither start a relaxation nor reopen a finished session.
    #[test]
    fn invalid_drags_leave_a_finished_session_alone() {
        let graph = ladder(1, |_| PointConstraint::default());
        let energy = crossing_energy(&graph);
        let cfg = BasinHoppingConfig {
            hops: 4,
            ..BasinHoppingConfig::default()
        };
        let mut session = BasinHoppingSession::new(twisted(&graph, &energy), energy, cfg);
        session.run_to_end();
        let finished = session.snapshot();
        session.set_drag_node(NodeIndex(1), Point2::new(f64::NAN, 0.0));
        session.set_drag_node(NodeIndex(9), Point2::new(1.0, 0.0));
        session.set_drag_edge(EdgeIndex(0), Point2::new(0.0, f64::INFINITY));
        session.set_drag_edge(EdgeIndex(9), Point2::new(1.0, 0.0));
        session.set_drag_seam_pair([EdgeIndex(0), EdgeIndex(1)], [f64::NAN, 0.0]);
        session.set_drag_seam_pair([EdgeIndex(0), EdgeIndex(9)], [1.0, 0.0]);
        assert!(session.done() && session.relaxer.is_none());
        assert_eq!(session.step(3).vertex_points, finished.vertex_points);
    }

    /// Thermal noise stays finite however hot or wide the schedule asks for.
    #[test]
    fn extreme_temperatures_and_kicks_stay_finite() {
        let graph = ladder(2, |_| PointConstraint::default());
        let energy = crossing_energy(&graph);
        for (temp, step) in [(1e308, 0.6), (0.5, 1e308), (f64::NAN, f64::NAN)] {
            let cfg = BasinHoppingConfig {
                hops: 6,
                temp,
                step,
                ..BasinHoppingConfig::default()
            };
            let mut session = BasinHoppingSession::new(twisted(&graph, &energy), energy, cfg);
            session.run_to_end();
            let frame = session.snapshot();
            assert!(
                (frame.vertex_points.iter().map(|(_, point)| point))
                    .chain(frame.edge_points.iter().map(|(_, point)| point))
                    .all(|point| point.x.is_finite() && point.y.is_finite()),
                "temp {temp}, step {step}"
            );
            assert!(frame.energy.is_finite());
        }
    }

    /// A warm session shows its state unchanged first, relaxes it on the plane
    /// within the movement clamp, and then resumes its share of the hops.
    #[test]
    fn warm_sessions_continue_exactly_from_their_state() {
        let graph = ladder(2, |_| PointConstraint::default());
        let energy = crossing_energy(&graph);
        let cfg = BasinHoppingConfig {
            hops: 20,
            seed: 5,
            ..BasinHoppingConfig::default()
        };
        let state = twisted(&graph, &energy);
        let mut session = BasinHoppingSession::warm(state.clone(), energy, cfg, 0.55);
        let first = session.snapshot();
        assert_eq!(first.vertex_points, state.vertex_points);
        assert_eq!(first.edge_points, state.edge_points);
        assert!(!first.done && session.relaxer.is_some());
        let limit = cfg.relax_steps as f64 * cfg.max_delta * energy.spring_length + 1e-9;
        let frame = session.step(1);
        assert_eq!(frame.hop, 0, "the start relaxes before any hop");
        assert!(frame.max_move <= limit, "{}", frame.max_move);
        session.run_to_end();
        let last = session.snapshot();
        assert!(last.done && last.hop <= 9, "{}", last.hop);

        let finished = BasinHoppingConfig { hops: 0, ..cfg };
        let session = BasinHoppingSession::warm(state.clone(), energy, finished, 0.55);
        assert!(session.done());
        assert_eq!(session.into_state().vertex_points, state.vertex_points);
    }

    /// Nodes absorbed by pending identifications keep their points, and the
    /// live nodes move exactly as in the compacted graph.
    #[test]
    fn basin_hopping_skips_nodes_absorbed_by_pending_identifications() {
        let fixture = PendingIdentification::new();
        let energy = SpringChargeEnergy::from_graph(
            fixture.graph.n_live(),
            4.0,
            4.0,
            ParamTuning {
                crossing_penalty: 2.0,
                ..ParamTuning::default()
            },
        );
        let cfg = BasinHoppingConfig {
            hops: 12,
            seed: 3,
            ..BasinHoppingConfig::default()
        };
        let [pending, compacted] = fixture.states().map(|mut state| {
            basin_hopping_layout(&mut state, &energy, cfg);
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
        assert_eq!(pending.vertex_depths, initial.vertex_depths);
        assert_eq!(pending.edge_points, compacted.edge_points);
    }
}
