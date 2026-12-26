//! Topology-preserving ImPrEd relaxation of an explicitly embedded carrier.
//!
//! Physical nodes, edge anchors and route samples use one coordinate space. The
//! movement solver preserves native affine constraints jointly with old-state
//! separators. Refinement changes drawing samples only, never graph incidence.

pub mod movement;

use cgmath::{InnerSpace, Vector2, Zero};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

use movement::{AxisConstraint, Halfplane, MovementDofs, PointRecord};

#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
pub struct ImpredConfig {
    /// Nominal duration of the cooling schedule, in reference steps.
    pub steps: usize,
    /// Maximum integration stride after the initial fine-step settling phase.
    pub step_scale: usize,
    pub target: f64,
    pub repulsion: f64,
    pub attraction: f64,
    pub parallel_attraction_balance: f64,
    pub pull: f64,
    pub pull_balance: f64,
    pub external_max_points: usize,
    pub split_length_ratio: f64,
    pub contract_chord_ratio: f64,
    pub edge_clearance: f64,
    pub node_edge_strength: f64,
    /// Multiplier on the mutual repulsion between edge points (interior route
    /// samples and external anchors). It shapes the curvature between
    /// parallel edges and the angular spread of edges around a vertex,
    /// independently of vertex spacing and edge clearance.
    #[serde(default = "ImpredConfig::default_edge_repulsion")]
    pub edge_repulsion: f64,
    /// Lay out measured labels as tethered points beside their carriers. Off
    /// by default; label-aware rendering opts in.
    #[serde(default = "ImpredConfig::default_labels")]
    pub labels: bool,
    /// Cooling progress to resume from, in `[0, 1)`: a warm pass refines an
    /// already relaxed layout without reheating it.
    #[serde(default)]
    pub warm_start: f64,
    /// Rotate the drawing to its external-pull optimum at every refinement
    /// checkpoint. Overdamped forces turn a whole drawing only very slowly.
    pub level: bool,
    /// Relative preferred length multiplier for external (dangling) routes.
    #[serde(default = "ImpredConfig::default_external_length")]
    pub external_length: f64,
    /// Optional iteration cadence for `solve_with_progress` snapshots (`None` keeps the
    /// default 100-epoch cooling snapshot cadence; `Some(k)` emits frame 0 and every `k`
    /// solver iterations without changing solver forces or step sizes).
    #[serde(default)]
    pub progress_every: Option<usize>,
    /// Damp overshoot: a point coordinate whose force changes sign between
    /// iterations halves its step gain, which recovers while the sign holds.
    /// Without it stiff modes swing between opposite cap bounds instead of
    /// settling.
    #[serde(default = "ImpredConfig::default_reversal_damping")]
    pub reversal_damping: bool,
}

impl Default for ImpredConfig {
    fn default() -> Self {
        Self {
            steps: 500,
            step_scale: 2,
            target: 2.4,
            repulsion: 2.5,
            attraction: 2.5,
            parallel_attraction_balance: 1.0,
            pull: 0.45,
            pull_balance: 1.0,
            external_max_points: 2,
            split_length_ratio: 1.5,
            contract_chord_ratio: 1.25,
            edge_clearance: 0.4,
            node_edge_strength: 4.0,
            edge_repulsion: Self::default_edge_repulsion(),
            labels: Self::default_labels(),
            warm_start: 0.0,
            level: true,
            external_length: Self::default_external_length(),
            progress_every: None,
            reversal_damping: Self::default_reversal_damping(),
        }
    }
}

impl ImpredConfig {
    fn default_labels() -> bool {
        false
    }

    fn default_reversal_damping() -> bool {
        true
    }

    fn default_external_length() -> f64 {
        1.0
    }

    /// Edge-point repulsion multiplier that keeps the reference forces.
    #[must_use]
    pub fn default_edge_repulsion() -> f64 {
        1.0
    }

    /// Check force, cooling, and refinement parameters before starting a layout.
    pub fn validate(self) -> Result<(), String> {
        if self.step_scale == 0 {
            return Err("ImPrEd step scale must be positive".into());
        }
        for value in [
            self.repulsion,
            self.attraction,
            self.parallel_attraction_balance,
            self.pull,
            self.pull_balance,
            self.node_edge_strength,
            self.edge_repulsion,
        ] {
            if !value.is_finite() || value < 0.0 {
                return Err("ImPrEd force multipliers must be finite and nonnegative".into());
            }
        }
        if !self.target.is_finite()
            || self.target <= 0.0
            || !self.edge_clearance.is_finite()
            || self.edge_clearance <= 0.0
            || !self.external_length.is_finite()
            || self.external_length <= 0.0
        {
            return Err(
                "ImPrEd spacing, edge clearance, and external length must be finite and positive"
                    .into(),
            );
        }
        if !self.split_length_ratio.is_finite()
            || !self.contract_chord_ratio.is_finite()
            || self.contract_chord_ratio <= 0.0
            || self.contract_chord_ratio >= self.split_length_ratio
        {
            return Err("ImPrEd refinement requires 0 < contraction < subdivision".into());
        }
        if !(0.0..1.0).contains(&self.warm_start) {
            return Err("ImPrEd warm start must lie in [0, 1)".into());
        }
        if self.external_max_points > 3 {
            return Err("External routes support at most three intermediate points".into());
        }
        Ok(())
    }

    fn integration_stride(self, epoch: usize) -> usize {
        // Large early forces repeatedly hit the movement constraints. Settle
        // with the reference step first, then advance the same cooling schedule
        // faster. Land on every original refinement checkpoint and the final
        // temperature instead of skipping route changes or truncating cooling.
        // Checkpoints run after their update, so that update also stays fine.
        let scale = if epoch < self.steps.div_ceil(5) || epoch.is_multiple_of(25) {
            1
        } else {
            self.step_scale
        };
        scale
            .min(25 - epoch % 25)
            .min(self.steps.saturating_sub(epoch).saturating_sub(1).max(1))
    }

    /// Cooling progress at `epoch`, from `warm_start` to one at the last step.
    fn progress(self, epoch: usize) -> f64 {
        self.warm_start
            + (1.0 - self.warm_start) * epoch as f64 / self.steps.saturating_sub(1).max(1) as f64
    }

    /// The displacement cap of one integration advancing `stride` steps.
    ///
    /// The proposal advances the full stride, but the separating planes come
    /// from one geometry sample. Grow the cap only sublinearly until the next
    /// sample updates those planes.
    fn displacement_cap(self, progress: f64, stride: usize) -> f64 {
        self.target * (0.10 * (1.0 - progress) + 0.002) * (stride as f64).sqrt()
    }
}

/// Per-coordinate overshoot brake shared by the batch and live solvers.
///
/// Overdamped steps are proportional to the force. Where a mode is stiffer
/// than the step allows, each step overshoots the force balance and the next
/// force points back, so the cap alone leaves a point swinging between
/// opposite cap bounds. A coordinate whose force changes sign halves its step
/// gain; the gain recovers geometrically while the sign holds.
///
/// Successive forces, not projected steps, witness the overshoot: grouped
/// coordinates and active separators can move a point against its own force
/// without any oscillation. Each axis keeps its own gain, like the movement
/// constraints, so a swing along a free axis is caught even while a strong
/// force along a grouped axis keeps its sign.
#[derive(Clone, Debug, Default)]
struct ReversalBrake {
    gains: Vec<[f64; 2]>,
    forces: Vec<[f64; 2]>,
}

impl ReversalBrake {
    const SHRINK: f64 = 0.5;
    const GROWTH: f64 = 1.1;
    const FLOOR: f64 = 1.0 / 64.0;

    fn new(count: usize) -> Self {
        Self {
            gains: vec![[1.0; 2]; count],
            forces: vec![[0.0; 2]; count],
        }
    }

    /// Forget all motion history, as after a reheat.
    fn reset(&mut self) {
        *self = Self::new(self.gains.len());
    }

    /// Follow refinement: drop removed points in removal order, then give
    /// appended points a fresh history.
    fn refine(&mut self, removed: &[usize], count: usize) {
        for &point in removed {
            self.gains.remove(point);
            self.forces.remove(point);
        }
        self.gains.resize(count, [1.0; 2]);
        self.forces.resize(count, [0.0; 2]);
    }

    /// Scale each displacement proposed along its point's force by the
    /// adapted gains of its coordinates.
    fn damp(&mut self, proposal: &mut [[f64; 2]]) {
        for ((delta, gains), forces) in proposal
            .iter_mut()
            .zip(&mut self.gains)
            .zip(&mut self.forces)
        {
            for ((value, gain), force) in delta.iter_mut().zip(gains).zip(forces) {
                *gain = if *value * *force < 0.0 {
                    (*gain * Self::SHRINK).max(Self::FLOOR)
                } else {
                    (*gain * Self::GROWTH).min(1.0)
                };
                *force = *value;
                *value *= *gain;
            }
        }
    }
}

/// External momentum flow. Mixed flow uses horizontal pull; a single flow uses
/// radial pull from the centroid of the physical interaction nodes.
#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq, Eq)]
pub enum ExternalFlow {
    Incoming,
    Outgoing,
}

impl ExternalFlow {
    /// Signed mixed-flow pull: incoming tips go left, outgoing tips right.
    fn horizontal(self, pull: f64) -> f64 {
        match self {
            Self::Incoming => -pull,
            Self::Outgoing => pull,
        }
    }
}

/// A measured label box beside an internal carrier. ImPrEd moves it as a free
/// point tethered to its edge's anchor. It never joins routes or the crossing
/// certificate, so it may cross its own carrier to change sides.
#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq)]
pub struct EdgeLabel {
    /// Half-width and half-height of the label box.
    pub extents: [f64; 2],
    /// Box center; seeded beside the carrier when absent.
    #[serde(default)]
    pub center: Option<[f64; 2]>,
    /// Hold a drawn label where it was placed: at its arc fraction and signed
    /// normal offset on its own carrier, without sliding or changing sides.
    #[serde(default)]
    pub pinned: bool,
    /// The pinned placement, `[arc fraction, normal offset]`, taken from
    /// `center` when solving starts.
    #[serde(default)]
    pub pin: Option<[f64; 2]>,
}

/// Fractions of the spacing: the clear gap between a carrier and its label's
/// tether rest, and the contact distance a label keeps from other geometry.
const LABEL_GAP: f64 = 0.25;
const LABEL_CONTACT: f64 = 0.1;
/// Label tethers and contacts relative to the edge attraction and repulsion.
const LABEL_STIFFNESS: f64 = 3.0;

/// A label's position relative to its own carrier polyline.
struct LabelFrame {
    foot: Vector2<f64>,
    tangent: Vector2<f64>,
    normal: Vector2<f64>,
    arc: f64,
    length: f64,
}

/// Extent of a box with half-extents `[x, y]` along a unit direction.
fn box_support([x, y]: [f64; 2], direction: Vector2<f64>) -> f64 {
    x * direction.x.abs() + y * direction.y.abs()
}

/// A dense, portable view of existing native layout coordinates.
///
/// Routes follow physical source-to-target orientation. Internal anchors occur
/// once inside a route; external anchors are its dangling endpoint. `samples`
/// distinguishes drawing samples from physical vertices and preserves their
/// fixed charge budget, including an anchor selected from a seed route knot.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ImpredLayout {
    pub positions: Vec<[f64; 2]>,
    pub routes: Vec<Vec<usize>>,
    pub node_points: Vec<usize>,
    pub anchor_points: Vec<usize>,
    pub external: Vec<Option<ExternalFlow>>,
    pub constraints: Vec<PointRecord>,
    pub pull_scales: Vec<f64>,
    pub samples: Vec<bool>,
    pub nodes_fixed: bool,
    /// Per-edge labels, empty without labels. External edges carry none.
    #[serde(default)]
    pub labels: Vec<Option<EdgeLabel>>,
    /// Optional per-edge preferred-length multipliers (from `spring-length`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub edge_lengths: Vec<f64>,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct ImpredReport {
    /// Actual force/projection iterations; cooling may advance multiple steps.
    pub iterations: usize,
    pub geometry_checks: usize,
    pub inserted_points: usize,
    pub removed_points: usize,
    pub initial_crossings: usize,
    pub max_primal_residual: f64,
    pub max_stationarity_residual: f64,
    pub max_complementarity_residual: f64,
    pub max_separator_residual: f64,
    pub max_cap_residual: f64,
}

#[derive(Clone, Copy, Debug)]
struct Segment {
    edge: usize,
    index: usize,
    a: usize,
    b: usize,
}

#[derive(Clone, Copy)]
struct PointSegment {
    point: usize,
    segment: usize,
    t: f64,
    distance: f64,
    difference: Vector2<f64>,
}

impl PointSegment {
    fn normal(&self) -> Vector2<f64> {
        self.difference / self.distance.max(1e-15)
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct Geometry {
    crossings: Vec<((usize, usize), (usize, usize))>,
    contacts: usize,
    overlaps: usize,
    degenerate: usize,
}

impl Geometry {
    fn certify(&self, initial: &Self) -> Result<(), String> {
        if self.contacts > 0
            || self.overlaps > 0
            || self.degenerate > 0
            || self.crossings != initial.crossings
        {
            return Err(format!("ImPrEd carrier topology changed: {self:?}"));
        }
        Ok(())
    }
}

struct Model {
    segments: Vec<Segment>,
    pair_weights: Vec<Vec<f64>>,
    attraction_weights: Vec<f64>,
    /// Points on each edge's route; a label never contacts its own carrier.
    route_points: Vec<BTreeSet<usize>>,
}

impl ImpredLayout {
    fn point(&self, point: usize) -> Vector2<f64> {
        self.positions[point].into()
    }

    fn validate(&self) -> Result<(), String> {
        let count = self.positions.len();
        if self.constraints.len() != count
            || self.samples.len() != count
            || self.routes.len() != self.anchor_points.len()
            || self.routes.len() != self.external.len()
            || self.routes.len() != self.pull_scales.len()
        {
            return Err("ImPrEd coordinate and physical ownership arrays disagree".into());
        }
        if !self.edge_lengths.is_empty() {
            if self.edge_lengths.len() != self.routes.len() {
                return Err("ImPrEd edge lengths must cover every edge".into());
            }
            if self
                .edge_lengths
                .iter()
                .any(|scale| !scale.is_finite() || *scale <= 0.0)
            {
                return Err("ImPrEd edge lengths must be positive finite multipliers".into());
            }
        }
        if !self.labels.is_empty() && self.labels.len() != self.routes.len() {
            return Err("ImPrEd labels must cover every edge".into());
        }
        for (edge, label) in self.labels.iter().enumerate() {
            let Some(label) = label else { continue };
            if self.external[edge].is_some()
                || label.extents.iter().any(|x| !x.is_finite() || *x < 0.0)
                || label
                    .center
                    .is_some_and(|c| c.iter().any(|x| !x.is_finite()))
            {
                return Err("ImPrEd labels need finite boxes on internal edges".into());
            }
        }
        if self.positions.iter().flatten().any(|x| !x.is_finite()) {
            return Err("ImPrEd positions must be finite".into());
        }
        if self
            .node_points
            .iter()
            .chain(&self.anchor_points)
            .any(|p| *p >= count)
        {
            return Err("Invalid physical point identity".into());
        }
        let nodes: BTreeSet<_> = self.node_points.iter().copied().collect();
        if nodes.len() != self.node_points.len() {
            return Err("Physical vertices need unique drawing identities".into());
        }
        let mut owned = vec![false; count];
        for &node in &self.node_points {
            owned[node] = true;
        }
        for (edge, route) in self.routes.iter().enumerate() {
            if route.len() < 2
                || route.iter().any(|p| *p >= count)
                || route
                    .iter()
                    .filter(|&&p| p == self.anchor_points[edge])
                    .count()
                    != 1
            {
                return Err("Invalid ImPrEd route or anchor identity".into());
            }
            let anchor = self.anchor_points[edge];
            if self.external[edge].is_some() {
                if anchor != route[0] && anchor != *route.last().unwrap() {
                    return Err("External anchor must be a route endpoint".into());
                }
                if !self.pull_scales[edge].is_finite() || self.pull_scales[edge] <= 0.0 {
                    return Err("External pull scales must be positive finite values".into());
                }
            } else if anchor == route[0] || anchor == *route.last().unwrap() {
                return Err("Internal anchor must be inside its route".into());
            }
            for &point in route {
                if !nodes.contains(&point) {
                    if owned[point] {
                        return Err("A route point has multiple physical owners".into());
                    }
                    owned[point] = true;
                }
            }
        }
        if owned.iter().any(|x| !x) {
            return Err("ImPrEd contains unowned drawing points".into());
        }
        Ok(())
    }

    fn segments(&self) -> Vec<Segment> {
        self.routes
            .iter()
            .enumerate()
            .flat_map(|(edge, route)| {
                route.windows(2).enumerate().map(move |(index, p)| Segment {
                    edge,
                    index,
                    a: p[0],
                    b: p[1],
                })
            })
            .collect()
    }

    fn geometry(&self) -> Geometry {
        let segments = self.segments();
        let mut out = Geometry {
            crossings: Vec::new(),
            contacts: 0,
            overlaps: 0,
            degenerate: 0,
        };
        let orient = |a: Vector2<f64>, b: Vector2<f64>, c: Vector2<f64>| (b - a).perp_dot(c - a);
        let on = |a: Vector2<f64>, b: Vector2<f64>, p: Vector2<f64>| {
            orient(a, b, p).abs() <= 1e-8
                && (0..2).all(|k| p[k] >= a[k].min(b[k]) - 1e-8 && p[k] <= a[k].max(b[k]) + 1e-8)
        };
        for (i, first) in segments.iter().enumerate() {
            let (a, b) = (self.point(first.a), self.point(first.b));
            if (a - b).magnitude() <= 1e-8 {
                out.degenerate += 1;
            }
            for second in &segments[i + 1..] {
                let (c, d) = (self.point(second.a), self.point(second.b));
                let values = [
                    orient(a, b, c),
                    orient(a, b, d),
                    orient(c, d, a),
                    orient(c, d, b),
                ];
                if values.iter().all(|x| x.abs() <= 1e-8) {
                    let axis = usize::from((a.x - b.x).abs() < (a.y - b.y).abs());
                    let extent = a[axis].max(b[axis]).min(c[axis].max(d[axis]))
                        - a[axis].min(b[axis]).max(c[axis].min(d[axis]));
                    if extent > 1e-8 {
                        out.overlaps += 1;
                        continue;
                    }
                }
                let signs = values.map(|x| if x.abs() <= 1e-8 { 0.0 } else { x.signum() });
                if signs[0] * signs[1] < 0.0 && signs[2] * signs[3] < 0.0 {
                    out.crossings
                        .push(((first.edge, first.index), (second.edge, second.index)));
                } else if first.a != second.a
                    && first.a != second.b
                    && first.b != second.a
                    && first.b != second.b
                    && (on(a, b, c) || on(a, b, d) || on(c, d, a) || on(c, d, b))
                {
                    out.contacts += 1;
                }
            }
        }
        out
    }

    fn model(&self, flexible: &[bool], balance: f64, edge_repulsion: f64) -> Model {
        let count = self.positions.len();
        let segments = self.segments();
        let mut charges: Vec<_> = self
            .samples
            .iter()
            .map(|sample| if *sample { 0.35 } else { 1.0 })
            .collect();
        let mut edge_points = self.samples.clone();
        let mut pairs = BTreeMap::new();
        for (edge, route) in self.routes.iter().enumerate() {
            let samples: Vec<_> = route
                .iter()
                .copied()
                .filter(|&point| {
                    self.samples[point]
                        || (self.external[edge].is_some() && point == self.anchor_points[edge])
                })
                .collect();
            if !samples.is_empty() {
                let weight = if self.external[edge].is_some() {
                    1.0
                } else {
                    0.35
                } / samples.len() as f64;
                for point in samples {
                    charges[point] = weight;
                    edge_points[point] = true;
                }
            }
            if self.external[edge].is_none() && route[0] != *route.last().unwrap() {
                let pair = (
                    route[0].min(*route.last().unwrap()),
                    route[0].max(*route.last().unwrap()),
                );
                *pairs.entry(pair).or_insert(0usize) += 1;
            }
        }
        let mut pair_weights = vec![vec![0.0; count]; count];
        for i in 0..count {
            for j in 0..count {
                if i != j {
                    // Multiplying by the default 1.0 is exact, so default
                    // layouts keep their reference forces bit for bit.
                    pair_weights[i][j] = if edge_points[i] && edge_points[j] {
                        charges[i] * charges[j] * edge_repulsion
                    } else {
                        charges[i] * charges[j]
                    };
                }
            }
        }
        for (edge, route) in self
            .routes
            .iter()
            .enumerate()
            .filter(|(edge, _)| flexible[*edge])
        {
            if self.external[edge].is_some() {
                for (i, &first) in route.iter().enumerate() {
                    for &second in &route[i + 1..] {
                        pair_weights[first][second] = 0.0;
                        pair_weights[second][first] = 0.0;
                    }
                }
            } else {
                for pair in route.windows(2) {
                    pair_weights[pair[0]][pair[1]] = 0.0;
                    pair_weights[pair[1]][pair[0]] = 0.0;
                }
            }
        }
        let attraction_weights = segments
            .iter()
            .map(|segment| {
                let route = &self.routes[segment.edge];
                if self.external[segment.edge].is_none() && route[0] != *route.last().unwrap() {
                    let pair = (
                        route[0].min(*route.last().unwrap()),
                        route[0].max(*route.last().unwrap()),
                    );
                    (pairs[&pair] as f64).powf(-balance)
                } else {
                    1.0
                }
            })
            .collect();
        Model {
            segments,
            pair_weights,
            attraction_weights,
            route_points: self
                .routes
                .iter()
                .map(|route| route.iter().copied().collect())
                .collect(),
        }
    }

    fn point_segments(&self, model: &Model) -> Vec<PointSegment> {
        let mut result =
            Vec::with_capacity(self.positions.len().saturating_sub(2) * model.segments.len());
        let geometry: Vec<_> = model
            .segments
            .iter()
            .map(|segment| {
                let a = self.point(segment.a);
                let ab = self.point(segment.b) - a;
                (a, ab, ab.magnitude2().max(1e-20))
            })
            .collect();
        for point in 0..self.positions.len() {
            for (index, segment) in model.segments.iter().enumerate() {
                if point == segment.a || point == segment.b {
                    continue;
                }
                let (a, ab, squared) = geometry[index];
                let t = ((self.point(point) - a).dot(ab) / squared).clamp(0.0, 1.0);
                let difference = self.point(point) - (a + t * ab);
                let distance = difference.magnitude();
                result.push(PointSegment {
                    point,
                    segment: index,
                    t,
                    distance,
                    difference,
                });
            }
        }
        result
    }

    fn edge_length_scale(&self, edge: usize, config: ImpredConfig) -> f64 {
        let per_edge = self.edge_lengths.get(edge).copied().unwrap_or(1.0);
        if self.external[edge].is_some() {
            per_edge * config.external_length
        } else {
            per_edge
        }
    }

    fn segment_forces(
        &self,
        model: &Model,
        config: ImpredConfig,
        exponent: f64,
    ) -> Vec<Vector2<f64>> {
        let mut force = vec![Vector2::zero(); self.positions.len()];
        for (segment, &weight) in model.segments.iter().zip(&model.attraction_weights) {
            let scale = self.edge_length_scale(segment.edge, config);
            let vector = self.point(segment.b) - self.point(segment.a);
            let scaled = if scale == 1.0 { vector } else { vector / scale };
            let attraction = config.attraction
                * weight
                * (scaled.magnitude() / config.target).powf(exponent)
                * scaled;
            force[segment.a] += attraction;
            force[segment.b] -= attraction;
        }
        force
    }

    fn forces(
        &self,
        model: &Model,
        pairs: &[PointSegment],
        config: ImpredConfig,
        progress: f64,
        pull: &[f64],
    ) -> Vec<Vector2<f64>> {
        let rep_exponent = 2.0 + 2.0 * progress;
        let mut force = vec![Vector2::zero(); self.positions.len()];
        // Visit each symmetric pair once, while each point still accumulates
        // neighbors in ascending order (including its original diagonal term).
        // Every finite self-pair has the same zero displacement and weight.
        // Keep its addition (and exceptional coefficient values) in order, but
        // evaluate the shared power only once per epoch.
        let diagonal =
            config.repulsion * (0.0 * (config.target / (config.target * 0.02)).powf(rep_exponent));
        for i in 0..self.positions.len() {
            force[i] += diagonal * Vector2::zero();
            for j in i + 1..self.positions.len() {
                let difference = self.point(i) - self.point(j);
                let weight = model.pair_weights[i][j];
                // With a positive distance floor the ratio is bounded (at most
                // 100 even when the floor is subnormal), and the exponent is
                // between 2 and 4. A zero weight therefore has a zero coefficient.
                // Retain the vector additions, including their signed zeros and
                // overflow behavior; keep the original arithmetic if the floor
                // itself underflows to zero.
                let coefficient = if weight == 0.0 && config.target * 0.02 > 0.0 {
                    weight
                } else {
                    weight
                        * (config.target / difference.magnitude().max(config.target * 0.02))
                            .powf(rep_exponent)
                };
                force[i] += config.repulsion * coefficient * difference;
                // Recompute the reversed difference rather than negating:
                // equal coordinates can carry different signed zeros.
                force[j] += config.repulsion * coefficient * (self.point(j) - self.point(i));
            }
        }
        for (total, attraction) in
            force
                .iter_mut()
                .zip(self.segment_forces(model, config, 1.0 - 0.6 * progress))
        {
            *total += attraction;
        }
        let clearance = config.target * config.edge_clearance;
        for pair in pairs {
            if pair.t > 0.0 && pair.t < 1.0 && pair.distance < clearance {
                let repulsion = config.node_edge_strength
                    * config.target
                    * (1.0 - pair.distance / clearance)
                        .max(0.0)
                        .powf(rep_exponent)
                    * pair.normal();
                let segment = model.segments[pair.segment];
                force[pair.point] += repulsion;
                force[segment.a] -= (1.0 - pair.t) * repulsion;
                force[segment.b] -= pair.t * repulsion;
            }
        }
        let mixed = self.mixed_flow();
        let center = self.node_center();
        let mut reaction = Vector2::zero();
        for (edge, flow) in self.external.iter().enumerate() {
            if let Some(flow) = flow {
                let anchor = self.anchor_points[edge];
                let outward = if mixed {
                    Vector2::new(flow.horizontal(pull[edge]), 0.0)
                } else {
                    let vector = self.point(anchor) - center;
                    let length = vector.magnitude();
                    if length <= 1e-9 {
                        continue;
                    }
                    pull[edge] * vector / length
                };
                force[anchor] += outward;
                reaction += outward;
            }
        }
        if !self.node_points.is_empty() {
            for &point in &self.node_points {
                force[point] -= reaction / self.node_points.len() as f64;
            }
        }
        force
    }

    // The movement certificate also bounds each component by 2*cap. If both
    // normal components have magnitude at most one, their rounded dot product
    // cannot exceed 4*cap. Such a distant separator has nonpositive residual
    // and needs neither matrix storage nor the later residual scan. Infinite
    // cap retains all separators for geometry inspection and reference checks.
    fn separators(&self, model: &Model, pairs: &[PointSegment], cap: f64) -> Vec<Halfplane> {
        let mut lengths = Vec::with_capacity(model.segments.len());
        let perpendiculars: Vec<_> = model
            .segments
            .iter()
            .map(|segment| {
                let vector = self.point(segment.b) - self.point(segment.a);
                let length = vector.magnitude();
                lengths.push(length);
                Vector2::new(-vector.y, vector.x) / length.max(1e-30)
            })
            .collect();
        lengths.sort_by(f64::total_cmp);
        let median = if lengths.is_empty() {
            1.0
        } else if lengths.len() % 2 == 1 {
            lengths[lengths.len() / 2]
        } else {
            (lengths[lengths.len() / 2 - 1] + lengths[lengths.len() / 2]) * 0.5
        };
        let clearance = 1e-6 * median.max(1.0);
        let count = self.positions.len();
        let mut rows = Vec::with_capacity(3 * pairs.len() + count * count.saturating_sub(1));
        for pair in pairs {
            let segment = model.segments[pair.segment];
            let perpendicular = perpendiculars[pair.segment];
            let interior = pair.t > 0.0 && pair.t < 1.0;
            let signed = if interior {
                (self.point(pair.point) - self.point(segment.a)).dot(perpendicular)
            } else {
                0.0
            };
            let distance = if interior {
                signed.abs()
            } else {
                pair.distance
            };
            let room = 0.45 * (distance - clearance).max(0.0);
            // Both endpoint bounds are at least this shared room, so the
            // same certificate omits all three rows before endpoint arithmetic.
            if cap.is_finite()
                && room >= 4.0 * cap
                && if interior {
                    perpendicular.x.abs() <= 1.0 && perpendicular.y.abs() <= 1.0
                } else {
                    // A finite positive divisor at least as large as either
                    // component guarantees the rounded normal is bounded by
                    // one, without evaluating either division.
                    let divisor = pair.distance.max(1e-15);
                    divisor.is_finite()
                        && pair.difference.x.abs() <= divisor
                        && pair.difference.y.abs() <= divisor
                }
            {
                continue;
            }
            let normal = if interior {
                perpendicular * if signed >= 0.0 { 1.0 } else { -1.0 }
            } else {
                pair.normal()
            };
            rows.push(Halfplane {
                point: pair.point,
                normal: (-normal).into(),
                bound: room,
            });
            for endpoint in [segment.a, segment.b] {
                let offset = normal.dot(self.point(pair.point) - self.point(endpoint));
                let available = if interior {
                    room
                } else {
                    (offset - distance).max(0.0) + room
                };
                rows.push(Halfplane {
                    point: endpoint,
                    normal: normal.into(),
                    bound: available,
                });
            }
        }
        for i in 0..self.positions.len() {
            for j in 0..self.positions.len() {
                if i != j {
                    let difference = self.point(i) - self.point(j);
                    let distance = difference.magnitude();
                    let bound = 0.45 * (distance - clearance).max(0.0);
                    let divisor = distance.max(1e-30);
                    if cap.is_finite()
                        && bound >= 4.0 * cap
                        && divisor.is_finite()
                        && difference.x.abs() <= divisor
                        && difference.y.abs() <= divisor
                    {
                        continue;
                    }
                    let normal = -difference / divisor;
                    rows.push(Halfplane {
                        point: i,
                        normal: normal.into(),
                        bound,
                    });
                }
            }
        }
        rows
    }

    /// Unit normal of an internal carrier at its anchor, left of the route.
    fn carrier_normal(&self, edge: usize) -> Option<Vector2<f64>> {
        let route = &self.routes[edge];
        let slot = route.iter().position(|&p| p == self.anchor_points[edge])?;
        let tangent = self.point(route[(slot + 1).min(route.len() - 1)])
            - self.point(route[slot.saturating_sub(1)]);
        let length = tangent.magnitude();
        (length > 0.0).then(|| Vector2::new(-tangent.y, tangent.x) / length)
    }

    /// The tether rest of a label: beside its anchor, on `side` of the carrier.
    fn label_rest(
        &self,
        edge: usize,
        label: &EdgeLabel,
        normal: Vector2<f64>,
        side: f64,
        config: ImpredConfig,
    ) -> Vector2<f64> {
        let offset = box_support(label.extents, normal) + LABEL_GAP * config.target;
        self.point(self.anchor_points[edge]) + side * offset * normal
    }

    /// Seat every label at its tether rest, keeping its side of the carrier.
    /// New labels face away from the vertex centroid.
    fn seat_labels(&mut self, config: ImpredConfig) {
        let center = self.node_center();
        for edge in 0..self.labels.len() {
            let (Some(label), Some(normal)) = (self.labels[edge], self.carrier_normal(edge)) else {
                continue;
            };
            if label.pinned && label.center.is_some() {
                continue;
            }
            let anchor = self.point(self.anchor_points[edge]);
            let away = label
                .center
                .map_or(anchor - center, |c| Vector2::from(c) - anchor);
            let side = if away.dot(normal) < 0.0 { -1.0 } else { 1.0 };
            let rest = self.label_rest(edge, &label, normal, side, config);
            self.labels[edge] = Some(EdgeLabel {
                center: Some(rest.into()),
                ..label
            });
        }
    }

    /// The nearest point on an edge's own carrier polyline to `center`, with
    /// the route's unit tangent, left normal, arc position and total length.
    fn label_frame(&self, edge: usize, center: Vector2<f64>) -> Option<LabelFrame> {
        let mut arc = 0.0;
        let mut best: Option<(f64, LabelFrame)> = None;
        for pair in self.routes[edge].windows(2) {
            let a = self.point(pair[0]);
            let ab = self.point(pair[1]) - a;
            let length = ab.magnitude();
            if length > 0.0 {
                let t = ((center - a).dot(ab) / (length * length)).clamp(0.0, 1.0);
                let foot = a + t * ab;
                let distance = (center - foot).magnitude();
                if best.as_ref().is_none_or(|(nearest, _)| distance < *nearest) {
                    let tangent = ab / length;
                    best = Some((
                        distance,
                        LabelFrame {
                            foot,
                            tangent,
                            normal: Vector2::new(-tangent.y, tangent.x),
                            arc: arc + t * length,
                            length: 0.0,
                        },
                    ));
                }
            }
            arc += length;
        }
        best.map(|(_, frame)| LabelFrame {
            length: arc,
            ..frame
        })
    }

    /// The point, unit tangent and left normal at an arc distance along an
    /// edge's route polyline.
    fn route_point_at(
        &self,
        edge: usize,
        arc: f64,
    ) -> Option<(Vector2<f64>, Vector2<f64>, Vector2<f64>)> {
        let mut remaining = arc.max(0.0);
        let mut last = None;
        for pair in self.routes[edge].windows(2) {
            let a = self.point(pair[0]);
            let ab = self.point(pair[1]) - a;
            let length = ab.magnitude();
            if length <= 0.0 {
                continue;
            }
            let tangent = ab / length;
            let normal = Vector2::new(-tangent.y, tangent.x);
            if remaining <= length {
                return Some((a + remaining * tangent, tangent, normal));
            }
            remaining -= length;
            last = Some((a + ab, tangent, normal));
        }
        last
    }

    /// Record each pinned label's placement relative to its carrier.
    fn pin_labels(&mut self) {
        for edge in 0..self.labels.len() {
            let Some(label) = self.labels[edge] else {
                continue;
            };
            let (true, Some(center)) = (label.pinned, label.center.map(Vector2::from)) else {
                continue;
            };
            let Some(frame) = self.label_frame(edge, center) else {
                continue;
            };
            let pin = [
                frame.arc / frame.length.max(1e-300),
                (center - frame.foot).dot(frame.normal),
            ];
            self.labels[edge] = Some(EdgeLabel {
                pin: Some(pin),
                ..label
            });
        }
    }

    /// Total overlap depth of a label box at `center` with other geometry:
    /// other edges' points and segments, and other labels.
    fn label_overlap(
        &self,
        model: &Model,
        edge: usize,
        label: &EdgeLabel,
        center: Vector2<f64>,
        config: ImpredConfig,
    ) -> f64 {
        let contact = LABEL_CONTACT * config.target;
        let route = &model.route_points[edge];
        let depth = |difference: Vector2<f64>, extra: f64| {
            let distance = difference.magnitude();
            let unit = if distance > 0.0 {
                difference / distance
            } else {
                Vector2::new(1.0, 0.0)
            };
            (box_support(label.extents, unit) + extra + contact - distance).max(0.0)
        };
        let mut total = 0.0;
        for point in (0..self.positions.len()).filter(|point| !route.contains(point)) {
            total += depth(center - self.point(point), 0.0);
        }
        for segment in model.segments.iter().filter(|segment| segment.edge != edge) {
            let a = self.point(segment.a);
            let ab = self.point(segment.b) - a;
            let t = ((center - a).dot(ab) / ab.magnitude2().max(1e-20)).clamp(0.0, 1.0);
            total += depth(center - (a + t * ab), 0.0);
        }
        for (other, label) in self.labels.iter().enumerate() {
            if let Some(EdgeLabel {
                extents,
                center: Some(c),
                ..
            }) = label.filter(|_| other != edge)
            {
                let difference = center - Vector2::from(c);
                let unit = difference / difference.magnitude().max(1e-300);
                total += depth(difference, box_support(extents, unit));
            }
        }
        total
    }

    /// At refinement checkpoints, move each label to its carrier's other side
    /// when its rest there overlaps less than half as much, as the label
    /// search would choose.
    fn flip_labels(&mut self, model: &Model, config: ImpredConfig) {
        for edge in 0..self.labels.len() {
            let Some(label) = self.labels[edge].filter(|label| !label.pinned) else {
                continue;
            };
            let Some(center) = label.center.map(Vector2::from) else {
                continue;
            };
            let Some(frame) = self.label_frame(edge, center) else {
                continue;
            };
            let side = if (center - frame.foot).dot(frame.normal) < 0.0 {
                -1.0
            } else {
                1.0
            };
            let offset = box_support(label.extents, frame.normal) + LABEL_GAP * config.target;
            let here = frame.foot + side * offset * frame.normal;
            let there = frame.foot - side * offset * frame.normal;
            if self.label_overlap(model, edge, &label, there, config)
                < 0.5 * self.label_overlap(model, edge, &label, here, config)
            {
                self.labels[edge] = Some(EdgeLabel {
                    center: Some(there.into()),
                    ..label
                });
            }
        }
    }

    /// Forces on each label, with their reactions added to `force`. A label
    /// rides a rail beside its own carrier: held at its gap across the carrier
    /// but free to slide along it within the label search's central range,
    /// so only contact that sliding cannot relieve reaches the carrier.
    /// Contact with other edges' points and segments and with other labels
    /// follows the point repulsion law in excess of its value at the reach.
    /// The tether's reaction spreads over the anchor and endpoints, so the
    /// carrier moves aside rather than bowing.
    fn label_forces(
        &self,
        model: &Model,
        config: ImpredConfig,
        rep_exponent: f64,
        force: &mut [Vector2<f64>],
    ) -> Vec<Vector2<f64>> {
        let mut result = vec![Vector2::zero(); self.labels.len()];
        let labelled: Vec<_> = self
            .labels
            .iter()
            .enumerate()
            .filter_map(|(edge, label)| {
                let label = (*label)?;
                Some((edge, label, Vector2::from(label.center?)))
            })
            .collect();
        if labelled.is_empty() {
            return result;
        }
        let contact = LABEL_CONTACT * config.target;
        let floor = config.target * 0.02;
        let excess = |reach: f64, distance: f64| {
            LABEL_STIFFNESS
                * config.repulsion
                * ((reach / distance.max(floor)).powf(rep_exponent) - 1.0).max(0.0)
                * distance.max(floor)
        };
        let direction = |difference: Vector2<f64>| {
            let distance = difference.magnitude();
            let unit = if distance > 0.0 {
                difference / distance
            } else {
                Vector2::new(1.0, 0.0)
            };
            (distance, unit)
        };
        for &(edge, label, center) in &labelled {
            let route = &self.routes[edge];
            let own = &model.route_points[edge];
            let pinned = label.pin.and_then(|[fraction, offset]| {
                let length = self.label_frame(edge, center)?.length;
                let (point, _, normal) = self.route_point_at(edge, fraction * length)?;
                Some(point + offset * normal)
            });
            if let Some(rest) = pinned {
                let tether = LABEL_STIFFNESS * 2.0 * config.attraction * (rest - center);
                result[edge] += tether;
                force[self.anchor_points[edge]] -= 0.5 * tether;
                force[route[0]] -= 0.25 * tether;
                force[*route.last().unwrap()] -= 0.25 * tether;
            } else if let Some(frame) = self.label_frame(edge, center) {
                let side = if (center - frame.foot).dot(frame.normal) < 0.0 {
                    -1.0
                } else {
                    1.0
                };
                let offset = box_support(label.extents, frame.normal) + LABEL_GAP * config.target;
                let rest = frame.foot + side * offset * frame.normal;
                let across = (rest - center).dot(frame.normal) * frame.normal;
                let range = (frame.length * 3.0 / 32.0, frame.length * 29.0 / 32.0);
                let along = (frame.arc.clamp(range.0, range.1) - frame.arc) * frame.tangent;
                let tether = LABEL_STIFFNESS * 2.0 * config.attraction * (across + along);
                result[edge] += tether;
                force[self.anchor_points[edge]] -= 0.5 * tether;
                force[route[0]] -= 0.25 * tether;
                force[*route.last().unwrap()] -= 0.25 * tether;
            }
            for point in (0..self.positions.len()).filter(|point| !own.contains(point)) {
                let (distance, unit) = direction(center - self.point(point));
                let reach = box_support(label.extents, unit) + contact;
                if distance < reach {
                    let push = excess(reach, distance) * unit;
                    result[edge] += push;
                    force[point] -= push;
                }
            }
            for segment in model.segments.iter().filter(|segment| segment.edge != edge) {
                let a = self.point(segment.a);
                let ab = self.point(segment.b) - a;
                let t = ((center - a).dot(ab) / ab.magnitude2().max(1e-20)).clamp(0.0, 1.0);
                let (distance, unit) = direction(center - (a + t * ab));
                let reach = box_support(label.extents, unit) + contact;
                if distance < reach {
                    let push = excess(reach, distance) * unit;
                    result[edge] += push;
                    force[segment.a] -= (1.0 - t) * push;
                    force[segment.b] -= t * push;
                }
            }
        }
        for (i, &(first, a, ca)) in labelled.iter().enumerate() {
            for &(second, b, cb) in &labelled[i + 1..] {
                let (distance, unit) = direction(ca - cb);
                let reach = box_support(a.extents, unit) + box_support(b.extents, unit) + contact;
                if distance < reach {
                    let push = excess(reach, distance) * unit;
                    result[first] += push;
                    result[second] -= push;
                }
            }
        }
        result
    }

    fn mixed_flow(&self) -> bool {
        self.external.contains(&Some(ExternalFlow::Incoming))
            && self.external.contains(&Some(ExternalFlow::Outgoing))
    }

    fn node_center(&self) -> Vector2<f64> {
        self.node_points
            .iter()
            .map(|&point| self.point(point))
            .fold(Vector2::zero(), |a, b| a + b)
            / (self.node_points.len().max(1) as f64)
    }

    /// A rigid rotation respects only free axes and directed groups that
    /// reference their own point; pins and alignments fix the drawing frame.
    fn levelable(&self) -> bool {
        self.mixed_flow()
            && !self.nodes_fixed
            && !self.node_points.is_empty()
            && self.constraints.iter().enumerate().all(|(index, record)| {
                !record.fixed_axes.iter().any(|fixed| *fixed)
                    && record.constraints.iter().all(|axis| match axis {
                        AxisConstraint::Free => true,
                        AxisConstraint::Fixed => false,
                        AxisConstraint::Grouped { point, .. } => *point == index,
                    })
            })
    }

    /// Rotation about the physical-vertex centroid c that minimizes the
    /// horizontal pull potential -Σ F·(r - c) = -(A cos θ - B sin θ).
    fn pull_rotation(&self, pull: &[f64]) -> f64 {
        let center = self.node_center();
        let (mut along, mut across) = (0.0, 0.0);
        for ((flow, &anchor), &pull) in self.external.iter().zip(&self.anchor_points).zip(pull) {
            if let Some(flow) = flow {
                let force = flow.horizontal(pull);
                let offset = self.point(anchor) - center;
                along += force * offset.x;
                across += force * offset.y;
            }
        }
        -across.atan2(along)
    }

    /// Every force other than the pull depends only on distances, so the pull
    /// rotation is the exact optimum of the rotation mode. Turn toward it by
    /// at most `max_shift` at the farthest point, so a live drawing follows
    /// the optimum smoothly instead of snapping to it. Halve the angle until
    /// directed coordinates keep their movement margins and the crossing
    /// witnesses still hold.
    fn level(&mut self, pull: &[f64], dofs: &MovementDofs, initial: &Geometry, max_shift: f64) {
        let optimum = self.pull_rotation(pull);
        if !optimum.is_finite() || optimum == 0.0 {
            return;
        }
        let center = self.node_center();
        let radius = self
            .positions
            .iter()
            .map(|&point| (Vector2::from(point) - center).magnitude())
            .fold(0.0, f64::max);
        let angle = if radius * optimum.abs() > max_shift {
            optimum.signum() * max_shift / radius
        } else {
            optimum
        };
        let original = self.positions.clone();
        for halving in 0..12 {
            let (sin, cos) = (angle * 0.5_f64.powi(halving)).sin_cos();
            let rotate = |point: [f64; 2]| -> [f64; 2] {
                let offset = Vector2::from(point) - center;
                (center
                    + Vector2::new(
                        cos * offset.x - sin * offset.y,
                        sin * offset.x + cos * offset.y,
                    ))
                .into()
            };
            for (point, &start) in self.positions.iter_mut().zip(&original) {
                *point = rotate(start);
            }
            if dofs.validate(&self.positions).is_ok()
                && dofs
                    .sign_rows(&self.positions)
                    .iter()
                    .all(|row| row.bound >= 0.0)
                && self.geometry().certify(initial).is_ok()
            {
                // Labels turn with the drawing they annotate.
                for label in self.labels.iter_mut().flatten() {
                    label.center = label.center.map(rotate);
                }
                return;
            }
        }
        self.positions = original;
    }

    fn protected(&self, point: usize) -> bool {
        self.node_points.contains(&point)
            || self.anchor_points.contains(&point)
            || self.constraints[point].fixed_axes.iter().any(|x| *x)
            || self.constraints[point]
                .constraints
                .iter()
                .any(|axis| !matches!(axis, AxisConstraint::Free))
            || self.constraints.iter().any(|record| {
                record.constraints.iter().any(|axis| {
                    matches!(axis, AxisConstraint::Grouped { point: reference, .. } if *reference == point)
                })
            })
    }

    fn remove_point(&mut self, point: usize) {
        self.positions.remove(point);
        self.constraints.remove(point);
        self.samples.remove(point);
        let remap = |index: &mut usize| {
            if *index > point {
                *index -= 1;
            }
        };
        for index in self.node_points.iter_mut().chain(&mut self.anchor_points) {
            remap(index);
        }
        for route in &mut self.routes {
            for index in route {
                remap(index);
            }
        }
        for record in &mut self.constraints {
            for axis in &mut record.constraints {
                if let AxisConstraint::Grouped {
                    point: reference, ..
                } = axis
                {
                    remap(reference);
                }
            }
        }
    }

    fn empty_corner(&self, corner: [usize; 3], target: f64) -> bool {
        let [a, b, c] = corner.map(|point| self.point(point));
        let low = Vector2::new(a.x.min(b.x).min(c.x), a.y.min(b.y).min(c.y));
        let high = Vector2::new(a.x.max(b.x).max(c.x), a.y.max(b.y).max(c.y));
        let tolerance = 1e-10 * target.max(1.0);
        for point in 0..self.positions.len() {
            if corner.contains(&point) {
                continue;
            }
            let p = self.point(point);
            if (0..2)
                .any(|axis| p[axis] < low[axis] - tolerance || p[axis] > high[axis] + tolerance)
            {
                continue;
            }
            let orientations = [
                (b - a).perp_dot(p - a),
                (c - b).perp_dot(p - b),
                (a - c).perp_dot(p - c),
            ];
            if orientations.iter().all(|value| *value >= -tolerance)
                || orientations.iter().all(|value| *value <= tolerance)
            {
                return false;
            }
        }
        true
    }

    /// Remove empty, short external corners. Returns the removed point
    /// indices in removal order; each index refers to the points remaining
    /// after the previous removals.
    fn contract_external(
        &mut self,
        config: ImpredConfig,
        eligible: &[bool],
        initial: &Geometry,
    ) -> Vec<usize> {
        let mut removed = Vec::new();
        for (edge, &eligible) in eligible.iter().enumerate() {
            if !eligible {
                continue;
            }
            let mut slot = 1;
            while slot + 1 < self.routes[edge].len() {
                let corner = [
                    self.routes[edge][slot - 1],
                    self.routes[edge][slot],
                    self.routes[edge][slot + 1],
                ];
                let chord = (self.point(corner[2]) - self.point(corner[0])).magnitude();
                let edge_target = config.target * self.edge_length_scale(edge, config);
                if !self.protected(corner[1])
                    && chord > 1e-7
                    && chord < config.contract_chord_ratio * edge_target
                    && self.empty_corner(corner, config.target)
                {
                    self.routes[edge].remove(slot);
                    if self.geometry().certify(initial).is_ok() {
                        self.remove_point(corner[1]);
                        removed.push(corner[1]);
                        continue;
                    }
                    self.routes[edge].insert(slot, corner[1]);
                }
                slot += 1;
            }
        }
        removed
    }

    fn insert_external(&mut self, config: ImpredConfig, eligible: &[bool]) -> usize {
        let mut inserted = 0;
        for (edge, &eligible) in eligible.iter().enumerate() {
            if !eligible {
                continue;
            }
            let old = self.routes[edge].clone();
            let mut room = config.external_max_points.saturating_sub(old.len() - 2);
            let mut route = vec![old[0]];
            let split_limit =
                config.target * config.split_length_ratio * self.edge_length_scale(edge, config);
            for pair in old.windows(2) {
                if room > 0 && (self.point(pair[1]) - self.point(pair[0])).magnitude() > split_limit
                {
                    let midpoint: [f64; 2] =
                        ((self.point(pair[0]) + self.point(pair[1])) * 0.5).into();
                    let anchor = &self.constraints[self.anchor_points[edge]];
                    let fixed_axes = std::array::from_fn(|axis| {
                        anchor.fixed_axes[axis]
                            || matches!(anchor.constraints[axis], AxisConstraint::Fixed)
                    });
                    route.push(self.positions.len());
                    self.positions.push(midpoint);
                    self.samples.push(true);
                    self.constraints.push(PointRecord {
                        constraints: fixed_axes.map(|fixed| {
                            if fixed {
                                AxisConstraint::Fixed
                            } else {
                                AxisConstraint::Free
                            }
                        }),
                        shift: [0.0, 0.0],
                        reference: midpoint,
                        fixed_axes,
                        is_node: false,
                    });
                    inserted += 1;
                    room -= 1;
                }
                route.push(pair[1]);
            }
            self.routes[edge] = route;
        }
        inserted
    }

    /// Relax the supplied embedding without changing its crossing witnesses.
    /// Native affine degrees of freedom are eliminated before every protected
    /// movement solve. Existing crossing routes keep their fixed sample counts.
    pub fn solve(&mut self, config: ImpredConfig) -> Result<ImpredReport, String> {
        self.solve_with_progress(config, |_, _| Ok(()))
    }

    /// The callback observes the same hundred-step cooling snapshots as the
    /// reference solver, reports nominal progress, and can cancel with an error.
    pub fn solve_with_progress(
        &mut self,
        config: ImpredConfig,
        mut progress: impl FnMut(usize, &Self) -> Result<(), String>,
    ) -> Result<ImpredReport, String> {
        config.validate()?;
        self.validate()?;
        let initial = self.geometry();
        initial.certify(&initial)?;
        let mut report = ImpredReport {
            initial_crossings: initial.crossings.len(),
            ..Default::default()
        };
        let crossed: BTreeSet<_> = initial
            .crossings
            .iter()
            .flat_map(|&(a, b)| [a.0, b.0])
            .collect();
        let eligible: Vec<_> = self
            .external
            .iter()
            .enumerate()
            .map(|(edge, flow)| flow.is_some() && !crossed.contains(&edge))
            .collect();
        let flexible: Vec<_> = self
            .routes
            .iter()
            .enumerate()
            .map(|(edge, route)| {
                !crossed.contains(&edge)
                    && ((self.external[edge].is_none() && route.len() > 2)
                        || (self.external[edge].is_some() && config.external_max_points > 0))
            })
            .collect();
        let pull: Vec<_> = self
            .external
            .iter()
            .enumerate()
            .map(|(edge, flow)| {
                if flow.is_none() || config.pull == 0.0 {
                    0.0
                } else {
                    config.pull * config.target * self.pull_scales[edge].powf(config.pull_balance)
                }
            })
            .collect();
        if pull.iter().any(|value| !value.is_finite()) {
            return Err("Topology balancing produces non-finite external force".into());
        }
        let mut dofs = MovementDofs::new(&self.constraints, self.nodes_fixed)?;
        dofs.validate(&self.positions)?;
        if !config.labels {
            self.labels.clear();
        }
        self.seat_labels(config);
        self.pin_labels();
        let mut model = self.model(
            &flexible,
            config.parallel_attraction_balance,
            config.edge_repulsion,
        );
        if model.segments.is_empty() {
            return Ok(report);
        }
        let cap_normals: [[f64; 2]; 16] = std::array::from_fn(|i| {
            let angle = (i as f64 + 0.5) * (2.0 * std::f64::consts::PI / 16.0);
            [angle.cos(), angle.sin()]
        });
        let cap_apothem = (std::f64::consts::PI / 16.0).cos();
        if config.progress_every.is_some() {
            progress(0, self)?;
        }
        let mut brake = ReversalBrake::new(self.positions.len());
        let mut epoch = 0;
        while epoch < config.steps {
            let stride = config.integration_stride(epoch);
            let u = config.progress(epoch);
            let pairs = self.point_segments(&model);
            let mut forces = self.forces(&model, &pairs, config, u, &pull);
            let label_forces = self.label_forces(&model, config, 2.0 + 2.0 * u, &mut forces);
            let mut proposal: Vec<[f64; 2]> = forces
                .into_iter()
                .map(|force| (force * (0.045 * stride as f64)).into())
                .collect();
            let cap = config.displacement_cap(u, stride);
            if config.reversal_damping {
                brake.damp(&mut proposal);
            }
            let separators = self.separators(&model, &pairs, cap);
            let mut rows: Vec<_> = separators
                .iter()
                .filter(|row| row.bound < cap * (1.0 + 1e-12))
                .cloned()
                .collect();
            rows.reserve(cap_normals.len() * self.positions.len());
            for point in 0..self.positions.len() {
                for &normal in &cap_normals {
                    rows.push(Halfplane {
                        point,
                        normal,
                        bound: cap * cap_apothem,
                    });
                }
            }
            rows.extend(dofs.sign_rows(&self.positions));
            let (step, certificate) = dofs.project(&proposal, &rows, cap)?;
            let separator_error = separators
                .iter()
                .map(|row| Vector2::from(row.normal).dot(step[row.point].into()) - row.bound)
                .fold(0.0, f64::max);
            let cap_error = step
                .iter()
                .map(|&point| Vector2::from(point).magnitude() - cap)
                .fold(0.0, f64::max);
            // The Euclidean check is tighter for ordinary magnitudes. This
            // component bound also certifies omitted far separators when squared
            // lengths underflow, without relying on unit-normal roundoff bounds.
            let component_error = step.iter().flatten().any(|value| value.abs() > 2.0 * cap);
            if separator_error > 2e-9 * cap || cap_error > 2e-9 * cap || component_error {
                return Err(format!(
                    "ImPrEd movement geometry certificate failed: separators={separator_error},cap={cap_error},component_limit_exceeded={component_error}"
                ));
            }
            report.max_primal_residual =
                report.max_primal_residual.max(certificate.primal_residual);
            report.max_stationarity_residual = report
                .max_stationarity_residual
                .max(certificate.stationarity_residual);
            report.max_complementarity_residual = report
                .max_complementarity_residual
                .max(certificate.complementarity_residual);
            report.max_separator_residual = report.max_separator_residual.max(separator_error);
            report.max_cap_residual = report.max_cap_residual.max(cap_error);
            for (point, delta) in self.positions.iter_mut().zip(step) {
                point[0] += delta[0];
                point[1] += delta[1];
            }
            // Labels move freely under the same cap; they certify nothing.
            for (label, force) in self.labels.iter_mut().zip(label_forces) {
                if let Some(center) = label.as_mut().and_then(|label| label.center.as_mut()) {
                    let delta = force * (0.045 * stride as f64);
                    let delta = delta * (cap / delta.magnitude().max(cap));
                    center[0] += delta.x;
                    center[1] += delta.y;
                }
            }
            dofs.validate(&self.positions)?;
            report.iterations += 1;
            let mut emitted_progress = false;
            let last = epoch + 1 == config.steps;
            // Follow the pull optimum within the step cap at every iteration,
            // and reach it exactly at the last. Refinement can pin new samples,
            // so eligibility is rechecked.
            if config.level && self.levelable() {
                let limit = if last { f64::INFINITY } else { cap };
                self.level(&pull, &dofs, &initial, limit);
            }
            if epoch % 25 == 0 || last {
                self.flip_labels(&model, config);
                self.geometry().certify(&initial)?;
                report.geometry_checks += 1;
                if config.progress_every.is_none() && (epoch % 100 == 0 || last) {
                    progress(epoch + 1, self)?;
                    emitted_progress = true;
                }
                if config.external_max_points > 0 && epoch > 0 {
                    let removed = self.contract_external(config, &eligible, &initial);
                    let inserted = self.insert_external(config, &eligible);
                    if !removed.is_empty() || inserted > 0 {
                        self.geometry().certify(&initial)?;
                        report.removed_points += removed.len();
                        report.inserted_points += inserted;
                        brake.refine(&removed, self.positions.len());
                        dofs = MovementDofs::new(&self.constraints, self.nodes_fixed)?;
                        dofs.validate(&self.positions)?;
                        model = self.model(
                            &flexible,
                            config.parallel_attraction_balance,
                            config.edge_repulsion,
                        );
                    }
                }
            }
            if let Some(every) = config.progress_every {
                let cadence = every.max(1);
                let next_epoch = epoch + stride;
                if !emitted_progress
                    && (report.iterations.is_multiple_of(cadence) || next_epoch >= config.steps)
                {
                    progress(next_epoch.min(config.steps), self)?;
                }
            }
            epoch += stride;
        }
        Ok(report)
    }
}

/// Interactive, stateful ImPrEd solver session supporting step-by-step streaming,
/// live crossing-free vertex dragging, and dynamic vertex pinning.
pub struct ImpredLayoutSession {
    layout: ImpredLayout,
    config: ImpredConfig,
    initial: Geometry,
    eligible: Vec<bool>,
    flexible: Vec<bool>,
    pull: Vec<f64>,
    settled_interactive: bool,
    /// Dragged or reheated: the drawing turns toward the pull optimum within
    /// the step cap to the end, instead of snapping to it on the last step.
    steered: bool,
    dofs: MovementDofs,
    model: Model,
    cap_normals: [[f64; 2]; 16],
    cap_apothem: f64,
    epoch: usize,
    iterations: usize,
    last_max_movement: f64,
    pinned_nodes: Vec<bool>,
    orig_node_constraints: Vec<PointRecord>,
    drag_targets: Vec<(usize, [f64; 2])>,
    brake: ReversalBrake,
}

impl ImpredLayoutSession {
    /// Initialize a live ImPrEd session from a seeded [`ImpredLayout`] and [`ImpredConfig`].
    pub fn new(mut layout: ImpredLayout, config: ImpredConfig) -> Result<Self, String> {
        config.validate()?;
        layout.validate()?;
        let initial = layout.geometry();
        initial.certify(&initial)?;
        let crossed: BTreeSet<_> = initial
            .crossings
            .iter()
            .flat_map(|&(a, b)| [a.0, b.0])
            .collect();
        let eligible: Vec<_> = layout
            .external
            .iter()
            .enumerate()
            .map(|(edge, flow)| flow.is_some() && !crossed.contains(&edge))
            .collect();
        let flexible: Vec<_> = layout
            .routes
            .iter()
            .enumerate()
            .map(|(edge, route)| {
                !crossed.contains(&edge)
                    && ((layout.external[edge].is_none() && route.len() > 2)
                        || (layout.external[edge].is_some() && config.external_max_points > 0))
            })
            .collect();
        let pull: Vec<_> = layout
            .external
            .iter()
            .enumerate()
            .map(|(edge, flow)| {
                if flow.is_none() || config.pull == 0.0 {
                    0.0
                } else {
                    config.pull * config.target * layout.pull_scales[edge].powf(config.pull_balance)
                }
            })
            .collect();
        if pull.iter().any(|value| !value.is_finite()) {
            return Err("Topology balancing produces non-finite external force".into());
        }
        let dofs = MovementDofs::new(&layout.constraints, layout.nodes_fixed)?;
        dofs.validate(&layout.positions)?;
        if !config.labels {
            layout.labels.clear();
        }
        layout.seat_labels(config);
        layout.pin_labels();
        let model = layout.model(
            &flexible,
            config.parallel_attraction_balance,
            config.edge_repulsion,
        );
        let cap_normals: [[f64; 2]; 16] = std::array::from_fn(|i| {
            let angle = (i as f64 + 0.5) * (2.0 * std::f64::consts::PI / 16.0);
            [angle.cos(), angle.sin()]
        });
        let cap_apothem = (std::f64::consts::PI / 16.0).cos();
        let orig_node_constraints: Vec<PointRecord> = layout
            .node_points
            .iter()
            .map(|&pt| layout.constraints[pt].clone())
            .collect();
        let pinned_nodes = vec![false; layout.node_points.len()];
        let point_count = layout.positions.len();
        Ok(Self {
            layout,
            config,
            initial,
            eligible,
            flexible,
            pull,
            settled_interactive: false,
            steered: false,
            dofs,
            model,
            cap_normals,
            cap_apothem,
            epoch: 0,
            iterations: 0,
            last_max_movement: 0.0,
            pinned_nodes,
            orig_node_constraints,
            drag_targets: Vec::new(),
            brake: ReversalBrake::new(point_count),
        })
    }

    /// Mark the session as already settled (`epoch = config.steps`) so live
    /// dragging starts from a calm equilibrium rather than re-running from step 0.
    pub fn set_settled(&mut self) {
        self.epoch = self.config.steps;
        self.settled_interactive = true;
    }

    fn warm_for_drag(&mut self) {
        self.steered = true;
        let warm_epoch = (self.config.steps * 7 / 10).min(self.config.steps.saturating_sub(1));
        if self.epoch > warm_epoch {
            self.epoch = warm_epoch;
        }
    }

    fn dangling_tip_point(&self, edge: usize) -> Option<usize> {
        let route = self.layout.routes.get(edge)?;
        let first = *route.first()?;
        let last = *route.last()?;
        let first_is_node = self
            .layout
            .constraints
            .get(first)
            .is_some_and(|c| c.is_node);
        let last_is_node = self.layout.constraints.get(last).is_some_and(|c| c.is_node);
        match (first_is_node, last_is_node) {
            (true, false) => Some(last),
            (false, true) => Some(first),
            _ => self.layout.anchor_points.get(edge).copied(),
        }
    }

    /// Pull vertex `node` toward `(x, y)` on subsequent [`Self::step`] calls while
    /// enforcing ImPrEd's crossing-free separating halfplanes.
    pub fn set_drag(&mut self, node: usize, x: f64, y: f64) {
        if node >= self.layout.node_points.len() || !x.is_finite() || !y.is_finite() {
            return;
        }
        self.drag_targets = vec![(self.layout.node_points[node], [x, y])];
        self.warm_for_drag();
    }

    /// Pull an edge (interior bend/anchor point, both endpoints of a straight edge,
    /// or the dangling tip of an external half-edge) toward `(x, y)` while
    /// preserving ImPrEd's crossing-free separating halfplanes.
    pub fn set_drag_edge(&mut self, edge: usize, x: f64, y: f64) {
        if edge >= self.layout.routes.len() || !x.is_finite() || !y.is_finite() {
            return;
        }
        if self.layout.external.get(edge).is_some_and(Option::is_some) {
            if let Some(tip) = self.dangling_tip_point(edge) {
                self.drag_targets = vec![(tip, [x, y])];
                self.warm_for_drag();
            }
            return;
        }
        let route = &self.layout.routes[edge];
        if route.len() > 2 {
            let mid_pt = route[route.len() / 2];
            self.drag_targets = vec![(mid_pt, [x, y])];
            self.warm_for_drag();
        } else if route.len() == 2 {
            let p0 = self.layout.positions[route[0]];
            let p1 = self.layout.positions[route[1]];
            let dx = x - 0.5 * (p0[0] + p1[0]);
            let dy = y - 0.5 * (p0[1] + p1[1]);
            self.drag_targets = vec![
                (route[0], [p0[0] + dx, p0[1] + dy]),
                (route[1], [p1[0] + dx, p1[1] + dy]),
            ];
            self.warm_for_drag();
        }
    }

    /// Pull a glued pair of left/right initial-state seam half-edges together to
    /// the same strip height `y` so they remain combined across the annulus seam.
    pub fn set_drag_seam_pair(&mut self, left_edge: usize, right_edge: usize, y: f64) {
        if !y.is_finite() {
            return;
        }
        let mut targets = Vec::with_capacity(2);
        for edge in [left_edge, right_edge] {
            if let Some(tip) = self.dangling_tip_point(edge) {
                let cur = self.layout.positions[tip];
                targets.push((tip, [cur[0], y]));
            }
        }
        if !targets.is_empty() {
            self.drag_targets = targets;
            self.warm_for_drag();
        }
    }

    /// Release any active vertex or edge drag and leave a short warm relaxation tail.
    pub fn clear_drag(&mut self) {
        if !self.drag_targets.is_empty() {
            self.drag_targets.clear();
            let settle_epoch =
                (self.config.steps * 9 / 10).min(self.config.steps.saturating_sub(1));
            if self.epoch > settle_epoch {
                self.epoch = settle_epoch;
            }
        }
    }

    /// Pin or unpin vertex `node` at its current position and rebuild movement DOFs.
    pub fn set_pinned(&mut self, node: usize, pinned: bool) -> Result<(), String> {
        if node >= self.layout.node_points.len() {
            return Err(format!("node index {node} out of bounds"));
        }
        let pt = self.layout.node_points[node];
        let prev_constraint = self.layout.constraints[pt].clone();
        let pos = self.layout.positions[pt];
        self.layout.constraints[pt] = if pinned {
            PointRecord {
                constraints: [AxisConstraint::Fixed, AxisConstraint::Fixed],
                shift: [0.0, 0.0],
                reference: pos,
                fixed_axes: [true, true],
                is_node: true,
            }
        } else {
            let mut restored = self.orig_node_constraints[node].clone();
            restored.reference = pos;
            restored
        };
        match MovementDofs::new(&self.layout.constraints, self.layout.nodes_fixed) {
            Ok(dofs) if dofs.validate(&self.layout.positions).is_ok() => {
                self.dofs = dofs;
                self.pinned_nodes[node] = pinned;
                Ok(())
            }
            Ok(_) | Err(_) => {
                self.layout.constraints[pt] = prev_constraint;
                Err("cannot change pin state on a grouped reference node".into())
            }
        }
    }

    /// Clear all user-applied vertex pins.
    pub fn clear_pins(&mut self) -> Result<(), String> {
        for node in 0..self.pinned_nodes.len() {
            if self.pinned_nodes[node] {
                let _ = self.set_pinned(node, false);
            }
        }
        Ok(())
    }

    #[must_use]
    pub fn is_pinned(&self, node: usize) -> bool {
        self.pinned_nodes.get(node).copied().unwrap_or(false)
    }

    /// Reheat the cooling schedule to `warm_u` in `[0, 1)`, with fresh step
    /// gains.
    pub fn reheat(&mut self, warm_u: f64) {
        let u = warm_u.clamp(0.0, 0.95);
        self.steered = true;
        self.epoch =
            ((u * self.config.steps as f64) as usize).min(self.config.steps.saturating_sub(1));
        self.brake.reset();
    }

    /// Advance the ImPrEd solver by up to `iterations` crossing-free steps.
    /// Returns the maximum point displacement on the last step.
    pub fn step(&mut self, iterations: usize) -> Result<f64, String> {
        if self.model.segments.is_empty() || iterations == 0 {
            self.last_max_movement = 0.0;
            return Ok(0.0);
        }
        let mut max_move = 0.0;
        let has_drag = !self.drag_targets.is_empty();
        for _ in 0..iterations {
            if self.epoch >= self.config.steps && !has_drag {
                break;
            }
            let effective_epoch = self.epoch.min(self.config.steps.saturating_sub(1));
            let stride = if has_drag {
                1
            } else {
                self.config.integration_stride(effective_epoch)
            };
            // A settled session keeps the final force law, while its cap
            // still cools along the schedule so a released drag comes to rest.
            let schedule = self.config.progress(effective_epoch);
            let u = if self.settled_interactive {
                1.0
            } else {
                schedule
            };
            let pairs = self.layout.point_segments(&self.model);
            let mut forces = self
                .layout
                .forces(&self.model, &pairs, self.config, u, &self.pull);
            let label_forces =
                self.layout
                    .label_forces(&self.model, self.config, 2.0 + 2.0 * u, &mut forces);
            let mut proposal: Vec<[f64; 2]> = forces
                .into_iter()
                .map(|force| (force * (0.045 * stride as f64)).into())
                .collect();
            let cap = self.config.displacement_cap(schedule, stride);
            if self.config.reversal_damping {
                self.brake.damp(&mut proposal);
            }
            let step_cap = if has_drag {
                (cap * 2.4).max(self.config.target * 0.22)
            } else {
                cap
            };
            for &(pt, target) in &self.drag_targets {
                if pt >= self.layout.positions.len() {
                    continue;
                }
                let cur = self.layout.positions[pt];
                // Direct crossing-free pull toward the user's pointer.
                let dx = target[0] - cur[0];
                let dy = target[1] - cur[1];
                let dist = dx.hypot(dy);
                if dist > 1e-6 {
                    let scale = (dist.min(step_cap)) / dist;
                    proposal[pt] = [dx * scale, dy * scale];
                } else {
                    proposal[pt] = [0.0, 0.0];
                }
            }
            let separators = self.layout.separators(&self.model, &pairs, step_cap);
            let mut rows: Vec<_> = separators
                .iter()
                .filter(|row| row.bound < step_cap * (1.0 + 1e-12))
                .cloned()
                .collect();
            rows.reserve(self.cap_normals.len() * self.layout.positions.len());
            for point in 0..self.layout.positions.len() {
                let local_cap = if self.drag_targets.iter().any(|&(pt, _)| pt == point) {
                    step_cap
                } else {
                    cap
                };
                for &normal in &self.cap_normals {
                    rows.push(Halfplane {
                        point,
                        normal,
                        bound: local_cap * self.cap_apothem,
                    });
                }
            }
            rows.extend(self.dofs.sign_rows(&self.layout.positions));
            let (step, _) = self.dofs.project(&proposal, &rows, step_cap)?;
            let before = self.layout.positions.clone();
            let mut step_max = 0.0_f64;
            for (point, delta) in self.layout.positions.iter_mut().zip(step) {
                point[0] += delta[0];
                point[1] += delta[1];
                step_max = step_max.max(delta[0].hypot(delta[1]));
            }
            for (label, force) in self.layout.labels.iter_mut().zip(label_forces) {
                if let Some(center) = label.as_mut().and_then(|label| label.center.as_mut()) {
                    let delta = force * (0.045 * stride as f64);
                    let delta = delta * (cap / delta.magnitude().max(cap));
                    center[0] += delta.x;
                    center[1] += delta.y;
                }
            }
            self.dofs.validate(&self.layout.positions)?;
            self.iterations += 1;
            max_move = step_max;
            if !has_drag {
                let last = effective_epoch + 1 == self.config.steps;
                // Level and refine as the batch solver does. A steered drawing
                // keeps turning within the cap: snapping to the optimum on the
                // last step would undo the steering in one jump.
                if self.config.level && self.layout.levelable() {
                    let limit = if last && !self.steered {
                        f64::INFINITY
                    } else {
                        cap
                    };
                    self.layout
                        .level(&self.pull, &self.dofs, &self.initial, limit);
                    // The turn adds to the step: report how far points went.
                    max_move = (self.layout.positions.iter())
                        .zip(&before)
                        .map(|(point, start)| (point[0] - start[0]).hypot(point[1] - start[1]))
                        .fold(0.0, f64::max);
                }
                if effective_epoch.is_multiple_of(25) || last {
                    self.layout.flip_labels(&self.model, self.config);
                    if self.config.external_max_points > 0 && effective_epoch > 0 {
                        let removed = self.layout.contract_external(
                            self.config,
                            &self.eligible,
                            &self.initial,
                        );
                        let inserted = self.layout.insert_external(self.config, &self.eligible);
                        if !removed.is_empty() || inserted > 0 {
                            self.brake.refine(&removed, self.layout.positions.len());
                            self.dofs = MovementDofs::new(
                                &self.layout.constraints,
                                self.layout.nodes_fixed,
                            )?;
                            self.dofs.validate(&self.layout.positions)?;
                            self.model = self.layout.model(
                                &self.flexible,
                                self.config.parallel_attraction_balance,
                                self.config.edge_repulsion,
                            );
                        }
                    }
                }
                self.epoch = (self.epoch + stride).min(self.config.steps);
            }
        }
        self.last_max_movement = max_move;
        Ok(max_move)
    }

    #[must_use]
    pub fn node_positions(&self) -> Vec<[f64; 2]> {
        self.layout
            .node_points
            .iter()
            .map(|&pt| self.layout.positions[pt])
            .collect()
    }

    #[must_use]
    pub fn route_polylines(&self) -> Vec<Vec<[f64; 2]>> {
        self.layout
            .routes
            .iter()
            .map(|route| route.iter().map(|&pt| self.layout.positions[pt]).collect())
            .collect()
    }

    #[must_use]
    pub fn epoch(&self) -> usize {
        self.epoch
    }

    #[must_use]
    pub fn iterations(&self) -> usize {
        self.iterations
    }

    #[must_use]
    pub fn done(&self) -> bool {
        self.drag_targets.is_empty() && self.epoch >= self.config.steps
    }

    #[must_use]
    pub fn max_movement(&self) -> f64 {
        self.last_max_movement
    }

    #[must_use]
    pub fn layout(&self) -> &ImpredLayout {
        &self.layout
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const FIXTURES: [(&str, &str); 4] = [
        (
            "higgs-sunset",
            include_str!("impred/fixtures/higgs-sunset.json"),
        ),
        (
            "xs-scattering",
            include_str!("impred/fixtures/xs-extra-higgs-scattering.json"),
        ),
        (
            "eight-gluon-ladder",
            include_str!("impred/fixtures/multi-leg-eight-gluon-ladder.json"),
        ),
        (
            "nonplanar-k5",
            include_str!("impred/fixtures/nonplanar-gluon-k5.json"),
        ),
    ];

    #[derive(Deserialize)]
    struct ForceSample {
        progress: f64,
        forces: Vec<[f64; 2]>,
    }
    #[derive(Deserialize)]
    struct Fixture {
        layout: ImpredLayout,
        config: ImpredConfig,
        forces: Vec<ForceSample>,
        separators: Vec<Halfplane>,
        final_state: FinalState,
    }

    #[derive(Deserialize)]
    struct FinalState {
        routes: Vec<Vec<[f64; 2]>>,
        insertions: usize,
        removals: usize,
    }

    #[test]
    fn native_forces_and_separators_match_frozen_python_reference() {
        for (name, source) in FIXTURES {
            let fixture: Fixture = serde_json::from_str(source).unwrap();
            let layout = fixture.layout;
            layout.validate().unwrap();
            let crossed: BTreeSet<_> = layout
                .geometry()
                .crossings
                .iter()
                .flat_map(|&(a, b)| [a.0, b.0])
                .collect();
            let flexible: Vec<_> = layout
                .routes
                .iter()
                .enumerate()
                .map(|(edge, route)| {
                    !crossed.contains(&edge) && (layout.external[edge].is_some() || route.len() > 2)
                })
                .collect();
            let model = layout.model(
                &flexible,
                fixture.config.parallel_attraction_balance,
                fixture.config.edge_repulsion,
            );
            let pairs = layout.point_segments(&model);
            let pull: Vec<_> = layout
                .pull_scales
                .iter()
                .map(|value| {
                    fixture.config.pull
                        * fixture.config.target
                        * value.powf(fixture.config.pull_balance)
                })
                .collect();
            for sample in fixture.forces {
                let actual = layout.forces(&model, &pairs, fixture.config, sample.progress, &pull);
                for (point, (actual, expected)) in actual.iter().zip(&sample.forces).enumerate() {
                    let expected = Vector2::from(*expected);
                    let tolerance = 1e-11 * expected.magnitude().max(1.0);
                    assert!(
                        (*actual - expected).magnitude() <= tolerance,
                        "{name} point {point} at {}: {actual:?} != {expected:?}",
                        sample.progress
                    );
                }
            }
            let actual = layout.separators(&model, &pairs, f64::INFINITY);
            assert_eq!(actual.len(), fixture.separators.len(), "{name}");
            let mut used = vec![false; fixture.separators.len()];
            for row in actual {
                let found = fixture
                    .separators
                    .iter()
                    .enumerate()
                    .position(|(i, expected)| {
                        !used[i]
                            && row.point == expected.point
                            && (Vector2::from(row.normal) - Vector2::from(expected.normal))
                                .magnitude()
                                < 1e-12
                            && (row.bound - expected.bound).abs() < 1e-12
                    });
                let Some(index) = found else {
                    panic!("{name} separator missing from reference: {row:?}");
                };
                used[index] = true;
            }
        }
    }

    #[test]
    fn infinite_diagnostic_cap_retains_even_infinite_bound_rows() {
        let layout = dangling(&[[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [1e200, 0.0]]);
        let model = layout.model(&[true], 1.0, 1.0);
        let pairs = layout.point_segments(&model);
        let rows = layout.separators(&model, &pairs, f64::INFINITY);
        assert!(rows.iter().any(|row| row.bound.is_infinite()));
        assert_eq!(
            rows.len(),
            3 * pairs.len() + layout.positions.len() * (layout.positions.len() - 1)
        );
    }

    #[test]
    fn omitted_separators_are_satisfied_at_every_component_cap_corner() {
        for (name, source) in FIXTURES {
            let fixture: Fixture = serde_json::from_str(source).unwrap();
            let layout = fixture.layout;
            let model = layout.model(&vec![false; layout.routes.len()], 1.0, 1.0);
            let pairs = layout.point_segments(&model);
            let full = layout.separators(&model, &pairs, f64::INFINITY);
            let key =
                |row: &Halfplane| (row.point, row.normal.map(f64::to_bits), row.bound.to_bits());
            let mut omitted = 0;
            for cap in [f64::from_bits(1), f64::MIN_POSITIVE, 0.001, 0.1, 1.0] {
                let retained: BTreeSet<_> = layout
                    .separators(&model, &pairs, cap)
                    .iter()
                    .map(key)
                    .collect();
                for row in full.iter().filter(|row| !retained.contains(&key(row))) {
                    omitted += 1;
                    // A linear separator attains its box maximum at a corner.
                    // Test the actual floating-point evaluation, including caps
                    // so small that the Euclidean norm would underflow.
                    for x in [-2.0 * cap, 2.0 * cap] {
                        for y in [-2.0 * cap, 2.0 * cap] {
                            assert!(
                                row.normal[0] * x + row.normal[1] * y <= row.bound,
                                "{name}: omitted {row:?} rejects the certified corner {x},{y}"
                            );
                        }
                    }
                }
            }
            assert!(omitted > 0, "{name}: fixture must exercise far-row pruning");
        }
    }

    #[test]
    fn complete_relaxation_matches_the_accepted_python_layouts() {
        for (name, source) in FIXTURES {
            let mut fixture: Fixture = serde_json::from_str(source).unwrap();
            // The frozen reference integrates without the overshoot brake.
            fixture.config.reversal_damping = false;
            let report = fixture.layout.solve(fixture.config).unwrap();
            assert_eq!(report.iterations, fixture.config.steps, "{name}");
            assert_eq!(
                report.inserted_points, fixture.final_state.insertions,
                "{name}"
            );
            assert_eq!(
                report.removed_points, fixture.final_state.removals,
                "{name}"
            );
            assert_eq!(
                fixture.layout.routes.len(),
                fixture.final_state.routes.len(),
                "{name}"
            );
            // Near active separator intersections, roundoff can amplify along
            // the nonplanar trajectory while all movement certificates hold.
            let tolerance = if name == "nonplanar-k5" { 1e-6 } else { 1e-9 };
            for (edge, (route, expected)) in fixture
                .layout
                .routes
                .iter()
                .zip(fixture.final_state.routes)
                .enumerate()
            {
                assert_eq!(route.len(), expected.len(), "{name} edge {edge}");
                for (&point, expected) in route.iter().zip(expected) {
                    let distance =
                        (fixture.layout.point(point) - Vector2::from(expected)).magnitude();
                    assert!(
                        distance <= tolerance,
                        "{name} edge {edge}: coordinate difference {distance}"
                    );
                }
            }
        }
    }

    #[test]
    fn larger_steps_preserve_routes_and_cooling_checkpoints() {
        // Shifting the same K5 changes rounding near active separators. Move
        // the constraint origins with the points to preserve the physical input.
        let mut shifted_k5: Fixture = serde_json::from_str(FIXTURES[3].1).unwrap();
        for (point, record) in shifted_k5
            .layout
            .positions
            .iter_mut()
            .zip(&mut shifted_k5.layout.constraints)
        {
            for xy in [point, &mut record.reference, &mut record.shift] {
                xy[0] += 4.0;
                xy[1] -= 4.0;
            }
        }
        let fixtures = FIXTURES
            .into_iter()
            .map(|(name, source)| (name, serde_json::from_str::<Fixture>(source).unwrap()));
        for (name, fixture) in fixtures.chain([("translated nonplanar-k5", shifted_k5)]) {
            let mut reference = fixture.layout.clone();
            let mut accelerated = fixture.layout;
            let mut reference_progress = Vec::new();
            let reference_report = reference
                .solve_with_progress(fixture.config, |epoch, _| {
                    reference_progress.push(epoch);
                    Ok(())
                })
                .unwrap();
            let mut accelerated_progress = Vec::new();
            let report = accelerated
                .solve_with_progress(
                    ImpredConfig {
                        step_scale: 2,
                        ..fixture.config
                    },
                    |epoch, _| {
                        accelerated_progress.push(epoch);
                        Ok(())
                    },
                )
                .unwrap();
            assert!(
                report.iterations < 3 * reference_report.iterations / 4,
                "{name}"
            );
            assert_eq!(reference_progress, accelerated_progress, "{name}");
            assert_eq!(
                reference_report.geometry_checks, report.geometry_checks,
                "{name}"
            );
            assert_eq!(reference.routes, accelerated.routes, "{name}");
            assert_eq!(reference.geometry(), accelerated.geometry(), "{name}");

            // Translation does not change the rendered shape. Retain a tight
            // physical-distance bound on every vertex and route point, without
            // permitting rotation, scaling, or a change of route correspondence.
            let translation = reference
                .node_points
                .iter()
                .fold(Vector2::zero(), |sum, &p| {
                    sum + accelerated.point(p) - reference.point(p)
                })
                / reference.node_points.len() as f64;
            for point in 0..reference.positions.len() {
                let error =
                    (accelerated.point(point) - translation - reference.point(point)).magnitude();
                assert!(
                    error < 0.01 * fixture.config.target,
                    "{name}: point {point} moved {error}"
                );
            }
        }
    }

    #[test]
    fn levelling_reaches_the_external_pull_optimum_within_constraints() {
        let fixture: Fixture = serde_json::from_str(FIXTURES[3].1).unwrap();
        let config = ImpredConfig {
            steps: 200,
            ..fixture.config
        };
        let pull: Vec<_> = fixture
            .layout
            .pull_scales
            .iter()
            .map(|scale| config.pull * config.target * scale.powf(config.pull_balance))
            .collect();
        // Tilt the drawing together with its directed references. Overdamped
        // forces alone do not turn it back within a short schedule.
        let (sin, cos) = 25_f64.to_radians().sin_cos();
        let turn = |[x, y]: [f64; 2]| [cos * x - sin * y, sin * x + cos * y];
        let mut tilted = fixture.layout;
        for point in &mut tilted.positions {
            *point = turn(*point);
        }
        for record in &mut tilted.constraints {
            record.reference = turn(record.reference);
        }
        assert!(tilted.levelable());

        let mut drifting = tilted.clone();
        drifting
            .solve(ImpredConfig {
                level: false,
                ..config
            })
            .unwrap();
        let residual = drifting.pull_rotation(&pull);
        assert!(residual.abs() > 1_f64.to_radians(), "residual {residual}");

        let mut levelled = tilted.clone();
        levelled
            .solve(ImpredConfig {
                level: true,
                ..config
            })
            .unwrap();
        let residual = levelled.pull_rotation(&pull);
        assert!(residual.abs() < 1e-9, "residual {residual}");

        // Shared-coordinate external groups define the drawing frame.
        let aligned: Fixture = serde_json::from_str(FIXTURES[2].1).unwrap();
        assert!(!aligned.layout.levelable());
    }

    #[test]
    fn integration_stride_handles_small_budgets_and_rejects_zero_scale() {
        let fixture: Fixture = serde_json::from_str(FIXTURES[0].1).unwrap();
        let accelerated = ImpredConfig {
            step_scale: 2,
            ..fixture.config
        };
        assert_eq!(accelerated.integration_stride(750), 1);
        assert_eq!(accelerated.integration_stride(751), 2);
        assert_eq!(accelerated.integration_stride(774), 1);
        assert_eq!(accelerated.integration_stride(775), 1);
        for steps in [0, 1, 2, 24, 25, 26, 100, 101] {
            let mut layout = fixture.layout.clone();
            let mut progress = Vec::new();
            let report = layout
                .solve_with_progress(
                    ImpredConfig {
                        steps,
                        step_scale: usize::MAX,
                        ..fixture.config
                    },
                    |epoch, _| {
                        progress.push(epoch);
                        Ok(())
                    },
                )
                .unwrap();
            assert!(report.iterations <= steps);
            if steps == 0 {
                assert!(progress.is_empty());
            } else {
                assert_eq!(progress.last(), Some(&steps));
            }
        }
        assert!(ImpredConfig {
            step_scale: 0,
            ..fixture.config
        }
        .validate()
        .is_err());
    }

    fn dangling(points: &[[f64; 2]]) -> ImpredLayout {
        ImpredLayout {
            positions: points.to_vec(),
            routes: vec![(0..points.len()).collect()],
            node_points: vec![0],
            anchor_points: vec![points.len() - 1],
            external: vec![Some(ExternalFlow::Outgoing)],
            constraints: points
                .iter()
                .map(|&reference| PointRecord {
                    constraints: [AxisConstraint::Free, AxisConstraint::Free],
                    shift: [0.0, 0.0],
                    reference,
                    fixed_axes: [false, false],
                    is_node: false,
                })
                .collect(),
            pull_scales: vec![1.0],
            samples: (0..points.len())
                .map(|i| i > 0 && i + 1 < points.len())
                .collect(),
            nodes_fixed: false,
            labels: Vec::new(),
            edge_lengths: Vec::new(),
        }
    }

    #[test]
    fn external_length_scales_dangling_equilibrium_proportionally() {
        let base = ImpredConfig {
            steps: 250,
            ..ImpredConfig::default()
        };
        let mut short = dangling(&[[0.0, 0.0], [1.5, 0.0]]);
        short.solve(base).unwrap();
        let short_len = (short.point(1) - short.point(0)).magnitude();

        let stretched_cfg = ImpredConfig {
            external_length: 2.0,
            ..base
        };
        let mut long = dangling(&[[0.0, 0.0], [1.5, 0.0]]);
        long.solve(stretched_cfg).unwrap();
        let long_len = (long.point(1) - long.point(0)).magnitude();

        assert!(
            (long_len / short_len - 2.0).abs() < 0.05,
            "expected ~2x external length, got short={short_len}, long={long_len}"
        );
    }

    #[test]
    fn subdivision_retains_charge_budget_and_serial_compliance() {
        let config = ImpredConfig::default();
        let mut layout = dangling(&[[0.0, 0.0], [8.0, 0.0]]);
        let before = layout.segment_forces(&layout.model(&[true], 1.0, 1.0), config, 1.0);
        assert_eq!(layout.insert_external(config, &[true]), 1);
        assert_eq!(layout.routes[0], vec![0, 2, 1]);
        assert_eq!(layout.positions[2], [4.0, 0.0]);
        let model = layout.model(&[true], 1.0, 1.0);
        assert!(model
            .pair_weights
            .iter()
            .flatten()
            .all(|&value| value == 0.0));
        let after = layout.segment_forces(&model, config, 1.0);
        assert_eq!(after[0], before[0] * 0.25);
        assert_eq!(after[2], Vector2::zero());
    }

    #[test]
    fn contraction_cannot_sweep_across_an_isolated_physical_vertex() {
        let config = ImpredConfig::default();
        let mut layout = dangling(&[[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]]);
        let isolated = layout.positions.len();
        layout.positions.push([1.0, 0.25]);
        layout.samples.push(false);
        layout.node_points.push(isolated);
        layout.constraints.push(PointRecord {
            constraints: [AxisConstraint::Free, AxisConstraint::Free],
            shift: [0.0, 0.0],
            reference: [1.0, 0.25],
            fixed_axes: [false, false],
            is_node: true,
        });
        let geometry = layout.geometry();
        assert!(layout
            .contract_external(config, &[true], &geometry)
            .is_empty());
        assert_eq!(layout.routes[0], vec![0, 1, 2]);
        layout.positions[isolated] = [1.0, 2.0];
        assert_eq!(layout.contract_external(config, &[true], &geometry), [1]);
        assert_eq!(layout.routes[0], vec![0, 1]);
        assert_eq!(layout.node_points, vec![0, 2]);
        assert_eq!(layout.anchor_points, vec![1]);
    }

    #[test]
    fn impred_session_steps_drags_and_pins_without_crossings() {
        let fixture: Fixture = serde_json::from_str(FIXTURES[0].1).expect("higgs-sunset fixture");
        let initial = fixture.layout.geometry();
        let mut session =
            ImpredLayoutSession::new(fixture.layout, fixture.config).expect("session init");
        let mv = session.step(5).expect("step 5");
        assert!(mv >= 0.0);
        assert_eq!(session.iterations(), 5);
        assert!(session.layout().geometry().certify(&initial).is_ok());

        // Drag vertex 0 strongly and ensure planarity/crossing certificate still holds.
        let p0 = session.node_positions()[0];
        session.set_drag(0, p0[0] + 1.5, p0[1] + 1.0);
        session.step(6).expect("drag step");
        assert!(session.layout().geometry().certify(&initial).is_ok());

        // Drag an edge midpoint / dangling tip and ensure planarity/crossing certificate holds.
        let r0 = session.route_polylines()[0].clone();
        let mid = r0[r0.len() / 2];
        session.set_drag_edge(0, mid[0] + 0.8, mid[1] + 0.9);
        session.step(4).expect("edge drag step");
        assert!(session.layout().geometry().certify(&initial).is_ok());
        session.clear_drag();

        // Pin vertex 0 and verify it stays fixed across subsequent steps.
        session.set_pinned(0, true).expect("pin node 0");
        assert!(session.is_pinned(0));
        let pinned_pos = session.node_positions()[0];
        session.step(4).expect("post-pin step");
        let after_pos = session.node_positions()[0];
        assert!((after_pos[0] - pinned_pos[0]).abs() < 1e-9);
        assert!((after_pos[1] - pinned_pos[1]).abs() < 1e-9);
    }

    /// Direction reversals of drawing points between successive session
    /// steps, counted where both steps exceed a thousandth of the spacing.
    #[derive(Debug, Default)]
    struct Motion {
        steps: usize,
        reversals: usize,
        /// Sum of the shorter step of each reversal, in units of the spacing.
        reversed: f64,
        /// Largest displacement of the last step.
        last: f64,
    }

    fn motion(session: &mut ImpredLayoutSession, max_steps: usize) -> Motion {
        let target = session.config.target;
        let mut motion = Motion::default();
        let mut previous: Option<Vec<Vector2<f64>>> = None;
        for _ in 0..max_steps {
            if session.done() {
                break;
            }
            let before = session.layout().positions.clone();
            motion.last = session.step(1).unwrap();
            motion.steps += 1;
            let after = &session.layout().positions;
            if after.len() != before.len() {
                previous = None;
                continue;
            }
            let step: Vec<Vector2<f64>> = after
                .iter()
                .zip(&before)
                .map(|(&a, &b)| Vector2::from(a) - Vector2::from(b))
                .collect();
            if let Some(previous) = &previous {
                for (a, b) in step.iter().zip(previous) {
                    let (na, nb) = (a.magnitude(), b.magnitude());
                    if na > 1e-3 * target && nb > 1e-3 * target && a.dot(*b) < -0.5 * na * nb {
                        motion.reversals += 1;
                        motion.reversed += na.min(nb) / target;
                    }
                }
            }
            previous = Some(step);
        }
        motion
    }

    /// The playground's schedule on every fixture: 500 steps at stride two.
    fn live_config(fixture: &Fixture) -> ImpredConfig {
        ImpredConfig {
            steps: 500,
            step_scale: 2,
            level: true,
            ..fixture.config
        }
    }

    /// A change of solver settings applied to a fixture's configuration.
    type Adjustment = fn(ImpredConfig) -> ImpredConfig;

    /// Settings that oscillate without the brake: small spacing on a seed
    /// drawn at the default scale, and springs, clearance and vertex-edge
    /// repulsion far stiffer than the step allows.
    const DAMPING_VARIANTS: [(&str, Adjustment); 3] = [
        ("live", |config| config),
        ("small spacing", |config| ImpredConfig {
            target: 0.96,
            ..config
        }),
        ("stiff", |config| ImpredConfig {
            attraction: 6.25,
            edge_clearance: 1.2,
            node_edge_strength: 12.0,
            ..config
        }),
    ];

    /// Reversals while solving, holding a drag, and settling after release.
    fn interactive_motion(layout: ImpredLayout, config: ImpredConfig) -> [Motion; 3] {
        let initial = layout.geometry();
        let mut session = ImpredLayoutSession::new(layout, config).unwrap();
        let solve = motion(&mut session, 10_000);
        let [x, y] = session.node_positions()[0];
        session.set_drag(0, x + 0.5 * config.target, y + 0.3 * config.target);
        motion(&mut session, 60);
        let hold = motion(&mut session, 100);
        session.clear_drag();
        let release = motion(&mut session, 10_000);
        assert!(session.done());
        session.layout().geometry().certify(&initial).unwrap();
        [solve, hold, release]
    }

    #[test]
    fn reversal_brake_halves_on_sign_changes_and_recovers() {
        let mut brake = ReversalBrake::new(2);
        let mut proposal = [[1.0, 2.0], [3.0, -1.0]];
        brake.damp(&mut proposal);
        assert_eq!(proposal, [[1.0, 2.0], [3.0, -1.0]]);
        // Only the reversed coordinate loses gain.
        let mut proposal = [[-1.0, 2.0], [3.0, -1.0]];
        brake.damp(&mut proposal);
        assert_eq!(proposal, [[-0.5, 2.0], [3.0, -1.0]]);
        for _ in 0..10 {
            let sign = -brake.forces[0][0].signum();
            brake.damp(&mut [[sign, 0.0], [0.0, 0.0]]);
        }
        assert_eq!(brake.gains[0][0], ReversalBrake::FLOOR);
        // A zero force neither brakes nor reverses its successor.
        assert_eq!(brake.gains[1], [1.0, 1.0]);
        let sign = brake.forces[0][0].signum();
        let mut proposal = [[sign, 0.0], [0.0, 0.0]];
        brake.damp(&mut proposal);
        assert_eq!(
            proposal[0][0],
            sign * ReversalBrake::FLOOR * ReversalBrake::GROWTH
        );
        for _ in 0..60 {
            brake.damp(&mut [[sign, 0.0], [0.0, 0.0]]);
        }
        assert_eq!(brake.gains[0][0], 1.0);

        // Refinement keeps the surviving history and appends fresh points.
        brake.gains = vec![[0.5; 2], [0.25; 2]];
        brake.refine(&[0], 3);
        assert_eq!(brake.gains, [[0.25; 2], [1.0; 2], [1.0; 2]]);
        assert_eq!(brake.forces.len(), 3);
        brake.reset();
        assert_eq!(brake.gains, [[1.0; 2]; 3]);
        assert_eq!(brake.forces, [[0.0; 2]; 3]);
    }

    #[test]
    fn reversal_damping_stops_overshoot_while_solving_dragging_and_settling() {
        for (name, source) in FIXTURES {
            let fixture: Fixture = serde_json::from_str(source).unwrap();
            for (variant, adjust) in DAMPING_VARIANTS {
                let config = adjust(live_config(&fixture));
                let free = interactive_motion(
                    fixture.layout.clone(),
                    ImpredConfig {
                        reversal_damping: false,
                        ..config
                    },
                );
                let damped = interactive_motion(fixture.layout.clone(), config);
                for (phase, (free, damped)) in ["solve", "hold", "release"]
                    .into_iter()
                    .zip(free.iter().zip(&damped))
                {
                    println!(
                        "{name} {variant} {phase}: reversals {} -> {}, reversed path {:.4} -> {:.4} spacings",
                        free.reversals, damped.reversals, free.reversed, damped.reversed
                    );
                    assert!(
                        damped.reversed <= 0.05 + 0.02 * free.reversed,
                        "{name} {variant} {phase}: {damped:?} against {free:?}"
                    );
                    // Where the undamped solver visibly swings, the brake removes
                    // nearly all of it.
                    if free.reversed > 1.0 {
                        assert!(
                            50.0 * damped.reversed < free.reversed,
                            "{name} {variant} {phase}: {damped:?} against {free:?}"
                        );
                    }
                }
            }
        }
    }

    /// The k5 fixture turned with its directed references, so levelling has a
    /// large rotation to make.
    fn tilted_k5() -> (ImpredLayout, ImpredConfig) {
        let fixture: Fixture = serde_json::from_str(FIXTURES[3].1).unwrap();
        let (sin, cos) = 25_f64.to_radians().sin_cos();
        let turn = |[x, y]: [f64; 2]| [cos * x - sin * y, sin * x + cos * y];
        let mut layout = fixture.layout.clone();
        for point in &mut layout.positions {
            *point = turn(*point);
        }
        for record in &mut layout.constraints {
            record.reference = turn(record.reference);
        }
        assert!(layout.levelable());
        (layout, live_config(&fixture))
    }

    #[test]
    fn live_session_reproduces_the_batch_layout_exactly() {
        let fixtures = FIXTURES.into_iter().map(|(name, source)| {
            let fixture: Fixture = serde_json::from_str(source).unwrap();
            let config = live_config(&fixture);
            (name, fixture.layout, config)
        });
        let (tilted, tilted_config) = tilted_k5();
        for (name, layout, base) in fixtures.chain([("tilted nonplanar-k5", tilted, tilted_config)])
        {
            for (variant, adjust) in DAMPING_VARIANTS {
                let config = adjust(base);
                let mut batch = layout.clone();
                let report = batch.solve(config).unwrap();
                let mut repeated = layout.clone();
                repeated.solve(config).unwrap();
                assert_eq!(batch.positions, repeated.positions, "{name} {variant}");

                let mut session = ImpredLayoutSession::new(layout.clone(), config).unwrap();
                while !session.done() {
                    session.step(7).unwrap();
                }
                assert_eq!(session.iterations(), report.iterations, "{name} {variant}");
                assert_eq!(session.layout().routes, batch.routes, "{name} {variant}");
                assert_eq!(
                    session.layout().positions,
                    batch.positions,
                    "{name} {variant}"
                );
            }
        }
    }

    #[test]
    fn levelling_follows_the_pull_optimum_without_jumps() {
        let (layout, config) = tilted_k5();
        let pull: Vec<_> = layout
            .pull_scales
            .iter()
            .map(|scale| config.pull * config.target * scale.powf(config.pull_balance))
            .collect();
        let mut session = ImpredLayoutSession::new(layout, config).unwrap();
        while !session.done() {
            let epoch = session.epoch();
            let stride = config.integration_stride(epoch);
            let cap = config.displacement_cap(config.progress(epoch), stride);
            let before = session.layout().positions.clone();
            session.step(1).unwrap();
            let shift = session
                .layout()
                .positions
                .iter()
                .zip(&before)
                .map(|(&a, &b)| (Vector2::from(a) - Vector2::from(b)).magnitude())
                .fold(0.0, f64::max);
            // One capped force step and one capped turn; only the last step
            // may complete the turn exactly.
            if !session.done() {
                assert!(
                    shift <= 2.0 * cap * (1.0 + 1e-9),
                    "epoch {epoch}: {shift} > 2 * {cap}"
                );
            }
        }
        let residual = session.layout().pull_rotation(&pull);
        assert!(residual.abs() < 1e-9, "residual {residual}");
    }

    #[test]
    fn settled_sessions_cool_to_rest_after_a_released_drag() {
        for (name, source) in FIXTURES {
            let fixture: Fixture = serde_json::from_str(source).unwrap();
            for (variant, adjust) in [DAMPING_VARIANTS[0], DAMPING_VARIANTS[2]] {
                let [free, damped] = [false, true].map(|damping| {
                    let config = ImpredConfig {
                        reversal_damping: damping,
                        ..adjust(live_config(&fixture))
                    };
                    let mut layout = fixture.layout.clone();
                    layout.solve(config).unwrap();
                    let mut session = ImpredLayoutSession::new(layout, config).unwrap();
                    session.set_settled();
                    assert_eq!(session.step(5).unwrap(), 0.0, "{name} {variant}");
                    let [x, y] = session.node_positions()[0];
                    session.set_drag(0, x + 0.5 * config.target, y + 0.3 * config.target);
                    session.step(60).unwrap();
                    let hold = motion(&mut session, 100);
                    session.clear_drag();
                    let release = motion(&mut session, 10_000);
                    assert!(session.done(), "{name} {variant}");
                    // Even an undamped swing ends at the final cap floor, not
                    // at the drag-time bound: one capped force step and one
                    // capped levelling turn, which a steered session never
                    // completes in a single jump.
                    let floor = config.displacement_cap(1.0, 1);
                    assert!(
                        release.last <= 2.0 * floor * (1.0 + 1e-9),
                        "{name} {variant} damping={damping}: {release:?} against floor {floor}"
                    );
                    [hold, release]
                });
                for (free, damped) in free.iter().zip(&damped) {
                    assert!(
                        damped.reversed <= 0.05 + 0.02 * free.reversed,
                        "{name} {variant}: {damped:?} against {free:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn fresh_subdivisions_survive_the_next_contraction() {
        let config = ImpredConfig::default();
        // Just past the subdivision length, the new sample's chord is still
        // longer than the contraction chord, so refinement cannot toggle it.
        let length = config.target * config.split_length_ratio * 1.001;
        let mut layout = dangling(&[[0.0, 0.0], [length, 0.0]]);
        assert_eq!(layout.insert_external(config, &[true]), 1);
        let geometry = layout.geometry();
        assert!(layout
            .contract_external(config, &[true], &geometry)
            .is_empty());
        assert_eq!(layout.routes[0], [0, 2, 1]);
    }

    #[test]
    fn refinement_changes_each_route_at_most_once_each_way() {
        for (name, source) in FIXTURES {
            let fixture: Fixture = serde_json::from_str(source).unwrap();
            for config in [fixture.config, live_config(&fixture)] {
                let mut session = ImpredLayoutSession::new(fixture.layout.clone(), config).unwrap();
                let lengths = |session: &ImpredLayoutSession| -> Vec<usize> {
                    session.layout().routes.iter().map(Vec::len).collect()
                };
                let mut previous = lengths(&session);
                let mut changes = vec![Vec::new(); previous.len()];
                while !session.done() {
                    session.step(1).unwrap();
                    let current = lengths(&session);
                    for (edge, (now, before)) in current.iter().zip(&previous).enumerate() {
                        if now != before {
                            let grew = now > before;
                            if changes[edge].last() != Some(&grew) {
                                changes[edge].push(grew);
                            }
                        }
                    }
                    previous = current;
                }
                for (edge, changes) in changes.iter().enumerate() {
                    assert!(
                        changes.len() <= 2,
                        "{name} edge {edge} toggles: {changes:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn edge_repulsion_scales_only_pairs_of_edge_points() {
        for (name, source) in FIXTURES {
            let fixture: Fixture = serde_json::from_str(source).unwrap();
            // The frozen fixtures predate the option and keep its default.
            assert_eq!(fixture.config.edge_repulsion.to_bits(), 1.0f64.to_bits());
            let layout = fixture.layout;
            let flexible = vec![true; layout.routes.len()];
            let base = layout.model(&flexible, 1.0, 1.0);
            let scaled = layout.model(&flexible, 1.0, 2.5);
            let mut edge_points = layout.samples.clone();
            for (edge, route) in layout.routes.iter().enumerate() {
                if layout.external[edge].is_some() {
                    edge_points[layout.anchor_points[edge]] = true;
                }
                assert!(route.iter().all(|&point| point < edge_points.len()));
            }
            let mut scaled_pairs = 0;
            for (i, (base, scaled)) in base
                .pair_weights
                .iter()
                .zip(&scaled.pair_weights)
                .enumerate()
            {
                for (j, (&base, &scaled)) in base.iter().zip(scaled).enumerate() {
                    if edge_points[i] && edge_points[j] {
                        assert_eq!(scaled.to_bits(), (base * 2.5).to_bits(), "{name} {i}-{j}");
                        scaled_pairs += usize::from(base != 0.0);
                    } else {
                        assert_eq!(scaled.to_bits(), base.to_bits(), "{name} {i}-{j}");
                    }
                }
            }
            assert!(scaled_pairs > 0, "{name} has no repelling edge points");
        }
    }

    #[test]
    fn default_edge_repulsion_reproduces_the_baseline_bit_for_bit() {
        let fixture: Fixture = serde_json::from_str(FIXTURES[1].1).unwrap();
        let mut baseline = fixture.layout.clone();
        baseline.solve(fixture.config).unwrap();
        let mut explicit = fixture.layout;
        explicit
            .solve(ImpredConfig {
                edge_repulsion: 1.0,
                ..fixture.config
            })
            .unwrap();
        assert_eq!(explicit.routes, baseline.routes);
        for (left, right) in explicit.positions.iter().zip(&baseline.positions) {
            assert_eq!(left.map(f64::to_bits), right.map(f64::to_bits));
        }
    }

    #[test]
    fn edge_repulsion_must_be_finite_and_nonnegative() {
        for edge_repulsion in [0.0, 0.25, 1.0, 4.0] {
            ImpredConfig {
                edge_repulsion,
                ..ImpredConfig::default()
            }
            .validate()
            .unwrap();
        }
        for edge_repulsion in [-0.1, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(ImpredConfig {
                edge_repulsion,
                ..ImpredConfig::default()
            }
            .validate()
            .is_err());
        }
    }

    /// Solve the Higgs sunset, a three-edge bubble with two legs, and measure
    /// the bubble width relative to the vertex distance and the smallest angle
    /// between neighbouring edges at either vertex.
    fn sunset_shape(edge_repulsion: f64) -> (f64, f64) {
        let mut fixture: Fixture = serde_json::from_str(FIXTURES[0].1).unwrap();
        fixture
            .layout
            .solve(ImpredConfig {
                edge_repulsion,
                ..fixture.config
            })
            .unwrap();
        let layout = fixture.layout;
        assert!(
            layout.geometry().crossings.is_empty(),
            "edge repulsion {edge_repulsion} crosses"
        );
        assert!(layout
            .positions
            .iter()
            .flatten()
            .all(|value| value.is_finite()));
        let [first, second] = [layout.node_points[0], layout.node_points[1]];
        let (a, b) = (layout.point(first), layout.point(second));
        let axis = (b - a).normalize();
        let normal = Vector2::new(-axis.y, axis.x);
        let offsets: Vec<f64> = layout
            .routes
            .iter()
            .enumerate()
            .filter(|(edge, _)| layout.external[*edge].is_none())
            .map(|(_, route)| (layout.point(route[route.len() / 2]) - a).dot(normal))
            .collect();
        let width = offsets.iter().copied().fold(f64::NEG_INFINITY, f64::max)
            - offsets.iter().copied().fold(f64::INFINITY, f64::min);
        let mut smallest_angle = f64::INFINITY;
        for node in [first, second] {
            let mut angles: Vec<f64> = layout
                .routes
                .iter()
                .filter_map(|route| {
                    let neighbour = if route[0] == node {
                        route[1]
                    } else if *route.last().unwrap() == node {
                        route[route.len() - 2]
                    } else {
                        return None;
                    };
                    let direction = layout.point(neighbour) - layout.point(node);
                    Some(direction.y.atan2(direction.x))
                })
                .collect();
            angles.sort_by(f64::total_cmp);
            let wrap = angles[0] + std::f64::consts::TAU - angles[angles.len() - 1];
            for gap in angles
                .windows(2)
                .map(|pair| pair[1] - pair[0])
                .chain([wrap])
            {
                smallest_angle = smallest_angle.min(gap);
            }
        }
        (width / (b - a).magnitude(), smallest_angle.to_degrees())
    }

    #[test]
    fn edge_repulsion_widens_bubbles_and_spreads_incident_edges() {
        let shapes = [0.2, 1.0, 3.0].map(sunset_shape);
        eprintln!("sunset (bubble width / vertex distance, smallest angle): {shapes:?}");
        for pair in shapes.windows(2) {
            let ((narrow, tight), (wide, open)) = (pair[0], pair[1]);
            assert!(wide > narrow * 1.05, "bubble width {shapes:?}");
            assert!(open > tight + 1.0, "incident angles {shapes:?}");
        }
    }
}
