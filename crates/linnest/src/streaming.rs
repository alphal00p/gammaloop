use std::marker::PhantomData;

use cgmath::{Point2, Vector2, Zero};
use figment::providers::Serialized;
use figment::{Figment, Profile};
use linnet::half_edge::involution::{EdgeIndex, EdgeVec, Flow, HedgePair, HedgeVec};
use linnet::half_edge::layout::force::{ForceLayoutSession, ForceLayoutSnapshot, ForcePinError};
use linnet::half_edge::layout::impred::{ImpredConfig, ImpredLayout, ImpredLayoutSession};
use linnet::half_edge::layout::simulatedanneale::{BasinHoppingSession, BasinHoppingSnapshot};
use linnet::half_edge::layout::stochastic_fire::{StochasticFireSession, StochasticFireSnapshot};
use linnet::half_edge::nodestore::NodeForest;
use linnet::half_edge::{NodeIndex, NodeVec};
use linnet::parser::set::DotGraphSet;

use crate::{
    LayoutAlgo, LayoutConfig, SessionStart, TypstEdge, TypstGraph, TypstHedge, TypstNode,
    TypstPoint,
};

/// A frame of a native session in solver coordinates, whichever solver drew it.
struct SessionFrame {
    vertex_points: NodeVec<Point2<f64>>,
    edge_points: EdgeVec<Point2<f64>>,
    route_points: HedgeVec<Vec<Point2<f64>>>,
    /// Steps run so far; hops for basin hopping.
    iteration: usize,
    done: bool,
    max_move: f64,
}

impl From<ForceLayoutSnapshot> for SessionFrame {
    fn from(snapshot: ForceLayoutSnapshot) -> Self {
        Self {
            vertex_points: snapshot.vertex_points,
            edge_points: snapshot.edge_points,
            route_points: snapshot.route_points,
            iteration: snapshot.iteration,
            done: snapshot.done,
            max_move: snapshot.max_move,
        }
    }
}

impl From<BasinHoppingSnapshot> for SessionFrame {
    fn from(snapshot: BasinHoppingSnapshot) -> Self {
        Self {
            vertex_points: snapshot.vertex_points,
            edge_points: snapshot.edge_points,
            route_points: snapshot.route_points,
            iteration: snapshot.hop,
            done: snapshot.done,
            max_move: snapshot.max_move,
        }
    }
}

impl From<StochasticFireSnapshot> for SessionFrame {
    fn from(snapshot: StochasticFireSnapshot) -> Self {
        Self {
            vertex_points: snapshot.vertex_points,
            edge_points: snapshot.edge_points,
            route_points: snapshot.route_points,
            iteration: snapshot.iteration,
            done: snapshot.done,
            max_move: snapshot.max_move,
        }
    }
}

/// What a [`SteeredLayoutStream`] asks of a native solver session, in solver
/// coordinates. The sessions document each method.
trait SteeredSession {
    /// Advance by up to `iterations` steps, or hops for basin hopping.
    fn advance(&mut self, iterations: usize) -> SessionFrame;
    fn current(&self) -> SessionFrame;
    fn set_drag_node(&mut self, node: NodeIndex, target: Point2<f64>);
    fn set_drag_edge(&mut self, edge: EdgeIndex, target: Point2<f64>);
    fn set_drag_seam_pair(&mut self, edges: [EdgeIndex; 2], heights: [f64; 2]);
    fn clear_drag(&mut self);
    fn set_pinned(&mut self, node: NodeIndex, pinned: bool) -> Result<(), ForcePinError>;
    fn hold_at(&mut self, node: NodeIndex, target: Point2<f64>) -> Result<(), ForcePinError>;
    fn is_pinned(&self, node: NodeIndex) -> bool;
    fn clear_pins(&mut self);
    fn reheat(&mut self, warm_u: f64);
    fn done(&self) -> bool;
}

/// Implement [`SteeredSession`] for native sessions, whose inherent methods
/// share its names and signatures and take precedence in the calls below.
macro_rules! steered_sessions {
    ($($session:ident),+ $(,)?) => {$(
        impl SteeredSession for $session<'_, TypstEdge, TypstNode, TypstHedge, NodeForest> {
            fn advance(&mut self, iterations: usize) -> SessionFrame {
                self.step(iterations).into()
            }
            fn current(&self) -> SessionFrame {
                self.snapshot().into()
            }
            fn set_drag_node(&mut self, node: NodeIndex, target: Point2<f64>) {
                self.set_drag_node(node, target);
            }
            fn set_drag_edge(&mut self, edge: EdgeIndex, target: Point2<f64>) {
                self.set_drag_edge(edge, target);
            }
            fn set_drag_seam_pair(&mut self, edges: [EdgeIndex; 2], heights: [f64; 2]) {
                self.set_drag_seam_pair(edges, heights);
            }
            fn clear_drag(&mut self) {
                self.clear_drag();
            }
            fn set_pinned(&mut self, node: NodeIndex, pinned: bool) -> Result<(), ForcePinError> {
                self.set_pinned(node, pinned)
            }
            fn hold_at(
                &mut self,
                node: NodeIndex,
                target: Point2<f64>,
            ) -> Result<(), ForcePinError> {
                self.hold_at(node, target)
            }
            fn is_pinned(&self, node: NodeIndex) -> bool {
                self.is_pinned(node)
            }
            fn clear_pins(&mut self) {
                self.clear_pins();
            }
            fn reheat(&mut self, warm_u: f64) {
                self.reheat(warm_u);
            }
            fn done(&self) -> bool {
                self.done()
            }
        }
    )+};
}

steered_sessions!(
    ForceLayoutSession,
    BasinHoppingSession,
    StochasticFireSession
);

type DynSession<'a> = Box<dyn SteeredSession + 'a>;

self_cell::self_cell! {
    struct SteeredCell {
        owner: TypstGraph,
        #[covariant]
        dependent: DynSession,
    }
}

mod sealed {
    use crate::TypstGraph;

    /// The layout algorithms that one kind of stream runs.
    pub trait Algorithms {
        /// The accepted `layout-algo` values, as an error names them.
        const NAMES: &'static str;

        /// Whether the stream runs the algorithm that `owner` is set up with.
        fn accepts(owner: &TypstGraph) -> bool;
    }
}

/// The layout algorithms that a [`SteeredLayoutStream`] can run. Implemented
/// by [`AnySteerable`], [`ForceAlgorithm`], [`BasinHoppingAlgorithm`] and
/// [`StochasticFireAlgorithm`] only.
pub trait SteerableAlgorithm: sealed::Algorithms {}

/// Whichever steerable algorithm the layout settings choose: `force`, `anneal`
/// or `stochastic-fire`.
pub enum AnySteerable {}

/// The force layout, `layout-algo = "force"`.
pub enum ForceAlgorithm {}

/// Basin hopping, `layout-algo = "anneal"` or its alias `"basin-hopping"`.
pub enum BasinHoppingAlgorithm {}

/// Stochastic FIRE, `layout-algo = "stochastic-fire"`.
pub enum StochasticFireAlgorithm {}

impl sealed::Algorithms for AnySteerable {
    const NAMES: &'static str = "force, anneal or stochastic-fire";

    fn accepts(owner: &TypstGraph) -> bool {
        owner.layout_config.layout_algo.is_iterative()
    }
}

impl sealed::Algorithms for ForceAlgorithm {
    const NAMES: &'static str = "force";

    fn accepts(owner: &TypstGraph) -> bool {
        matches!(owner.layout_config.layout_algo, LayoutAlgo::Force)
    }
}

impl sealed::Algorithms for BasinHoppingAlgorithm {
    const NAMES: &'static str = "anneal";

    fn accepts(owner: &TypstGraph) -> bool {
        matches!(owner.layout_config.layout_algo, LayoutAlgo::Anneal)
    }
}

impl sealed::Algorithms for StochasticFireAlgorithm {
    const NAMES: &'static str = "stochastic-fire";

    fn accepts(owner: &TypstGraph) -> bool {
        matches!(owner.layout_config.layout_algo, LayoutAlgo::StochasticFire)
    }
}

impl SteerableAlgorithm for AnySteerable {}
impl SteerableAlgorithm for ForceAlgorithm {}
impl SteerableAlgorithm for BasinHoppingAlgorithm {}
impl SteerableAlgorithm for StochasticFireAlgorithm {}

/// A native, synchronous stream of a steerable layout, run by algorithm `A`.
///
/// The graph and solver state share a lifetime so each batch continues the
/// original schedule: cooling and auxiliary depth for the force solvers, hops
/// for basin hopping. Labels are not measured or relaxed by this geometry
/// preview. Every algorithm is steered alike, as the example on
/// [`Self::set_drag_node`] shows for the force layout; basin hopping pauses
/// its hops while dragged.
///
/// ```
/// use ciborium::Value;
/// use linnest::BasinHoppingStream;
///
/// let settings = Value::Map(vec![
///     ("layout-algo".into(), "anneal".into()),
///     ("steps".into(), "12".into()),
/// ]);
/// let mut bytes = Vec::new();
/// ciborium::ser::into_writer(&settings, &mut bytes)?;
/// let dot = "digraph { a -> b; b -> c; c -> d; d -> a; a -> c }";
/// let mut stream = BasinHoppingStream::from_dot(dot, &bytes)?;
/// // Each step is one hop between relaxed basins.
/// while !stream.step(1).done {}
/// assert_eq!(stream.frame().iteration, 12);
///
/// // Other algorithms are refused.
/// let force = Value::Map(vec![("layout-algo".into(), "force".into())]);
/// let mut bytes = Vec::new();
/// ciborium::ser::into_writer(&force, &mut bytes)?;
/// assert!(BasinHoppingStream::from_dot(dot, &bytes).is_err());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub struct SteeredLayoutStream<A = AnySteerable> {
    cell: SteeredCell,
    algorithm: PhantomData<A>,
}

/// A stream of the force layout; see [`SteeredLayoutStream`].
pub type ForceLayoutStream = SteeredLayoutStream<ForceAlgorithm>;

/// A stream of basin hopping, `layout-algo = "anneal"`; see [`SteeredLayoutStream`].
pub type BasinHoppingStream = SteeredLayoutStream<BasinHoppingAlgorithm>;

/// A stream of stochastic FIRE; see [`SteeredLayoutStream`].
pub type StochasticFireStream = SteeredLayoutStream<StochasticFireAlgorithm>;

#[derive(Debug, Clone)]
pub struct LayoutFrame {
    pub nodes: Vec<TypstPoint>,
    pub edges: Vec<TypstPoint>,
    /// Complete source-to-sink carriers, including vertices, bends and the edge anchor.
    pub paths: Vec<Vec<TypstPoint>>,
    pub iteration: usize,
    pub done: bool,
    pub max_movement: f64,
}

impl<A: SteerableAlgorithm> SteeredLayoutStream<A> {
    /// Start a stream from one DOT graph and CBOR layout settings, whose
    /// `layout-algo` must be one that `A` runs.
    ///
    /// # Errors
    /// Fails for anything but one valid DOT graph, invalid settings, other
    /// algorithms and `layout-nodes=fixed`.
    pub fn from_dot(dot: &str, settings: &[u8]) -> Result<Self, String> {
        let dots = DotGraphSet::from_string(dot).map_err(|error| error.to_string())?;
        if dots.set.len() != 1 {
            return Err("a layout stream needs exactly one DOT graph".to_owned());
        }
        let dot = dots.into_iter().next().expect("checked one graph");
        let value: ciborium::Value = ciborium::de::from_reader(settings)
            .map_err(|error| format!("invalid layout settings: {error}"))?;
        let figment = Figment::from(Serialized::from(value, Profile::Default));
        let config = LayoutConfig::from_figment(&figment)?;
        let owner = TypstGraph::from_dot_with_layout_config(dot, config);
        Self::from_graph(owner)
    }

    /// Continue the solver of `owner`'s settings from its geometry, including
    /// route bends.
    ///
    /// # Errors
    /// Fails like [`Self::from_dot`] for invalid layouts and settings.
    pub fn from_graph(owner: TypstGraph) -> Result<Self, String> {
        Self::open(owner, SessionStart::Fresh)
    }

    /// Continue the solver of `owner`'s settings exactly from its geometry,
    /// warm from schedule fraction `warm_u` as [`Self::reheat`] resumes a
    /// finished stream. Unlike [`Self::from_graph`], nothing places, jitters or
    /// relaxes the start first: the first frame is the geometry itself.
    ///
    /// ```
    /// use linnest::{ForceLayoutStream, TypstGraph};
    ///
    /// let dot = "digraph { a -> b; b -> c; c -> a }";
    /// let mut graph = TypstGraph::parse(dot)?;
    /// graph.layout();
    /// let mut streamed = ForceLayoutStream::from_graph(TypstGraph::parse(dot)?)?;
    /// while !streamed.step(50).done {}
    ///
    /// // The finished layout resumes where it is, and relaxes from there.
    /// let mut resumed = ForceLayoutStream::from_warm_graph(graph, 0.5)?;
    /// let first = resumed.frame();
    /// assert_eq!(first.nodes, streamed.frame().nodes);
    /// assert!(first.iteration == 0 && !first.done);
    /// while !resumed.step(50).done {}
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Fails like [`Self::from_graph`].
    pub fn from_warm_graph(owner: TypstGraph, warm_u: f64) -> Result<Self, String> {
        Self::open(owner, SessionStart::Warm { warm_u })
    }

    fn open(owner: TypstGraph, start: SessionStart) -> Result<Self, String> {
        owner.validate_layout()?;
        if !A::accepts(&owner) {
            return Err(format!(
                "this layout stream runs only the {} layout",
                A::NAMES
            ));
        }
        if owner.layout_config.layout_nodes.nodes_are_fixed() {
            return Err(
                "streaming does not support layout-nodes=fixed; use explicit DOT pins".to_owned(),
            );
        }
        let cell = SteeredCell::new(owner, |owner| {
            let (state, energy) = owner.layout_energy_state();
            let session: DynSession<'_> = match owner.layout_config.layout_algo {
                LayoutAlgo::Anneal => Box::new(owner.basin_hopping_session(state, &energy, start)),
                LayoutAlgo::Force => Box::new(owner.force_session(state, &energy, None, start)),
                LayoutAlgo::StochasticFire => {
                    Box::new(owner.stochastic_fire_session(state, &energy, None, start))
                }
                algorithm => unreachable!("every stream refuses {algorithm:?} above"),
            };
            session
        });
        Ok(Self {
            cell,
            algorithm: PhantomData,
        })
    }
}

impl<A> SteeredLayoutStream<A> {
    /// Advance the solver by up to `iterations` steps, or hops for basin
    /// hopping, and return the geometry.
    pub fn step(&mut self, iterations: usize) -> LayoutFrame {
        self.cell
            .with_dependent_mut(|owner, session| layout_frame(owner, session.advance(iterations)))
    }

    /// Snapshot the current geometry without advancing the solver; see the
    /// example on [`Self::set_drag_node`].
    #[must_use]
    pub fn frame(&self) -> LayoutFrame {
        self.cell
            .with_dependent(|owner, session| layout_frame(owner, session.current()))
    }

    /// The solver point of a drawn vertex position: frames add each vertex's shift.
    fn node_target(&self, node: usize, x: f64, y: f64) -> Option<(NodeIndex, Point2<f64>)> {
        let owner = self.cell.borrow_owner();
        let node = NodeIndex(node);
        (node.0 < owner.node_bound()).then(|| {
            let shift = owner[node].shift.unwrap_or_else(Vector2::zero);
            (node, Point2::new(x, y) - shift)
        })
    }

    /// The solver point of a drawn edge position, like [`Self::node_target`].
    fn edge_target(&self, edge: usize, x: f64, y: f64) -> Option<(EdgeIndex, Point2<f64>)> {
        let owner = self.cell.borrow_owner();
        let edge = EdgeIndex(edge);
        (edge.0 < owner.graph.n_edges()).then(|| {
            let shift = owner[edge].shift.unwrap_or_else(Vector2::zero);
            (edge, Point2::new(x, y) - shift)
        })
    }

    /// Pull vertex `node` toward the drawn point `(x, y)` on the following
    /// steps, which keep running on the plane until [`Self::clear_drag`].
    ///
    /// ```
    /// use ciborium::Value;
    /// use linnest::ForceLayoutStream;
    ///
    /// let settings = Value::Map(vec![("layout-algo".into(), "force".into())]);
    /// let mut bytes = Vec::new();
    /// ciborium::ser::into_writer(&settings, &mut bytes)?;
    /// let mut stream = ForceLayoutStream::from_dot("digraph { a -> b; b -> c; }", &bytes)?;
    /// while !stream.step(500).done {}
    ///
    /// // The vertex follows the pointer while the rest relaxes around it.
    /// stream.set_drag_node(0, 6.0, -2.0);
    /// assert!(!stream.done());
    /// let a = &stream.step(200).nodes[0];
    /// assert!((a.x - 6.0).abs() < 1e-9 && (a.y + 2.0).abs() < 1e-9);
    ///
    /// // Dropped and pinned, it stays there while the layout settles again.
    /// stream.clear_drag();
    /// stream.set_pinned(0, true)?;
    /// while !stream.step(500).done {}
    /// let a = &stream.frame().nodes[0];
    /// assert!((a.x - 6.0).abs() < 1e-9 && (a.y + 2.0).abs() < 1e-9);
    ///
    /// // Released and reheated, it moves again.
    /// stream.set_pinned(0, false)?;
    /// stream.reheat(0.25);
    /// assert!(!stream.done());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn set_drag_node(&mut self, node: usize, x: f64, y: f64) {
        if let Some((node, target)) = self.node_target(node, x, y) {
            self.cell
                .with_dependent_mut(|_, session| session.set_drag_node(node, target));
        }
    }

    /// Pull the middle of an internal edge, or the tip of a dangling one,
    /// toward the drawn point `(x, y)`, like [`Self::set_drag_node`].
    pub fn set_drag_edge(&mut self, edge: usize, x: f64, y: f64) {
        if let Some((edge, target)) = self.edge_target(edge, x, y) {
            self.cell
                .with_dependent_mut(|_, session| session.set_drag_edge(edge, target));
        }
    }

    /// Pull the tips of a glued pair of initial-state legs to the drawn height
    /// `y`, keeping them joined across the seam, like [`Self::set_drag_node`].
    /// Each tip is drawn at that height, whatever its own shift.
    pub fn set_drag_seam_pair(&mut self, left_edge: usize, right_edge: usize, y: f64) {
        let (Some((left, left_target)), Some((right, right_target))) = (
            self.edge_target(left_edge, 0.0, y),
            self.edge_target(right_edge, 0.0, y),
        ) else {
            return;
        };
        self.cell.with_dependent_mut(|_, session| {
            session.set_drag_seam_pair([left, right], [left_target.y, right_target.y]);
        });
    }

    /// Let go of whatever is dragged, leaving a short relaxation tail; see the
    /// example on [`Self::set_drag_node`].
    pub fn clear_drag(&mut self) {
        self.cell
            .with_dependent_mut(|_, session| session.clear_drag());
    }

    /// Hold vertex `node` where it is, or release it. Releasing does not resume
    /// a finished layout; see [`Self::reheat`] and the example on
    /// [`Self::set_drag_node`].
    ///
    /// # Errors
    /// Fails for vertices outside the graph and for vertices that share a
    /// grouped coordinate with other points.
    pub fn set_pinned(&mut self, node: usize, pinned: bool) -> Result<(), String> {
        self.cell
            .with_dependent_mut(|_, session| session.set_pinned(NodeIndex(node), pinned))
            .map_err(|error| error.to_string())
    }

    /// Move vertex `node` to the drawn point `(x, y)` at once and hold it there,
    /// as if it had been dragged there and pinned. Fixed axes stay where they
    /// are, and non-finite points leave the vertex in place.
    ///
    /// # Errors
    /// Fails like [`Self::set_pinned`].
    pub fn hold_at(&mut self, node: usize, x: f64, y: f64) -> Result<(), String> {
        let Some((node, target)) = self.node_target(node, x, y) else {
            return Err(ForcePinError::OutOfBounds(node).to_string());
        };
        self.cell
            .with_dependent_mut(|_, session| session.hold_at(node, target))
            .map_err(|error| error.to_string())
    }

    /// Whether vertex `node` is held by [`Self::set_pinned`] or
    /// [`Self::hold_at`]. Vertices outside the graph are not.
    #[must_use]
    pub fn is_pinned(&self, node: usize) -> bool {
        node < self.cell.borrow_owner().node_bound()
            && self.cell.borrow_dependent().is_pinned(NodeIndex(node))
    }

    /// Release every vertex held by [`Self::set_pinned`].
    pub fn clear_pins(&mut self) {
        self.cell
            .with_dependent_mut(|_, session| session.clear_pins());
    }

    /// Resume the schedule on the plane from fraction `warm_u` in `[0, 1)`;
    /// see the example on [`Self::set_drag_node`].
    pub fn reheat(&mut self, warm_u: f64) {
        self.cell
            .with_dependent_mut(|_, session| session.reheat(warm_u));
    }

    /// Whether further steps would change nothing. Dragging and
    /// [`Self::reheat`] clear this at once, before the next [`Self::step`], as
    /// the example on [`Self::set_drag_node`] shows.
    #[must_use]
    pub fn done(&self) -> bool {
        self.cell.borrow_dependent().done()
    }

    pub fn node_names(&self) -> Vec<String> {
        let owner = self.cell.borrow_owner();
        (0..owner.node_bound())
            .map(|i| {
                owner[NodeIndex(i)]
                    .name
                    .clone()
                    .unwrap_or_else(|| format!("n{i}"))
            })
            .collect()
    }

    pub fn endpoints(&self) -> Vec<(Option<usize>, Option<usize>)> {
        let owner = self.cell.borrow_owner();
        owner
            .graph
            .iter_edges()
            .map(|(pair, _, _)| match pair {
                HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                    (Some(owner.node_id(source).0), Some(owner.node_id(sink).0))
                }
                HedgePair::Unpaired {
                    hedge,
                    flow: Flow::Source,
                } => (Some(owner.node_id(hedge).0), None),
                HedgePair::Unpaired {
                    hedge,
                    flow: Flow::Sink,
                } => (None, Some(owner.node_id(hedge).0)),
            })
            .collect()
    }
}

/// The drawn geometry of a session frame: solver points, constrained as a
/// finished batch layout constrains them, plus each element's shift.
fn layout_frame(owner: &TypstGraph, mut snapshot: SessionFrame) -> LayoutFrame {
    // A group's direction, such as `x:@+right`, binds the drawing, not the
    // solver: every frame shows it, as the batch layout and its exports do.
    owner.apply_layout_constraints(&mut snapshot.vertex_points, &mut snapshot.edge_points);
    let node_point = |index: NodeIndex| {
        let point =
            snapshot.vertex_points[index] + owner[index].shift.unwrap_or_else(Vector2::zero);
        TypstPoint {
            x: point.x,
            y: point.y,
        }
    };
    let paths = owner
        .graph
        .iter_edges()
        .map(|(pair, edge, _)| {
            let shift = owner[edge].shift.unwrap_or_else(Vector2::zero);
            let interior = |hedge| {
                snapshot.route_points[hedge]
                    .iter()
                    .map(|point| {
                        let point = *point + shift;
                        TypstPoint {
                            x: point.x,
                            y: point.y,
                        }
                    })
                    .collect::<Vec<_>>()
            };
            let anchor = snapshot.edge_points[edge] + shift;
            let anchor = TypstPoint {
                x: anchor.x,
                y: anchor.y,
            };
            let (source, sink) = match pair {
                HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                    (Some(source), Some(sink))
                }
                HedgePair::Unpaired {
                    hedge,
                    flow: Flow::Source,
                } => (Some(hedge), None),
                HedgePair::Unpaired {
                    hedge,
                    flow: Flow::Sink,
                } => (None, Some(hedge)),
            };
            let mut path = Vec::new();
            if let Some(hedge) = source {
                path.push(node_point(owner.node_id(hedge)));
                path.extend(interior(hedge));
            }
            path.push(anchor);
            if let Some(hedge) = sink {
                path.extend(interior(hedge).into_iter().rev());
                path.push(node_point(owner.node_id(hedge)));
            }
            path
        })
        .collect();
    LayoutFrame {
        paths,
        nodes: snapshot
            .vertex_points
            .into_iter()
            .map(|(i, point)| {
                let point = point + owner[i].shift.unwrap_or_else(Vector2::zero);
                TypstPoint {
                    x: point.x,
                    y: point.y,
                }
            })
            .collect(),
        edges: snapshot
            .edge_points
            .into_iter()
            .map(|(i, point)| {
                let point = point + owner[i].shift.unwrap_or_else(Vector2::zero);
                TypstPoint {
                    x: point.x,
                    y: point.y,
                }
            })
            .collect(),
        iteration: snapshot.iteration,
        done: snapshot.done,
        max_movement: snapshot.max_move,
    }
}

/// Interactive, crossing-free live ImPrEd layout stream backed directly by
/// [`linnet::half_edge::layout::impred::ImpredLayoutSession`].
///
/// Supports incremental stepping, live vertex dragging under ImPrEd's
/// separating-halfplane constraints, dynamic vertex pinning, and cooling reheat.
pub struct ImpredStream {
    session: ImpredLayoutSession,
}

impl ImpredStream {
    /// Start an interactive ImPrEd stream from a single DOT graph and JSON options.
    #[cfg(feature = "svg")]
    pub fn from_dot(dot: &str, options: &serde_json::Value) -> Result<Self, String> {
        let dots = DotGraphSet::from_string(dot).map_err(|error| error.to_string())?;
        if dots.set.len() != 1 {
            return Err("an ImPrEd stream needs exactly one DOT graph".to_owned());
        }
        let dot = dots.into_iter().next().expect("checked one graph");
        let graph = TypstGraph::from_dot_with_layout_config(dot, Default::default());
        Self::from_graph(graph, options)
    }

    /// Start an interactive ImPrEd stream from a [`TypstGraph`] and JSON options.
    #[cfg(feature = "svg")]
    pub fn from_graph(graph: TypstGraph, options: &serde_json::Value) -> Result<Self, String> {
        let prepared = crate::ImpredRun::prepare_seeded(graph, options)?;
        Self::from_layout(prepared.layout, prepared.config)
    }

    /// Start an interactive ImPrEd stream directly from a prepared [`crate::svg::Scene`].
    #[cfg(feature = "svg")]
    pub fn from_scene(scene: &crate::svg::Scene) -> Result<Self, String> {
        let graph = TypstGraph::from_spec(scene.graph.clone())?;
        let options = serde_json::Value::Object(scene.layout.clone());
        Self::from_graph(graph, &options)
    }

    /// Start an interactive ImPrEd stream directly from a seeded [`ImpredLayout`]
    /// and [`ImpredConfig`].
    pub fn from_layout(layout: ImpredLayout, config: ImpredConfig) -> Result<Self, String> {
        let session = ImpredLayoutSession::new(layout, config)?;
        Ok(Self { session })
    }

    /// Snapshot the current geometry without advancing the solver.
    #[must_use]
    pub fn frame(&self) -> LayoutFrame {
        let nodes = self
            .session
            .node_positions()
            .into_iter()
            .map(|[x, y]| TypstPoint { x, y })
            .collect();
        let paths: Vec<Vec<TypstPoint>> = self
            .session
            .route_polylines()
            .into_iter()
            .map(|route| {
                route
                    .into_iter()
                    .map(|[x, y]| TypstPoint { x, y })
                    .collect()
            })
            .collect();
        let layout = self.session.layout();
        let edges = layout
            .anchor_points
            .iter()
            .map(|&anchor| {
                let [x, y] = layout.positions[anchor];
                TypstPoint { x, y }
            })
            .collect();
        LayoutFrame {
            nodes,
            edges,
            paths,
            iteration: self.session.iterations(),
            done: self.session.done(),
            max_movement: self.session.max_movement(),
        }
    }

    /// Advance the ImPrEd solver by `iterations` crossing-free steps and return
    /// the updated [`LayoutFrame`].
    pub fn step(&mut self, iterations: usize) -> Result<LayoutFrame, String> {
        self.session.step(iterations)?;
        Ok(self.frame())
    }

    /// Pull vertex `node` toward `(x, y)` on subsequent [`Self::step`] calls
    /// while preserving ImPrEd's crossing-free constraints.
    pub fn set_drag(&mut self, node: usize, x: f64, y: f64) {
        self.session.set_drag(node, x, y);
    }

    /// Pull an internal edge midpoint or dangling half-edge tip toward `(x, y)`
    /// while preserving ImPrEd's crossing-free constraints.
    pub fn set_drag_edge(&mut self, edge: usize, x: f64, y: f64) {
        self.session.set_drag_edge(edge, x, y);
    }

    /// Pull a glued pair of left/right initial-state seam half-edges together to
    /// strip height `y` so they stay combined across the annulus seam.
    pub fn set_drag_seam_pair(&mut self, left_edge: usize, right_edge: usize, y: f64) {
        self.session.set_drag_seam_pair(left_edge, right_edge, y);
    }

    /// Stop dragging and leave a warm relaxation tail.
    pub fn clear_drag(&mut self) {
        self.session.clear_drag();
    }

    /// Pin or unpin vertex `node` at its current position.
    pub fn set_pinned(&mut self, node: usize, pinned: bool) -> Result<(), String> {
        self.session.set_pinned(node, pinned)
    }

    /// Unpin all user-pinned vertices.
    pub fn clear_pins(&mut self) -> Result<(), String> {
        self.session.clear_pins()
    }

    /// Reheat the cooling schedule to `warm_u` in `[0, 1)`.
    pub fn reheat(&mut self, warm_u: f64) {
        self.session.reheat(warm_u);
    }

    /// Whether the schedule has ended and nothing is dragged. Dragging and
    /// [`Self::reheat`] clear this at once, before the next [`Self::step`].
    #[must_use]
    pub fn done(&self) -> bool {
        self.session.done()
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use super::*;
    use crate::{
        graph_edges_bytes, graph_nodes_bytes, layout_graph_bytes, TypstDotEdge, TypstDotNode,
    };

    #[test]
    fn streamed_batches_match_full_layout_and_preserve_constraints() {
        let dot = r#"digraph {
            a [id=0 pos="1,2!"]
            b [id=1 pos="x:@column!,y:0"]
            c [id=2 pos="x:@column!,y:3"]
            ext [style=invis]
            a -> b [id=0 "spring-length"="1.75"]
            b -> c [id=1]
            c -> ext [id=2]
        }"#;
        let settings = BTreeMap::from([
            ("layout-algo", "force"),
            ("steps", "9"),
            ("epochs", "3"),
            ("seed", "7"),
            ("early-tol", "0"),
        ]);
        let mut bytes = Vec::new();
        ciborium::ser::into_writer(&settings, &mut bytes).unwrap();
        let figment = Figment::from(Serialized::from(settings, Profile::Default));
        let parsed = DotGraphSet::from_string(dot).unwrap();
        let mut graph = TypstGraph::from_dot(parsed.into_iter().next().unwrap(), &figment).unwrap();
        graph.layout();

        for every in [1, 7, 64] {
            let mut stream = ForceLayoutStream::from_dot(dot, &bytes).unwrap();
            assert_eq!(stream.node_names(), ["a", "b", "c"]);
            assert_eq!(
                stream.endpoints(),
                [(Some(0), Some(1)), (Some(1), Some(2)), (Some(2), None)]
            );
            let initial = stream.step(0);
            assert_eq!(initial.iteration, 0);
            assert!(!initial.done);
            let mut frame = initial.clone();
            while !frame.done {
                assert_eq!(frame.nodes[0], TypstPoint { x: 1.0, y: 2.0 });
                assert_eq!(frame.nodes[1].x, frame.nodes[2].x);
                frame = stream.step(every);
            }
            assert_eq!(frame.iteration, 27);
            for (i, point) in frame.nodes.iter().enumerate() {
                let expected = graph[NodeIndex(i)].pos;
                assert_eq!((point.x, point.y), (expected.x, expected.y));
            }
            for (i, point) in frame.edges.iter().enumerate() {
                let expected = graph[EdgeIndex(i)].pos;
                assert_eq!((point.x, point.y), (expected.x, expected.y));
            }
            assert_eq!(stream.step(every).nodes, frame.nodes);
            assert_eq!(initial.iteration, 0);
        }
    }

    /// `settings` as the CBOR that [`SteeredLayoutStream::from_dot`] reads.
    fn settings_bytes(settings: &BTreeMap<&str, &str>) -> Vec<u8> {
        let mut bytes = Vec::new();
        ciborium::ser::into_writer(settings, &mut bytes).unwrap();
        bytes
    }

    /// Finite settings whose derived spring products or start overflow `f64`.
    const OVERFLOWING_SETTINGS: [(&str, &str); 10] = [
        ("length-scale", "1e308"),
        ("step", "1e308"),
        ("beta", "1e308"),
        ("k-spring", "1e308"),
        ("gamma-ev", "1e308"),
        ("gamma-ee", "1e308"),
        ("g-center", "1e308"),
        ("external-pull", "1e308"),
        ("crossing-penalty", "1e308"),
        ("depth-scale", "1e308"),
    ];

    /// Tree spacings whose products with the spring length stay finite, while
    /// sums of the tree start they place overflow `f64`.
    /// The last spells its minus sign as Typst's `str` writes it.
    const OVERFLOWING_STARTS: [&[(&str, &str)]; 5] = [
        &[("length-scale", "0.35"), ("tree-dy", "6e307")],
        &[("length-scale", "0.35"), ("tree-dx", "6e307")],
        &[
            ("length-scale", "0.35"),
            ("tree-dx", "6e307"),
            ("tree-dy", "6e307"),
        ],
        &[("length-scale", "0.35"), ("tree-dy", "-6e307")],
        &[("length-scale", "0.35"), ("tree-dy", "\u{2212}6e307")],
    ];

    /// Tree spacings so wide that, in units of the largest offset, the
    /// principal axis of the spread of [`BRANCHING`] has components whose
    /// squares underflow.
    const HUGE_SPACINGS: [&[(&str, &str)]; 3] = [
        &[("length-scale", "0.35"), ("tree-dy", "1e200")],
        &[("length-scale", "0.35"), ("tree-dx", "1e200")],
        &[
            ("length-scale", "0.35"),
            ("tree-dx", "1e200"),
            ("tree-dy", "1e200"),
        ],
    ];

    /// The pair of the reproducers.
    const PAIR: &str = "digraph { a -> b; }";

    /// A deep, wide tree, whose ranks and siblings multiply the tree spacings.
    const DEEP_TREE: &str = "digraph { a -> b -> c -> d -> e; a -> f; a -> g; a -> h; }";

    /// A branching tree whose free vertices spread along one line.
    const BRANCHING: &str = "digraph { a -> b -> c; a -> d; }";

    /// Every extreme case, as the settings it adds to a short schedule and the
    /// graph it lays out. The deep tree refuses the tree spreads; see
    /// [`overflowing_tree_spreads_are_refused`].
    fn overflowing_cases() -> Vec<(Vec<(&'static str, &'static str)>, &'static str)> {
        OVERFLOWING_SETTINGS
            .iter()
            .flat_map(|&setting| [PAIR, DEEP_TREE].map(|dot| (vec![setting], dot)))
            .chain(OVERFLOWING_STARTS.iter().map(|&case| (case.to_vec(), PAIR)))
            .chain(HUGE_SPACINGS.iter().map(|&case| (case.to_vec(), BRANCHING)))
            .collect()
    }

    /// A short `algorithm` schedule with `case` on top, as CBOR settings.
    fn overflowing_settings_bytes(algorithm: &str, case: &[(&str, &str)]) -> Vec<u8> {
        let mut settings =
            BTreeMap::from([("layout-algo", algorithm), ("steps", "4"), ("epochs", "2")]);
        settings.extend(case.iter().copied());
        settings_bytes(&settings)
    }

    /// Such settings still stream finite geometry: no solver panics or
    /// spreads a `NaN`.
    #[test]
    fn overflowing_finite_settings_stream_finite_geometry() {
        for (case, dot) in overflowing_cases() {
            for algorithm in ["force", "anneal", "stochastic-fire"] {
                let bytes = overflowing_settings_bytes(algorithm, &case);
                let mut stream = <SteeredLayoutStream>::from_dot(dot, &bytes)
                    .unwrap_or_else(|error| panic!("{algorithm} {case:?} {dot}: {error}"));
                let mut frame = stream.step(0);
                assert_eq!(frame.iteration, 0);
                loop {
                    assert!(
                        frame
                            .nodes
                            .iter()
                            .chain(&frame.edges)
                            .chain(frame.paths.iter().flatten())
                            .all(|point| point.x.is_finite() && point.y.is_finite())
                            && frame.max_movement.is_finite(),
                        "{algorithm} {case:?} {dot}: {frame:?}"
                    );
                    if frame.done {
                        break;
                    }
                    frame = stream.step(3);
                }
            }
        }
    }

    /// Typst's `layout` lays such settings out to finite positions too.
    #[test]
    fn overflowing_finite_settings_lay_out_finite_typst_positions() {
        for (case, dot) in overflowing_cases() {
            for algorithm in ["force", "anneal", "stochastic-fire"] {
                let settings = overflowing_settings_bytes(algorithm, &case);
                let laid_out = layout_graph_bytes(dot.as_bytes(), &settings)
                    .unwrap_or_else(|error| panic!("{algorithm} {case:?} {dot}: {error}"));
                let graphs: Vec<Vec<u8>> = ciborium::de::from_reader(laid_out.as_slice()).unwrap();
                let nodes: Vec<TypstDotNode> =
                    ciborium::de::from_reader(graph_nodes_bytes(&graphs[0]).unwrap().as_slice())
                        .unwrap();
                let edges: Vec<TypstDotEdge> =
                    ciborium::de::from_reader(graph_edges_bytes(&graphs[0]).unwrap().as_slice())
                        .unwrap();
                let positions = nodes
                    .iter()
                    .map(|node| node.pos.as_ref())
                    .chain(edges.iter().map(|edge| edge.pos.as_ref()))
                    .collect::<Vec<_>>();
                assert!(
                    positions
                        .iter()
                        .all(|pos| pos.is_some_and(|pos| pos.x.is_finite() && pos.y.is_finite())),
                    "{algorithm} {case:?} {dot}: {positions:?}"
                );
            }
        }
    }

    /// Spacings that fit a pair but whose ranks and siblings spread a deep,
    /// wide tree beyond `f64` are refused, never laid out to infinities.
    #[test]
    fn overflowing_tree_spreads_are_refused() {
        let dot = DEEP_TREE;
        for case in OVERFLOWING_STARTS {
            for algorithm in [
                "force",
                "anneal",
                "stochastic-fire",
                "tree",
                "dot",
                "railroad",
            ] {
                let settings = overflowing_settings_bytes(algorithm, case);
                let error = layout_graph_bytes(dot.as_bytes(), &settings)
                    .expect_err(&format!("{algorithm} {case:?}"));
                assert!(
                    error.contains("spread the start"),
                    "{algorithm} {case:?}: {error}"
                );
                if ["force", "anneal", "stochastic-fire"].contains(&algorithm) {
                    let error = <SteeredLayoutStream>::from_dot(dot, &settings)
                        .err()
                        .unwrap_or_else(|| panic!("{algorithm} {case:?} streams"));
                    assert!(
                        error.contains("spread the start"),
                        "{algorithm} {case:?}: {error}"
                    );
                }
            }
        }
    }

    /// Typst's `str` writes a negative number with the minus sign U+2212. It
    /// reads like the ASCII hyphen-minus, rather than failing and leaving
    /// every setting at its default.
    #[test]
    fn typst_minus_signs_read_like_hyphen_minus() {
        let settings = |tree_dy| {
            BTreeMap::from([
                ("layout-algo", "stochastic-fire"),
                ("length-scale", "0.35"),
                ("steps", "4"),
                ("epochs", "2"),
                ("tree-dy", tree_dy),
            ])
        };
        for (typst, ascii) in [("\u{2212}1.5", "-1.5"), ("\u{2212}6e307", "-6e307")] {
            let config = LayoutConfig::from_figment(&Figment::from(Serialized::from(
                settings(typst),
                Profile::Default,
            )))
            .unwrap();
            assert_eq!(config.tree_dy, ascii.parse::<f64>().unwrap(), "{typst}");
            assert!(
                matches!(config.layout_algo, LayoutAlgo::StochasticFire),
                "{typst}: {config:?}"
            );
        }

        let laid_out = |tree_dy| {
            layout_graph_bytes(DEEP_TREE.as_bytes(), &settings_bytes(&settings(tree_dy)))
                .unwrap_or_else(|error| panic!("{tree_dy}: {error}"))
        };
        assert_eq!(laid_out("\u{2212}1.5"), laid_out("-1.5"));
        let streamed = |tree_dy| {
            let mut stream =
                <SteeredLayoutStream>::from_dot(DEEP_TREE, &settings_bytes(&settings(tree_dy)))
                    .unwrap_or_else(|error| panic!("{tree_dy}: {error}"));
            let mut frame = stream.step(0);
            while !frame.done {
                frame = stream.step(3);
            }
            frame.nodes
        };
        assert_eq!(streamed("\u{2212}1.5"), streamed("-1.5"));
    }

    /// A setting that does not parse is refused, never laid out with the
    /// defaults of every other one.
    #[test]
    fn unparsable_settings_are_refused() {
        for (key, value) in [
            ("tree-dy", "minus six"),
            ("tree-dy", "\u{2012}6"),
            ("steps", "-4"),
            ("layout-algo", "spiral"),
        ] {
            let mut settings = BTreeMap::from([("layout-algo", "stochastic-fire")]);
            settings.insert(key, value);
            let bytes = settings_bytes(&settings);
            let error = layout_graph_bytes(DEEP_TREE.as_bytes(), &bytes)
                .expect_err(&format!("{key}={value}"));
            assert!(
                error.contains("invalid layout settings"),
                "{key}={value}: {error}"
            );
            let error = <SteeredLayoutStream>::from_dot(DEEP_TREE, &bytes)
                .err()
                .unwrap_or_else(|| panic!("{key}={value} streams"));
            assert!(
                error.contains("invalid layout settings"),
                "{key}={value}: {error}"
            );
        }
    }

    #[test]
    fn every_steerable_algorithm_streams_its_full_layout() {
        let dot = r#"digraph {
            a [id=0 pos="1,2!"]
            b [id=1 pos="x:@column!,y:0"]
            c [id=2 pos="x:@column!,y:3"]
            d [id=3]
            ext [style=invis]
            a -> b [id=0]
            b -> c [id=1]
            c -> d [id=2]
            d -> a [id=3]
            a -> c [id=4]
            d -> ext [id=5]
        }"#;
        for algorithm in ["force", "anneal", "basin-hopping", "stochastic-fire"] {
            let settings = BTreeMap::from([
                ("layout-algo", algorithm),
                ("steps", "9"),
                ("epochs", "3"),
                ("seed", "7"),
                ("early-tol", "0"),
            ]);
            let bytes = settings_bytes(&settings);
            let figment = Figment::from(Serialized::from(settings, Profile::Default));
            let parsed = DotGraphSet::from_string(dot).unwrap();
            let mut graph =
                TypstGraph::from_dot(parsed.into_iter().next().unwrap(), &figment).unwrap();
            graph.layout();

            for every in [1, 4, 100] {
                let mut stream = <SteeredLayoutStream>::from_dot(dot, &bytes).unwrap();
                let mut frame = stream.step(0);
                while !frame.done {
                    assert_eq!(frame.nodes[0], TypstPoint { x: 1.0, y: 2.0 });
                    assert_eq!(frame.nodes[1].x, frame.nodes[2].x);
                    frame = stream.step(every);
                }
                for (i, point) in frame.nodes.iter().enumerate() {
                    let expected = graph[NodeIndex(i)].pos;
                    assert_eq!((point.x, point.y), (expected.x, expected.y), "{algorithm}");
                }
                for (i, point) in frame.edges.iter().enumerate() {
                    let expected = graph[EdgeIndex(i)].pos;
                    assert_eq!((point.x, point.y), (expected.x, expected.y), "{algorithm}");
                }
            }
        }
    }

    /// A group direction such as `x:@+right` binds every streamed frame, and
    /// the paths through the vertex, exactly as it binds the batch layout.
    #[test]
    fn streamed_frames_keep_group_directions_like_the_batch_layout() {
        let dot = r#"digraph { a [pin="x:@+right"]; b [pos="-20,0!"]; a -> b; }"#;
        for algorithm in ["force", "anneal", "stochastic-fire"] {
            let settings = BTreeMap::from([("layout-algo", algorithm)]);
            let bytes = settings_bytes(&settings);
            let figment = Figment::from(Serialized::from(settings, Profile::Default));
            let parsed = DotGraphSet::from_string(dot).unwrap();
            let mut graph =
                TypstGraph::from_dot(parsed.into_iter().next().unwrap(), &figment).unwrap();
            graph.layout();
            let batch = graph[NodeIndex(0)].pos;
            assert!(batch.x > 0.0, "{algorithm}: {batch:?}");

            let mut stream = <SteeredLayoutStream>::from_dot(dot, &bytes).unwrap();
            let mut frame = stream.step(0);
            loop {
                let a = &frame.nodes[0];
                assert!(a.x > 0.0, "{algorithm}: {a:?}");
                assert_eq!(frame.paths[0][0], *a, "{algorithm}");
                if frame.done {
                    break;
                }
                frame = stream.step(7);
            }
            assert_eq!((frame.nodes[0].x, frame.nodes[0].y), (batch.x, batch.y));
        }
    }

    #[test]
    fn named_streams_run_only_their_algorithm() {
        let dot = "digraph { a -> b; b -> c; c -> a }";
        for algorithm in ["force", "anneal", "stochastic-fire", "tree", "impred"] {
            let bytes = settings_bytes(&BTreeMap::from([("layout-algo", algorithm)]));
            assert_eq!(
                ForceLayoutStream::from_dot(dot, &bytes).is_ok(),
                algorithm == "force"
            );
            assert_eq!(
                BasinHoppingStream::from_dot(dot, &bytes).is_ok(),
                algorithm == "anneal"
            );
            assert_eq!(
                StochasticFireStream::from_dot(dot, &bytes).is_ok(),
                algorithm == "stochastic-fire"
            );
            assert_eq!(
                <SteeredLayoutStream>::from_dot(dot, &bytes).is_ok(),
                matches!(algorithm, "force" | "anneal" | "stochastic-fire")
            );
        }
    }

    /// Every algorithm follows a drag on the plane, holds a pinned vertex, and
    /// resumes when reheated.
    #[test]
    fn every_steerable_algorithm_follows_drags_and_holds_pins() {
        let dot = "digraph { a -> b; b -> c; c -> d; d -> a; a -> c }";
        for algorithm in ["force", "anneal", "stochastic-fire"] {
            let settings =
                BTreeMap::from([("layout-algo", algorithm), ("steps", "20"), ("epochs", "4")]);
            let mut stream =
                <SteeredLayoutStream>::from_dot(dot, &settings_bytes(&settings)).unwrap();
            while !stream.step(50).done {}

            stream.set_drag_node(0, 6.0, -2.0);
            assert!(!stream.done(), "{algorithm}");
            let a = &stream.step(200).nodes[0];
            assert!(
                (a.x - 6.0).abs() < 1e-6 && (a.y + 2.0).abs() < 1e-6,
                "{algorithm}: {a:?}"
            );
            stream.clear_drag();
            stream.set_pinned(0, true).unwrap();
            assert!(stream.is_pinned(0) && !stream.is_pinned(1) && !stream.is_pinned(99));
            while !stream.step(50).done {}
            let a = &stream.frame().nodes[0];
            assert!(
                (a.x - 6.0).abs() < 1e-6 && (a.y + 2.0).abs() < 1e-6,
                "{algorithm}: {a:?}"
            );

            stream.hold_at(1, -4.0, 3.0).unwrap();
            let b = &stream.frame().nodes[1];
            assert!((b.x + 4.0).abs() < 1e-9 && (b.y - 3.0).abs() < 1e-9);
            assert!(stream.hold_at(99, 0.0, 0.0).is_err());
            stream.clear_pins();
            assert!(!stream.is_pinned(0) && !stream.is_pinned(1));
            stream.reheat(0.5);
            assert!(!stream.done(), "{algorithm}");
            while !stream.step(50).done {}
            assert!(stream
                .frame()
                .nodes
                .iter()
                .all(|point| point.x.is_finite() && point.y.is_finite()));
        }
    }

    #[test]
    fn routed_stream_paths_match_full_layout_in_both_directions() {
        use cgmath::Point2;
        use linnet::half_edge::involution::Hedge;

        let mut graph = TypstGraph::parse(
            r#"digraph {
            ext [style=invis]
            a [id=0 pos="0,0!"]
            b [id=1 pos="4,0!"]
            ext -> a:0 [id=0 pos="-2,0"]
            a:1 -> b:2 [id=1 pos="2,0"]
            b:3 -> ext [id=2 pos="6,0"]
        }"#,
        )
        .unwrap();
        for (hedge, points) in [
            vec![Point2::new(-1.0, 1.0)],
            vec![Point2::new(0.5, 1.0), Point2::new(1.5, 1.0)],
            vec![Point2::new(3.0, -1.0)],
            vec![Point2::new(5.0, 1.0)],
        ]
        .into_iter()
        .enumerate()
        {
            graph.graph[Hedge(hedge)].route_points = points;
        }
        let settings = BTreeMap::from([
            ("layout-algo", "force"),
            ("steps", "10"),
            ("epochs", "2"),
            ("depth-scale", "0"),
            ("early-tol", "0"),
            ("label-steps", "0"),
        ]);
        graph.layout_config = crate::LayoutConfig::from_figment(&Figment::from(Serialized::from(
            settings,
            Profile::Default,
        )))
        .unwrap();
        let mut expected = graph.clone();
        expected.layout();
        for batch in [1, 7, 100] {
            let mut stream = ForceLayoutStream::from_graph(graph.clone()).unwrap();
            let initial = stream.step(0);
            assert_eq!(
                initial.paths.iter().map(Vec::len).collect::<Vec<_>>(),
                [3, 6, 3]
            );
            assert_eq!(initial.paths[0][0], initial.edges[0]);
            assert_eq!(initial.paths[0][2], initial.nodes[0]);
            assert_eq!(initial.paths[1][0], initial.nodes[0]);
            assert_eq!(initial.paths[1][5], initial.nodes[1]);
            assert_eq!(initial.paths[2][0], initial.nodes[1]);
            assert_eq!(initial.paths[2][2], initial.edges[2]);
            let mut frame = initial.clone();
            while !frame.done {
                frame = stream.step(batch);
            }
            for (hedge, edge, path_index) in [(0, 0, 1), (1, 1, 1), (2, 1, 4), (3, 2, 1)] {
                let point = expected.graph[Hedge(hedge)].route_points[0];
                assert_eq!(
                    frame.paths[edge][path_index],
                    TypstPoint {
                        x: point.x,
                        y: point.y
                    }
                );
            }
            assert_ne!(frame.paths[1], initial.paths[1]);
        }
    }

    #[test]
    fn edge_spring_length_changes_the_streamed_solution() {
        let settings = BTreeMap::from([
            ("layout-algo", "force"),
            ("steps", "30"),
            ("epochs", "1"),
            ("depth-scale", "0"),
            ("early-tol", "0"),
        ]);
        let mut bytes = Vec::new();
        ciborium::ser::into_writer(&settings, &mut bytes).unwrap();
        let mut solutions = Vec::new();
        for scale in [1, 3] {
            let dot =
                format!("digraph {{ a -> b [\"spring-length\"=\"{scale}\"]; b -> c; c -> a }}");
            let mut stream = ForceLayoutStream::from_dot(&dot, &bytes).unwrap();
            solutions.push(stream.step(30).nodes);
        }
        assert_ne!(solutions[0], solutions[1]);
    }

    #[test]
    fn empty_graphs_and_zero_budgets_finish_with_finite_snapshots() {
        for dot in ["digraph {}", "digraph { a -> b }"] {
            for (steps, epochs) in [(0, 2), (2, 0), (2, 2)] {
                let settings = BTreeMap::from([
                    ("layout-algo", "force".to_owned()),
                    ("steps", steps.to_string()),
                    ("epochs", epochs.to_string()),
                ]);
                let mut bytes = Vec::new();
                ciborium::ser::into_writer(&settings, &mut bytes).unwrap();
                let mut stream = ForceLayoutStream::from_dot(dot, &bytes).unwrap();
                let initial = stream.step(0);
                let frame = stream.step(4);
                assert!(frame.done);
                assert!(frame.max_movement.is_finite());
                assert!(frame
                    .nodes
                    .iter()
                    .chain(&frame.edges)
                    .all(|point| { point.x.is_finite() && point.y.is_finite() }));
                if steps * epochs == 0 {
                    assert!(initial.done);
                    assert_eq!(frame.iteration, 0);
                    assert_eq!(initial.nodes, frame.nodes);
                    assert_eq!(initial.edges, frame.edges);
                }
            }
        }
    }

    #[test]
    fn invalid_dot_and_settings_return_errors() {
        let settings = BTreeMap::from([("layout-algo", "force")]);
        let mut bytes = Vec::new();
        ciborium::ser::into_writer(&settings, &mut bytes).unwrap();
        for dot in [
            "this is not DOT",
            "digraph { a -> }",
            "digraph {} digraph {}",
            "digraph { a -> b [\"spring-length\"=\"0\"] }",
            "digraph { a [\"pos-z\"=\"NaN\"] }",
        ] {
            assert!(ForceLayoutStream::from_dot(dot, &bytes).is_err(), "{dot}");
        }
        assert!(ForceLayoutStream::from_dot("digraph {}", &[]).is_err());
        for (key, value) in [
            ("layout-algo", "tree"),
            ("layout-nodes", "fixed"),
            ("depth-scale", "-1"),
            ("flattening-end", "2"),
            ("steps", "invalid"),
        ] {
            let mut settings = BTreeMap::from([("layout-algo", "force")]);
            settings.insert(key, value);
            let mut bytes = Vec::new();
            ciborium::ser::into_writer(&settings, &mut bytes).unwrap();
            assert!(ForceLayoutStream::from_dot("digraph { a -> b }", &bytes).is_err());
        }
    }
}
