//! Canonization with Linnet's native canonizer.
use super::display;
use super::display::{Cell, Row};
use super::keys::{ElementKeys, PayloadKeys};
use super::{
    pymethods, Bound, EdgeIndex, Flow, GraphState, Hedge, HedgeGraph, HedgePair, NodeIndex,
    Orientation, Py, PyAny, PyGraph, PyHedgeGraph, PyReferenceError, PyResult, Python,
};
use linnet::half_edge::EdgeAccessors;
use pyo3::exceptions::PyOverflowError;
use pyo3::prelude::*;
use pyo3::types::{PyAnyMethods, PyModule, PyTuple};
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::{gen_stub_pyclass, gen_stub_pymethods};
use std::fmt::Write;

/// `(edge key, tail half-edge key, head half-edge key, direction)` as dense ranks. For a
/// paired edge the direction is 0 when undirected and 1 when oriented from tail to head; for a
/// dangling half-edge (head key 0) it is 0 when undirected, 1 out of and 2 into its node.
type EdgeKey = (u32, u32, u32, u8);
type CanonicalGraph = (PyGraph, Vec<usize>, u128, Vec<usize>);

/// One automorphism of a graph, expressed as permutations of its node and half-edge indices.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Automorphism", frozen, eq, hash, from_py_object)]
#[pyo3(module = "symbolica.community.graph")]
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct PyAutomorphism {
    nodes: Vec<usize>,
    half_edges: Vec<usize>,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[pymethods]
impl PyAutomorphism {
    /// Image of each node index `0..n_nodes`.
    #[getter]
    fn nodes(&self) -> Vec<usize> {
        self.nodes.clone()
    }
    /// Image of each half-edge index `0..n_half_edges`.
    #[getter]
    fn half_edges(&self) -> Vec<usize> {
        self.half_edges.clone()
    }
    fn __repr__(&self) -> String {
        format!(
            "Automorphism(nodes={:?}, half_edges={:?})",
            self.nodes, self.half_edges
        )
    }
    /// Print this automorphism in IPython.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import graph as g
    /// >>> square = g.build(
    /// ...     *map(g.node, "abcd"),
    /// ...     g.edge(g.source("a"), "ab", g.sink("b")),
    /// ...     g.edge(g.source("b"), "bc", g.sink("c")),
    /// ...     g.edge(g.source("c"), "cd", g.sink("d")),
    /// ...     g.edge(g.source("d"), "da", g.sink("a")),
    /// ... )
    /// >>> rotation = square.automorphism_generators()[0]
    /// >>> class Printer:
    /// ...     def text(self, value):
    /// ...         self.value = value
    /// >>> printer = Printer()
    /// >>> rotation._repr_pretty_(printer, False)
    /// >>> assert printer.value == repr(rotation)
    fn _repr_pretty_(&self, printer: &Bound<'_, PyAny>, cycle: bool) -> PyResult<()> {
        display::pretty(
            printer,
            if cycle {
                "Automorphism(...)".to_owned()
            } else {
                self.__repr__()
            },
        )
    }
    /// Summarize the node and half-edge permutations in disjoint-cycle notation as a
    /// theme-neutral HTML table. Fixed points are omitted; the identity reads `()`.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import graph as g
    /// >>> square = g.build(
    /// ...     *map(g.node, "abcd"),
    /// ...     g.edge(g.source("a"), "ab", g.sink("b")),
    /// ...     g.edge(g.source("b"), "bc", g.sink("c")),
    /// ...     g.edge(g.source("c"), "cd", g.sink("d")),
    /// ...     g.edge(g.source("d"), "da", g.sink("a")),
    /// ... )
    /// >>> html = square.automorphism_generators()[0]._repr_html_()
    /// >>> assert "Automorphism" in html and "Half-edges" in html
    fn _repr_html_(&self) -> String {
        let node_cycles = permutation_cycles(&self.nodes);
        let half_edge_cycles = permutation_cycles(&self.half_edges);
        // The order of a permutation is the least common multiple of its cycle lengths.
        let order = node_cycles
            .iter()
            .chain(&half_edge_cycles)
            .try_fold(1u128, |order, cycle| {
                let length = u128::try_from(cycle.len()).ok()?;
                (order / gcd(order, length)).checked_mul(length)
            });
        let badge = match order {
            Some(1) => "identity".to_owned(),
            Some(order) => format!("order {order}"),
            None => "order > 2^128".to_owned(),
        };
        let rows = [
            ("Nodes", self.nodes.len(), node_cycles),
            ("Half-edges", self.half_edges.len(), half_edge_cycles),
        ]
        .into_iter()
        .map(|(header, count, cycles)| Row {
            header: header.to_owned(),
            cells: vec![
                Cell::Number(count.to_string()),
                Cell::Code(cycle_notation(&cycles)),
            ],
        })
        .collect::<Vec<_>>();
        display::summary_card(
            "Automorphism",
            Some(&badge),
            &["Elements", "Count", "Cycles"],
            &rows,
        )
    }
}

/// The non-trivial cycles of a permutation, each starting at its smallest index.
fn permutation_cycles(image: &[usize]) -> Vec<Vec<usize>> {
    let mut seen = vec![false; image.len()];
    let mut cycles = Vec::new();
    for start in 0..image.len() {
        if seen[start] || image[start] == start {
            continue;
        }
        let mut cycle = Vec::new();
        let mut current = start;
        while !seen[current] {
            seen[current] = true;
            cycle.push(current);
            current = image[current];
        }
        cycles.push(cycle);
    }
    cycles
}

/// Disjoint-cycle notation, such as `(0 1)(2 3 4)`; the identity is `()`.
fn cycle_notation(cycles: &[Vec<usize>]) -> String {
    if cycles.is_empty() {
        return "()".to_owned();
    }
    let mut notation = String::new();
    for cycle in cycles {
        let members = cycle.iter().map(usize::to_string).collect::<Vec<_>>();
        write!(notation, "({})", members.join(" ")).expect("writing to String cannot fail");
    }
    notation
}

fn gcd(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

/// An index map as `source→image` pairs, such as `0→2, 1→0, 2→1`.
fn arrow_mapping(image: &[usize]) -> String {
    image
        .iter()
        .enumerate()
        .map(|(source, image)| format!("{source}\u{2192}{image}"))
        .collect::<Vec<_>>()
        .join(", ")
}

/// An isomorphism between two graphs, mapping each element index of the source graph
/// to its image index in the target graph.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Isomorphism", frozen, eq, hash, from_py_object)]
#[pyo3(module = "symbolica.community.graph")]
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct PyIsomorphism {
    nodes: Vec<usize>,
    edges: Vec<usize>,
    half_edges: Vec<usize>,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[pymethods]
impl PyIsomorphism {
    /// Image in `other` of each node index `0..n_nodes`.
    #[getter]
    fn nodes(&self) -> Vec<usize> {
        self.nodes.clone()
    }
    /// Image in `other` of each edge index `0..n_edges`.
    #[getter]
    fn edges(&self) -> Vec<usize> {
        self.edges.clone()
    }
    /// Image in `other` of each half-edge index `0..n_half_edges`.
    #[getter]
    fn half_edges(&self) -> Vec<usize> {
        self.half_edges.clone()
    }
    fn __repr__(&self) -> String {
        format!(
            "Isomorphism(nodes={:?}, edges={:?}, half_edges={:?})",
            self.nodes, self.edges, self.half_edges
        )
    }
    /// Print this isomorphism in IPython.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import graph as g
    /// >>> first = g.build(*map(g.node, "ab"), g.edge(g.source("a"), "ab", g.sink("b")))
    /// >>> second = g.build(*map(g.node, "xy"), g.edge(g.source("x"), "xy", g.sink("y")))
    /// >>> iso = first.isomorphism_to(second)
    /// >>> class Printer:
    /// ...     def text(self, value):
    /// ...         self.value = value
    /// >>> printer = Printer()
    /// >>> iso._repr_pretty_(printer, False)
    /// >>> assert printer.value == repr(iso)
    fn _repr_pretty_(&self, printer: &Bound<'_, PyAny>, cycle: bool) -> PyResult<()> {
        display::pretty(
            printer,
            if cycle {
                "Isomorphism(...)".to_owned()
            } else {
                self.__repr__()
            },
        )
    }
    /// Summarize the node, edge, and half-edge maps as `source→image` pairs in a
    /// theme-neutral HTML table.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import graph as g
    /// >>> first = g.build(*map(g.node, "ab"), g.edge(g.source("a"), "ab", g.sink("b")))
    /// >>> second = g.build(*map(g.node, "xy"), g.edge(g.source("x"), "xy", g.sink("y")))
    /// >>> html = first.isomorphism_to(second)._repr_html_()
    /// >>> assert "Isomorphism" in html and "0→" in html
    fn _repr_html_(&self) -> String {
        let rows = [
            ("Nodes", &self.nodes),
            ("Edges", &self.edges),
            ("Half-edges", &self.half_edges),
        ]
        .into_iter()
        .map(|(header, image)| Row {
            header: header.to_owned(),
            cells: vec![
                Cell::Number(image.len().to_string()),
                Cell::Code(arrow_mapping(image)),
            ],
        })
        .collect::<Vec<_>>();
        display::summary_card(
            "Isomorphism",
            None,
            &["Elements", "Count", "Mapping"],
            &rows,
        )
    }
}

pub(super) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PyAutomorphism>()?;
    module.add_class::<PyIsomorphism>()?;
    Ok(())
}

/// An automorphism-group order, which Linnet counts up to `u128::MAX`.
pub(super) fn automorphism_order(count: Option<u128>) -> PyResult<u128> {
    count.ok_or_else(|| PyOverflowError::new_err("the automorphism group order exceeds 2**128"))
}

/// A paired edge or a dangling half-edge with its ends ordered independently of the stored
/// source/sink roles.
struct Normal {
    tail: Hedge,
    head: Option<Hedge>,
    key: EdgeKey,
}

impl ElementKeys<u32> {
    /// The topology with the key ids or ranks as payloads.
    fn ranked(&self, graph: &PyHedgeGraph) -> HedgeGraph<u32, u32, u32> {
        let mut nodes = self.nodes.iter().copied();
        graph.map_data_ref(
            |_, _, _| nodes.next().expect("one key per node"),
            |_, edge, _, data| data.map(|_| self.edges[edge.0]),
            |hedge, _| self.hedges[hedge.0],
        )
    }
    /// Order the ends of an edge by its physical direction, else by half-edge key, else by
    /// node `position`.
    fn normal(
        &self,
        graph: &PyHedgeGraph,
        pair: HedgePair,
        edge: EdgeIndex,
        orientation: Orientation,
        position: impl Fn(NodeIndex) -> usize,
    ) -> Normal {
        let data = self.edges[edge.0];
        match pair {
            HedgePair::Unpaired { hedge, flow } => Normal {
                tail: hedge,
                head: None,
                key: (
                    data,
                    self.hedges[hedge.0],
                    0,
                    match (orientation, flow) {
                        (Orientation::Undirected, _) => 0,
                        (Orientation::Default, Flow::Source)
                        | (Orientation::Reversed, Flow::Sink) => 1,
                        _ => 2,
                    },
                ),
            },
            HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                let rank = |h: Hedge| (self.hedges[h.0], position(graph.node_id(h)));
                let (tail, head) = match orientation {
                    Orientation::Default => (source, sink),
                    Orientation::Reversed => (sink, source),
                    Orientation::Undirected if rank(source) <= rank(sink) => (source, sink),
                    Orientation::Undirected => (sink, source),
                };
                Normal {
                    tail,
                    head: Some(head),
                    key: (
                        data,
                        self.hedges[tail.0],
                        self.hedges[head.0],
                        (orientation != Orientation::Undirected).into(),
                    ),
                }
            }
        }
    }
    /// Edge order by normalized endpoint positions and keys.
    fn edge_order(
        &self,
        graph: &PyHedgeGraph,
        position: impl Fn(NodeIndex) -> usize + Copy,
    ) -> Vec<usize> {
        let mut order = graph
            .iter_edges()
            .map(|(pair, index, edge)| {
                let normal = self.normal(graph, pair, index, edge.orientation, position);
                let end = |h: Hedge| position(graph.node_id(h));
                (
                    (end(normal.tail), normal.head.map(end), normal.key),
                    index.0,
                )
            })
            .collect::<Vec<_>>();
        order.sort_unstable();
        order.into_iter().map(|(_, index)| index).collect()
    }
    /// Store every edge in its normal direction, so that the stored roles only depend on its
    /// class: Reversed becomes Default, and the tail of an undirected edge its source.
    fn normalize_directions(
        &self,
        graph: &mut PyHedgeGraph,
        position: impl Fn(NodeIndex) -> usize,
    ) {
        let flips = graph
            .iter_edges()
            .filter_map(|(pair, index, edge)| {
                let normal = self.normal(graph, pair, index, edge.orientation, &position);
                let (hedge, flow) = match pair {
                    HedgePair::Unpaired { hedge, flow } => (hedge, flow),
                    HedgePair::Paired { source, .. } | HedgePair::Split { source, .. } => {
                        (source, Flow::Source)
                    }
                };
                let wanted = if normal.tail == hedge && normal.key.3 != 2 {
                    Flow::Source
                } else {
                    Flow::Sink
                };
                let flip = wanted != flow || edge.orientation == Orientation::Reversed;
                flip.then_some((index, hedge, wanted, edge.orientation))
            })
            .collect::<Vec<_>>();
        for (index, hedge, flow, orientation) in flips {
            graph.set_flow(hedge, flow);
            if orientation == Orientation::Reversed {
                graph.set_orientation(index, Orientation::Default);
            }
        }
    }
}
impl PyGraph {
    /// A copy of the state, so that key callbacks run while no borrow is held.
    fn state_copy(&self, py: Python<'_>) -> PyResult<GraphState> {
        self.state
            .borrow()
            .as_ref()
            .ok_or_else(|| PyReferenceError::new_err("graph has been cleared"))?
            .copy(py)
    }
}
#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[pymethods]
impl PyGraph {
    fn __copy__(&self, py: Python<'_>) -> PyResult<Self> {
        Ok(Self::from_state(self.state_copy(py)?))
    }
    /// Canonical graph, old-to-new vertex map, automorphism-group size, and vertex orbits
    /// indexed by canonical vertex, each mapped to the smallest canonical vertex of its orbit.
    /// Keys are the element payloads, or what the key callbacks return for them; names and
    /// drawing metadata do not affect equivalence. Keys must be hashable; keys of the same kind
    /// compare by Python equality, Symbolica expressions structurally, and keys of different
    /// kinds never compare equal. Distinct keys sort as None, numbers (`numbers.Real`), strings,
    /// bytes, tuples and expressions, then other values by type name and repr, which must be
    /// the same for equal keys and differ for distinct ones; the default repr is rejected.
    /// The group counts permutations of identical dangling half-edges at a node, and swaps
    /// the ends of an undirected edge only when they have equal half-edge keys.
    ///
    /// The canonical graph is a reordered copy in which every edge is stored in a normal
    /// direction, so `Orientation.Reversed` edges become `Orientation.Default` with swapped
    /// roles. This graph is unchanged.
    ///
    /// Parameters
    /// ----------
    /// node_key : typing.Callable[[typing.Any], typing.Hashable] or None, optional
    ///     Called with each node payload; the result is the node's key. Defaults to None,
    ///     which uses the payload itself as the key.
    /// edge_key : typing.Callable[[typing.Any], typing.Hashable] or None, optional
    ///     Called with each edge payload; the result is the edge's key. Defaults to None,
    ///     which uses the payload itself as the key.
    /// half_edge_key : typing.Callable[[typing.Any], typing.Hashable] or None, optional
    ///     Called with each half-edge payload; the result is the half-edge's key. Defaults
    ///     to None, which uses the payload itself as the key.
    ///
    /// Returns
    /// -------
    /// tuple[Graph, list[int], int, list[int]]
    ///     The canonical graph, the canonical index of each original node, the automorphism
    ///     group order, and the orbit representative of each canonical node.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If a key is unhashable, or keys outside the built-in kinds lack a canonical order
    ///     (default repr, or type and repr that do not identify equality).
    /// ValueError
    ///     If a key is NaN.
    /// OverflowError
    ///     If the automorphism group order is `2**128` or more, beyond the largest
    ///     representable order `2**128 - 1`.
    #[pyo3(signature=(*, node_key=None, edge_key=None, half_edge_key=None))]
    #[gen_stub(override_return_type(type_repr = "tuple[Graph, list[int], int, list[int]]"))]
    fn canonize(
        &self,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr = "_LabelKey"))] node_key: Option<Bound<'_, PyAny>>,
        #[gen_stub(override_type(type_repr = "_LabelKey"))] edge_key: Option<Bound<'_, PyAny>>,
        #[gen_stub(override_type(type_repr = "_LabelKey"))] half_edge_key: Option<Bound<'_, PyAny>>,
    ) -> PyResult<CanonicalGraph> {
        let mut state = self.state_copy(py)?;
        let mut keys = PayloadKeys::new(
            py,
            node_key.as_ref(),
            edge_key.as_ref(),
            half_edge_key.as_ref(),
        );
        let read = keys.read(&state.graph)?;
        let keys = keys.rank(read)?;
        let ranked = keys.ranked(&state.graph);
        let canonical = py.detach(|| ranked.canonize_by(|&v| v, |&e| e, |&h| h));
        let size = automorphism_order(canonical.automorphism_count())?;
        let position = |n: NodeIndex| canonical.canonical_node(n).0;
        let n = state.graph.node_bound();
        let vertex_map = (0..n).map(|v| position(NodeIndex(v))).collect::<Vec<_>>();
        let mut node_order = vec![0; n];
        for (old, &new) in vertex_map.iter().enumerate() {
            node_order[new] = old;
        }
        let orbits = canonical.node_orbits();
        let mut smallest = vec![usize::MAX; n];
        for (old, &new) in vertex_map.iter().enumerate() {
            let first = &mut smallest[orbits[NodeIndex(old)].0];
            *first = (*first).min(new);
        }
        let orbit = node_order
            .iter()
            .map(|&old| smallest[orbits[NodeIndex(old)].0])
            .collect();
        let edge_order = keys.edge_order(&state.graph, position);
        keys.normalize_directions(&mut state.graph, position);
        state.reorder_nodes(node_order)?;
        state.reorder_edges(edge_order)?;
        let result = GraphState {
            revision: 0,
            element_epoch: 0,
            ..state
        };
        Ok((Self::from_state(result), vertex_map, size, orbit))
    }
    /// Return whether two graphs are isomorphic when elements must have equal keys.
    ///
    /// Keys are compared for equality only, so they need not be orderable. Names and drawing
    /// metadata do not affect the result.
    ///
    /// Parameters
    /// ----------
    /// other : Graph
    ///     Graph to compare with.
    /// node_key : typing.Callable[[typing.Any], typing.Hashable] or None, optional
    ///     Called with each node payload; the result is the node's key. Defaults to None,
    ///     which uses the payload itself as the key.
    /// edge_key : typing.Callable[[typing.Any], typing.Hashable] or None, optional
    ///     Called with each edge payload; the result is the edge's key. Defaults to None,
    ///     which uses the payload itself as the key.
    /// half_edge_key : typing.Callable[[typing.Any], typing.Hashable] or None, optional
    ///     Called with each half-edge payload; the result is the half-edge's key. Defaults
    ///     to None, which uses the payload itself as the key.
    ///
    /// Returns
    /// -------
    /// bool
    ///     Whether a key-preserving isomorphism exists.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If a key is unhashable.
    /// ValueError
    ///     If a key is NaN.
    #[pyo3(signature=(other, *, node_key=None, edge_key=None, half_edge_key=None))]
    fn is_isomorphic(
        &self,
        py: Python<'_>,
        other: &Self,
        #[gen_stub(override_type(type_repr = "_LabelKey"))] node_key: Option<Bound<'_, PyAny>>,
        #[gen_stub(override_type(type_repr = "_LabelKey"))] edge_key: Option<Bound<'_, PyAny>>,
        #[gen_stub(override_type(type_repr = "_LabelKey"))] half_edge_key: Option<Bound<'_, PyAny>>,
    ) -> PyResult<bool> {
        let (a, b) = (self.state_copy(py)?, other.state_copy(py)?);
        let mut keys = PayloadKeys::new(
            py,
            node_key.as_ref(),
            edge_key.as_ref(),
            half_edge_key.as_ref(),
        );
        // Equal ids for equal keys suffice: isomorphism does not depend on the key order.
        let (ka, kb) = (keys.read(&a.graph)?, keys.read(&b.graph)?);
        let (a, b) = (ka.ranked(&a.graph), kb.ranked(&b.graph));
        Ok(py.detach(|| a.is_isomorphic_by(&b, |&v| v, |&e| e, |&h| h)))
    }
    /// Sort edges by their endpoints and keys, ordered as in `canonize`, while fixing every
    /// vertex.
    ///
    /// The graph is reordered in place, so existing element views and topology results become
    /// stale.
    ///
    /// Parameters
    /// ----------
    /// edge_key : typing.Callable[[typing.Any], typing.Hashable] or None, optional
    ///     Called with each edge payload; the result is the edge's key. Defaults to None,
    ///     which uses the payload itself as the key.
    /// half_edge_key : typing.Callable[[typing.Any], typing.Hashable] or None, optional
    ///     Called with each half-edge payload; the result is the half-edge's key. Defaults
    ///     to None, which uses the payload itself as the key.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If a key is unhashable, or keys outside the built-in kinds lack a canonical order
    ///     (default repr, or type and repr that do not identify equality).
    /// ValueError
    ///     If a key is NaN.
    #[pyo3(signature=(*, edge_key=None, half_edge_key=None))]
    fn canonize_edges(
        &self,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr = "_LabelKey"))] edge_key: Option<Bound<'_, PyAny>>,
        #[gen_stub(override_type(type_repr = "_LabelKey"))] half_edge_key: Option<Bound<'_, PyAny>>,
    ) -> PyResult<()> {
        let state = self.state_copy(py)?;
        let mut keys = PayloadKeys::new(py, None, edge_key.as_ref(), half_edge_key.as_ref());
        let read = keys.read_edges(&state.graph)?;
        let keys = keys.rank(read)?;
        self.check_revision(state.revision)?;
        self.reorder_edges(keys.edge_order(&state.graph, |n| n.0))
    }
    /// Hashable canonical words and key tables `(words, node_keys, edge_keys, half_edge_keys)`.
    ///
    /// Equal for isomorphic graphs under the same key functions, without constructing a
    /// reordered graph. Key ordering follows the same rules as `canonize`.
    ///
    /// Parameters
    /// ----------
    /// node_key : typing.Callable[[typing.Any], typing.Hashable] or None, optional
    ///     Called with each node payload; the result is the node's key. Defaults to None,
    ///     which uses the payload itself as the key.
    /// edge_key : typing.Callable[[typing.Any], typing.Hashable] or None, optional
    ///     Called with each edge payload; the result is the edge's key. Defaults to None,
    ///     which uses the payload itself as the key.
    /// half_edge_key : typing.Callable[[typing.Any], typing.Hashable] or None, optional
    ///     Called with each half-edge payload; the result is the half-edge's key. Defaults
    ///     to None, which uses the payload itself as the key.
    ///
    /// Returns
    /// -------
    /// tuple
    ///     `(words, node_keys, edge_keys, half_edge_keys)`: the canonical integer words and
    ///     the distinct node, edge and half-edge keys they refer to.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If a key is unhashable, or keys outside the built-in kinds lack a canonical order
    ///     (default repr, or type and repr that do not identify equality).
    /// ValueError
    ///     If a key is NaN.
    #[pyo3(signature=(*, node_key=None, edge_key=None, half_edge_key=None))]
    #[gen_stub(override_return_type(
        type_repr = "tuple[tuple[builtins.int, ...], tuple[_Key, ...], tuple[_Key, ...], tuple[_Key, ...]]"
    ))]
    fn canonical_form(
        &self,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr = "_LabelKey"))] node_key: Option<Bound<'_, PyAny>>,
        #[gen_stub(override_type(type_repr = "_LabelKey"))] edge_key: Option<Bound<'_, PyAny>>,
        #[gen_stub(override_type(type_repr = "_LabelKey"))] half_edge_key: Option<Bound<'_, PyAny>>,
    ) -> PyResult<Py<PyTuple>> {
        let state = self.state_copy(py)?;
        let mut keys = PayloadKeys::new(
            py,
            node_key.as_ref(),
            edge_key.as_ref(),
            half_edge_key.as_ref(),
        );
        let read = keys.read(&state.graph)?;
        let (ranked_keys, values) = keys.rank_with_values(read)?;
        let ranked = ranked_keys.ranked(&state.graph);
        let form = py.detach(|| ranked.canonical_form_by(|&v| v, |&e| e, |&h| h));
        let words = PyTuple::new(py, form.words())?;
        let nodes = PyTuple::new(
            py,
            form.node_keys()
                .iter()
                .map(|&r| values[r as usize].clone_ref(py)),
        )?;
        let edges = PyTuple::new(
            py,
            form.edge_keys()
                .iter()
                .map(|&r| values[r as usize].clone_ref(py)),
        )?;
        let hedges = PyTuple::new(
            py,
            form.hedge_keys()
                .iter()
                .map(|&r| values[r as usize].clone_ref(py)),
        )?;
        Ok(PyTuple::new(py, [words, nodes, edges, hedges])?.unbind())
    }
    /// Return an `Isomorphism` mapping `self`'s nodes, edges, and half-edges to `other`'s,
    /// or `None` if the graphs are not isomorphic under the given keys.
    ///
    /// Keys are compared for equality only, as in `is_isomorphic()`.
    ///
    /// Parameters
    /// ----------
    /// other : Graph
    ///     Target graph of the isomorphism.
    /// node_key : typing.Callable[[typing.Any], typing.Hashable] or None, optional
    ///     Called with each node payload; the result is the node's key. Defaults to None,
    ///     which uses the payload itself as the key.
    /// edge_key : typing.Callable[[typing.Any], typing.Hashable] or None, optional
    ///     Called with each edge payload; the result is the edge's key. Defaults to None,
    ///     which uses the payload itself as the key.
    /// half_edge_key : typing.Callable[[typing.Any], typing.Hashable] or None, optional
    ///     Called with each half-edge payload; the result is the half-edge's key. Defaults
    ///     to None, which uses the payload itself as the key.
    ///
    /// Returns
    /// -------
    /// Isomorphism or None
    ///     Index maps from this graph's elements to `other`'s, or None.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If a key is unhashable.
    /// ValueError
    ///     If a key is NaN.
    #[pyo3(signature=(other, *, node_key=None, edge_key=None, half_edge_key=None))]
    fn isomorphism_to(
        &self,
        py: Python<'_>,
        other: &Self,
        #[gen_stub(override_type(type_repr = "_LabelKey"))] node_key: Option<Bound<'_, PyAny>>,
        #[gen_stub(override_type(type_repr = "_LabelKey"))] edge_key: Option<Bound<'_, PyAny>>,
        #[gen_stub(override_type(type_repr = "_LabelKey"))] half_edge_key: Option<Bound<'_, PyAny>>,
    ) -> PyResult<Option<PyIsomorphism>> {
        let (a, b) = (self.state_copy(py)?, other.state_copy(py)?);
        let mut keys = PayloadKeys::new(
            py,
            node_key.as_ref(),
            edge_key.as_ref(),
            half_edge_key.as_ref(),
        );
        let (ka, kb) = (keys.read(&a.graph)?, keys.read(&b.graph)?);
        let (a_ranked, b_ranked) = (ka.ranked(&a.graph), kb.ranked(&b.graph));
        let iso = py.detach(|| a_ranked.isomorphism_by(&b_ranked, |&v| v, |&e| e, |&h| h));
        Ok(iso.map(|iso| PyIsomorphism {
            nodes: iso.nodes.into_iter().map(|(_, n)| n.0).collect(),
            edges: iso.edges.into_iter().map(|(_, e)| e.0).collect(),
            half_edges: iso.hedges.into_iter().map(|(_, h)| h.0).collect(),
        }))
    }
    /// Generating set of automorphisms of the graph under the given keys.
    ///
    /// Each `Automorphism` gives the node and half-edge permutations indexed by `self`'s
    /// element indices. The generated subgroup has order `canonize(...)[2]`.
    ///
    /// Keys are compared for equality only, as in `is_isomorphic()`.
    ///
    /// Parameters
    /// ----------
    /// node_key : typing.Callable[[typing.Any], typing.Hashable] or None, optional
    ///     Called with each node payload; the result is the node's key. Defaults to None,
    ///     which uses the payload itself as the key.
    /// edge_key : typing.Callable[[typing.Any], typing.Hashable] or None, optional
    ///     Called with each edge payload; the result is the edge's key. Defaults to None,
    ///     which uses the payload itself as the key.
    /// half_edge_key : typing.Callable[[typing.Any], typing.Hashable] or None, optional
    ///     Called with each half-edge payload; the result is the half-edge's key. Defaults
    ///     to None, which uses the payload itself as the key.
    ///
    /// Returns
    /// -------
    /// list[Automorphism]
    ///     Generators of the key-preserving automorphism group.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If a key is unhashable.
    /// ValueError
    ///     If a key is NaN.
    #[pyo3(signature=(*, node_key=None, edge_key=None, half_edge_key=None))]
    fn automorphism_generators(
        &self,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr = "_LabelKey"))] node_key: Option<Bound<'_, PyAny>>,
        #[gen_stub(override_type(type_repr = "_LabelKey"))] edge_key: Option<Bound<'_, PyAny>>,
        #[gen_stub(override_type(type_repr = "_LabelKey"))] half_edge_key: Option<Bound<'_, PyAny>>,
    ) -> PyResult<Vec<PyAutomorphism>> {
        let state = self.state_copy(py)?;
        let mut keys = PayloadKeys::new(
            py,
            node_key.as_ref(),
            edge_key.as_ref(),
            half_edge_key.as_ref(),
        );
        let read = keys.read(&state.graph)?;
        let ranked = read.ranked(&state.graph);
        let n_nodes = state.graph.node_bound();
        let n_hedges = read.hedges.len();
        let generators = py.detach(|| {
            let canonical = ranked.canonize_by(|&v| v, |&e| e, |&h| h);
            canonical
                .generators()
                .map(|auto| PyAutomorphism {
                    nodes: (0..n_nodes).map(|v| auto.node(NodeIndex(v)).0).collect(),
                    half_edges: (0..n_hedges).map(|h| auto.hedge(Hedge(h)).0).collect(),
                })
                .collect()
        });
        Ok(generators)
    }
    /// Export a Mermaid flowchart, with escaped display labels and dangling terminals.
    fn to_mermaid(&self, py: Python<'_>) -> PyResult<String> {
        let state = self.state_copy(py)?;
        let mut lines = vec!["flowchart LR".to_owned()];
        let label = |data: &Py<PyAny>| -> PyResult<String> {
            Ok(data
                .bind(py)
                .str()?
                .to_string()
                .replace('&', "&amp;")
                .replace('"', "&quot;")
                .replace('<', "&lt;")
                .replace('>', "&gt;")
                .replace('\n', " "))
        };
        for (i, _, node) in state.graph.iter_nodes() {
            lines.push(format!("  n{}[\"{}\"]", i.0, label(&node.data)?));
        }
        for (pair, index, edge) in state.graph.iter_edges() {
            let (mut a, mut b) = match pair {
                HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => (
                    format!("n{}", state.graph.node_id(source).0),
                    format!("n{}", state.graph.node_id(sink).0),
                ),
                HedgePair::Unpaired { hedge, flow } => {
                    let n = format!("n{}", state.graph.node_id(hedge).0);
                    let t = format!("e{}", index.0);
                    lines.push(format!("  {t}(( ))"));
                    if flow == Flow::Source {
                        (n, t)
                    } else {
                        (t, n)
                    }
                }
            };
            if edge.orientation == Orientation::Reversed {
                std::mem::swap(&mut a, &mut b);
            }
            let arrow = if edge.orientation == Orientation::Undirected {
                "---"
            } else {
                "-->"
            };
            lines.push(format!(
                "  {a} {arrow}|\"{}\"| {b}",
                label(&edge.data.data)?
            ));
        }
        Ok(lines.join("\n"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn permutations_print_in_disjoint_cycle_notation() {
        let cycles = permutation_cycles(&[1, 0, 2, 4, 5, 3]);
        assert_eq!(cycles, vec![vec![0, 1], vec![3, 4, 5]]);
        assert_eq!(cycle_notation(&cycles), "(0 1)(3 4 5)");
        assert_eq!(cycle_notation(&permutation_cycles(&[0, 1, 2])), "()");
        assert_eq!(
            arrow_mapping(&[2, 0, 1]),
            "0\u{2192}2, 1\u{2192}0, 2\u{2192}1"
        );
        assert_eq!(gcd(12, 18), 6);
    }

    #[test]
    fn automorphism_cards_report_the_permutation_order() {
        let rotation = PyAutomorphism {
            nodes: vec![1, 2, 0, 4, 3],
            half_edges: vec![0, 1],
        };
        let html = rotation._repr_html_();
        assert!(html.contains("order 6"));
        assert!(html.contains("<code>(0 1 2)(3 4)</code>"));
        let identity = PyAutomorphism {
            nodes: vec![0, 1],
            half_edges: vec![0],
        };
        assert!(identity._repr_html_().contains(">identity<"));
    }
}
