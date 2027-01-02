// Subgraphs pair native selection bytes with Typst-only data and hedge-data
// (keyed by str(hedge ID)). Topology signatures bind selections to incidence
// and names, not graph identity or drawing state; raw bytes are not public inputs.

#import "graph.typ" as graph-module
#import "impl/subgraph.typ" as _impl

#let _plugin = plugin("../linnest.wasm")

/// Builds a half-edge selection from a base62 label.
///
/// ```example
/// #let g = samples.diamond
/// #let east = subgraph.compass(g, "e")
/// #let same = subgraph.label(g, subgraph.to-label(east))
/// #draw(g, subgraph: same, unit: 1.7)
/// ```
/// -> dictionary
#let label(
  /// Graph object whose half-edge set the label refers to. -> dictionary
  graph,
  /// Base62 subgraph label returned by @to-label or produced by Linnest. -> string
  label,
) = _impl.wrap(
  _plugin.graph_archived_subgraph(
    graph-module.graph-bytes(graph),
    cbor.encode(label),
  ),
  topology: _impl.topology(graph),
)

/// Builds a half-edge selection from an array of booleans.
///
/// ```example
/// #let g = samples.compact-link
/// #let first = subgraph.bits(g, (true, false))
/// #draw(g, subgraph: first, show-half-edge-ids: true, unit: 5.2)
/// ```
/// -> dictionary
#let bits(
  /// Graph object whose half-edge order defines the bit array. -> dictionary
  graph,
  /// One boolean per half-edge in graph order. A `true` at index `i`
  /// selects half-edge `i`. -> array
  bits,
) = _impl.wrap(
  _plugin.graph_archived_subgraph(
    graph-module.graph-bytes(graph),
    cbor.encode(bits),
  ),
  topology: _impl.topology(graph),
)

/// Selects half-edges with a given DOT compass point, such as `"n"` or `"s"`.
///
/// ```example
/// #let g = samples.diamond
/// #let east = subgraph.compass(g, "e")
/// #draw(g, subgraph: east, unit: 1.7)
/// ```
/// -> dictionary
#let compass(
  /// Graph object to filter by half-edge compass statement. -> dictionary
  graph,
  /// DOT compass point such as `"n"`, `"s"`, `"e"`, or `"w"`. -> string
  compass,
) = _impl.wrap(
  _plugin.graph_archived_compass_subgraph(
    graph-module.graph-bytes(graph),
    cbor.encode(compass),
  ),
  topology: _impl.topology(graph),
)

/// Encodes the selected half-edges in a base62 label.
///
/// The @label function restores membership on a graph. Only the original
/// subgraph retains its topology signature and annotations.
///
/// ```example
/// #let g = samples.compact-link
/// #let s = subgraph.select(g, hedges: (0,))
/// #draw(g, subgraph: s, unit: 5.2, show-half-edge-ids: true,
///   title: subgraph.to-label(s))
/// ```
/// -> string
#let to-label(
  /// Subgraph object returned by this module or by `graph.cycles`/`graph.forests`. -> dictionary
  subgraph,
) = cbor(_plugin.subgraph_label(_impl.subgraph-bytes(subgraph)))

/// Lists the half-edge indices in a selection.
///
/// ```example
/// #let g = samples.compact-link
/// #let s = subgraph.select(g, hedges: (0,))
/// #draw(g, subgraph: s, unit: 5.2, show-half-edge-ids: true,
///   title: repr(subgraph.hedges(s)))
/// ```
/// -> array
#let hedges(
  /// Subgraph object to inspect. -> dictionary
  subgraph,
) = cbor(_plugin.subgraph_hedges(_impl.subgraph-bytes(subgraph)))

/// Checks whether a selection contains a given half-edge.
///
/// ```example
/// #let g = samples.compact-link
/// #let s = subgraph.select(g, hedges: (0,))
/// #draw(g, subgraph: s, unit: 5.2, show-half-edge-ids: true,
///   title: repr(subgraph.contains(s, 0)))
/// ```
/// -> bool
#let contains(
  /// Subgraph object to inspect. -> dictionary
  subgraph,
  /// Half-edge index to test. -> int
  hedge,
) = {
  cbor(_plugin.subgraph_contains_hedge(
    _impl.subgraph-bytes(subgraph),
    cbor.encode(hedge),
  ))
}

#let _edge-half(edge, key) = {
  let half = edge.at(key + "-half-edge", default: none)
  if half == none {
    edge.at(key, default: none)
  } else {
    half
  }
}

#let _half-edge-count(graph) = {
  let count = 0
  for edge in graph-module.edges(graph) {
    for endpoint in (_edge-half(edge, "source"), _edge-half(edge, "sink")) {
      if endpoint != none {
        count = calc.max(count, endpoint.hedge + 1)
      }
    }
  }
  count
}

/// Selects half-edges by node, edge, endpoint, or half-edge ID.
///
/// ```example
/// #let g = samples.diamond
/// #let left = subgraph.select(g, nodes: (<a>,),
///   source: (<bd>,), sink: (<cd>,))
/// #draw(g, subgraph: left, unit: 1.7)
/// ```
///
/// The result is the union of all selections. In this example it includes
/// the crown of `a`, the source half of `bd`, and the sink half of `cd`.
///
/// - Node and edge references accept Typst labels or numeric IDs.
/// - `source` and `sink` refer to structural endpoints, independently of
///   drawn arrow orientation.
/// - An isolated node contributes no half-edges. Unknown references and
///   requests for missing halves raise errors.
/// -> dictionary
#let select(
  /// Graph whose records define names and IDs. -> dictionary
  g,
  /// All half-edges incident to the specified nodes. -> array
  nodes: (),
  /// All available halves of the specified edges. -> array
  edges: (),
  /// Source halves of the specified edges. -> array
  source: (),
  /// Sink halves of the specified edges. -> array
  sink: (),
  /// Exact numeric half-edge IDs. -> array
  hedges: (),
) = {
  let node-records = graph-module.nodes(g)
  let edge-records = graph-module.edges(g)
  let resolved = (:)
  for (kind, refs) in (nodes: nodes, edges: edges, source: source, sink: sink) {
    assert(
      type(refs) == array,
      message: "subgraph.select: " + kind + " must be an array",
    )
    let records = if kind == "nodes" { node-records } else { edge-records }
    let field = if kind == "nodes" { "node" } else { "edge" }
    resolved.insert(kind, refs.map(value => {
      assert(
        type(value) == int or type(value) == type(<name>),
        message: "subgraph.select: "
          + field
          + " reference must be an integer or Typst label",
      )
      let record = records.find(record => if type(value) == int {
        record.at(field) == value
      } else {
        record.at("name", default: none) == value
      })
      assert(
        record != none,
        message: "subgraph.select: unknown " + field + " " + repr(value),
      )
      record.at(field)
    }))
  }

  let selected = (:)
  let all-hedges = ()
  for edge in edge-records {
    for flow in ("source", "sink") {
      let half = _edge-half(edge, flow)
      let requested = edge.edge in resolved.at(flow)
      assert(
        not requested or half != none,
        message: "subgraph.select: edge "
          + str(edge.edge)
          + " has no "
          + flow
          + " half-edge",
      )
      if half != none {
        all-hedges.push(half.hedge)
        if (
          requested
            or edge.edge in resolved.edges
            or half.node in resolved.nodes
        ) {
          selected.insert(str(half.hedge), true)
        }
      }
    }
  }
  assert(
    type(hedges) == array,
    message: "subgraph.select: hedges must be an array",
  )
  for hedge in hedges {
    assert(
      type(hedge) == int and hedge in all-hedges,
      message: "subgraph.select: unknown half-edge ID " + repr(hedge),
    )
    selected.insert(str(hedge), true)
  }
  bits(g, range(all-hedges.len()).map(i => str(i) in selected))
}

/// Annotates a selection with native Typst values without WebAssembly
/// serialization.
///
/// The `data` argument applies to the entire selection. The `hedge` argument
/// determines the annotations on individual half-edges.
///
/// - `none` keeps the existing annotations.
/// - A callback replaces each selected annotation with its return value,
///   including `none`.
/// - Any other value applies uniformly to all selected half-edges.
///
/// The callback receives the original endpoint record plus the numeric `edge`
/// ID, `edge-name` (a Typst label or `none`), and `flow` (`"source"` or `"sink"`).
/// The `data` field contains the current annotation and `graph-data` contains
/// the original half-edge data.
///
/// Only selected half-edges retain annotations. To store a function as data,
/// return it from the updater. Only the function supplied as `hedge` runs.
///
/// ```illustration
/// #let g = samples.diamond
/// #let s = subgraph.select(g, edges: (<ab>, <bd>))
/// #let path = subgraph.with-data(g, s, data: [Upper route],
///   hedge: h => h.flow)
/// #draw(g, subgraph: path, title: path.data, unit: 1.6)
/// ```
/// -> dictionary
#let with-data(
  /// Compatible graph supplying endpoint records and graph data. -> dictionary
  g,
  /// Subgraph to annotate. -> dictionary
  s,
  /// Replacement subgraph-wide data, or `auto` to preserve it. -> any
  data: auto,
  /// Half-edge updater, constant annotation, or `none` to preserve annotations. -> any
  hedge: none,
) = {
  let s = _impl.validate(g, s)
  let annotations = s.hedge-data
  if hedge != none {
    annotations = (:)
    let selected = hedges(s)
    for edge in graph-module.edges(g) {
      for flow in ("source", "sink") {
        let half = _edge-half(edge, flow)
        if half != none and half.hedge in selected {
          let key = str(half.hedge)
          let value = if type(hedge) == function {
            hedge(
              half
                + (
                  edge: edge.edge,
                  edge-name: edge.at("name", default: none),
                  flow: flow,
                  data: s.hedge-data.at(key, default: none),
                  graph-data: half.at("data", default: none),
                ),
            )
          } else { hedge }
          annotations.insert(key, value)
        }
      }
    }
  }
  _impl.wrap(
    s.bytes,
    data: if data == auto { s.data } else { data },
    hedge-data: annotations,
    topology: s.topology,
  )
}

/// Returns the annotation of a selected half-edge, or `none` for an
/// unannotated half-edge. The ID must be in range and in the selection.
///
/// ```illustration
/// #let g = samples.compact-link
/// #let s = subgraph.select(g, hedges: (0,))
/// #let s = subgraph.with-data(g, s, hedge: h => h.flow)
/// #draw(g, subgraph: s, title: subgraph.hedge-data(s, 0),
///   show-half-edge-ids: true, unit: 5.2)
/// ```
/// -> any
#let hedge-data(
  /// Subgraph whose annotation is read. -> dictionary
  s,
  /// Selected numeric half-edge ID. -> int
  h,
) = {
  assert(
    type(h) == int and h in hedges(s),
    message: "subgraph.hedge-data: half-edge ID is not selected: " + repr(h),
  )
  s.hedge-data.at(str(h), default: none)
}

/// Selects all half-edges outside the given subgraph.
///
/// The complement retains the shared data. Newly selected half-edges
/// have no annotations.
///
/// ```illustration
/// #let g = samples.diamond
/// #let s = subgraph.select(g, nodes: (<a>, <b>))
/// #let rest = subgraph.complement(g, s)
/// <<<#draw(g, subgraph: rest, unit: 1.6)
/// >>>#samples.compare((s, rest), part => draw(g, subgraph: part, unit: 1.6), captions: ("selected", "complement"))
/// ```
/// -> dictionary
#let complement(
  /// Graph object whose half-edge order defines the result. -> dictionary
  graph,
  /// Subgraph object to invert. -> dictionary
  selected,
) = {
  let selected = _impl.validate(graph, selected)
  let selected-hedges = hedges(selected)
  let result = bits(
    graph,
    range(_half-edge-count(graph)).map(i => not selected-hedges.contains(i)),
  )
  result.data = selected.data
  result
}

/// Tests whether either half of an edge belongs to the selection.
///
/// The predicate applies to the complete edge, so a style callback can
/// highlight both halves even when only one is selected.
///
/// ```illustration
/// #let g = samples.diamond
/// #let s = subgraph.select(g, nodes: (<a>,))
/// #draw(g, unit: 1.7, subgraph: s, edge-style: e => {
///   if subgraph.contains-edge(s, e) { (stroke: teal + 1.5pt) }
///   else { (stroke: luma(145) + 0.7pt) }
/// })
/// ```
/// -> bool
#let contains-edge(
  /// Subgraph object to inspect. -> dictionary
  subgraph,
  /// Edge record from `graph.edges(...)` or draw callback data. -> dictionary
  edge,
) = {
  let selected = hedges(subgraph)
  let source = _edge-half(edge, "source")
  let sink = _edge-half(edge, "sink")
  (
    (source != none and source.hedge in selected)
      or (sink != none and sink.hedge in selected)
  )
}

/// Computes node depths by breadth-first traversal of the selected edges.
///
/// Each depth counts edges along a shortest path from the root using
/// only the selected edges.
///
/// ```illustration
/// #let g = samples.diamond
/// #let s = subgraph.select(g, edges: (<ab>, <ac>, <bd>))
/// #let depth = subgraph.node-depths(g, s, root: 0)
/// #draw(g, subgraph: s, unit: 1.7,
///   node-label: n => str(depth.at(str(n.vid))))
/// ```
/// -> dictionary
#let node-depths(
  /// Graph object to inspect. -> dictionary
  graph,
  /// Subgraph whose selected half-edges define the traversal edges. -> dictionary
  selected,
  /// Root node index. -> int
  root: 0,
) = {
  let selected = _impl.validate(graph, selected)
  let adjacency = (:)
  for edge in graph-module.edges(graph) {
    let source = _edge-half(edge, "source")
    let sink = _edge-half(edge, "sink")
    if source != none and sink != none and contains-edge(selected, edge) {
      let source-key = str(source.node)
      let sink-key = str(sink.node)
      adjacency.insert(
        source-key,
        adjacency.at(source-key, default: ()) + (sink.node,),
      )
      adjacency.insert(
        sink-key,
        adjacency.at(sink-key, default: ()) + (source.node,),
      )
    }
  }

  let depths = (:)
  let frontier = (root,)
  depths.insert(str(root), 0)
  while frontier.len() > 0 {
    let next = ()
    for node in frontier {
      for child in adjacency.at(str(node), default: ()) {
        if not (str(child) in depths) {
          depths.insert(str(child), depths.at(str(node)) + 1)
          next.push(child)
        }
      }
    }
    frontier = next
  }
  depths
}
