#import "crates/linnest/typst/src/lib.typ": graph, subgraph
#import "crates/linnest/typst/src/render/layout.typ" as renderer
#import "gamma-physics-edge-style.typ" as physics
#import "gamma-layout-core.typ": bind-render

// Every hit region and half-edge label links to the inspection details of its own
// half, which follow the shared ones of the edge and replace its rows with the same
// label, and its compact card and expanded rows as a whole, but never rename the edge,
// its vertices or its half-edges. The links of a whole edge and of the opposite half
// never carry them.
#let render = bind-render(
  graph: graph,
  renderer: renderer,
  physics: physics,
  edge-style: (default-edge: physics.default-edge, map: physics.default-map),
  subgraph: subgraph,
)

// The inspection data of an edge with details of its own for either half.
#let inspection(source, sink) = {
  let own(id, side) = (
    summary: side + " of " + str(id),
    chip: "i" + str(id),
    badge: "cof*(3)",
    "context": side + " · slot 1",
    properties: (("Slot", str(id)), ("Side", side)),
    expanded-properties: (("Slot", "dind(cof(3, i))"),),
    // None of these may replace the topology of the drawing.
    edge: 91,
    source: 89,
    sink: 88,
    orientation: "forged",
    source-hedge: 87,
    sink-hedge: 86,
    half-edge: 77,
    node: 66,
    flow: "wrong",
    pair: 55,
  )
  (
    source-hedge: source,
    sink-hedge: sink,
    summary: "shared",
    chip: "i",
    badge: "cof(3)",
    properties: (("Side", "both"), ("Order", "1")),
    expanded-properties: (("Edge", "whole"),),
    source-details: own(source, "source"),
    sink-details: own(sink, "sink"),
  )
}

// A forward-scattering graph whose initial state is drawn as two halves, which
// both keep the inspection data of the sewn edge.
#context render(
  (
    options: (show-half-edge-ids: true, mode: "cross-section"),
    layouts: ((steps: 0, label-steps: 0),),
    draw: (title: none, identity-targets: true),
  ),
  input: graph.build({
    graph.node(<a>)
    graph.node(<b>)
    graph.edge(
      graph.source(<b>),
      graph.sink(<a>),
      particle: "a",
      is_cut: 0,
      inspection: inspection(7, 8),
    )
    graph.edge(graph.source(<a>), graph.sink(<b>), particle: "g", inspection: inspection(9, 10))
  }),
)

// Edges without inspection data of their own, or that rename one half-edge only.
#metadata(none) <ordinary>
#context render(
  (
    layouts: ((steps: 0, label-steps: 0),),
    draw: (title: none, identity-targets: true),
  ),
  input: graph.build({
    graph.node(<a>)
    graph.node(<b>)
    graph.edge(graph.source(<a>), graph.sink(<b>))
    graph.edge(graph.source(<a>), graph.sink(<b>), inspection: (source-hedge: 17))
    graph.edge(graph.source(<b>), particle: "a")
  }),
)

#context {
  // The links to an edge and to its halves name both half-edges: the drawn ones,
  // unless the edge renames them, and none where the edge has no half.
  let expected = ("0": (0, 1), "1": (17, 3), "2": (4, none))
  let seen = (edge: (), halfedge: ())
  for link in query(selector(link).after(<ordinary>)) {
    let (target, details) = link.dest.split("?")
    let (kind, id) = target.trim("#linnet-", at: start).split("-")
    if kind == "node" { continue }
    let details = json(bytes(details))
    let hedges = (details.source-hedge, details.sink-hedge)
    assert.eq(hedges, expected.at(str(details.edge)), message: link.dest)
    if kind == "halfedge" {
      let (own, pair) = if details.flow == "source" { hedges } else { hedges.rev() }
      assert.eq((id, details.half-edge, details.pair), (str(own), own, pair))
    }
    seen.at(kind).push(id)
  }
  assert.eq(seen.edge.dedup().sorted(), ("0", "1", "2"))
  assert.eq(seen.halfedge.dedup().sorted(), ("0", "1", "17", "3", "4"))
}

#context {
  // The topology that the links to an edge and to its halves share.
  let topology(details) = (
    "edge", "source", "sink", "orientation", "source-hedge", "sink-hedge",
  ).map(key => details.at(key))
  let edges = (:)
  let halves = (:)
  for link in query(selector(link).before(<ordinary>)) {
    let (target, ..details) = link.dest.split("?")
    let (kind, id) = target.trim("#linnet-", at: start).split("-")
    if kind == "node" { continue }
    let details = json(bytes(details.join("?")))
    let keys = details.keys()
    assert("source-details" not in keys and "sink-details" not in keys, message: link.dest)
    if kind == "edge" {
      let shared = (("Side", "both"), ("Order", "1"))
      assert.eq((details.summary, details.properties), ("shared", shared))
      assert.eq((details.chip, details.badge), ("i", "cof(3)"))
      assert.eq(details.expanded-properties, (("Edge", "whole"),))
      assert("context" not in keys, message: link.dest)
      assert.eq(str(details.edge), id)
      // The hit regions of an edge name the half they lie on, its label does not.
      if "half-edge" in keys { edges.insert(str(details.half-edge), topology(details)) }
      continue
    }
    assert.eq(details.summary, details.flow + " of " + id)
    let own = (("Slot", id), ("Side", details.flow))
    assert.eq(details.properties, (("Order", "1"),) + own)
    assert.eq(details.expanded-properties, (("Slot", "dind(cof(3, i))"),))
    assert.eq((details.chip, details.badge), ("i" + id, "cof*(3)"))
    assert.eq(details.at("context"), details.flow + " · slot 1")
    // The topology wins over details of the same name.
    assert.eq(str(details.half-edge), id)
    let place = (details.flow, details.node, details.pair)
    halves.insert(id, (place: place, topology: topology(details)))
  }
  // Vertex a is 0 and b is 1; the halves of the opened cut stay a pair.
  let places = (
    "7": ("source", 1, 8),
    "8": ("sink", 0, 7),
    "9": ("source", 0, 10),
    "10": ("sink", 1, 9),
  )
  assert.eq(halves.pairs().map(((id, half)) => (id, half.place)).to-dict(), places)
  assert.eq(halves.pairs().map(((id, half)) => (id, half.topology)).to-dict(), edges)
}
