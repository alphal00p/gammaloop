#import "crates/linnest/typst/src/lib.typ": graph, layout, draw, subgraph
#import "crates/linnest/typst/src/render/layout.typ" as renderer
#import "gamma-physics-edge-style.typ" as physics
#import "gamma-layout-core.typ": autogen-external-edge-fields, bind-layout
#set page(width: auto, height: auto, margin: 0pt)

// This tests the renderer's compact DOT contract with dangling cut pairs. The end of
// the file covers unsplit forward-scattering graphs, compact and annotated.
#let input = ```dot
digraph {
  ext0 [style=invis, is_cut=10];
  ext1 [style=invis, is_cut=20];
  ext2 [style=invis, is_cut=20];
  ext3 [style=invis, is_cut=10];
  right -> ext0 [id=0, particle="e-"];
  right -> ext1 [id=1, particle="e+"];
  ext2 -> left [id=2, particle="e-"];
  ext3 -> left [id=3, particle="e+"];
  left -> right [id=4, particle="photon"];
}
```.text
#let original = graph.parse(input).first()
#let gamma-layout = bind-layout(
  graph: graph, subgraph: subgraph, renderer: renderer, physics: physics,
  edge-style: (default-edge: physics.default-edge, map: physics.default-map),
)

// Exercise the actual Gamma entrypoint: automatic cross-section detection must
// enable placement, pair by inherited invisible-node cut tags, and freely group each row.
#context gamma-layout(input, auto-mode: true,
  edge-style-options: (momentum-arrows: true, show-particle: false),
  layout-passes: ((solver: (seed: 42, depth-scale: 2), labels: (steps: 2)),),
  diagram-options: (title: none, draw-after: (g, _) => {
    let nodes = graph.nodes(g)
    let edges = graph.edges(g)
    let left = calc.min(..nodes.map(node => node.pos.x))
    let right = calc.max(..nodes.map(node => node.pos.x))
    let labels = graph.info(g).data.at("linnest-style").at("edge-label")
    for eid in range(4) {
      let edge = edges.at(eid)
      let edge-dot = graph.dot(g).split("\n").find(
        line => line.contains("->") and line.contains("[id=" + str(eid) + " "),
      )
      assert(edge-dot.contains("y:@is_cut-"))
      assert(edge.statements.at("pos-z") == "0")
      assert(edge.statements.at("pos-z-mode") == "pin")
      if eid < 2 { assert(edge.pos.x > right) }
      else { assert(edge.pos.x < left) }
      // Cut matching never renumbers EMR momentum labels: equal tags still
      // display distinct q_0/q_3 and q_1/q_2 labels.
      let label = repr(labels((eid: eid, data: edge.data)))
      assert(label.contains("base: [q]"))
      assert(label.contains("b: [" + str(eid) + "]"))
    }
    assert(edges.at(0).pos.y == edges.at(3).pos.y)
    assert(edges.at(1).pos.y == edges.at(2).pos.y)
    assert(edges.at(0).pos.x == edges.at(1).pos.x)
    assert(edges.at(2).pos.x == edges.at(3).pos.x)
    assert(edges.at(0).statements.at("is_cut") == edges.at(3).statements.at("is_cut"))
    assert(edges.at(1).statements.at("is_cut") == edges.at(2).statements.at("is_cut"))
    ()
  }),
)

// A provided coordinate is authoritative without suppressing the other axis's
// automatic placement. Include a complete XY override and an internal depth pin.
#let partial = graph.map(original, edge: edge => {
  if edge.edge == 0 { (pos: graph.pos(y: -17, z: graph.start(3))) }
  else if edge.edge == 1 { (pos: graph.pos(x: 25, y: 11, z: graph.pin(4))) }
  else if edge.edge == 2 { (pos: graph.pos(x: -30, z: graph.pin(5))) }
  else if edge.edge == 4 { (pos: graph.pos(z: graph.pin(9))) }
})
#let before = graph.edges(partial)
#assert(not before.at(0).at("pos-x-set") and before.at(0).at("pos-y-set"))
#assert(before.at(2).at("pos-x-set") and not before.at(2).at("pos-y-set"))
#let prepared = autogen-external-edge-fields(partial, graph: graph, match-field: "is_cut")
#let prepared-edges = graph.edges(prepared)
#for eid in (0, 1, 2, 3) {
  assert(prepared-edges.at(eid).at("pos-x-set"))
  assert(prepared-edges.at(eid).at("pos-y-set"))
}
#let positioned = layout(prepared,
  solver: (seed: 42, steps: 80, depth-scale: 2), labels: (steps: 0))
#let edges = graph.edges(positioned)
#assert(edges.at(0).pos.y == -17)
#assert(edges.at(0).pos.x > 0)
#assert(edges.at(1).pos == before.at(1).pos)
#assert(edges.at(2).pos.x == -30)
#for eid in (2, 3) {
  let edge-dot = graph.dot(positioned).split("\n").find(
    line => line.contains("->") and line.contains("[id=" + str(eid) + " "),
  )
  assert(edge-dot.contains("y:@is_cut-"))
  assert(edges.at(eid).pos.y != prepared-edges.at(eid).pos.y)
}
#for eid in (0, 1, 2, 3) {
  assert(edges.at(eid).statements.at("pos-z") == "0")
  assert(edges.at(eid).statements.at("pos-z-mode") == "pin")
}
#assert(edges.at(4).statements.at("pos-z") == "9")
#assert(edges.at(4).statements.at("pos-z-mode") == "pin")
#draw(positioned, title: none)

// Public Gamma layout keeps outside labels close to the free endpoint, with
// extra room only when momentum is shown (layout-core's label-length-scale of
// 0.45 versus 0.30). Explicit layout distances still win.
#let spacing-input = ```dot
digraph {
  a [pos="0,0!"];
  exte0 [style=invis];
  exte1 [style=invis];
  exte0 -> a [id=0 particle="e-" is_cut="42" pos="-8,0!"];
  a -> exte1 [id=1 particle="e-" is_cut="42" pos="8,0!"];
}
```.text
#for cross-section in (false, true) {
  for (arrows, momentum, distance, expected) in (
    (true, auto, none, 0.60),
    (true, false, none, 0.45),
    (false, auto, none, 0.45),
    (false, true, none, 0.60),
    (true, false, 0.6, 0.6),
  ) {
    context gamma-layout(spacing-input,
      amplitude-mode: not cross-section, cross-section-mode: cross-section,
      edge-style-options: (momentum-arrows: arrows, show-momentum: momentum),
      layout-passes: ((viewport-w: 1, viewport-h: 1, spring: (length: 1),
        solver: (algorithm: "force", steps: 0), labels: (steps: 1, repulsion: 0,
          ..if distance == none { (:) } else { (external-distance: distance) })),),
      diagram-options: (title: none, draw-after: (g, _) => {
        for edge in graph.edges(g) {
          let sign = if edge.source == none { -1 } else { 1 }
          assert(calc.abs(edge.label-pos.x - edge.pos.x - sign * expected) < 1e-9)
          assert(calc.abs(edge.label-pos.y - edge.pos.y) < 1e-9)
        }
        ()
      }),
    )
  }
}

// Forward scattering from the unsplit graph: a sewn initial-state edge tagged
// by `is_cut` (compact DOT) or by a non-null `external` (annotated FeynKit DOT,
// here `epemttbar.dot` with connections 0 and 1) opens into a left leg at its
// sink and a right leg at its source that share one Y group.
#let forward = ```dot
digraph {
  a; b;
  b -> a [id=0, particle="e-", is_cut=5];
  a -> b [id=1, particle="e-"];
  a -> b [id=2, particle="photon"];
}
```.text
#let _tag(edge) = {
  let data = edge.at("data", default: none)
  if type(data) == dictionary and "is_cut" in data { str(data.is_cut) }
  else { edge.statements.at("is_cut", default: none) }
}
#let assert-opened(connections) = (g, _) => {
  let legs = graph.edges(g).filter(edge => edge.source == none or edge.sink == none)
  assert(legs.len() == 2 * connections, message: repr(legs.len()))
  for leg in legs.filter(edge => edge.source == none) {
    let partners = legs.filter(other => other.edge != leg.edge and _tag(other) == _tag(leg))
    assert(partners.len() == 1, message: repr(_tag(leg)))
    let right = partners.first()
    assert(right.sink == none and right.source != none)
    assert(right.pos.y == leg.pos.y)
    assert(leg.pos.x < right.pos.x)
  }
  ()
}
#for (input, connections) in ((forward, 1), (read("epemttbar.dot"), 2)) {
  context gamma-layout(input, auto-mode: true,
    layout-passes: ((solver: (seed: 42), labels: (steps: 2)),),
    diagram-options: (title: none, draw-after: assert-opened(connections)),
  )
}
// `split-initial-state: false` keeps the graph sewn.
#context gamma-layout(forward, auto-mode: true, split-initial-state: false,
  layout-passes: ((solver: (seed: 42), labels: (steps: 2)),),
  diagram-options: (title: none, draw-after: (g, _) => {
    let edges = graph.edges(g)
    assert(edges.len() == 3)
    assert(edges.all(edge => edge.source != none and edge.sink != none))
    ()
  }),
)
