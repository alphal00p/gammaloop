#import "@preview/tidy:0.4.3"
#import "example-scope.typ" as _prelude
#import _prelude: build, draw, edge, layout, legend, node, sink, source

#let package-version = toml("../typst.toml").package.version

#let accent = rgb("#2e4f7e")
#let pale-accent = rgb("#eef3fa")
#let rule-color = rgb("#cdd8e6")
#let muted = rgb("#5b6472")

// Static output for HTML is a framed SVG; documentation cells replace it with
// their live output after a run.
#let _output(body) = context if target() == "html" {
  html.elem(
    "div",
    attrs: (class: "documentation-static-output"),
    html.frame(body),
  )
} else {
  block(width: 100%, above: 0.8em, below: 1.4em, align(center, body))
}

// HTML frames are block-level, so an inline graphic needs an inline wrapper to
// stay inside its paragraph.
#let _inline-output(body) = context if target() == "html" {
  html.elem(
    "span",
    attrs: (class: "documentation-inline-output"),
    html.frame(body),
  )
} else {
  body
}

// Show a fenced example and the result of evaluating exactly that text with
// the prelude bindings. Browser cells import the same prelude before running
// it, so the displayed source is the complete runnable program.
#let example(code) = {
  let output = eval(code.text, mode: "markup", scope: dictionary(_prelude))
  context if target() == "html" {
    code
    _output(output)
  } else {
    // Short examples and their results travel together. Longer listings can
    // break, leaving their last lines beside the picture.
    show raw.where(block: true): set block(above: 0.9em, below: 0pt, sticky: true)
    code
    block(
      width: 100%,
      inset: (x: 9pt, y: 10pt),
      radius: 3pt,
      stroke: 0.5pt + rule-color,
      breakable: false,
      above: 3pt,
      below: 1.4em,
      align(center, output),
    )
  }
}

// Keep the manual self-contained when the package is staged on its own.
#let _note(title, body) = context if target() == "html" {
  html.elem("div", attrs: (class: "callout", role: "note"))[
    #strong(title)
    #parbreak()
    #body
  ]
} else {
  block(
    width: 100%, breakable: false, inset: (x: 11pt, y: 8pt), radius: 2pt,
    fill: pale-accent, stroke: (left: 2pt + accent),
  )[
    #strong(title)
    #linebreak()
    #body
  ]
}

#let linnest-guide = [
  == Linnet

  Linnet represents a graph by a set of vertices $V$, a set of _half-edges_
  $H$, and two maps. Each half-edge is incident to one vertex. Two paired
  half-edges form an internal edge, while an unpaired half-edge represents
  an external leg.

  #figure(
    _output({
      let g = build({
        node(<v>, label: [$v$], pos: _prelude.pos(x: 0, y: 0))
        node(<w>, label: [$w$], pos: _prelude.pos(x: 5, y: 0))
        edge(source(<v>), <e>, sink(<w>))
        edge(source(<v>), <h3>, pos: _prelude.pos(x: -2, y: 1.2))
        edge(source(<v>), <h4>, pos: _prelude.pos(x: -2, y: -1.2))
      })
      draw(g, unit: 2.1, padding: 0.7,
        node-stroke: accent + 1pt, node-fill: pale-accent,
        source-style: (stroke: accent + 1.6pt),
        sink-style: (stroke: rgb("#b45232") + 1.6pt),
        draw-after: (_, _) => {
          for (p, label) in (
            ((1.25, 0.48), [$h_1$]), ((3.75, 0.48), [$h_2$]),
            ((-1.4, 1.34), [$h_3$]), ((-1.4, -1.34), [$h_4$]),
          ) {
            _prelude.cetz.draw.content(p, label)
          }
        },
      )
    }),
    caption: [The crown of $v$ consists of $h_1$, $h_3$, and $h_4$ (blue).
      The pair $(h_1, h_2)$ connects $v$ to $w$.],
  )

  - The incidence map $partial : H --> V$ assigns each half-edge to its
    vertex. The _crown_ of $v$ is the preimage $partial^(-1)(v)$.
  - The involution $iota : H --> H$ pairs half-edges. In the figure,
    $iota(h_1) = h_2$ and $iota(h_2) = h_1$. Its fixed points, $h_3$ and
    $h_4$, are _external half-edges_.

  #_note("Subgraphs as half-edge sets", [
    A subgraph is a subset of $H$ and can contain a single half of a paired
    edge. A set of vertices induces a subgraph given by the union of their
    crowns.
  ])

  == Linnest

  Linnest exposes Linnet's graph model, DOT parser, layout algorithms, and
  selected graph queries in Typst through WebAssembly. The plugin runs
  inside Typst, and CeTZ renders the resulting diagrams.

  #example(```typ
  #let g = parse("digraph { a -> b; b -> c; c -> a; c -> d }").first()
  #draw(layout(g))
  ```)

  `parse` accepts multiple DOT digraphs and always returns an array.
  For a single graph, `.first()` extracts the graph object. Separating
  `layout` from `draw` allows several figures to reuse the same positions.

  #_note("Linnest and Fletcher", [
    #link("https://typst.app/universe/package/fletcher")[Fletcher] lets you set
    grid coordinates and arrow bends for commutative diagrams and flowcharts.
    Linnest borrows Fletcher's `node` and `edge` syntax for `graph.build`.
    You declare the vertices and half-edges, and the Rust plugin computes
    positions from their connections. Both packages render through
    #link("https://typst.app/universe/package/cetz")[CeTZ], so you can use
    them together in one document.
  ])

  `build` accepts Typst content, including mathematical labels. An edge with
  both `source` and `sink` connects two vertices. Omitting one endpoint creates
  an external half-edge.

  #example(```typ
  #let g = build({
    node(<a>, label: [$v$])
    node(<b>)
    edge(source(<a>), <a-b>, sink(<b>), label: [$e$])
    edge(source(<a>), <out-1>, label: [$h_1$])
    edge(source(<a>), <out-2>, label: [$h_2$])
  })
  #draw(layout(g), edge-label: edge => edge.label)
  ```)

  Both constructors represent each graph as a Typst dictionary. Rust stores
  the topology, layout state, and statements in an archive. Typst retains
  native data such as content and functions. Queries combine the two in
  each record using opaque identifiers stored in the archive.

  Domain-specific styles are ordinary Typst data and callbacks shared by
  `graph.style` and `draw`. The Feynman diagram examples define these
  styles in a separate template.

  === Quick reference

  #table(
    columns: (auto, 1fr, 1fr),
    table.header([*Module*], [*Purpose*], [*Functions and options*]),
    [`graph`],
    [Build, parse, inspect, cut, and join graphs.],
    [`build`, `parse`, `node`, `edge`, `map`, `style`, `cut`],
    [`layout`],
    [Place nodes, edges, and labels in a separate pass.],
    [`layout(g, layout-algo: ..)`, `layouts.options`],
    [`draw`],
    [Render positioned graphs with CeTZ and adjust label and arrow placement.],
    [`draw(g, edge-label: ..)`, `edge-style`, `draw-after`],
    [`subgraph`],
    [Select, annotate, and inspect half-edges.],
    [`select`, `compass`, `with-data`, `complement`],
    [`overlays`],
    [Add cut curves, seam rays, half-edge ticks, punctures, counterterms, and
      annulus embeddings.],
    [`cut-through`, `cut-edge-style`, `draw-annulus`],
    [`legend`],
    [Create legends from the styles used in a diagram.],
    [`key`, `swatch`, `edge-swatch`],
  )

  The `layout-algo` argument to `layout` selects the placement algorithm.

  #table(
    columns: (auto, 1fr, 1fr),
    table.header([*Algorithm*], [*Applications*], [*Method*]),
    [`"force"` (default)],
    [General graphs, pins, and partial layouts.],
    [Deterministic spring and repulsion forces.],
    [`"impred"`],
    [Diagrams with external legs and few crossings.],
    [Planarization followed by crossing-preserving relaxation.],
    [`"anneal"`],
    [Small graphs with persistent crossings.],
    [Basin hopping between relaxed force layouts.],
    [`"stochastic-fire"`],
    [Reducing crossings in a single force simulation.],
    [Force integration with decreasing thermal noise.],
    [`"tree"`],
    [Trees and selected spanning forests.],
    [Traversal levels, without iteration.],
    [`"dot"`],
    [Directed acyclic graphs.],
    [Ranked layers in the style of Graphviz.],
    [`"stable-layered"`],
    [Flowcharts whose input order matters.],
    [Ranked layers that keep the input order.],
  )

  === Choose an import path

  Linnest requires Typst 0.15.0 or later. For releases available on Typst
  Universe, use the following imports. Typst also downloads Kurvst, the
  package that constructs and decorates curves.

  #raw(
    "#import \"@preview/cetz:0.5.1\" as cetz\n"
      + "#import \"@preview/linnest:" + package-version + "\": *\n"
      + "#import graph: *\n"
      + "#let options = layouts.options",
    lang: "typ",
    block: true,
  )

  The guide and API examples use these bindings. Importing `graph: *`
  makes constructors and queries such as `build`, `parse`, `info`, and
  `edges` available without the module prefix. The examples use `cetz`
  for custom overlays and `options` as an alias for `layouts.options`.

  #_note("Wildcard imports", [
    The Linnest wildcard import shadows Typst's built-in `layout` and
    `curve` functions. Import individual names to avoid conflicts.
  ])

  In a GammaLoop checkout, the manual and live examples share the prelude
  in `crates/linnest/typst/docs/example-scope.typ`. The equivalent imports
  below assume the repository root as the project root (`typst compile --root .`).

  ```typ
  #import "@preview/cetz:0.5.1" as cetz
  #import "/crates/linnest/typst/src/lib.typ": curve, draw, edge-halves, graph, layout, layout-sequence, layouts, legend, overlays, subgraph, to-cetz-edge-halves
  #import graph: *
  #let options = layouts.options
  ```

  #_note("Clinnet templates", [
    Clinnet installs Linnest and Kurvst under `build/templates/`. Templates
    in that directory import `"crates/linnest/typst/src/lib.typ"`. When
    copying a template, include both package directories and their `.wasm`
    files.
  ])

  === Minimal build example

  Compass points identify individual half-edges. In this example the
  source faces east and the sink faces west. The selection depends only
  on the compass point, independently of the colors in the edge statements.

  #example(```typ
  #let g = build(
    {
      node(<a>)
      node(<c>)
      edge(
        source(<a>, compass: "e"),
        <a-c>,
        sink(<c>, compass: "w"),
        label: [a-c],
        statements: (color: "0055ff", source-color: "d72638", sink-color: "1b7f4c"),
      )
    },
    name: "demo",
  )
  #let g = layout(g)
  #let east = subgraph.compass(g, "e")
  #draw(
    g,
    unit: 1.5,
    subgraph: east,
    edge-label: edge => text(fill: rgb("#" + edge.color), edge.label),
    edge-label-style: (anchor: "south"),
    source-style: edge => (stroke: rgb("#" + edge.source-color) + 0.8pt),
    sink-style: edge => (stroke: rgb("#" + edge.sink-color) + 0.8pt),
  )
  #edges(g, subgraph: east).map(edge => edge.name)
  ```)

  The query returns `<a-c>` because `edges` includes a paired edge if
  either half belongs to the selection.

  === Graph objects

  Layout preserves the graph's topology and data. The
  #context if target() == "html" {
    link("reference/typst/graph/#graph-object-api")[graph object reference]
  } else {
    link(<graph-object-api>)[graph object reference]
  }
  covers construction, queries, and updates before and after layout.
]

#let graph-objects = [
  // The website links this section by its heading id. Only paged output
  // carries a label, because a documentation bundle holds both outputs.
  #context if target() != "html" [#metadata(none) <graph-object-api>]
  === Graph object API

  Graph transformations return new objects. The input remains available
  for queries, alternative layouts, and comparisons with the result.

  ==== Build or import a graph

  - `graph.parse(input)` reads one or more DOT digraphs into an array of
    graph objects. The options `eval-graph-fields`, `eval-node-fields`,
    `eval-edge-fields`, `eval-source-fields`, and `eval-sink-fields` apply
    `graph.eval-fields` during import.
  - `graph.build(..)` constructs a graph from `node(..)` and `edge(..)`
    items. Each edge requires a `source(..)`, a `sink(..)`, or both.
    Edge names are optional.

  ==== Read and change data

  - `graph.node-data(graph, <name>)` and `graph.edge-data(graph, <name>)`
    look up the data for a single node or edge.
  - `graph.update-node-data(graph, <name>, data)` and
    `graph.update-edge-data(graph, <name>, data)` accept either a replacement
    value or a Typst callback that receives `(data, record)`.
  - `graph.eval-fields(graph, ..)` evaluates selected fields into data entries
    on both built and parsed graphs.
  - `graph.map(graph, ..)` updates data and structural fields on graph, node,
    edge, source, and sink records while preserving topology. The `node` and
    `edge` arguments accept a callback or a dictionary keyed by current names.
    Entries can be patches, callbacks on full records, or `none`. Unlisted
    records remain unchanged. Unknown names raise an error. An edge patch
    can set `spring-length` directly, subject to the same validation as an
    edge constructor.

  ==== Make a view or a drawing

  - `graph.cut(graph, left: left, right: right, boundary: patch)` opens a
    weighted directed cut in a new graph. Each fragment retains its Typst
    data and a reference to its origin. `graph.boundaries(view)` returns
    the current boundary endpoints.
  - `layout(graph, ..)` computes node, edge, and label positions.
  - `draw(graph, ..)` renders the positioned graph with CeTZ.
  - `dot(graph)` exports the graph as a DOT string.

  #_note("Graph and subgraph dictionaries", [
    A graph contains a Rust archive and native Typst data arrays for the
    graph, nodes, edges, sources, and sinks. Public records omit the
    optional opaque Rust payload.

    A subgraph contains an archived half-edge selection, a topology
    signature, and Typst annotations. Functions that accept a subgraph
    require the complete dictionary. Raw bytes alone are insufficient.
  ])
]

#let graph-concepts = [
  === Graph specs

  `graph.build` accepts nodes and edges as separate arguments or as a
  sequence of items in a Typst code block. Extra named arguments become
  native data on the corresponding node, edge, source, or sink.

  Both `graph.build` and `graph.parse` accept `default-node-data`,
  `default-edge-data`, `default-source-data`, and `default-sink-data`.
  Local values take precedence over defaults for the same field.

  #example(```typ
  #let g = build(
    {
      node(<a>, label: [a])
      node(<b>, label: [b])
      edge(
        source(<a>, style: (stroke: red + 0.7pt)),
        <e>,
        sink(<b>, style: (stroke: blue + 0.7pt)),
        label: [connection],
        kind: "dependency",
      )
    },
    default-edge-data: (kind: "propagator"),
  )
  #let endpoint-style(edge, side) = {
    let endpoint = edge.at(side + "-half-edge", default: none)
    if endpoint == none { return (:) }
    endpoint.data.at("style", default: (:))
  }
  #draw(
    layout(g),
    unit: 1.4,
    source-style: edge => endpoint-style(edge, "source"),
    sink-style: edge => endpoint-style(edge, "sink"),
    edge-label: edge => edge.at("label", default: none),
  )
  ```)

  The edge's `kind: "dependency"` overrides the default `"propagator"`.
  Each endpoint has its own `data.style`, so the source and sink callbacks
  can assign independent strokes to a single edge.

  ==== Names and indices

  Typst labels such as `<a>`, `<h1>`, and `<e1>` name nodes, half-edges,
  and edges. The queries `nodes(g)` and `edges(g)` return names as labels.
  A numeric `id` specifies an index or ordering. Node IDs fix the actual
  node indices and must be unique and in bounds.

  Typst resolves names before passing the graph to Rust. An opaque payload
  associates the assigned indices with entries in the native Typst data
  arrays. The queries `graph.info`, `graph.nodes`, and `graph.edges` merge
  those values into the corresponding records.

  #_note("Display labels and DOT statements", [
    `label: [A]` supplies native display content, whereas
    `statements: (label: "A")` stores a DOT attribute. Statements accept
    strings, numbers, and booleans. Store nested values and Typst content
    in native data.
  ])

  ==== Turning DOT strings into labels

  When importing DOT, Rust parses the topology and statements. Typst then
  applies the data defaults and evaluates selected strings in the scope of
  each record's merged `fields` dictionary.

  #example(```typ
  #let g = parse(
    "digraph g { a [label=\"A\"]; a -> b [label=\"$p$\", source=\"out\", sink=\"in\"] }",
    eval-node-fields: ("label",),
    eval-edge-fields: ("label",),
    eval-source-fields: ("statement",),
    eval-sink-fields: ("statement",),
  ).first()
  Node #nodes(g).first().data.label, edge #edges(g).first().data.label:
  #draw(layout(g), unit: 1.4, edge-label: edge => edge.label)
  ```)

  Evaluating `label` typesets the edge momentum as $p$. At the endpoints,
  `statement` supplies the strings `"out"` and `"in"`. To display a node's
  name in an expression, convert its Typst label to text with `#str(name)`.

  After construction, `graph.eval-fields` can evaluate a shared expression
  against each edge's local fields.

  #example(```typ
  #let g = build(
    {
      node(<a>)
      node(<b>)
      node(<c>)
      edge(source(<a>), sink(<b>), statements: (mom: "p"))
      edge(source(<b>), sink(<c>), statements: (mom: "q"))
    },
    default-edge-statements: (display-label: "$#mom^2$"),
  )
  #let g = graph.eval-fields(g, eval-edge-fields: ("display-label",))
  #draw(layout(g), unit: 1.4, edge-label: edge => edge.display-label)
  ```)

  The same `display-label` expression yields $p^2$ and $q^2$ because each
  edge defines its own `mom`.

  ==== Updating a single item

  The named update functions accept either replacement data or a callback
  of the form `(data, record) => ...`. A callback can retain fields from
  the previous value or derive new data from the full record.

  #example(```typ
  #let g = build({
    node(<a>)
    node(<c>)
    edge(source(<a>), <e1>, sink(<c>))
  })
  #let g = update-node-data(g, <a>, (label: [A]))
  #let g = update-edge-data(g, <e1>, (data, edge) => (
    label: [$p$],
    source: edge.source.node,
  ))
  #node-data(g, <a>).label, #edge-data(g, <e1>)
  ```)

  ==== External half-edges

  Both `source(..)` and `sink(..)` take a node reference and optional
  `name`, `id`, `statement`, and `compass` arguments. The constructor
  determines the flow, so no separate `flow` argument is required.

  #example(```typ
  #let g = build({
    node(<a>)
    node(<c>)
    edge(source(<a>, name: <h1>, id: 0), <e1>, sink(<c>, id: 1), label: [a-c])
    edge(<incoming>, sink(<a>))
    edge(source(<c>), <outgoing>)
  })
  #draw(layout(g), unit: 1.4, edge-label: edge => edge.label)
  #let hedge(end) = if end == none [--] else [#end.hedge]
  #table(
    columns: 3,
    [edge], [source hedge], [sink hedge],
    ..edges(g).map(edge => (raw(str(edge.name)), hedge(edge.source), hedge(edge.sink))).flatten(),
  )
  ```)

  A missing endpoint has the value `none`. An incoming leg has only a
  sink, and an outgoing leg has only a source.

  ==== Edge-specific spring lengths

  The `spring-length` factor scales the preferred length of an individual
  edge. The two layouts below differ only in the factor on the edge from
  `<a>` to `<b>`.

  #example(```typ
  #let ring(stretch) = build({
    for v in (<a>, <b>, <c>, <d>) { node(v) }
    edge(source(<a>), sink(<b>), spring-length: stretch)
    edge(source(<b>), sink(<c>))
    edge(source(<c>), sink(<d>))
    edge(source(<d>), sink(<a>))
  })
  #grid(
    columns: 2,
    gutter: 2em,
    draw(layout(ring(1))), draw(layout(ring(2.5))),
  )
  ```)

  The factor `2.5` applies to the spring rest length. The equilibrium
  length also depends on the other springs and repulsive forces.

  #_note("Spring length and precedence", [
    In each force solver, `graph.edge(..., spring-length: 1.5)` multiplies
    every node-to-control-point rest length on that edge by `1.5`, including
    the doubled rest length on dangling edges. The factor must be positive,
    finite, and dimensionless. It has no effect on the global `spring.length`
    or on the `"tree"`, `"dot"`, and `"stable-layered"` layouts.

    An explicit factor overrides local and default `spring-length` statements.
    With `none` (the default), the local statement takes precedence over
    the default statement. In the absence of either, the factor is `1`.
  ])

  ==== Combining local and default statements

  `graph.build` preserves statement strings verbatim. Use `graph.eval-fields`
  or `graph.map` to convert them to Typst content or structured data.

  #example(```typ
  #let g = build(
    {
      node(<a>)
      node(<c>)
      edge(
        source(<a>),
        <a-c>,
        sink(<c>),
        statements: (color: "0055ff", label: "a-c"),
      )
    },
    default-edge-statements: (color: "000000", display-label: "$#label$"),
  )
  #let g = graph.eval-fields(g, eval-edge-fields: ("display-label",))
  #draw(
    layout(g),
    unit: 1.4,
    edge-label: edge => text(fill: rgb("#" + edge.color), edge.display-label),
  )
  ```)

  The local `color` overrides the default for that field alone. Evaluation
  uses the merged fields, so the default `display-label` expression can
  refer to the local `label`.
]

#let placement-concepts = [
  === Placements

  `graph.pos` specifies absolute coordinates or offsets from another point.
  The default `mode: "pin"` fixes the supplied coordinates. With
  `mode: "start"`, the solver uses them as initial values.

  #example(```typ
  #let g = build({
    node(<a>, pos: graph.pos(x: -2, y: 0))
    node(<c>, pos: graph.pos(ref: <a>, dx: 4, dy: 0))
    node(<d>, pos: graph.pos(x: 0, y: -1.5, mode: "start"))
    edge(source(<a>), <a-c>, sink(<c>), pos: graph.pos(x: 0, y: 1.2))
    edge(source(<c>), sink(<d>))
    edge(source(<d>), sink(<a>))
  })
  #draw(layout(g))
  ```)

  A position on an edge constrains its control point. Here `<a-c>` has a
  fixed control point even though the solver can move node `<d>`.

  #_note("Per-axis constraints", [
    `graph.pin(value)` and `graph.start(value)` override `mode` for one
    axis at a time. Pinning both x and y supplies a position that `draw`
    can use without a layout pass.
  ])

  ==== Starting in three dimensions

  An initial depth can separate points whose projections coincide.
  Both `graph.build` and `graph.map` accept a `z` coordinate on nodes
  and edge control points.

  #example(```typ
  #let g = parse("digraph { a -> b; b -> c; c -> d; d -> a; a -> c }").first()
  #let lifted = graph.map(g,
    node: node => (pos: graph.pos(z: graph.start(if node.name in (<a>, <b>) { 2 } else { -2 }))),
    edge: edge => (pos: graph.pos(z: graph.start(-1))),
  )
  #draw(layout(lifted, layout-algo: "force"))
  ```)

  A patch containing only `z` preserves the x and y coordinates, constraints,
  partial-position flags, and automatic midpoint estimates. A patch that
  omits `z` preserves the existing depth.

  `graph.pos(z: graph.pin(2))` fixes the raw depth, while
  `graph.pos(z: graph.start(2))` specifies a movable initial value.
  A bare `graph.pos(z: 2)` follows `mode`, which defaults to `"pin"`.
  All three axes require finite numbers in layout units.

  Node and edge statements store depth as `"pos-z"` (numeric text) and
  `"pos-z-mode"` (`"pin"` or `"start"`). The options `ref`, `dx`, and
  `dy` apply only to x and y. Depth groups, relative depth references,
  and `dz` are unsupported.

  #_note("Effective depth", [
    During relaxation the force solver reduces the global depth scale to
    zero, even for fixed raw depths. The final `pos` contains only x and y.
    Depth has no effect on drawing order or crossing styles. Other layout
    backends ignore `z`.
  ])

  ==== Coordinate groups

  `graph.group` constrains nodes or edge control points to share a coordinate
  without fixing its value. Separate x and y groups can organize incoming
  and outgoing legs into columns and align corresponding legs by row.

  #example(```typ
  #let leg(column, row) = graph.pos(
    x: graph.group(column, side: if column == "in" { "-" } else { "+" }),
    y: graph.group(row),
  )
  #let g = build({
    for v in (<a>, <b>, <c>, <d>) { node(v) }
    edge(<p1>, sink(<a>), pos: leg("in", "top"))
    edge(<p2>, sink(<b>), pos: leg("in", "bottom"))
    edge(source(<c>), <p3>, pos: leg("out", "top"))
    edge(source(<d>), <p4>, pos: leg("out", "bottom"))
    edge(source(<a>), sink(<c>))
    edge(source(<b>), sink(<d>))
    edge(source(<a>), sink(<b>))
    edge(source(<c>), sink(<d>))
  })
  #draw(layout(g, external-pull: 1))
  ```)

  The sign constraint `side: "-"` restricts a group to non-positive values
  and `side: "+"` to non-negative values. An endpoint can belong to
  different groups on its two axes.

  In force and annealing layouts each group has one degree of freedom
  along its axis. Springs and repulsion act on the group as a whole. If
  several members specify `start`, their mean sets the initial coordinate.

  ==== Specifying positions in DOT

  In DOT, `pos="x,y"` sets an initial position and `pos="x,y!"` pins it.
  Linnest extends this notation with relative references and independent
  constraints on each axis.

  ```dot
  digraph {
    a [id=0 pos="0,0!"]
    b [id=1 pos="ref(node:0)+4,0!"]
    a -> b [id=0 pos="ref(node:1)+0,1!"]
    b -> c [id=1 pos="ref(edge:0)+1,0!"]
    c [id=2 pos="x:2!"]
    d [id=3 pos="x:2!,y:1"]
    ext -> a [id=2 pos="x:@-left!,y:@edge0!"]
  }
  ```

  In the per-axis form, `!` pins only the coordinate it follows. Thus
  `x:2!,y:1` fixes x at 2 and initializes y at 1.

  #_note("DOT references and groups", [
    `ref(node:0)` and `ref(edge:0)` require explicit numeric IDs. Names
    and implicit edge order cannot serve as references. A group such as
    `@edge0` requires the constraint marker `!`. The prefixes `@+name`
    and `@-name` restrict the group to one side of zero.
  ])

  ```text
  pos="x,y"                   // start x and y
  pos="x,y!"                  // pin x and y
  pos="x:<coord>"             // start numeric x
  pos="x:<coord>!"            // pin x
  pos="y:<coord>!"            // pin y
  pos="x:<coord>!,y:<coord>"  // pin x, start numeric y
  pos="x:<coord>,y:<coord>!"  // start numeric x, pin y
  ```
]

#let drawing-concepts = [
  === Drawing

  `draw` accepts a style dictionary for a uniform appearance or a callback
  for styles that depend on individual records. Source and sink strokes can
  vary independently of the label color.

  #example(```typ
  #let g = build({
    node(<a>)
    node(<b>)
    node(<c>)
    edge(source(<a>), sink(<b>), label: [$p$], statements: (color: "d72638"))
    edge(source(<b>), sink(<c>), label: [$q$], statements: (color: "1b7f4c"))
  })
  #let edge-label(edge) = text(fill: rgb("#" + edge.color), edge.label)
  #let source-style(edge) = (stroke: red + 0.7pt)
  #let sink-style(edge) = (stroke: blue + 0.7pt)
  #draw(
    layout(g),
    unit: 1.4,
    edge-label: edge-label,
    source-style: source-style,
    sink-style: sink-style,
  )
  ```)

  The drawing record combines `scope`, edge statements, source and sink
  half-edge records, and the edge index. This makes the `color` statement
  available to `edge-label` as `edge.color`.

  CeTZ aligns the label's anchor with the position computed by layout.
  For instance, `edge-label-style: (anchor: "south")` places the bottom
  of the label at that point. A callback can also return the style for
  each edge.

  ==== Drawing bounds and overlays

  A `draw-after` callback receives the positioned graph and its bounds
  before overlays and canvas padding. These bounds allow a frame to adapt
  to the size of the diagram.

  #example(```typ
  #let g = parse("digraph { a -> b; b -> c; c -> a; c -> d }").first()
  #draw(layout(g), draw-after: (g, bounds) => {
    cetz.draw.rect(
      (bounds.left - 0.2, bounds.bottom - 0.2),
      (bounds.right + 0.2, bounds.top + 0.2),
      stroke: (paint: gray, dash: "dashed"),
      radius: 0.15,
    )
  })
  ```)

  The fields `left`, `right`, `top`, `bottom`, `width`, and `height` use
  graph units, with `top` equal to the greatest y coordinate. The bounds
  include shapes, curves, and label boxes but exclude extra stroke thickness.
  For an empty drawing, all six values are zero.

  `draw-after` also accepts an array of CeTZ elements or `none`. Overlays
  share the graph's `unit` and can enlarge the canvas without moving the graph.

  #_note("Overlay clearance", [
    Pass the same callback to `label-avoid` and `draw-after` to reserve space
    for cuts, seam rays, punctures, and counterterms during label and momentum
    arrow placement. `label-avoid` also accepts an obstacle dictionary.
  ])

  For coils and waves, automatic placement of labels and momentum arrows
  uses a default offset of `0.48 + amplitude`. Two edge style fields
  control the search for clear positions.

  - `label-arrow-avoid-edges` checks arrow shafts against neighboring edge
    strokes. It defaults to `false`.
  - `label-gap-tiers` lists additional offsets along the normal to try
    before accepting an overlap. It defaults to `()`.

  The physics edge style enables both for momentum arrows.

  ==== Mark orientation

  With `mark-orientation: "edge"`, a single mark style applies to edges
  of any orientation. Use the same layer on both halves of a paired edge.

  #example(```typ
  #let g = build({
    node(<a>, pos: graph.pos(x: 0, y: 0))
    node(<b>, pos: graph.pos(x: 3, y: 0.8))
    node(<c>, pos: graph.pos(x: 3, y: -0.8))
    edge(source(<a>), <default>, sink(<b>), orientation: "default")
    edge(source(<a>), <reversed>, sink(<c>), orientation: "reversed")
    edge(source(<b>), <undirected>, sink(<c>), orientation: "undirected")
    edge(source(<b>), <out>, pos: graph.pos(x: 4.4, y: 1.4))
  })
  #let oriented-arrow = (
    stroke: black + 0.7pt,
    mark: (end: (symbol: ">", fill: black, anchor: "center", shorten-to: auto), scale: 0.75),
    mark-position: "center-if-dangling",
    mark-orientation: "edge",
  )
  #draw(g, unit: 1.4, source-style: oriented-arrow, sink-style: oriented-arrow)
  ```)

  The default orientation places the mark on the source half. Reversing
  the edge moves the mark to the sink half and reverses its direction.
  Undirected edges omit the mark.

  `mark-position: "center-if-dangling"` centers marks on external legs
  and leaves marks on paired edges at the source/sink split. For a position
  along a straight or patterned path, specify `"center"` or a ratio from
  `0` to `1`. The signed arc length `mark-shift` displaces the mark along
  the derived path.

  #_note("Arrowheads on curved paths", [
    An arrowhead spans a chord of the full underlying curve, or _carrier_.
    For triangle and straight heads, the tip and the center of the base
    lie on the curve. Other marks use their declared tip and base anchors.
    A centered head straddles the requested arc position, so its chord
    midpoint can lie off the curve.
  ])

  Near an endpoint the sampling interval shifts inward. On a short carrier,
  the head compresses lengthwise while retaining its width and stroke
  thickness. Interior marks use the unshortened curve. With shortening
  enabled, the shaft ends at the inner contact of a filled head and at
  the tip of a straight open head.
]

#let domain-style-concepts = [
  === Domain styles and templates

  A style callback can map application data to a consistent visual
  convention across diagrams. The following example uses the edge field
  `kind` to distinguish events from dependencies.

  #example(```typ
  #let kinds = (
    dependency: (stroke: rgb("#315f9f") + 0.8pt),
    event: (
      stroke: rgb("#a24b36") + 0.8pt,
      mark: (end: ">"),
      mark-position: "center",
      mark-orientation: "edge",
    ),
  )
  #let edge-style(edge) = kinds.at(edge.fields.at("kind", default: "dependency"))
  #let g = build({
    node(<queued>, label: [queued])
    node(<running>, label: [running])
    node(<done>, label: [done])
    edge(source(<queued>), <starts>, sink(<running>), kind: "event", label: [starts])
    edge(source(<running>), <needs>, sink(<done>), kind: "dependency", label: [needs])
  })
  // Measuring labels needs the surrounding text style, hence `context`.
  #context draw(
    layout(
      graph.style(g, edge-label: edge => edge.label),
      layout-algo: "stable-layered",
      spacing: 2,
    ),
    edge-style: edge-style,
    edge-label-style: (anchor: "west", padding: 0.5),
  )
  ```)

  The template defines the meaning of `"event"` and `"dependency"`.
  Callbacks can use any node, edge, or half-edge data without changing
  the graph's topology.

  ==== A style for Feynman diagrams

  The Feynman template uses the `particle` field to select a propagator
  style and the `momentum` field to typeset the momentum label.

  #_note("Feynman template imports", [
    The Typst Universe bundle excludes the example styles. Copy
    `crates/linnest/typst/examples/map-style.typ` from the GammaLoop
    repository into the document directory and import `"map-style.typ"`.
    The manual uses `"../examples/map-style.typ"` relative to `docs/`.
  ])

  #example(```typ
  #import "../examples/map-style.typ" as feynman
  #let g = build({
    node(<a>)
    node(<b>)
    edge(<e-in>, sink(<a>), momentum: [$p$])
    edge(source(<a>), <photon>, sink(<b>), particle: "a", momentum: [$k$])
    edge(source(<a>), <electron>, sink(<b>), momentum: [$p - k$])
    edge(source(<b>), <e-out>, momentum: [$p$])
  })
  #context {
    let styled = graph.style(g, ..feynman.graph-style(
      unit: 1.35, line-width: 0.7pt, node-radius: 0.2,
      momentum-line-width: 0.4pt,
    ))
    draw(layout(styled, layout-algo: "impred"), ..feynman.draw-style)
  }
  ```)

  `feynman.graph-style` configures measurements before layout, including
  the line widths. The resulting graph retains this configuration for
  `draw`. The dictionary `feynman.draw-style` supplies drawing callbacks
  and defaults.

  For the default configuration, spread `..feynman.graph-style()` into
  `graph.style`. The parentheses are required because `feynman.graph-style`
  is now a function.

  - `unit: 1.35` sets one graph unit to `1.35em` in the current text style.
    An absolute length such as `10pt` is also valid.
  - `node-radius: 0.08` gives the visible radius in graph units.
  - `line-width: 0.5pt` sets the thickness of ordinary particle lines.
  - `node-line-width: auto` uses `line-width` for the node outline.
  - `massive-line-width: auto` uses `2 * line-width` for scalars and ghosts.
  - `fermion-arrow-line-width: auto` uses `0.4 * line-width` for the outline
    of a fermion arrowhead.
  - `momentum-line-width: auto` uses `0.8 * line-width` for both the momentum
    shaft and its arrowhead.

  Widths are Typst lengths independent of the graph unit and node radius.
  The defaults give `0.5pt` node and ordinary edge strokes, `1pt` scalar
  and ghost strokes, `0.2pt` fermion arrowheads, and `0.4pt` momentum strokes.

  Each configuration stores its resolved `node-style`, `fermion`, `particles`,
  `momentum-stroke`, and `momentum-mark` presets in `scope.feynman`. Direct
  calls to `feynman.node-style` and `feynman.edge-style` without a scope
  use the original defaults.

  The pairs `"a"` and `"photon"`, `"g"` and `"gluon"`, and `"scalar"` and
  `"ghG"` select the photon, gluon, and scalar presets, respectively.
  All other names select the fermion preset. Hidden nodes have zero
  radius and no fill or stroke.

  ==== Momentum annotations

  The `momentum` helper overrides arrow and label placement on individual
  edges. Unspecified fields retain their inherited values.

  #example(```typ
  #import "../examples/map-style.typ" as feynman: momentum
  #let g = build({
    node(<a>)
    node(<b>)
    edge(<in>, sink(<a>), momentum: [$p$])
    edge(source(<a>), <gluon>, sink(<b>), particle: "g", momentum: [$k$],
      ..momentum(offset: 0.45, length: 1.0, shift: 0.2, label: (gap: 0.2, slide: true)))
    edge(source(<a>), <quark>, sink(<b>), momentum: [$p - k$], ..momentum(side: "right"))
    edge(source(<b>), <out>, momentum: [$p$], show-momentum: false)
  })
  #context draw(
    layout(graph.style(g, ..feynman.graph-style()), layout-algo: "impred"),
    ..feynman.draw-style,
  )
  ```)

  Setting `show-momentum: false` on an edge or in a `graph.map` edge patch
  hides the momentum arrow and label. The propagator, fermion arrow, and
  momentum data remain intact. Hidden labels still participate in layout,
  so changing visibility preserves the solved geometry.

  #_note("Selective momentum labels", [
    `show-momentum` defaults to `true`. To label only selected edges, pass
    `default-edge-data: (show-momentum: false)` to `graph.build` and set
    `show-momentum: true` on those edges. Cut fragments inherit this flag.
    The flag belongs to the edge data. The `edge-style` callback in
    `feynman.draw-style` no longer takes a `show-momentum` argument.
  ])

  By default the shared physics renderer uses `momentum-arrow-offset: 0.35`,
  `momentum-arrow-length: 1.4`, and `momentum-arrow-ratio: 0.5`. On a short
  edge the arrow can therefore occupy at most half the arc length of the
  offset curve. Set the ratio to `none` to request an absolute length
  without that fractional cap.

  During label annealing, the arrow and text slide together along the
  edge at a fixed offset and relative arc shift. The solver can switch
  an automatic side or move neighboring annotations together. The arrow
  must fit entirely on the carrier, which limits its displacement.

  - Choose `side: "left"` or `"right"` to fix the side and still allow sliding.
  - Use `label: (slide: false)` or an explicit label anchor to pin the
    requested positions.
  - To move the label relative to its arrow, give `momentum-label-shift` a
    value of its own. It defaults to `momentum-arrow-shift`. The search adds
    the same displacement to both, unless `momentum-label-slide: false`
    pins them.

  Importing `momentum as mom` from `examples/map-style.typ` provides a
  short form. For example, `mom(side: "right", length: .7, shift: -.4,
  label: (gap: .2, shift: -.75, anchor: "south-west"))` expands to
  `momentum-arrow-*` and `momentum-label-*` fields.

  The arrow options are `side`, `offset`, `length`, `ratio`, and `shift`.
  The `label` dictionary accepts `gap`, `shift`, `anchor`, `slide`, and `side`.
  A patch such as `mom(label: (gap: .2))` changes only the label gap.
  Merge it into a dictionary or spread it into `edge(..)`. Placement is
  independent of stroke width.

  ==== Labels at free ends

  For a dangling edge without a stored `label-pos`, Linnest measures the
  label box with its anchor, padding, and rotation. It moves the box along
  the outward tangent until the nearest projection clears the rendered
  endpoint by `external-label-gap` (default `0.25` canvas units).

  The gap must be non-negative. At zero the box still lies outside the
  endpoint. Explicit positions, layout-generated positions, and labels
  attached to paths take precedence.

  The same rule applies to Python graphs, Feynman diagrams, and process
  schematics. The native SVG renderer for these Python displays uses
  the default clearance and rejects a custom `external-label-gap`.

  ==== Multiple strokes on one edge

  A style callback can return an array of dictionaries to draw several
  layers on a single edge, in array order. Set `edge-offset` on `draw`
  or `offset` in a `source-style` or `sink-style` dictionary to fit a
  parallel path.

  #example(```typ
  #let g = build({
    node(<a>, pos: graph.pos(x: 0, y: 0))
    node(<b>, pos: graph.pos(x: 4, y: 0))
    edge(source(<a>), <ab>, sink(<b>), pos: graph.pos(x: 2, y: 0.6))
  })
  #let base-style(edge) = (
    stroke: (paint: gray, thickness: 0.7pt, cap: "round"),
  )
  #let offset-style(edge) = (
    offset: 0.18,
    length: 1.4,
    ratio: 0.5,
    resolve-length: "min",
    shift: 0.2,
    stroke: (paint: rgb("#2f6f4e"), thickness: 1pt, cap: "round"),
    label: [active],
    label-side: "left",
    label-gap: 0.12,
  )
  #let source-style(edge) = (base-style(edge), offset-style(edge))
  #let sink-style(edge) = (base-style(edge), offset-style(edge) + (mark: (end: ">")))
  #draw(g, unit: 1.4, source-style: source-style, sink-style: sink-style)
  ```)

  Linnest offsets the base curve before applying patterns and decorations.
  Node outsets trim the shifted path to clear the fitted node circles.

  #_note("Arc length on offset paths", [
    An offset changes the arc length of a bend. Linnest measures lengths
    and shortening distances along the offset carrier, the path on which
    it places the decoration.
  ])

  `edge-length` (`length` on a layer) trims the path symmetrically to a
  fixed arc length. `edge-ratio` (`ratio`) specifies a fraction of the
  full offset path. When both are present, `edge-resolve-length`
  (`resolve-length`) determines the result.

  - `"min"` or `"shorter"` takes the shorter length by default.
  - `"max"` or `"longer"` takes the longer one.
  - `"length"` or `"fixed"` uses the absolute length.
  - `"ratio"` or `"relative"` uses the fraction.
  - `"none"` or `"full"` keeps the full path.
  - A function receives `(offset-path-length, length, ratio)`.

  On a finite layer, `shift` moves the stroke by a signed arc length along
  the offset path. Positive values move it toward the end, up to the
  endpoint. Compatible source and sink layers with a centered mark share
  one mark that moves with `shift`.

  With `offset-side: "label"`, the sign of `offset` places the parallel
  stroke on the same side as the edge label.

  ==== Labels attached to strokes

  A layer's `label-shift` (default `0`) moves its label independently of
  the stroke. The reference point lies at arc length
  `clamp(path-length / 2 + label-shift, 0, path-length)` from the start
  of the derived path.

  `label-side: "left"` and `"right"` are relative to the path direction
  at the reference point. With `auto`, the side comes from ordinary
  edge-label layout. The attached label replaces the visible edge label.
  The ordinary label can still supply the size for layout and side
  selection without introducing a second collision constraint.

  #_note("Automatic clearance and explicit anchors", [
    With `label-style.anchor` omitted, `auto`, or `"auto"`, Linnest centers
    the label and moves it along the normal until its measured CeTZ box
    clears the finite path by `label-gap`. Text bounds, wrapping, padding,
    and rotation all count.

    An explicit anchor, including `"center"`, lies at the reference point
    plus `label-gap` along the chosen normal. This bypasses box correction
    and can allow overlap. Both modes clamp negative gaps to zero.
  ])

  CeTZ receives the remaining `label-style` settings directly. In the
  Feynman style, `momentum-label-anchor` accepts the same choices. The
  default `auto` accounts for box clearance, while an explicit anchor
  such as `"east"` fixes the point of attachment. `momentum-label-gap`
  sets the distance in graph units.

  Clearance calculations use an adaptive approximation of each curve.
  Momentum text must clear both the finite arrow and its parent edge.
  If the parent edge limits placement, the gap to the arrow can exceed
  the requested value. Extensions beyond the endpoints do not contribute.

  Collision checks treat text boxes, shafts, and arrowheads separately
  and include fixed offset arrows as obstacles. Momentum annotations
  use the same collision padding and debug boxes as ordinary edge labels.

  For an ordinary edge, only intersections of the painted path with the
  measured text box count as collisions. The test excludes
  `label-collision-padding` and adds no repulsion band. Node boxes,
  neighboring labels, and self-loop bends retain their clearances. A
  conservative envelope accounts for stroke width. Dashes count as
  continuous strokes, so dash phase has no effect on label placement.

  ==== Overriding a style locally

  An edge accepts a local `style: (...)` patch or a callback on the full
  post-layout drawing record. The value `auto` delegates to the `edge-style`
  passed to `draw`, while `none` suppresses the stroke and preserves the
  edge in the graph.

  A custom template can collect these choices in its required `render(config)`
  export. The application that selects the template defines the schema
  and meaning of any extra options.

  ==== Keeping a pattern continuous

  Linnest applies a pattern to the entire continuous path before splitting
  the stroke by color or inserting gaps. Internal segment boundaries, color
  changes, and crossing gaps preserve the phase, endpoint taper, and coil
  fit. Split positions use arc length along the carrier even where the
  coil doubles back.

  Source and sink styles share a decoration when both carrier and pattern
  geometry agree. Different patterns or offsets produce independent
  decorations. For a shared pattern with `offset-side: "label"`, one signed
  offset applies to both halves and their marks.

  ==== Fitting a coil to its endpoints

  The gluon preset in `examples/map-style.typ` enables `pattern-natural-endpoints`.
  This option defaults to `false` in Linnest. Turn it on for a built-in
  `"coil"`, `"helix"`, or `"spring"` on a complete, continuous path with both
  ends anchored.

  Typst builds a fitted `kurvst.coil` dictionary from the path length and
  pattern settings and applies it once with `kurvst.pattern`. A half-integer
  number of periods gives full amplitude, inward endpoint phases, and exact
  endpoints without a taper, stubs, or connectors.

  #_note("Phase and endpoint constraints", [
    Natural endpoints override `pattern-phase`, bypass integer `pattern-fit`
    fitting, and ignore `pattern-endpoint-slope` (`endpoint-ramp: false`).
    On curved carriers, the coil uses local tangent and normal offsets
    without resampling at a corrected arc distance.
  ])

  Automatic fitting requires a built-in pattern name. Alternatively, pass
  a fitted dictionary directly as `pattern` with matching `pattern-*`
  settings and leave the flag off. The Kurvst manual covers fitting and
  applying a pattern in one pass under _Path Patterns_.

  To restore the gluon preset's earlier taper, set `pattern-natural-endpoints: false`.
  The taper covers 75% of a wavelength, capped at half the path length,
  with a squared longitudinal envelope and no straight end sections.
  With automatic fitting disabled, the following settings control the taper
  and phase.

  - `pattern-fit: true` adjusts `pattern-wavelength` to fit the nearest
    whole number of periods on a complete edge.
  - `pattern-phase` sets the phase in radians. A value of `calc.pi / 2`
    gives matching coil phases at the endpoints.
  - `pattern-endpoint-slope` ranges from `0` to `3`. The default `0` gives
    a tangential endpoint and `1` an angled end. The final angle also
    depends on phase, amplitude, and wavelength. The endpoints stay fixed.

  ==== Opening a gap at a crossing

  A paired edge is a Kurvst path split at `edge.pos`. To open a centered
  arc-length gap there, set `edge-split-gap` on `draw`. A source or sink
  layer can override it with `split-gap`. Waves and coils keep their phase
  across the hidden span. Both `edge-halves` and `to-cetz-edge-halves`
  accept `split-gap`. If either half is too short, read the effective gap
  from the dictionary returned by `edge-halves`.

  For crossings away from the split, `crossing-under` identifies the edge
  that passes over the interrupted layer.

  #example(```typ
  #let g = build({
    node(<a>, pos: graph.pos(x: 0, y: 0))
    node(<b>, pos: graph.pos(x: 3, y: 1.5))
    node(<c>, pos: graph.pos(x: 0, y: 1.5))
    node(<d>, pos: graph.pos(x: 3, y: 0))
    edge(source(<a>), <bridge>, sink(<b>))
    edge(source(<c>), <tunnel>, sink(<d>), under: <bridge>)
  })
  #let line = (stroke: black + 0.8pt)
  #let coil = line + (pattern: "coil", pattern-amplitude: 0.14, pattern-wavelength: 0.4)
  #let crossed-style(edge) = {
    let under = edge.at("under", default: none)
    if under == none { line } else { coil + (crossing-under: under, crossing-gap: 0.55) }
  }
  #draw(g, unit: 1.4, edge-style: crossed-style)
  ```)

  Kurvst finds proper intersections of the carriers and removes the
  corresponding intervals from the finished decoration. This preserves
  the coil phase across each gap. A mark appears once on the uncut carrier.

  `crossing-under` accepts an edge name such as `<bridge>` or a numeric
  edge ID, independently of edge order. The default `crossing-gap` is
  `0.55`. The interrupted layer may be dangling or paired. For paired
  layers, both halves must share the carrier, pattern geometry, target,
  and gap. Their paints may differ.

  #_note("Crossing requirements", [
    A shared endpoint alone creates no gap. A self-reference, unknown
    target, or invisible target raises an error. A layer with a crossing
    gap cannot participate in a subgraph underlay.
  ])

  ==== Endpoint tangents

  `edge-dangling-tangent` sets the tangent at the free end of an external
  leg to `"horizontal"` or `"vertical"` without disabling `bend`.
  The layer override is `dangling-tangent`. The default `auto` preserves
  the usual bent route.

  Only dangling edges use `bend`. A paired edge follows its source node,
  `edge.pos`, and sink node, with `edge-omega` controlling the Hobby curve.
  For anchored ends choose the tangent directions with `source-anchor` and
  `sink-anchor` in `edge-style`.

  `anchor-control-distance` sets the constrained handle length in graph
  units without moving the endpoint. A value in `edge-style` supplies the
  default for both ends. Overrides in `source-style` and `sink-style`
  apply independently, as does `auto`.

  Tangent constraints and gaps are independent. In particular, a layer
  can override a global `edge-split-gap` with `split-gap: 0`.

  #example(```typ
  #let g = build({
    node(<a>, pos: graph.pos(x: 0, y: 0))
    node(<b>, pos: graph.pos(x: 3, y: 0))
    edge(source(<a>), <wave>, sink(<b>), pos: graph.pos(x: 1.5, y: 0.7))
    edge(source(<a>), <whole>, sink(<b>), pos: graph.pos(x: 1.5, y: -0.7), gap: 0)
    edge(source(<b>), <leg>, pos: graph.pos(x: 4.4, y: 0.8))
  })
  #let wave = (stroke: black + 0.8pt, pattern: "wave", pattern-amplitude: 0.12, pattern-wavelength: 0.45)
  #let half(edge) = if "gap" in edge { (stroke: black + 0.8pt, split-gap: edge.gap) } else { wave }
  #draw(
    g,
    unit: 1.4,
    edge-split-gap: 0.35,
    edge-dangling-tangent: "horizontal",
    source-style: half,
    sink-style: half,
  )
  ```)

  ==== Sharing defaults across a graph

  `default-source-data` and `default-sink-data` provide separate defaults
  for each side. A local `style` field overrides the default only at the
  corresponding endpoint.

  #example(```typ
  #let g = build(
    {
      node(<a>)
      node(<c>)
      edge(source(<a>), <a-c>, sink(<c>), label: [a-c], kind: "highlight")
      edge(source(<c>), <c-a>, sink(<a>, style: (stroke: green + 0.8pt)))
    },
    name: "demo",
    default-source-data: (style: (stroke: red + 0.8pt)),
    default-sink-data: (style: (stroke: blue + 0.8pt)),
  )
  #let endpoint-style(edge, side) = {
    let endpoint = edge.at(side + "-half-edge", default: none)
    if endpoint == none { return (:) }
    endpoint.data.at("style", default: (:))
  }
  #draw(
    layout(g),
    unit: 1.4,
    source-style: edge => endpoint-style(edge, "source"),
    sink-style: edge => endpoint-style(edge, "sink"),
  )
  ```)

  The same precedence applies to node and edge data. `graph.map` and
  `graph.eval-fields` can update these values after construction.

  DOT export preserves graph, node, and edge statements. Native Typst
  values, including the result of evaluating a label expression, remain
  in the Typst graph.

  #example(```typ
  #let g = build(
    node(<a>),
    node(<b>),
    edge(
      source(<a>, compass: "e"),
      <ab>,
      sink(<b>, compass: "w"),
      statements: (color: "0055ff", label: "ab"),
    ),
    name: "demo",
    statements: (full_num: "x + y"),
    default-node-statements: (shape: "circle"),
    default-edge-statements: (color: "000000", display-label: "$#label$"),
  )
  #let g = graph.eval-fields(g, eval-edge-fields: ("display-label",))
  #draw(
    layout(g),
    unit: 1.4,
    edge-label: edge => text(fill: rgb("#" + edge.color), edge.display-label),
  )
  #raw(dot(g), lang: "dot", block: true)
  ```)
]

#let _selection-panel(g, s) = draw(g,
  unit: 2, subgraph: s, edge-stroke: accent + 0.85pt,
  subgraph-edge-style: (stroke: rgb("#ffcc7a") + 5pt),
  node-stroke: accent + 0.8pt,
)

#let graph-query-concepts = [
  === Graph queries

  `edges(g, subgraph: sg)` returns an edge if either half belongs to `sg`.
  Its record includes both available endpoints. `nodes(g, subgraph: sg)`
  returns the nodes incident to selected half-edges.

  Both queries return names as Typst labels when present. Filtering
  preserves the graph's topology. Use `graph.info(g)` for graph metadata.

  ==== Cut origins and boundaries

  After `graph.cut`, each node, edge, and half-edge has an `origin` relative
  to the immediate input. Boundary nodes and dangling cut edges also have
  a `boundary` record. `graph.boundaries(view)` returns the endpoints with
  their current positions, including any changes made by layout.

  #_note("Auxiliary nodes", [
    `graph.nodes(view)` includes auxiliary nodes. Filter the result by
    `node.boundary == none` to count only the original nodes.
  ])

  ==== Joining two graphs

  `graph.join(left, right, key: "statement")` pairs dangling half-edges
  with opposite flows and matching keys. Valid keys are `"statement"`,
  `"compass"`, `"port-label"`, and `"id"`. Use `graph.join-edges` to
  match a statement on the whole edge.

  Matches must be unique within each input. Node and edge names must be
  distinct across the two graphs. Unmatched half-edges remain open.

  The join preserves graph, node, edge, and endpoint data. When merging
  dictionaries, values from the left take precedence over conflicting
  values from the right. The left graph supplies the name and layout
  configuration.

  ==== Finding cycles and forests

  `graph.cycles(g)` returns a cycle basis and `graph.forests(g)` returns
  spanning forests. Both return arrays of subgraph dictionaries bound
  to the graph's topology. Each element can be passed directly to queries,
  `subgraph` functions, `layout`, or `draw`.

  #context if target() == "paged" {
    let g = _prelude.samples.diamond
    let loops = _prelude.cycles(g)
    let tree = _prelude.forests(g).first()
    figure(
      _prelude.samples.compare((..loops, tree), _selection-panel.with(g),
        captions: ("First cycle", "Second cycle", "Spanning tree")),
      caption: [A cycle basis and a spanning tree of the same graph.
        The tree connects all vertices without a cycle.],
    )
  }
]

#let layout-concepts = [
  === Default diagram layout

  In Typst, `layout(g)` defaults to `"force"`. Python diagrams, the shared
  Feynman renderer, and `just draw` default to `"impred"`. To use the same
  algorithm in Typst, specify `layout-algo: "impred"`.

  #example(```typ
  // A two-loop self-energy with a doubled propagator between b and d.
  #let g = build({
    for v in (<a>, <b>, <c>, <d>) { node(v) }
    edge(<p-in>, sink(<a>))
    edge(source(<a>), sink(<b>))
    edge(source(<a>), sink(<c>))
    edge(source(<b>), sink(<c>))
    edge(source(<b>), sink(<d>))
    edge(source(<b>), sink(<d>))
    edge(source(<c>), sink(<d>))
    edge(source(<d>), <p-out>)
  })
  #let g = layout(g,
    layout-algo: "impred",
    impred-parallel-balance: 1,
    impred-pull: 0.45,
  )
  #draw(g)
  ```)

  ImPrEd divides the attraction on each parallel internal edge by the
  multiplicity raised to `impred-parallel-balance`. With the default
  exponent `1`, the two propagators between `b` and `d` each contribute
  half the usual attraction. Setting the exponent to `0` disables the
  correction.

  The bundled `linnest.wasm` plugin first computes an initial drawing by
  EC-constrained planarization. Constrained ImPrEd relaxation then improves
  spacing while preserving crossings, pins, and coordinate groups.

  ==== External ordering and crossings

  The initial drawing places incoming and outgoing legs in separate groups
  on the outer face. This ordering can force a crossing even in a planar
  graph, as in the box below with incoming legs at opposite corners.

  #example(```typ
  #let g = build({
    for v in (<a>, <b>, <c>, <d>) { node(v) }
    edge(<p1>, sink(<a>))
    edge(<p2>, sink(<d>))
    edge(source(<b>), <p3>)
    edge(source(<c>), <p4>)
    edge(source(<a>), sink(<b>))
    edge(source(<b>), sink(<d>))
    edge(source(<d>), sink(<c>))
    edge(source(<c>), sink(<a>))
  })
  #draw(layout(g, layout-algo: "impred"))
  ```)

  Each edge insertion minimizes crossings for the current embedding.
  The sequence of insertions is a heuristic for the crossing number of the
  whole graph. If all legs have the same flow, Linnest places them radially.

  During relaxation, a topology-dependent outward force can lengthen the
  external legs. The solver may subdivide long external segments.

  #_note("Crossing guarantees", [
    ImPrEd certifies the crossings of the piecewise linear carrier.
    The certificate does not extend to the Hobby curves fitted to the
    routes or to decorations such as coils. The default pipeline proceeds
    directly to particle styling and joint placement of momentum arrows
    and labels, without a graph spring or annealing pass.
  ])

  ==== Making room for labels

  By default, a separate annealing pass places internal particle labels
  after ImPrEd. For every `label-layout` mode, the search slides each label
  along its carrier and selects a side. It enforces at least `label-gap`
  (default `0.15`) and clears a coil or wave band of `0.06` plus its amplitude.

  With `impred-labels: true`, ImPrEd reserves space during relaxation by
  modeling each measured internal label as a point tethered beside its
  carrier. The annotation search then favors that side. The relaxation
  models in `label-layout` apply only to the force solvers.

  ==== Relaxation and cooling

  `impred-steps` sets a nominal cooling budget of `500` ticks by default.
  The solver uses fine steps for the first 20% of the budget. Afterward,
  `impred-step-scale` scales both the force displacement and the movement
  cap. The default `2` reduces the number of solves with small numerical
  differences. A value of `1` reproduces the reference schedule.

  Steps end at geometry and refinement checkpoints every 25 ticks and at
  progress checkpoints every 100 ticks. Every move must satisfy the native
  constraints. The native report counts actual solves in `iterations`,
  while progress callbacks count nominal ticks.

  Distance-based forces exert no net torque on the drawing. For graphs
  with both incoming and outgoing legs, `impred-level` accelerates horizontal
  alignment when the outward pull is weak.

  At each refinement checkpoint the solver attempts a rotation about the
  vertex centroid that optimizes the external pull. It halves the angle
  until directed coordinates and crossing witnesses remain valid. Pins
  or aligned coordinates already define a frame and disable this rotation.
  Set `impred-level: false` to disable it explicitly.

  #table(
    columns: (auto, auto, 1fr),
    table.header([Option], [Default], [Meaning]),
    [`impred-spacing`], [`2.4`], [Characteristic force and movement length.],
    [`impred-repulsion`], [`2.5`], [Point repulsion multiplier.],
    [`impred-attraction`], [`2.5`], [Route-segment attraction multiplier.],
    [`impred-parallel-balance`], [`1`], [Parallel-edge attraction exponent.],
    [`impred-pull`], [`0.45`], [Base outward force on external endpoints.],
    [`impred-pull-balance`], [`1`], [Topology-normalization exponent.],
    [`impred-pull-attachment`], [`4`], [Extra demand from distributed attachments.],
    [`impred-external-max-points`], [`2`], [Maximum extra external route points, from 0 to 3.],
    [`impred-split-length-ratio`], [`1.5`], [External subdivision threshold relative to spacing.],
    [`impred-contract-chord-ratio`], [`1.25`], [External contraction threshold, strictly below the split threshold.],
    [`impred-edge-clearance`], [`0.4`], [Node-to-edge clearance scale.],
    [`impred-node-edge-strength`], [`4`], [Node-to-edge force multiplier.],
    [`impred-edge-repulsion`], [`1`], [Edge-point repulsion controls bubble width and angular spread around vertices.],
    [`impred-steps`], [`500`], [Nominal cooling budget.],
    [`impred-step-scale`], [`2`], [Maximum stride. A value of `1` gives the reference schedule.],
    [`impred-level`], [`true`], [Rotate mixed-flow drawings to the external-pull optimum at checkpoints.],
  )

  The `just draw` command accepts the same option names. This invocation
  selects the reference schedule with the default balance and pull.

  ```sh
  just draw --input impred-parallel-balance=1 --input impred-pull=0.45 --input impred-step-scale=1
  ```

  #_note("Subgraph layout", [
    ImPrEd requires the full graph for layout. A subgraph can still be
    highlighted in the resulting drawing. For partial layout with
    `layout(..., subgraph: ...)`, use `"force"`, `"anneal"`,
    `"stochastic-fire"`, `"tree"`, `"dot"`, or `"stable-layered"`.
  ])

  === Shared layout options

  Several algorithms expose the same controls for spacing and forces.
  For dimensionless multipliers, `1` preserves the solver's baseline
  and `auto` leaves the underlying option unchanged.

  #table(
    columns: (auto, 1fr),
    table.header([Option], [Effect]),
    [`algorithm`], [Same selector as `layout-algo` and `solver.algorithm`.],
    [`spacing`], [Scales the characteristic spacing in iterative and layered layouts. A value of `1.3` increases it by 30%.],
    [`external-length`], [Preferred length of external legs, without tightening the core.],
    [`attraction`], [Edge attraction or spring stiffness.],
    [`spread`], [Vertex-vertex repulsion.],
    [`pull`], [Outward pull on external legs.],
    [`edge-clearance`], [Vertex-edge clearance.],
    [`edge-repulsion`], [Edge–edge repulsion controls bubble width and the angular spread around vertices.],
    [`label-room`], [Reserve layout room for measured labels.],
    [`iterations`], [Sets `impred-steps` on ImPrEd and `steps` on the force solvers.],
  )

  Except for `spacing`, `label-room`, and `algorithm`, these options apply
  to `"impred"`, `"force"`, `"anneal"`, and `"stochastic-fire"`. The example
  varies one parameter at a time on a graph with three parallel edges.

  #example(```typ
  #let g = build({
    node(<l>)
    node(<r>)
    edge(<in>, sink(<l>))
    for e in (<top>, <mid>, <bot>) { edge(source(<l>), e, sink(<r>)) }
    edge(source(<r>), <out>)
  })
  #let knobs = ((:), (edge-repulsion: 3), (spacing: 1.5), (external-length: 2))
  #grid(
    columns: 2,
    gutter: 1.5em,
    align: bottom,
    ..knobs.map(knob => [
      #draw(layout(g, layout-algo: "impred", ..knob))
      #raw(if knob == (:) { "defaults" } else { repr(knob).slice(1, -1) })
    ]),
  )
  ```)

  Increasing `edge-repulsion` separates the parallel edges, while `spacing`
  scales the whole drawing. The `external-length` multiplier changes the
  preferred length of the external legs independently of the internal edges.

  === Spring and annealing layout model

  The `"force"`, `"anneal"`, and `"stochastic-fire"` solvers connect each
  node to the control points of its incident edges by springs. Both nodes
  and control points move under spring forces and repulsion.

  The initial traversal tree has characteristic length

  $ L = lambda sqrt((W H) / max(n, 1)). $

  The horizontal spacing is $tau_x L$ and the vertical spacing is $tau_y L$.
  Use `length-scale` for $lambda$, `viewport-w` and `viewport-h` for $W$
  and $H$, and `tree-dx` and `tree-dy` for $tau_x$ and $tau_y$.
  These settings determine the geometry scale for spring and annealing
  layouts. For an isolated subgraph, $n$ counts nodes incident to the
  selection. Otherwise it counts all nodes in the graph.

  ==== Drawing by levels

  The `"tree"`, `"dot"`, and `"stable-layered"` algorithms produce deterministic
  placements without iterative relaxation. They differ in how they assign
  levels and order nodes within a level.

  #example(```typ
  #let g = parse("digraph {
    a; b; c; d; e;
    a -> b; a -> c; b -> e; c -> d;
    tip [style=invis]; c -> tip
  }").first()
  #grid(
    columns: 3,
    gutter: 2em,
    align: bottom,
    ..("tree", "dot", "stable-layered").map(algo => [
      #draw(layout(g, layout-algo: algo), unit: 1.6, node-label: n => str(n.name))
      #raw(algo)
    ]),
  )
  ```)

  `"stable-layered"` preserves input order within each level. In this graph,
  placing `d` before `e` introduces a crossing that `"dot"` avoids by
  reordering the two nodes. For acyclic inputs, `"dot"` uses directed
  layers. If the selected edges contain a cycle, it falls back to the
  traversal forest used by `"tree"`.

  Both `"tree"` and `"dot"` can use a subgraph for placement. For instance,
  a spanning tree can determine the layout of a cycle.

  #example(```typ
  #let g = parse("digraph partial { a -> b; b -> c; c -> d; d -> a }").at(0)
  #let tree = graph.forests(g).at(0)
  #let g = layout(g, layout-algo: "tree", subgraph: tree)
  #draw(g)
  ```)

  Only nodes incident to the selection receive new positions. Linnest
  computes control points from the current node positions, so the
  unselected edge remains straight unless it has position constraints.

  ==== Partial force layouts

  For the three force solvers, `solver.subgraph-mode` determines how
  unselected elements influence the selected subgraph.

  - In `"fixed-boundary"` mode (the default), unselected nodes and control
    points remain fixed but contribute to springs, repulsion, centroid
    forces, and crossing interactions.
  - In `"isolated"` mode, unselected half-edges, nodes, control points, and
    labels are excluded from those interactions. A single selected half
    of a pair forms a dangling boundary. Other coordinates and labels
    remain unchanged. An empty selection has no effect.

  #_note("Coordinate groups in isolated layouts", [
    An isolated selection must include all or none of the members of a
    coordinate group. Remove the group to move its members independently.
  ])

  With `layout-nodes: "fixed"`, the solver can reroute edges around existing
  nodes. Restricting the pass to `<ac>` allows only its control point to move.

  #example(```typ
  #let g = build({
    node(<a>, pos: graph.pos(x: 0, y: 0))
    node(<b>, pos: graph.pos(x: 2, y: 0))
    node(<c>, pos: graph.pos(x: 4, y: 0))
    edge(source(<a>), <ab>, sink(<b>))
    edge(source(<b>), <bc>, sink(<c>))
    edge(source(<a>), <ac>, sink(<c>))
  })
  #let long = subgraph.select(g, edges: (<ac>,))
  #grid(
    columns: 2,
    gutter: 2em,
    draw(g),
    draw(layout(g, layout-nodes: "fixed", subgraph: long)),
  )
  ```)

  Without a subgraph selection all edge control points could move.
  `layout-nodes: "fixed"` applies only to the current pass. The result
  stores the new positions without adding persistent `pin` constraints.

  ==== Reusing layout options

  `layouts.options` groups related settings in shallow dictionaries.
  A configuration derived from `base` inherits unspecified fields within
  each group, independently of the drawing style.

  #example(```typ
  #let common = layouts.options(
    spring: (strength: 8, length: 0.5, rest-length-scale: 0.75),
    repulsion: (edge-node: 0.05, dangling: 2),
    constraints: (side-strength: 5, external-pull: 1, external-pull-balance: 1),
    labels: (steps: 0),
    solver: (
      algorithm: "force", steps: 50,
      initial-repulsion: 0.15, repulsion-growth: 0.7,
    ),
  )
  #let spacious = layouts.options(
    base: common,
    spring: (length: 0.7),
    repulsion: (dangling-centroid: 3),
  )
  #let g = parse("digraph { a -> b; b -> c; c -> a; c -> d; d -> e; e -> c }").first()
  #grid(columns: 2, gutter: 2em, draw(layout(g, ..common)), draw(layout(g, ..spacious)))
  ```)

  Overriding `spring.length` in `spacious` preserves the `spring.strength`
  of `common`. Grouped fields take precedence over their flat counterparts.

  ==== Intermediate route points

  `route-points` specifies intermediate points on a half-edge. Supply them
  to `graph.source(...)` or `graph.sink(...)`, or patch the half-edge with
  `graph.map`. Order points from the incident node toward the central edge
  point, excluding both endpoints. In Python, assign
  `half_edge.drawing.route_points = [(x, y), ...]`. Coordinates use the
  same layout units as node and edge positions.

  Force and annealing layouts can move these points. Springs measure the
  complete half-route, so inserting a collinear point leaves the preferred
  length and stiffness unchanged. The central point and active route points
  share the edge's charge equally, keeping the total charge and the local
  edge–edge, edge–vertex, and vertex–vertex interactions intact.

  A fixed edge axis also freezes that coordinate on its bends. Unselected
  half-routes stay fixed. Groups still refer to the central edge point.
  Annealing always evaluates the full energy, including all route points.

  #_note("Initialization of subsequent passes", [
    A full layout saves the solved node positions, central edge points, and
    half-routes. A later force or annealing pass starts there, skipping tree
    initialization. Manual geometry, layered layouts, and solver refinement
    share this representation. Edges can have different numbers of route
    points, but the counts stay fixed during a solver run.
  ])

  The renderer fits a Hobby curve through the resulting points. An empty
  list gives the usual curve with a single central control point. An
  explicit force pass can refine an ImPrEd result, but the ImPrEd
  crossing certificate no longer applies.

  In native code a `ForceLayoutStream` can start from a routed `TypstGraph`.
  Each frame includes complete source-to-sink `paths` as well as node and
  central edge positions.

  ==== Choosing a length scale

  The drawing unit, spring rest lengths, and characteristic length $L$
  control different aspects of the geometry.

  - `unit` scales the rendered coordinates without changing the layout.
  - `spring-length-scale` (`spring.rest-length-scale`) scales the rest
    lengths of incidence springs independently of repulsion. This positive,
    finite factor defaults to `1` and multiplies each edge's `spring-length`.
  - `length-scale` (`spring.length`) sets the characteristic length $L$,
    which also determines the scale of charges and numerical terms.

  The coefficients of the shared force model depend on $L$ as follows.

  $ c_("vv") = beta L^3 $
  $ c_("ev") = beta gamma_("ev") L^3 $
  $ c_("ee") = beta gamma_("ee") L^3 $
  $ c_("center") = beta g_("center") $
  $ c_("dangling") = beta gamma_("dangling") L^3 $
  $ c_("dangling-centroid") = beta gamma_("dangling-centroid") L^3 $

  The Typst parameter names are `beta` for $beta$, `gamma-ev` for
  $gamma_("ev")$, `gamma-ee` for $gamma_("ee")$, `g-center` for $g_("center")$,
  `gamma-dangling` for $gamma_("dangling")$, and
  `gamma-dangling-centroid` for $gamma_("dangling-centroid")$. The spring
  stiffness $k$ is `k-spring`, and the softening constant $epsilon$ is `eps`.

  The `edge-repulsion` multiplier controls the width of parallel edge
  bundles and the angular separation of edges and legs around a vertex.
  It is independent of `spread` (vertex–vertex) and `edge-clearance`
  (vertex–edge).

  The multiplier defaults to `1` and scales `gamma-ee` for `"force"`,
  `"anneal"`, and `"stochastic-fire"`, or `impred-edge-repulsion` for
  `"impred"`. A value of `0` disables edge–edge repulsion.

  ==== External pull

  For `external-pull` (or `constraints.external-pull`) equal to $a$, the
  base force on external endpoints is $F_0 = k L a$. The generic default
  is zero, which disables the pull. The shared physics template uses
  `external-pull: 1` and `spring-length-scale: 0.75`.

  #_note("Direction of the force", [
    With both momentum directions present, the force points left for
    incoming legs and right for outgoing legs. If all momenta have the
    same direction, the force points radially away from the node centroid.
    Reversing a particle or fermion arrow leaves the momentum flow and
    the force unchanged.
  ])

  A constant force imposes no finite target position, so a longer chain
  can stretch farther. For each connected component with both directions
  of flow, the solver estimates the load on its springs as follows.

  + Divide one unit of total pull on each side equally among its external
    legs.
  + Solve the linear spring network for the internal loads. Parallel routes
    share a load, and incoming and outgoing legs on one node can cancel.
  + Take the reciprocal of the largest load, including the dangling springs,
    to get a width $W$.

  The baseline multiplier for each endpoint is $W / N_("side")$, where
  $N_("side")$ counts external legs in its direction in this component.
  Components with only one direction keep $w_e = 1$.

  ==== Sharing an external line

  When external endpoints share an x coordinate, their attachment nodes
  can have different displacements. A correction based on the outermost
  attachment increases the pull on the shared line.

  Let $u_v$ be the displacement at attachment node $v$ under unit load,
  with $s = -1$ for incoming legs and $s = +1$ for outgoing legs.
  For each movable x group, connected component, and direction, the
  corrected multiplier is

  $w_e = W / N_("side") + c W "mean"_i ("max"_j(s u_j) - s u_i)$.

  The mean counts each leg, including repeated attachments to a node.
  Independent endpoints and groups with equal attachment displacements
  retain the baseline. Fixed x coordinates receive no correction.

  The calculation depends only on connectivity and coordinate constraints,
  independently of the current drawing. The correction can exceed one,
  and the total pulls on the two sides can differ.

  `external-pull-attachment` (or `constraints.external-pull-attachment`)
  sets the finite, non-negative coefficient $c$, which defaults to `1`.

  - At `0`, only the bottleneck load determines the multiplier.
  - Values above `1` increase the pull where a shared line spans different
    network displacements. The corrected multiplier is nondecreasing in
    $c$, even when the multiplier is below one.

  Terminal groups, independent endpoints, fixed x coordinates, and
  one-direction radial pull receive no extra force.

  ==== Balancing the pull

  The endpoint force is $F_e = F_0 w_e^b$, where
  `external-pull-balance` or `constraints.external-pull-balance` sets
  the balancing exponent $b$.

  - `0` gives every external endpoint the same pull.
  - Values between `0` and `1` weaken the balancing. The default `1`
    uses the multiplier as calculated above.
  - Above `1`, multipliers below one decrease further and multipliers
    above one increase further.

  The exponent must be finite and non-negative. Linnest rejects combinations
  that overflow the effective force.

  #_note("Bridges and parallel paths", [
    For two incoming and two outgoing legs separated by a single internal
    bridge, each leg receives $F_0 / 2$ by default. With
    `external-pull-balance: 2`, the force per leg is $F_0 / 4$.

    A Higgs sunset with three parallel internal edges and one leg on each
    side keeps $F_0$ on both legs. The internal routes share the load, but
    the dangling springs still limit the normalization.
  ])

  A series chain with one leg at each end retains the base pull at any
  length, independently of the exponent. Distributed attachments on a
  shared line can require more pull than terminal attachments. The linear
  estimate cannot guarantee equal strain or outward endpoints in a
  nonlinear layout with repulsion, curvature, and pins.

  For mixed directions the contribution to the energy is
  $-sum_e F_e s_e (x_e - macron(x))$, with $s_e$ equal to $-1$ for
  incoming and $+1$ for outgoing legs. For radial pull it is
  $-sum_e F_e d(e, macron(v))$.

  The weights depend on active topology and coordinate groups. Moving points
  or changing individual rest lengths leaves them unchanged. The nodes
  share the opposite reaction to prevent translational drift, and every
  force solver respects pins.

  ==== The energy of a drawing

  The `"force"`, `"anneal"`, and `"stochastic-fire"` solvers share the
  following energy function.

  $ E = &sum_(i < j) 1/2 c_("vv") / (d(v_i, v_j) + epsilon)
  + sum_(i, e) c_("ev") / (d(v_i, e) + epsilon)
  + sum_((v, e) " incident") 1/2 k (ell_e - d(v, e))^2 \
  &+ sum_("local edge pairs") 1/2 c_("ee") / (d(e_i, e_j) + epsilon)
  + sum_("dangling pairs") 1/2 c_("dangling") / (d(e_i, e_j) + epsilon) \
  &+ sum_("dangling" e) c_("dangling-centroid") / (d(e, macron(v)) + epsilon)
  + sum_(i) 1/2 c_("center") d(v_i, 0)^2
  + E_("pull") + p_("cross") N_("cross"). $

  Here $macron(v)$ is the mean node position. The centroid term repels each
  dangling endpoint from that mean. The opposite reaction is distributed
  among the nodes, giving zero net force. The quadratic center term attracts
  nodes toward the origin at every radius.

  $E_("pull")$ is the energy due to the constant external pull,
  $p_("cross")$ is `crossing-penalty`, and $N_("cross")$ counts detected
  edge crossings.

  ==== Crossings and local minima

  Even for a planar graph such as a triangular prism, force descent can
  converge to a local minimum with crossings. The comparison uses the
  same graph, seed, and crossing penalty for all three solvers.

  #example(```typ
  #let prism = parse("digraph { a->b; b->c; c->a; d->e; e->f; f->d; a->d; b->e; c->f }").first()
  #grid(
    columns: 3,
    gutter: 1.5em,
    align: bottom,
    ..("force", "anneal", "stochastic-fire").map(algo => [
      #draw(layout(prism, layout-algo: algo, crossing-penalty: 30, seed: 3))
      #raw(algo)
    ]),
  )
  ```)

  Both stochastic solvers assign a cost of `crossing-penalty` to each
  crossing and measure `temp` in units of $L^2$. At temperatures comparable
  to the penalty, the search may accept moves that introduce crossings.

  *Basin hopping.* With `layout-algo: "anneal"` (alias `"basin-hopping"`),
  each of the `steps` hops perturbs the drawing. Most moves exchange or
  reflect the ends of a crossing pair or reorder a constrained line.
  Other moves displace vertices by up to `step` natural lengths.

  After a short planar force relaxation, a Metropolis test at temperature
  `temp` determines whether to accept the candidate. The temperature
  decreases by `cool` per epoch, with `epochs` distributed over the hops.
  The solver returns the lowest-energy basin visited.

  *Stochastic FIRE.* With `layout-algo: "stochastic-fire"`, force integration
  includes thermal fluctuations at temperature `temp`, a Metropolis test
  for steps that introduce crossings, and moves to remove crossings. As
  the temperature decreases with `cool`, the method reduces to force descent.

  *Force descent.* With `layout-algo: "force"` Linnest applies the direct
  forces for vertex–vertex and edge–vertex interactions, incidence springs,
  local edge–edge interactions, dangling edges and their centroid term,
  constant external pull, and centering. Each epoch reduces the integration
  step `step` by `cool`. Use `delta` to cap movement per step and `steps`
  and `epochs` to set the budget.

  #_note("Early termination", [
    The movement tolerance `early-tol` can terminate a run only after
    effective depth reaches zero and repulsion reaches full strength.
    Both schedules must finish even if the step size has fallen to zero.
  ])

  During planar relaxation, adjacent points on a constrained line can
  exchange their free coordinates to change order. The same conditions
  apply to nodes and edge control points.

  - The common coordinate must be fixed or grouped, and the exchanged
    coordinate must be free. Fully pinned points, points grouped on the
    exchanged axis, and inactive points are ineligible.
  - A swap must lower the current planar energy, including `crossing-penalty`.
    Every force solver uses that penalty for discrete reordering.

  The solver tests swaps at epoch boundaries and before termination,
  then continues the current run. Crossings contribute a discrete penalty
  without a continuous force. Nonplanar graphs may retain crossings.

  ==== Gradual increase in repulsion

  The physics template uses `initial-repulsion: 0.15` and
  `repulsion-growth: 0.7` to favor spring forces early in the run.
  Repulsion starts at 15% strength and reaches full strength after
  70% of the iteration budget.

  Both options take finite fractions in `0..=1`, either directly or inside
  `solver`. They apply only to `"force"`. The generic defaults are
  `initial-repulsion: 1` and `repulsion-growth: 0.7`. An initial fraction
  of one or a growth fraction of zero starts at full strength.

  Let `u` run from zero to one over the `repulsion-growth` fraction of the
  budget. The multiplier is
  `initial-repulsion + (1 - initial-repulsion) * u^2 * (3 - 2*u)`.
  It reaches exactly one for all remaining iterations. Even with a growth
  fraction of one, the last iteration uses full repulsion.

  This scales vertex–vertex, edge–vertex, local edge–edge, dangling-pair,
  and dangling-centroid repulsion. Springs, constant pull, and center
  gravity keep their requested strengths. Cooling reduces the step size
  independently.

  The transition from attraction to stronger repulsion is inspired by
  #link("https://arxiv.org/abs/1509.05265")[Toosi and Nikolov's Sync-and-Burst]
  (2015). Linnest uses its own force laws, integration, and cooling.

  ==== Depth and flattening

  A temporary third dimension allows points to separate even when their
  projections overlap. The two cube layouts below use the same seed with
  different initial depth scales.

  #example(```typ
  #let cube = parse("digraph { a->b; b->c; c->d; d->a; e->f; f->g; g->h; h->e; a->e; b->f; c->g; d->h }").first()
  #grid(
    columns: 2,
    gutter: 2em,
    align: bottom,
    [#draw(layout(cube, layout-algo: "force", depth-scale: 0, seed: 7)) flat start],
    [#draw(layout(cube, layout-algo: "force", depth-scale: 1, flattening-end: 0.5, seed: 7)) 3D start],
  )
  ```)

  Both layouts finish in two dimensions. With `flattening-end: 0.5`,
  the solver spends the second half of its budget entirely in the plane.

  `"force"` and `"stochastic-fire"` accept `depth-scale` and `flattening-end`
  directly or as `solver: (depth-scale: 1.0, flattening-end: 0.5)`.
  Grouped values take precedence. The former depth-spring controls are
  unsupported.

  - `depth-scale` defaults to `1.0` and must be finite and non-negative.
  - `flattening-end` defaults to `0.5`. It gives the fraction of the total
    `steps` × `epochs` budget spent flattening and must be finite and in `0..=1`.
  - Set either to `0` to start in 2D. With `flattening-end: 1` the final
    iteration still runs exactly in the plane.

  Effective depth is `scale * raw-z`. For normalized progress `u` from zero
  to one over the flattening interval, the scale falls smoothly as
  `depth-scale * (1 - u)^2 * (1 + 2 * u)`. Afterward the scale remains
  zero and repulsion depends only on the planar distances.

  #_note("Flattening and convergence", [
    Flattening uses the existing cooling schedule without restarting `step`.
    The final layout is planar, but force convergence still depends on the
    iteration budget and movement tolerance. Label placement follows the
    graph pass.
  ])

  The initial spread and supplied depth magnitudes bound unpinned raw depths.
  A raw depth pin stays fixed even at zero effective depth. Pins in x and y,
  shared coordinates, and fixed subgraph boundaries apply throughout.
  Output positions stay 2D, and depth never changes the drawing order.

  All force solvers also use `directional-force` for an extra bias in the
  directions specified by pins and ports.

  ==== Label relaxation

  Each force solver relaxes labels in a separate pass. The target distance
  is $L_l = alpha_l L$ and the repulsion strength is $q_l = beta_l L^2$.
  `label-charge` sets $beta_l$, while `label-spring` sets the spring
  constant for attraction to the target.

  The paired and dangling edge scales $alpha_l$ can differ. Set
  `internal-label-length-scale` and `external-label-length-scale` directly,
  or use `internal-distance` and `external-distance` inside `labels`.

  The `label-layout` option determines the target geometry.

  - `"normal"` offsets the label perpendicular to the edge.
  - `"dangling-tangent"` keeps that target on paired edges but places a
    dangling label along the edge, away from its attached node.
  - `"fixed-length"` keeps the label at distance $L_l$ from the edge point
    and lets repulsion rotate it.
  - `"fixed-gap"` slides internal labels along the curve at a uniform
    clearance from their measured boxes. Dangling labels relax along
    the outward tangent.

  Use `label-steps`, `label-step`, `label-early-tol`, and
  `label-max-delta-scale` to tune the iteration.

  #_note("Box correction after relaxation", [
    `graph.style` measures nodes and labels before layout. These dimensions
    affect repulsion. A second pass checks each measured label box against
    nodes and previously placed labels. To resolve overlaps, this pass may
    adjust even a `"fixed-length"` distance.
  ])

  Repulsion accounts for edge layout points, while box correction accounts
  for nodes and labels. Neither guarantees clearance from full curves or
  layers such as momentum arrows. During rendering, `draw` may adjust path
  labels further to clear those layers.
]

#let subgraph-concepts = [
  === Subgraphs

  A _subgraph_ is a selection of half-edges. The API uses _hedge_ as an
  abbreviation for half-edge. A selection can include one half of an
  internal edge independently of the other.

  Pass `subgraph: sg` to `draw` to highlight the selection or to `layout`
  to restrict placement or optimization. Both operations preserve edge
  connectivity. To open selected edges, use `graph.cut`.

  ==== Selecting half-edges

  `subgraph.select(g, nodes: (), edges: (), source: (), sink: (), hedges: ())`
  returns the union of the specified selections. Node and edge references
  are arrays of Typst labels or numeric IDs.

  - `nodes` includes all half-edges incident to the nodes. An isolated
    node contributes none.
  - `edges` includes all available halves of each edge.
  - `source` and `sink` select the corresponding structural halves,
    independently of arrow orientation.
  - `hedges` selects exact numeric half-edge IDs.

  Unknown references and requests for missing halves raise an error.
  Alternative constructors accept a base62 label (`subgraph.label`),
  a boolean array (`subgraph.bits`), or a DOT compass point
  (`subgraph.compass`).

  `subgraph.hedges(sg)` lists the selected indices. `subgraph.contains(sg, hedge)`
  tests a single index, while `subgraph.contains-edge(sg, edge)` tests
  whether either half belongs to the selection.

  `subgraph.complement(g, sg)` selects all remaining half-edges. It retains
  the subgraph-wide data and leaves the newly selected halves unannotated.

  #context if target() == "paged" {
    let g = _prelude.samples.diamond
    let pick = _prelude.subgraph.select.with(g)
    let selections = (pick(source: (<ab>,)), pick(edges: (<ab>,)), pick(nodes: (<a>,)))
    figure(
      _prelude.samples.compare(selections, _selection-panel.with(g),
        captions: ("One half", "Both halves", "The crown of a")),
      caption: [The source half of `<ab>` belongs to both the edge
        and the crown of `a`. The sink half belongs only to the edge.],
    )
  }

  ==== Selection-specific annotations

  Each subgraph dictionary stores membership, a topology signature,
  shared `data`, and per-half-edge `hedge-data`. Two selections can assign
  different annotations to the same half-edge. Annotations, including
  content and callbacks, remain in Typst and require no WebAssembly
  serialization.

  `subgraph.with-data(g, sg, data: value, hedge: updater)` returns an
  annotated selection. The defaults `data: auto` and `hedge: none` preserve
  the shared value and existing annotations, respectively. Any other
  non-function `hedge` value replaces every selected annotation.

  A callback receives the endpoint record with `edge`, `edge-name`, and
  `flow`. Its `data` field holds the current annotation and `graph-data`
  holds the original half-edge data. The return value replaces the
  annotation, including when it is `none`. To store a function, return
  it from the updater. Read the result with `subgraph.hedge-data(sg, h)`.

  #_note("Selection validity", [
    The topology signature compares IDs, names, and source/sink incidence
    independently of graph identity or position. Selections remain valid
    after layout, styling, and data updates. Renaming elements or changing
    the topology can invalidate a selection. Construct a new selection
    for a cut view.
  ])

  Public functions require the full subgraph object returned by a
  constructor, `graph.cycles`, or `graph.forests`. The `bytes` field is
  internal.

  `subgraph.to-label(sg)` encodes membership alone. `subgraph.label(g, label)`
  binds that membership to `g`. Retain the original object to preserve its
  annotations and topology signature.

  === Directed cut views

  `graph.cut(g, left: left, right: right, boundary: patch)` opens selected
  edges along a seam and returns a new graph. The original graph remains
  available for queries and drawing.

  The disjoint `left` and `right` selections define *one weighted directed
  cut*. Each selected edge must be paired, with one half on each side.
  The two selections need not partition the vertices. An already dangling
  edge cannot be cut.

  #_note("Seam orientation", [
    Identifying the right boundary R with the left boundary L defines a
    positive crossing from R to L. A source on R and a sink on L give
    positive orientation. Exchanging them reverses it. Drawn fermion
    arrows have no effect on this convention. The `boundary` argument
    controls the geometric positions of the two sides.
  ])

  The annotation `(winding: n)` on either half specifies the number of
  passages in the same direction. This positive integer defaults to one
  and must agree on both halves if specified twice. Opposite crossings
  cannot cancel in this count.

  For winding two, the boundary callback positions both free ends and the
  endpoints of the intermediate segment. The annotations below also retain
  each endpoint's caption.

  #example(```typ
  #let master = graph.build({
    node(<a>, pos: graph.pos(x: 0, y: 0))
    node(<b>, pos: graph.pos(x: 0, y: -2))
    edge(
      <link>,
      source(<a>, caption: [output]),
      sink(<b>, caption: [input]),
      label: [connection],
    )
  })
  #let left = subgraph.with-data(
    master, subgraph.select(master, sink: (<link>,)),
    data: [left boundary],
    hedge: h => (winding: 2, caption: h.graph-data.caption),
  )
  #let right = subgraph.with-data(
    master, subgraph.select(master, source: (<link>,)),
    data: [right boundary],
    hedge: h => (caption: h.graph-data.caption),
  )
  #let view = graph.cut(master, left: left, right: right, boundary: record => {
    let b = record.boundary
    (pos: graph.pos(
      x: if b.side == "left" { -3 } else { 3 },
      y: -2 * b.crossing,
    ))
  })
  #let view = layout(view, layout-algo: "tree")
  #assert(graph.edges(master).len() == 1)
  #assert(graph.edges(view).len() == 3)
  #assert(graph.edge-data(view, <link.1>).label == [connection])
  #assert(graph.boundaries(view).len() == 4)
  #draw(view, unit: 1.6, node-label: node => str(node.name))
  ```)

  An edge of winding $n$ produces $n + 1$ segments and $2 n$ boundary
  endpoints. The two outer segments are source and sink stubs, with
  $n - 1$ intermediate segments between them.

  ==== Finding a fragment

  Fragment names run from `<link.0>` to `<link.n>` in source-to-sink
  order, independently of boundary sides or drawn arrows. Unnamed edges
  use the prefix `__linnest_cut_edge_ID`. Explicit names simplify subsequent
  patches. Generated name collisions raise an error.

  Linnest remaps graph, node, edge, and half-edge data, including Typst
  content and callbacks. Each fragment inherits the original edge label.
  On an intermediate segment, the source inherits the original sink's data
  and the sink inherits the original source's data, according to the side
  each continues.

  Fragments have independent geometry. An original midpoint pin does not
  constrain the new endpoints. Use `graph.map` for view-specific bends,
  positions, labels, and `crossing-under` targets. If a target edge was
  split, specify the corresponding fragment by name.

  ==== Placing the boundary

  The `boundary` callback receives a node or dangling-edge record for each
  new endpoint and returns a placement or data patch as for `graph.map`.
  In the strip above, `record.boundary.side` determines the column and
  `record.boundary.crossing` the row.

  The fields of `record.boundary` identify both the endpoint in the view
  and the original half-edge.

  - `edge` and the optional `node` are IDs in the output graph.
  - `hedge` identifies the original half-edge on this side. The `side` is
    `"left"` or `"right"`, and `crossing` counts from zero along the
    underlying flow.
  - `data` holds the half-edge annotation, including `boundary.data.caption`
    in the example. `cut-data` holds the subgraph-wide data for that side.
  - `origin` records the fragment's origin at creation.

  #_note("Origins after successive cuts", [
    On an ordinary node, edge, or half-edge record, `origin` always refers
    to the immediate input. On a boundary, `boundary.origin` and
    `boundary.hedge` keep referring to the input of the cut that created
    it. Only `boundary.edge` and `boundary.node` move to the current anchors.
  ])

  For nodes and half-edges the record's `origin` is an input ID. Generated
  nodes have `origin: none`. Edge origins give the input `edge` ID and
  `name` plus `segment` and `winding`. An uncut edge has `segment: none`
  and `winding: 0`.

  Inherited boundaries retain their placements, `side`, `crossing`, `data`,
  and `cut-data`. Only new boundaries invoke the callback.

  After layout, `graph.boundaries(view)` returns descriptors with the
  current `pos` for use in overlays such as a CeTZ frame in `draw-after`.
  A dangling endpoint has `node: none` and uses its edge position. An
  intermediate endpoint uses the position of its auxiliary node.

  Auxiliary nodes can serve as attachment points even though they have
  zero size. Linnest omits their paint, labels, and custom drawing callbacks.
]

#let overlays-concepts = [
  === Declarative overlays and annulus embeddings

  An overlay marks a cut on a positioned graph without changing its
  topology. The `overlays` module uses the same Rust geometry in Typst
  (`linnest.wasm`) and in native Rust and Python (`linnest::svg`).

  ==== Final-state cuts

  `overlays.cut-edge-style` opens gaps in the selected propagator strokes.
  `overlays.cut-through` constructs a dashed curve through the gaps using
  the solved positions of the propagators.

  #example(```typ
  #let bubble = layout(
    build({
      node(<L>)
      node(<R>)
      edge(<in>, sink(<L>), label: [$p$])
      edge(source(<L>), <top>, sink(<R>), label: [$k$])
      edge(source(<L>), <bot>, sink(<R>), label: [$p - k$])
      edge(source(<R>), <out>, label: [$p$])
    }),
    layout-algo: "impred",
  )
  #let cut = (g, _) => overlays.cut-through(g, (<bot>, <top>))
  #draw(
    bubble,
    unit: 1.6,
    ..overlays.cut-edge-style(_ => (stroke: rgb("#3d2645") + 1.2pt), (<top>, <bot>)),
    edge-label: edge => edge.label,
    label-avoid: cut,
    draw-after: cut,
  )
  ```)

  The curve starts at an oriented puncture (⊗ or ⊙) and ends in a pennant.
  `overlays.cut-through(sg, edges, root: "bottom", color: ..., flag: true)`
  controls the root, color, and flag.

  #_note("Overlay placement and rendering", [
    Passing the cut callback to `label-avoid` reserves space for the strokes
    and boxes of cut curves, seam rays, flags, and punctures before label
    and momentum arrow placement. Passing it to `draw-after` paints the cut.
    An explicit `(boxes: (...), elements: (...))` dictionary is also valid
    for `label-avoid`.
  ])

  Spreading `overlays.cut-edge-style(base, cut-edges, gap: 0.40, dashed-gap: auto,
  open-gap: 0.0, endpoint: "none")` into `draw(..)` supplies matching
  `source-style` and `sink-style` callbacks.

  - Solid strokes have butt caps. Dashed and dotted strokes retain round
    caps with an automatic gap of at least `0.78`.
  - End marks include `"hairline"`, `"bar"`, `"slash"`, `"diamond"`,
    `"diamond-solid"`, `"bead"`, and custom mark dictionaries.
  - For a free half-edge away from a cut ray,
    `overlays.half-edge-style(base, endpoint: "hairline")` adds a
    perpendicular tick.

  ==== Periodic strips and annulus embeddings

  Opening a forward-scattering diagram along its initial-state lines with
  `graph.cut-edges` produces a periodic strip. Identifying the two copies
  of its seam gives an annulus.

  #example(```typ
  #let box = build({
    node(<a>, pos: graph.pos(x: -1, y: 0.7))
    node(<b>, pos: graph.pos(x: -1, y: -0.7))
    node(<c>, pos: graph.pos(x: 1, y: 0.7))
    node(<d>, pos: graph.pos(x: 1, y: -0.7))
    edge(<t>, source(<a>), sink(<c>))
    edge(<u>, source(<b>), sink(<d>))
    edge(<l>, source(<a>), sink(<b>))
    edge(<r>, source(<c>), sink(<d>))
    edge(<p1>, source(<c>), sink(<a>))
    edge(<p2>, source(<d>), sink(<b>))
  })
  #let strip = layout(
    graph.cut-edges(
      box,
      (p1: (group: "p1", y: 0.7), p2: (group: "p2", y: -0.7)),
      x: (left: -2.2, right: 2.2),
    ),
    steps: 0,
    epochs: 0,
  )
  #grid(
    columns: 2,
    gutter: 2em,
    align: horizon,
    draw(strip, unit: 7mm, draw-after: (g, bounds) => {
      overlays.seam-cuts(g, bounds)
      overlays.cut-through(g, (<t>, <u>))
    }),
    overlays.draw-annulus(strip, unit: 7mm, canonical: true, conformal: true, cuts: ((<t>, <u>),)),
  )
  ```)

  `overlays.seam-cuts(sg, bounds, color: ..., flags: true)` marks the two
  copies of the seam in blue. In the annulus they coincide along a single
  rooted ray at `-90deg`. The final-state cut extends radially from the
  central puncture.

  With initial-state styling, dangling legs reach the strip boundary
  without a gap (`open-gap: 0.0`). On the annulus they split symmetrically
  across the seam.

  #_note("Annulus geometry", [
    `overlays.draw-annulus(g, ...)` renders the transformed graph directly.
    `overlays.to-annulus(g, canonical: true, conformal: true, external-stretch: 2.0)`
    returns the graph and its mapping information. These settings give
    an inward ⊗, automatic vertical orientation, and proportional stretching
    of the external legs.
  ])

  Specify radial final-state cuts with `overlays.annulus-cut(info, edges)`
  or the `cuts` argument to `draw-annulus`.

  ==== Punctures and counterterms

  Punctures and counterterms use physical lengths, so their size is
  independent of `unit`. Both can appear on a CeTZ canvas or as overlays
  at graph coordinates.

  #example(```typ
  #cetz.canvas(length: 9mm, {
    overlays.puncture((0, 0), orientation: "in")
    overlays.puncture((1, 0), orientation: "out", color: rgb("#2563eb"))
    for (x, scheme) in ((2.2, "ms-bar"), (3.2, "on-shell"), (4.2, "unspecified")) {
      overlays.counterterm((x, 0), scheme: scheme)
    }
  })

  #let propagator = build({
    node(<x>, pos: graph.pos(x: 0, y: 0))
    edge(<in>, sink(<x>), pos: graph.pos(x: -2, y: 0))
    edge(source(<x>), <out>, pos: graph.pos(x: 2, y: 0))
  })
  #draw(propagator, unit: 1.4, node-style: (radius: 0, stroke: none), draw-after: (g, _) => {
    let x = graph.nodes(g).first().pos
    overlays.counterterm((x.x, x.y), scheme: "on-shell")
  })
  ```)

  In `overlays.puncture`, `orientation: "in"` denotes an inward puncture
  (⊗) and `"out"` an outward puncture (⊙).

  `overlays.counterterm` distinguishes three UV counterterm schemes,
  `"ms-bar"`, `"on-shell"`, and `"unspecified"`. A `draw-after` callback
  can place the symbol at a node's solved position even when the node
  itself is invisible.
]

#let legend-concepts = [
  === Data-driven legends

  `legend.edge-swatch` renders a sample edge with `draw`. Sharing an
  `edge-style` callback between the diagram and the legend keeps their
  strokes, patterns, and marks consistent. The `legend.key` function
  groups swatches and captions into titled sections.

  #example(```typ
  #let ink = rgb("#3d2645")
  #let line(..style) = legend.edge-swatch(
    unit: 4.2mm,
    length: 1.8,
    edge-style: _ => (stroke: ink + 1pt) + style.named(),
  )
  #block(width: 12cm, legend.key(
    title: [Diagram key],
    (
      (
        title: [Propagators],
        items: (
          (line(), [fermion]),
          (line(pattern: "wave", pattern-amplitude: 0.14, pattern-wavelength: 0.52), [photon]),
          (line(pattern: "coil", pattern-amplitude: 0.14, pattern-wavelength: 0.52), [gluon]),
          (line(stroke: (paint: ink, thickness: 1pt, dash: "dashed")), [scalar]),
        ),
      ),
      (
        title: [Topology],
        items: (
          (line(split-gap: 0.5), [cut edge]),
          (legend.under-crossing-swatch(color: ink), [crossing]),
          (legend.swatch(width: 1.5, {
            overlays.rooted-cut-ray((-1.0, 0.0), angle: 0deg, length: 1.4)
          }), [final-state cut]),
        ),
      ),
    ),
  ))
  ```)

  `legend.under-crossing-swatch` provides a crossing symbol. For custom
  symbols such as a rooted cut ray, `legend.swatch` accepts CeTZ elements.

  #_note("Legend width", [
    `legend.key` divides the available width between sections. In a
    container without a defined width, wrap the key in a block with an
    explicit width such as `12cm`.
  ])

  Swatches align with the text baseline and can appear inline.
  For instance, the wavy stroke #_inline-output(legend.edge-swatch(edge-style: _ => (
    stroke: rgb("#3d2645") + 1.1pt,
    pattern: "wave",
    pattern-amplitude: 0.14,
    pattern-wavelength: 0.55,
  ))) denotes a photon.
]

#let _displayed-code(code) = {
  code
    .text
    .split("\n")
    .filter(line => not line.starts-with(">>>"))
    .map(line => line.trim("<<<", at: start))
    .join("\n")
}

#let _show-example-source(code, ..args) = {
  block(raw(_displayed-code(code), lang: "typ", block: true))
}

// Import here so the style function passed through Tidy doesn't capture
// the graph modules. A >>> line runs silently, a <<< line is for display only.
#let _example-output(code) = {
  import "example-scope.typ" as prelude
  import "../examples/map-style.typ" as feynman
  let program = code.text.split("\n")
    .filter(line => not line.starts-with("<<<"))
    .map(line => line.trim(">>>", at: start))
    .join("\n")
  eval(program,
    mode: "markup",
    scope: dictionary(prelude) + (feynman: feynman,),
  )
}

#let _show-example-visual(code, ..args) = {
  let output = _example-output(code)
  let source = raw(_displayed-code(code), lang: "typ")
  block(width: 100%, breakable: false, stroke: 0.5pt + rule-color, radius: 3pt, fill: white, {
    set text(font: "Libertinus Serif", size: 9.5pt)
    set par(justify: false, leading: 0.4em)
    std.layout(size => {
      let code-width = measure(source).width + 18pt
      let result-width = measure(output).width + 16pt
      let beside = code-width + result-width <= size.width
      let pane = calc.min(calc.max(size.width / 2, code-width), size.width - result-width)
      grid(
        columns: if beside { (pane, 1fr) } else { (1fr,) },
        inset: (x: 7pt, y: 6pt),
        align: (left + horizon, center + horizon),
        grid.cell(fill: rgb("#f3f6fa"), source),
        align(center, if result-width > size.width {
          scale((size.width - 16pt) / result-width * 100%, reflow: true, output)
        } else { output }),
      )
    })
  })
}

// Online, each reference has its own titled page. In print, `print-name` tells
// the references of top-level functions apart.
#let _show-reference(
  source,
  name,
  print-name: none,
  function-aliases: (:),
) = context {
  // Typst 0.15 drops Tidy's print layout from HTML. Preserve signatures and
  // variable headings with semantic containers while retaining the PDF layout.
  show pad: it => if target() == "html" { html.elem("div", it.body) } else { it }
  show stack: it => if target() == "html" {
    html.elem("div", it.children.filter(child => type(child) == content).join(" "))
  } else { it }
  show h: it => if target() == "html" { " " } else { it }
  show v: it => if target() == "html" { parbreak() } else { it }
  // Tighten Tidy's gap between functions.
  show v.where(amount: 4.8em): it => if target() == "html" { parbreak() } else {
    v(2.4em, weak: true)
  }
  let style = tidy.utilities.get-style-functions(tidy.styles.default)
  let _ = style.insert("show-example", if target() == "paged" {
    _show-example-visual
  } else {
    _show-example-source
  })
  // Preserve the illustration language so the site only offers an editor
  // for the reference examples registered as live cells.
  show raw.where(lang: "illustration"): it => if target() == "html" {
    html.elem("pre", html.elem("code", attrs: (data-lang: it.lang), _displayed-code(it)))
    _output(_example-output(it))
  } else {
    _show-example-visual(it)
  }
  if target() == "paged" {
    let _ = style.insert("show-outline", (module, ..) => grid(
      columns: (1fr,) * 3,
      row-gutter: 0.7em,
      ..module.functions.map(function => raw(function.name + "()")),
    ))
    // Signatures may break across pages, but parameters stay in one piece, except
    // the only one that is longer than a page.
    let parameter-block = style.show-parameter-block
    let _ = style.insert("show-parameter-block", (name, ..args) => block(
      breakable: name == "source-style",
      parameter-block(name, ..args),
    ))
  }
  // Resolve the full example scope only when rendering a result.
  // Tidy hashes its scope and style on every call: modules in them slow it down.
  let docs = tidy.parse-module(
    source,
    name: if target() == "paged" and print-name != none { print-name } else { name },
    scope: (api-link: _prelude.api-link),
  )
  for (index, function-doc) in docs.functions.enumerate() {
    if function-doc.name in function-aliases {
      docs.functions.at(index).name = function-aliases.at(function-doc.name)
    }
    if function-doc.name == "draw" {
      import "../src/impl/draw.typ": _label-collision-padding
      docs.functions.at(index).args.label-collision-padding.default = repr(_label-collision-padding.extra)
    }
  }
  tidy.show-module(
    docs,
    style: style,
    sort-functions: none,
    enable-cross-references: false,
    omit-private-parameters: true,
    // The signature of `layout` is longer than a page.
    break-param-descriptions: true,
  )
}

#let graph-reference = _show-reference(
  read("../src/graph.typ"),
  "graph",
)
#let layout-reference = _show-reference(
  read("../src/layout.typ"),
  "Reference",
  print-name: "layout",
  function-aliases: (sequence: "layout-sequence"),
)
#let drawing-reference = _show-reference(
  read("../src/draw.typ"),
  "Reference",
  print-name: "draw",
)
#let subgraph-reference = _show-reference(
  read("../src/subgraph.typ"),
  "subgraph",
)
#let overlays-reference = _show-reference(
  read("../src/overlays.typ"),
  "overlays",
)
#let legend-reference = _show-reference(
  read("../src/legend.typ"),
  "legend",
)

#let manual = [
  = User guide

  #linnest-guide

  == Building and querying graphs
  #graph-objects
  #graph-concepts
  #graph-query-concepts

  == Laying out graphs
  #placement-concepts
  #layout-concepts

  == Drawing graphs
  #drawing-concepts
  #domain-style-concepts

  == Subgraphs and cuts
  #subgraph-concepts

  == Overlays and legends
  #overlays-concepts
  #legend-concepts

  = Generated Reference

  Tidy generates the reference from Linnest's documentation comments.
  Each entry includes examples, a function signature, and parameter
  descriptions.

  In abbreviated examples, `g` denotes the illustrated graph. Captions
  beneath paired drawings identify the parameter values used for each
  rendering.

  #graph-reference
  #layout-reference
  #drawing-reference
  #subgraph-reference
  #overlays-reference
  #legend-reference
]

// Standalone PDF. Importers such as the website take only the bindings above:
// everything from here on styles and lays out this file when compiled itself.
#import "hero.typ" as art
#let repository = "https://github.com/alphal00p/gammaloop"
#let online-docs = "https://alphal00p.github.io/gammaloop/products/linnet/latest/"
// `typst_packages.py validate` compares the title's version with `typst.toml`.
#set document(title: "Linnest Manual " + package-version, author: "GammaLoop contributors")
#set page(
  paper: "a4",
  margin: (x: 20mm, top: 19mm, bottom: 18mm),
  header: context if counter(page).get().first() > 1 {
    set text(size: 8pt, fill: muted)
    grid(columns: (1fr, auto), [Linnest], [Version #package-version])
    line(length: 100%, stroke: 0.35pt + rule-color)
  },
  footer: context if counter(page).get().first() > 1 {
    align(center, text(size: 8pt, fill: muted, counter(page).display("1")))
  },
)
#set text(font: "Libertinus Serif", size: 10.5pt)
#set par(justify: true, leading: 0.65em)
#set table(
  inset: 6pt,
  stroke: 0.4pt + rule-color,
  fill: (_, y) => if y == 0 { pale-accent },
)
#show table: set par(justify: false)
#show link: set text(fill: accent)
#show figure.caption: set text(fill: muted, size: 9.5pt)
#show raw: set text(font: "DejaVu Sans Mono")
#show selector.or(raw.where(block: true, lang: "typ"), raw.where(block: true, lang: "dot")): set block(
  width: 100%,
  fill: rgb("#f3f6fa"),
  inset: 8pt,
  radius: 3pt,
)

// Two parts hold chapters: 1, 2, ... in the guide and A, B, ... in the reference.
#set heading(numbering: (part, ..levels) => if levels.pos().len() > 0 {
  numbering(if part == 1 { "1.1" } else { "A.1" }, ..levels)
})
#show heading: set text(font: art.title-font, fill: accent)
#show heading.where(level: 1): it => {
  pagebreak(weak: true)
  block(
    width: 100%,
    inset: (x: 14pt, y: 18pt),
    radius: 3pt,
    fill: pale-accent,
    stroke: (left: 2.2pt + accent),
    below: 1.6em,
    text(size: 1.5em, it.body),
  )
}
#show heading.where(level: 2): set text(size: 1.15em)
#show heading.where(level: 2): set block(above: 1.8em, below: 0.9em)
// Tidy sets every function, "Parameters" line and parameter as a heading: number
// the functions only, and keep the parameters out of the PDF bookmarks.
#show selector.or(
  heading.where(level: 4),
  heading.where(level: 5),
): set heading(numbering: none, outlined: false, bookmarked: false)

#{
  set par(justify: false)
  set text(size: 12pt, fill: art.ink)
  let rule = line(length: 100%, stroke: .6pt + art.rule)
  grid(
    columns: (1fr, auto), align: horizon,
    text(font: art.mono, weight: "bold", size: 9pt, tracking: 1pt, fill: art.slate)[USER MANUAL],
    text(font: art.mono, size: 9pt, fill: art.slate)[Version #package-version],
  )
  v(4pt)
  rule
  v(1fr)
  stack(
    dir: ttb, spacing: 16pt,
    art.wordmark(art.light, 72pt),
    text(font: art.title-font, size: 22pt, fill: art.slate, art.subtitle),
  )
  v(1fr)
  art.cloud(cover: true)
  v(1fr)
  text(size: 13.5pt)[
    Linnest renders half-edge graphs from DOT or Typst with CeTZ.
    The guide covers graph construction, layout, styling, cuts, overlays,
    and legends.
  ]
  v(1fr)
  rule
  v(8pt)
  [
    #link(online-docs + "guides/linnest/")[Online guide]
    #h(1fr)
    #link(online-docs + "reference/typst/")[API reference]
    #h(1fr)
    #link(repository)[Repository]
    #h(1fr)
    #link(repository + "/blob/main/crates/linnest/typst/LICENSE")[License]
  ]
}

#pagebreak()
#text(font: art.title-font, size: 22pt, weight: "bold", fill: accent)[Contents]
#v(5mm)
#{
  show outline.entry.where(level: 1): set text(weight: "bold", fill: accent)
  show outline.entry.where(level: 1): set block(above: 1.4em)
  // The reference lists its modules; their functions appear in each section.
  outline(
    title: none,
    indent: auto,
    target: selector.or(
      heading.where(level: 1),
      heading.where(level: 2),
      selector(heading.where(level: 3)).before(
        heading.where(level: 1, body: [Generated Reference]),
      ),
    ),
  )
}

#manual
