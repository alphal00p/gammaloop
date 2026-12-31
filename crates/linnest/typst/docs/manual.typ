#import "@preview/tidy:0.4.3"
#import "example-scope.typ" as _prelude
#import _prelude: build, draw, edge, layout, legend, node, sink, source

#let package-version = toml("../typst.toml").package.version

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
  code
  context if target() == "html" { _output(output) } else {
    block(
      width: 100%,
      inset: 8pt,
      radius: 3pt,
      stroke: 0.5pt + luma(215),
      above: 4pt,
      below: 1.4em,
      align(center, output),
    )
  }
}


#let linnest-guide = [
  == Linnet

  The `linnet` crate wrapped by this package is built around a half-edge graph data structure.
  This means that instead of a graph being represented as a set of nodes and edges, it is represented as a set of half-edges $H$, and a set of vertices $V$.
  The graph structure is then encoded through two maps.
  The first map, $partial : H --> V$ maps each half-edge to its corresponding vertex.
  The preimage of any vertex $v$ is the set of half-edges that map to it, called the crown of $v$.
  The second map, $iota : H --> H$, is an involution that _glues_ half-edges together to form edges.
  If a half-edge is glued to itself, we call that an external half-edge. This means that linnet graphs are strictly more capable than normal edge and vertex graphs.

  #figure(
    _output(draw(
      layout(
        build({
          node(<v>, label: [$v$])
          node(<w>, label: [$w$])
          edge(source(<v>), <e>, sink(<w>), label: [$h_1 h_2$])
          edge(source(<v>), <h3>, label: [$h_3$])
          edge(source(<v>), <h4>, label: [$h_4$])
        }),
        g-center: 0.005,
        length-scale: 0.3,
      ),
      edge-label: edge => edge.label,
    )),
    caption: [The crown of $v$ holds three half-edges: $h_1$ is glued to $h_2$
      at $w$, while $h_3$ and $h_4$ are external.],
  )

  Native half-edges also make subgraphs more granular because they can be encoded
  as sets of half-edges. This directly supports vertex-induced subgraphs: the
  union of the crowns of a set of vertices.


  == Linnest

  Linnest is the Typst and WebAssembly interface to Linnet. It provides layout
  algorithms, DOT parsing, and selected graph algorithms without a separate
  runtime process.

  Graphs can be constructed in two ways. `parse` reads one or more DOT digraphs
  and returns an array of graph objects:

  #example(```typ
  #let g = parse("digraph { a -> b; b -> c; c -> a; c -> d }").first()
  #draw(layout(g))
  ```)

  `build` assembles nodes and edges with a Fletcher-inspired syntax. An edge
  with one endpoint is a single external half-edge:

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

  In either case, `type(g)` is `dictionary`: graph values wrap an archived Linnet
  graph together with native Typst data. Rust owns topology, layout state,
  statement metadata, and internal opaque payload bytes. User data captured from
  Typst stays in Typst and is merged back into query records.

  The main use case is to place nodes and edges on a canvas with the `layout`
  function and render the result with `draw`. Domain-specific styles are ordinary
  Typst data and callbacks composed with `graph.style` and `draw`; Linnest does
  not reserve a domain or export a physics module.

  === Quick reference

  Linnest exports six modules or function groups:

  #table(
    columns: (auto, 1fr, 1fr),
    table.header([*Module*], [*Use it to*], [*Start with*]),
    [`graph`],
    [Build, parse, inspect, cut, and join graphs.],
    [`build`, `parse`, `node`, `edge`, `map`, `style`, `cut`],
    [`layout`],
    [Place nodes, edges, and labels in a separate pass.],
    [`layout(g, layout-algo: ..)`, `layouts.options`],
    [`draw`],
    [Render a laid-out graph with CeTZ, placing labels and momentum arrows clear
      of each other.],
    [`draw(g, edge-label: ..)`, `edge-style`, `draw-after`],
    [`subgraph`],
    [Select, annotate, and inspect half-edges.],
    [`select`, `compass`, `with-data`, `complement`],
    [`overlays`],
    [Add cut curves, seam rays, half-edge ticks, punctures, counterterms, and
      annulus embeddings.],
    [`cut-through`, `cut-edge-style`, `draw-annulus`],
    [`legend`],
    [Build diagram keys from the figure's own styles.],
    [`key`, `swatch`, `edge-swatch`],
  )

  `layout-algo` selects how `layout` places the graph:

  #table(
    columns: (auto, 1fr, 1fr),
    table.header([*Algorithm*], [*Choose it for*], [*How it works*]),
    [`"force"` (default)],
    [General graphs, pins, and partial layouts.],
    [Deterministic spring and repulsion forces.],
    [`"impred"`],
    [Diagrams with external legs and few crossings.],
    [Planarization, then relaxation that preserves the crossings.],
    [`"anneal"`],
    [Small graphs that `"force"` leaves crossed.],
    [Basin hopping between relaxed force layouts.],
    [`"stochastic-fire"`],
    [Untangling within one force run.],
    [Forces with thermal kicks that cool away.],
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

  Import Linnest from Typst Universe. It needs Typst 0.15.0 or newer, and Typst
  fetches the Kurvst package that Linnest draws with:

  #raw(
    "#import \"@preview/cetz:0.5.1\" as cetz\n"
      + "#import \"@preview/linnest:" + package-version + "\": *\n"
      + "#import graph: *\n"
      + "#let options = layouts.options",
    lang: "typ",
    block: true,
  )

  The first wildcard exposes the modules and top-level functions. It replaces
  Typst's own `layout` and `curve`, so import selected names in a document that
  needs those functions. The second exposes every graph constructor and query, such
  as `build`, `parse`, `info`, and `edges`, by its bare name. The other two lines
  serve some of the examples: `options` is the layout option builder
  `layouts.options`, and `cetz` draws custom overlays.

  Every example in this guide and in the Typst API reference runs after an
  equivalent prelude, so the examples show only the code that matters. In a
  GammaLoop checkout, with the repository root as the Typst project root
  (`typst compile --root .`), the same prelude reads as follows. The website's live
  cells and this manual import it from
  `crates/linnest/typst/docs/example-scope.typ`:

  ```typ
  #import "@preview/cetz:0.5.1" as cetz
  #import "/crates/linnest/typst/src/lib.typ": curve, draw, edge-halves, graph, layout, layout-sequence, layouts, legend, overlays, subgraph, to-cetz-edge-halves
  #import graph: *
  #let options = layouts.options
  ```

  A Clinnet run writes its bundled Linnest and Kurvst trees below
  `build/templates/`; from a custom template in that directory, import Linnest from
  `"crates/linnest/typst/src/lib.typ"`. Keep both package directories and their
  `.wasm` files together when copying them elsewhere.

  === Minimal Build Example

  This example builds one edge whose half-edges attach at compass points, lays
  the graph out, selects the east-facing half-edge as a subgraph, and draws it
  with colors read from the edge statements. The query below the drawing lists
  the edges that the selection touches:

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

  === Graph Objects

  Graph values combine archived Linnet topology with native Typst data. The
  #context if target() == "html" {
    link("reference/typst/graph/#graph-object-api")[focused graph reference]
  } else {
    link(<graph-object-api>)[focused graph reference]
  }
  documents their constructors, transforms, queries, and update operations.
]

#let graph-objects = [
  // The website links this section by its heading id. Only paged output
  // carries a label, because a documentation bundle holds both outputs.
  #context if target() != "html" [#metadata(none) <graph-object-api>]
  === Graph object API

  Graph objects are Typst dictionaries wrapping archived Rust graph bytes plus
  native Typst data arrays for graph, node, edge, source, and sink data. The Rust
  graph may also carry an internal opaque payload, but that payload is used only
  by the Typst wrapper and is not exposed in public records. Build or parse graph
  objects with `graph`, transform graph objects with `layout`, and pass objects
  back to `graph` or `subgraph` for inspection. Subgraphs are also dictionaries:
  they combine an archived half-edge selection with a topology signature and
  Typst-only annotations, rather than exposing raw bytes as public inputs.

  - `graph.parse(input)` parses one or more DOT digraphs and returns an array of
    graph objects. Its `eval-graph-fields`, `eval-node-fields`,
    `eval-edge-fields`, `eval-source-fields`, and `eval-sink-fields` arguments
    are convenience arguments for `graph.eval-fields`.
  - `graph.build(..)` constructs one graph object from a stream of node and edge
    items.
  - `graph.map(graph, ..)` maps graph, node, edge, source, and sink records to
    new native data or structural patches without changing topology. `node` and
    `edge` accept a callback or a dictionary keyed by current record names.
    Each dictionary value is a patch, a callback receiving the full record, or
    `none`. Edge patches may set `spring-length` directly; it is validated and
    stored as the layout statement. Unlisted records remain unchanged; unknown
    names are errors.
  - `graph.cut(graph, left: left, right: right, boundary: patch)` opens a
    weighted directed cut into a new graph, preserving Typst data and recording
    origins. `graph.boundaries(view)` queries its current boundary endpoints.
  - `graph.node-data(graph, <name>)` and `graph.edge-data(graph, <name>)` return
    one named node or edge data.
  - `graph.update-node-data(graph, <name>, data)` and
    `graph.update-edge-data(graph, <name>, data)` update one named node or edge
    data. Direct replacements and callbacks run in Typst with `(data, record)`.
  - `graph.eval-fields(graph, ..)` evaluates selected record fields into data
    entries. It works on parsed and built graph objects.
  - `node(..)` returns a node item.
  - `source(..)` and `sink(..)` return half-edge endpoints.
  - `edge(..)` returns an edge item built from source/sink endpoints and an
    optional edge name.
  - `layout(graph, ..)` runs layout as an explicit
    second step. Its settings are named parameters so calls stay descriptive and
    Tidy can document each field.
  - `draw(graph, ..)` draws a laid-out graph object with CeTZ.
  - `dot(graph)` returns a DOT string for inspection or export.
]

#let graph-concepts = [
  === Graph Specs

  The Typst construction API is half-edge first: create node items, create source
  and sink half-edge endpoints, then pass edge items to `graph.build`.
  `graph.build` accepts both comma-separated items and ordinary Typst code
  blocks. Typst labels such as `<a>`, `<h1>`, and `<e1>` are API names; node and
  edge names are emitted back from `nodes(g)` and `edges(g)` as Typst labels.
  They are resolved before the wire format is sent to the Rust plugin. Numeric `id`
  arguments choose graph indexes or ordering: on nodes, `id` fixes the resulting
  node index and must be unique and in bounds. On nodes, edges, sources, and
  sinks, extra named arguments are captured as opaque Typst data fields:
  `edge(source(<a>, style: (stroke: red + 0.7pt)), sink(<b>), kind: "link")`
  stores `(style: ..)` in the source data and `(kind: "link")` in the edge
  data. These user data values are not sent through the Rust plugin boundary.
  Typst sends an internal opaque payload with correlation data, asks Rust to
  resolve the graph indexes, then stores user data in arrays at those resolved
  graph, node, edge, and half-edge ids. `graph.info`, `graph.nodes`, and
  `graph.edges` merge those native values into the returned records. A captured
  `label` data field on nodes
  and edges is display content used by the default drawing style; use
  `statements: (label: "...")` when a flat metadata label string is needed.
  Statements are flat metadata used by DOT; they cannot nest. Values are scalar
  strings/numbers/booleans. Use data fields for structured Typst data or
  content.

  `graph.build` and `graph.parse` also accept `default-node-data`,
  `default-edge-data`, `default-source-data`, and `default-sink-data`.
  These defaults are merged into the corresponding data; captured data
  fields on nodes, edges, sources, and sinks override the defaults. Drawing
  callbacks decide how those fields affect the result. For example, endpoint
  styles can read `data.style` from the source and sink half-edge records:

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

  When parsing DOT, the same native data arrays can be filled from selected
  string fields. Rust parses DOT into topology and statement metadata; Typst
  applies defaults and evaluates selected fields afterward. The selected fields
  are evaluated with the record's merged `fields` dictionary in scope. Since node
  names are labels, use `#str(name)` when a name should become visible text:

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

  The same transform can run after construction. This is useful for global edge
  statements that should apply to every edge while still seeing local edge
  fields:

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

  Named nodes and edges can be updated after construction without scanning in the
  caller. The update replaces the native data, or it can be a callback receiving
  `(data, record)`:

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

  `source(..)` and `sink(..)` accept a node reference plus optional `name`, `id`,
  `statement`, and `compass`. `name` is a Typst label name for the half-edge;
  `id` is numeric. One half-edge creates an external edge; the side is
  determined by the constructor, so there is no public `flow` argument:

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

  `graph.edge(..., spring-length: 1.5)` multiplies that edge's existing preferred
  spring length by `1.5` in every force solver. The factor must be positive,
  finite, and dimensionless; it applies to each node-to-control-point spring,
  including the existing doubled rest length for dangling edges. The argument
  defaults to `none`, preserving local or default `spring-length` statements;
  a missing statement means `1`. An explicit argument overrides those statements.
  This is not a guaranteed rendered length, a rendering option, or a change to
  global layout `spring.length`; tree/dot/stable-layered layout is unaffected.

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

  `graph.build` does not interpolate statement strings on the Rust side. Use
  `graph.eval-fields` or `graph.map` when a default statement should turn into
  Typst content or structured data. The evaluation scope includes the
  record's merged fields, so default edge statements can still refer to local edge
  fields:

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
]

#let placement-concepts = [
  === Placements

  `graph.pos` creates a first-class placement. The default `mode: "pin"` turns a
  coordinate into a fixed layout constraint and, for x/y, a drawable position.
  Use `mode: "start"` when the coordinate should only seed the layout, or use
  `graph.pin(value)` / `graph.start(value)` to choose a mode for one axis:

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

  Auxiliary `z` is force-layout depth in the same numeric layout units as x/y,
  not a Typst length or a rendered coordinate. Both `graph.build` and `graph.map`
  accept `graph.pos(z: graph.pin(2))` for a hard raw-depth pin and
  `graph.pos(z: graph.start(2))` for a movable initial depth. A bare
  `graph.pos(z: 2)` follows `mode`, defaulting to `"pin"`:

  #example(```typ
  #let g = parse("digraph { a -> b; b -> c; c -> d; d -> a; a -> c }").first()
  #let lifted = graph.map(g,
    node: node => (pos: graph.pos(z: graph.start(if node.name in (<a>, <b>) { 2 } else { -2 }))),
    edge: edge => (pos: graph.pos(z: graph.start(-1))),
  )
  #draw(layout(lifted, layout-algo: "force"))
  ```)

  A z-only placement leaves XY coordinates, constraints, and partial-position
  flags alone, including automatic edge midpoint seeds. Omitting z preserves
  existing depth metadata during unrelated XY patches. `ref`, `dx`, and `dy`
  affect XY only; z groups, relative depth references, `dz`, and non-finite z
  values are not supported.

  Node and edge `statements` expose `"pos-z"` as finite numeric text and
  `"pos-z-mode"` as `"pin"` or `"start"`. These describe the supplied raw pin
  or seed; output `pos` remains a two-coordinate x/y record. The force solver
  multiplies raw depth by a global scale that flattens to zero: a hard raw pin
  remains fixed even when its effective depth is zero. Other layout backends do
  not use z. Auxiliary depth does not change draw order or provide an over/under
  rendering layer.

  `graph.group` links one XY coordinate across several nodes or edge control
  points. A `side` of "+" keeps the coordinate positive, and "-" keeps it negative.
  Use `start` to seed the shared coordinate without fixing it. Matching node and
  edge groups are one degree of freedom during force and annealing layouts, so
  repulsion and springs act on their combined force rather than being reconciled
  afterward. If several members supply starts for one group, their mean initializes
  the shared coordinate.
  GammaLoop external-edge columns use this to keep incoming and outgoing external
  legs on opposite sides while pairing rows by a shared `y` group:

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

  Raw DOT input uses the same placement model through the `pos` attribute. The
  standard Graphviz subset is preserved: `pos="x,y"` is a starting coordinate and
  `pos="x,y!"` is pinned. Linnest extends the value with explicit id references
  and axis entries. In axis entries, `!` belongs to that axis: numeric entries
  without `!` are starting coordinates, numeric entries with `!` are fixed
  constraints, and grouped entries must use `!` because groups are constraints.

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

  The DOT grammar is intentionally id-based: `ref(node:0)` uses a node `id` and
  `ref(edge:0)` uses an edge `id`. Bare names and implicit edge order are not
  placement references. The `@` syntax denotes grouped coordinate constraints;
  `@+name` and `@-name` keep the grouped coordinate on the positive or negative
  side respectively.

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

  Draw styling is Typst-native. Pass dictionaries or callbacks to `draw`; edge
  callbacks receive the merged `scope`, edge statements, source/sink half-edge
  records, and the edge index:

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

  Edge labels are drawn with CeTZ content at the layout label position. Use
  `edge-label-style: (anchor: "south")`, or an edge-data callback returning a
  style dictionary, to choose which point of the label is anchored there.

  Add post-draw overlays with `draw-after: (g, bounds) => { ... }`.
  To make cuts, seam rays, punctures, and counterterms participate in
  collision-free label and momentum-arrow placement, pass the same callback
  (or obstacle dictionary) to `label-avoid:` as well — see the `overlays`
  section below. The `draw-after` callback receives
  the positioned graph and its rendered bounds before overlays and canvas
  padding. The numeric `left`, `right`, `top`, `bottom`, `width`, and `height`
  fields use graph units; `top` is the greatest y coordinate. Bounds include
  drawn shapes, curves, and label boxes, following CeTZ's convention of excluding
  extra stroke thickness. An empty drawing supplies zeros for every field.
  Overlay elements share `unit` and can enlarge the final canvas without
  affecting graph layout. `draw-after` also accepts an array of CeTZ elements
  or `none`.

  Automatic label and momentum-arrow placement uses pattern-aware clearance
  (default offset `0.48 + amplitude` for coiled/wavy propagators). Two edge
  style fields refine it: `label-arrow-avoid-edges` (default `false`) checks
  arrow shafts against neighboring edge strokes, and `label-gap-tiers` (default
  `()`) lists extra normal-offset tiers to search before accepting an overlap.
  `draw` leaves both off; the physics edge style enables them for its momentum
  arrows.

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

  Marks can follow graph orientation as a first-class draw option. Put the same
  mark layer on both halves and set `mark-orientation: "edge"`; default-oriented
  edges mark the source half, reversed edges mark the sink half with the marker
  flipped, and undirected edges suppress the mark.
  Use `mark-position: "center"` or a numeric ratio from `0` to `1`, then
  `mark-shift` for a signed arc-length adjustment along the derived path. This
  positioning is independent of whether the layer is straight or patterned.
  `"center-if-dangling"` centers a dangling mark but keeps an orientation-selected
  paired mark at the source/sink split point. Heads span a chord between two
  points on the full carrier, not a tangent. Triangle and straight heads place
  their geometric tip and the center of their back on the curve; other marks
  use their declared tip/base anchors. Centered heads straddle the requested
  arc position, so the chord midpoint can lie off the curve. Near endpoints the
  sampling interval moves inward, and short carriers compress the head to fit.
  Longitudinal fitting preserves the head's width and stroke thickness.
  Interior marks overlay the unshortened curve. With shortening enabled, filled
  end heads meet the shaft at the inward contact; straight open heads keep the
  shaft running to their tip.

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
]

#let domain-style-concepts = [
  === Domain Styles And Templates

  Linnest's drawing layer is domain-neutral. A caller can map arbitrary node,
  edge, and half-edge data to reusable `draw` callbacks without changing topology
  or adding a domain-specific core option. The following map uses an
  application-defined `kind` field; the names and styles have no meaning to
  Linnest itself:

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
  )
  ```)

  The Feynman example style in `examples/map-style.typ` is not part of the download
  from Typst Universe. To use it, copy
  `crates/linnest/typst/examples/map-style.typ` from the GammaLoop repository beside
  your document and import `"map-style.typ"`; the examples below run in the
  package's `docs/` directory and import `"../examples/map-style.typ"` instead.

  The style is configured before layout. `graph-style` is a function returning
  options for `graph.style`; `draw-style` remains a dictionary of drawing
  callbacks and defaults. Edges carry a `particle` name and `momentum` content as
  ordinary edge data:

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

  Call `feynman.graph-style()` for the default appearance; replace the former
  dictionary spread `..feynman.graph-style` with `..feynman.graph-style()`.
  Its named options are:

  - `unit: 1.35`: graph coordinate unit; a number multiplies the current `1em`,
    or supply an absolute length such as `10pt`.
  - `line-width: 0.5pt`: ordinary particle stroke thickness.
  - `node-radius: 0.08`: visible node radius in graph units.
  - `node-line-width: auto`: node outline, defaulting to `line-width`.
  - `massive-line-width: auto`: scalar/ghost stroke, defaulting to
    `2 * line-width`.
  - `fermion-arrow-line-width: auto`: fermion arrowhead outline, defaulting to
    `0.4 * line-width`.
  - `momentum-line-width: auto`: momentum shaft and arrowhead thickness, both
    defaulting to `0.8 * line-width`.

  Width overrides are Typst lengths, independent of the graph unit and node
  radius. With all defaults, the node and ordinary edge strokes are `0.5pt`,
  scalar/ghost strokes `1pt`, fermion arrowheads `0.2pt`, and momentum strokes
  `0.4pt`. The constructor stores resolved `node-style`, `fermion`, `particles`,
  `momentum-stroke`, and `momentum-mark` presets in `scope.feynman`.
  `graph.style` uses this scope for measurement, and `draw` inherits it after
  layout; no repeated draw-time configuration is needed. Separate styles do not
  share configuration. Direct calls to the exported `feynman.node-style` and
  `feynman.edge-style` without scope still use the original defaults.

  Particle aliases remain `a`/`photon`, `g`/`gluon`, and `scalar`/`ghG`;
  other particle names use the fermion preset. Hidden nodes always have radius
  zero and no fill or stroke. Per-edge momentum fields, including sparse
  `mom(...)` patches described below, retain priority over inherited edge data
  and keep their arrow/label placement independent of these width options.

  Momentum visibility belongs to edge data: set `show-momentum: false` on an
  `edge(...)` or in a `graph.map` edge patch to omit its momentum arrow and label
  while retaining the propagator and fermion arrow. It defaults to `true`.
  Set `default-edge-data: (show-momentum: false)` on `graph.build` to hide all
  momenta, then opt individual edges back in with `show-momentum: true`.

  Ordinary dangling-edge labels without a stored `label-pos` clear their
  external endpoint by `external-label-gap` (default `0.25` canvas units).
  Linnest measures the text box, including its anchor, padding and rotation,
  and moves it along the rendered carrier's outward endpoint tangent until
  the nearest projection clears that endpoint. This applies to direct `draw`,
  Python graphs, Feynman diagrams and process schematics. Existing explicit
  or layout-produced label positions and path-attached labels retain their
  placement. Set `draw(..., external-label-gap: 0.65)` in Typst to change the
  clearance. The value must be non-negative; zero removes the extra gap while
  still placing the text box outside the endpoint. The native SVG renderer
  behind Python graph, diagram, and schematic displays always uses the default
  clearance and rejects this option.

  Momentum arrows and labels are placed together by the shared label annealing
  step. The arrow offset and relative arc shift remain fixed; the optimizer
  chooses a position along the full edge and may switch an automatic side.
  It can move neighbouring annotations together to escape crowded placements.
  The complete arrow stays within the carrier. The shared physics renderer
  uses `momentum-arrow-offset: 0.35`, `momentum-arrow-length: 1.4`, and
  `momentum-arrow-ratio: 0.5`: the requested length is capped at half the offset
  carrier's arc length. Set the ratio to `none` for an absolute length without
  this fractional cap. Sparse `momentum(...)` patches configure the arrow and
  nested label options independently:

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

  Use `label: (slide: false)` to pin the arrow and text at their requested
  positions, or `side: "left"` / `"right"` to keep the annotation on that side
  while still allowing arc movement. An explicit label anchor also pins it.
  Collision padding and the debugging boxes use the same settings as ordinary
  edge labels.

  Cut fragments inherit the flag like other edge data. Use `..feynman.draw-style`
  unchanged; `edge-style` no longer takes a `show-momentum` argument.
  Only drawing layers are suppressed: physical momentum data is retained, and
  hidden layout labels still participate, so the switch does not change solved
  graph geometry.

  An edge can sparsely patch the `edge-style` passed to `draw` with
  `style: (...)`, compute the patch with a callback, use `auto` to delegate, or
  use `none` to hide its paint while
  retaining topology. Local style callbacks receive the complete post-layout
  drawing record. Custom templates can package the same policy behind their
  mandatory `render(config)` export; the selected application owns the meaning
  and schema of any extra options.

  Set `edge-offset` on `draw`, or `offset` in a `source-style`/`sink-style`
  dictionary, to draw a fitted parallel path. Style callbacks may also return an
  array of dictionaries; the layers are drawn in order on the same graph edge, so
  parallel strokes do not require duplicate graph edges.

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

  The parallel path is applied to the base edge geometry before patterns and other
  decorations; node outsets then trim the shifted path, so shifted paths still
  start and end outside fitted node circles. Add `edge-length` or `length` to
  center-trim the shifted path to a fixed arc length, and add `edge-ratio` or
  `ratio` to cap it by a fraction of the full offset path length. `edge-resolve-length`
  / `resolve-length` decides how to combine both limits: `"min"`/`"shorter"` (default), `"max"`/`"longer"`,
  `"length"`/`"fixed"`, `"ratio"`/`"relative"`, `"none"`/`"full"`, or a function
  receiving `(offset-path-length, length, ratio)`.
  Lengths and shortening distances are measured after offsetting, since a curved
  parallel path need not have the same length as its centerline.
  For a finite layer, `shift` is an arc-length displacement along the complete
  offset path: positive values move toward the path end and values that would
  cross an endpoint are clamped. A layer can attach `label` content to its own
  path. `label-shift` (default `0`) moves the label's reference point by signed
  arc length from that derived path's midpoint, clamped to its endpoints:
  `clamp(path-length / 2 + label-shift, 0, path-length)`. Positive values move
  toward the path end, without moving or trimming the layer itself.
  `label-side` chooses `"left"` or `"right"` relative to the local path direction
  at the shifted point; `auto` follows the side selected by ordinary edge-label
  layout.
  With `label-style.anchor` omitted or set to `auto` (also `"auto"`), the label
  is centered and moved outward along the normal until its measured CeTZ box
  clears the finite attachment path by `label-gap`. This includes text bounds,
  wrapping, padding and rotation. Momentum text clears its finite arrow and
  also stays off its finite parent edge; when that edge binds, the arrow gap
  can be larger. Imaginary extensions beyond path endpoints do not repel text.
  An explicit anchor, including `"center"`, instead sits at the shifted reference
  point plus `label-gap` along the chosen normal, without any box-clearance
  correction. Negative gaps are clamped to zero in both modes.
  Other `label-style` fields are forwarded to CeTZ content drawing.
  Clearance uses an adaptive approximation of the actual curves. Explicit
  anchors intentionally bypass this correction and may overlap the path.
  In `examples/map-style.typ`, `momentum-label-anchor` selects this behavior:
  omit it or use `auto` for box clearance, or choose e.g. `"east"` for direct
  anchor placement. `momentum-label-gap` supplies the gap in graph units.
  The momentum annotation uses the full offset carrier for candidate placement.
  `momentum-label-shift` defaults to the requested `momentum-arrow-shift`;
  independent values set the preferred relative arc separation. Automatic
  placement adds the same displacement to the arrow and label, preserving that
  separation. Its allowed range keeps the entire arrow inside the carrier, so
  changing the arrow length can change the pair's available positions.
  `momentum-label-slide: false` pins the requested placement instead.
  Collision checks use separate text boxes and rendered arrow shafts and heads.
  Fixed offset arrows are obstacles too. Ordinary edges contribute only where
  their painted paths intersect the measured text box, with no surrounding
  repulsion band. This intersection test excludes `label-collision-padding`;
  node boxes, neighbouring labels and self-loop bends retain their clearances.
  Stroke width uses a conservative envelope around the text box; dash gaps are
  treated continuously, so placement does not depend on the phase of a dash.

  Import `momentum as mom` from `examples/map-style.typ` for compact, sparse
  options. `mom(side: "right", length: .7, shift: -.4,
  label: (gap: .2, shift: -.75, anchor: "south-west"))` expands to the existing
  `momentum-arrow-*` and `momentum-label-*` fields. Arrow options are `side`,
  `offset`, `length`, `ratio`, and `shift`; label options are `gap`, `shift`, and `anchor`.
  Only supplied options are emitted, so `mom(label: (gap: .2))` preserves an
  inherited arrow offset or label shift. Combine the result with other edge
  patches using dictionary addition, or spread it into `edge(..)`.

  The attached label replaces the ordinary painted edge
  label, while that ordinary label may still supply the pre-layout size used by
  label layout and side selection; attached labels do not add a second collision
  constraint.
  When compatible source and sink layers request a centered mark, Linnest emits
  that mark once on the complete derived layer. The mark therefore follows
  `shift` instead of being centered separately on either half-edge.
  Set `offset-side: "label"` on an offset layer to choose the sign of `offset`
  so the layer is drawn on the same side of the curve as the edge label.

  Pattern layers are generated over each continuous path before colour boundaries
  or gaps divide the painted stroke. Internal curve segments, source/sink colours,
  and crossing gaps do not restart the phase, shorten the endpoint taper, or
  change the fitted coil. Split positions follow distances on the underlying
  carrier, including when the decorated coil doubles back.

  `pattern-natural-endpoints` defaults to `false`. For built-in coil strings
  (`"coil"`, `"helix"`, or `"spring"`) on complete continuous paths with both
  endpoints anchored, `true` constructs a fitted `kurvst.coil` dictionary in
  Typst from the path length and layer's pattern settings, then applies it once
  through ordinary `kurvst.pattern`. Its half-integer coil periods retain full
  amplitude, inward endpoint phases, and exact endpoints, without taper, stubs,
  or connectors. This overrides `pattern-phase`, bypasses `pattern-fit` integer
  fitting, and ignores `pattern-endpoint-slope` (`endpoint-ramp: false`).

  Only automatic construction requires a built-in coil string. A fitted
  dictionary can be passed directly as `pattern` without this flag, with matching
  `pattern-*` settings; see the Kurvst manual's Path Patterns section for fitting
  and one-pass application. On curved carriers, fitted coils use local
  tangent/normal offsets, not evaluation at a corrected arc distance.

  The gluon preset in `examples/map-style.typ` enables this option. Set
  `pattern-natural-endpoints: false` to restore its earlier 75%-wavelength
  endpoint taper (capped at half the path length), with a squared longitudinal
  envelope and no straight end sections. Without automatic fitting, `pattern-fit: true`
  adjusts `pattern-wavelength` to the nearest whole number of periods on a
  complete edge; `pattern-phase` is in radians, with `calc.pi / 2` giving coils
  matching endpoint phases. Set `pattern-endpoint-slope: 1` on a layer to
  allow an angled endpoint instead of a tangential one; the default is `0` and
  the valid range is `0` to `3`. This controls the taper envelope, not an angle,
  so the final direction also depends on phase, amplitude, and wavelength.
  Endpoints remain attached.

  Source and sink styles with the same carrier and pattern geometry share this
  complete decoration even when their paints differ. Different patterns or
  carrier offsets define independent decorations on the two halves.
  For a shared pattern with `offset-side: "label"`, the full carrier selects the
  offset side once; both halves and their marks use that same signed offset.

  Paired edges are Kurvst paths split at their edge layout point. Set
  `edge-split-gap` on `draw` to open a centered arc-length gap there, or set
  `split-gap` on an individual source/sink style layer to override the global
  value for only that layer. Wave and coil phases continue across the hidden
  span. `edge-halves` and `to-cetz-edge-halves` accept the same `split-gap`
  control and report the effective gap if either half is too short. This cuts at
  `edge.pos`; it does not detect arbitrary crossings.

  For a known centerline crossing, put `crossing-under: 5` (using the target's
  integer edge id) or `crossing-under: <bridge>` (using its Typst edge name), and
  optionally `crossing-gap` (default `0.55`) on the style layer that should be
  interrupted. Targets are resolved independently of edge order.
  Kurvst locates proper intersections on the carrier and removes the corresponding
  intervals from the finished decoration. This works for dangling layers and for
  paired layers whose source and sink share carrier and pattern geometry;
  their paints may differ. Both paired half styles must name the same target
  and gap. A cut layer's mark is placed once on the original uncut carrier, while
  only its painted path is split; this keeps the mark present without duplicating
  it on every fragment.
  A cut layer cannot participate in a subgraph underlay. Self, unknown, and invisible references are reported as
  errors. A valid edge pair with no proper interior intersection, including one
  that only shares an endpoint, is left unchanged.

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

  For dangling edges, `edge-dangling-tangent: "horizontal"` or `"vertical"`
  constrains the tangent at the free edge position while retaining the edge's
  `bend`; the per-layer override is `dangling-tangent`. `auto` keeps the ordinary
  bent route, and `anchor-control-distance` controls the constrained handle
  length. `bend` affects dangling edges only. A paired edge instead follows its
  source node, `edge.pos`, and sink node, with `edge-omega` controlling its Hobby
  curve.

  For anchored paired edges, `anchor-control-distance` sets the control-handle
  distance in graph units, not the endpoint position. Each edge can specify
  `source-style: (anchor-control-distance: 4)` and
  `sink-style: (anchor-control-distance: 1.5)` to tune the two ends independently.
  Set `source-anchor` and `sink-anchor` in its `edge-style` to choose the tangent
  directions. A shared `edge-style: (anchor-control-distance: 2)` supplies both
  ends unless an endpoint style overrides it; `auto` is computed independently
  for each end. An override no longer supplies the opposite endpoint's distance.

  The global `edge-split-gap` below opens the wavy edge and the bent external
  leg, while the straight edge's own `split-gap: 0` layer override keeps it
  whole; the leg leaves its free end horizontally:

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

  Data defaults are also the global styling hook for all sources, sinks,
  nodes, and edges. More specific data can be added with captured named arguments
  on node, edge, source, and sink items, or by running
  `graph.map`/`graph.eval-fields` after construction. This keeps evaluated Typst
  values in the native data channel instead of adding renderer-specific eval
  fields to the Rust topology spec:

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

  `graph.build` also accepts comma-separated items, and graph-level
  `statements` travel with the graph into its DOT export:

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

#let graph-query-concepts = [
  === Graph Queries

  `graph.info(g)` returns graph metadata. `nodes(g)` returns node records,
  and `edges(g)` returns edge records. Node and edge record `name` values are
  Typst labels when present. Pass `subgraph: sg` to filter nodes
  or edges by a compatible subgraph object. Nodes must be incident to a selected
  half-edge; an edge is included if either half is selected, but its record keeps
  both available endpoints. These queries do not extract or open topology.

  After `graph.cut`, node, edge, and half-edge records carry `origin` relative
  to the immediate input graph. Boundary nodes and dangling cut edges also carry
  `boundary`. Use `graph.boundaries(view)` for a uniform endpoint query, including
  current positions after placement or layout. Auxiliary nodes remain visible in
  `graph.nodes(view)`; filter with `node.boundary == none` to exclude them.

  `graph.join(left, right, key: "statement")` joins dangling half edges with
  opposite flows. The supported keys are `"statement"`, `"compass"`,
  `"port-label"`, and `"id"`; unmatched half edges remain in partial joins.
  Matching identities must be unique within each input. Node and edge labels
  that occur in both inputs are rejected. Graph, node, edge, and endpoint data
  is preserved: right-only dictionary fields are retained and conflicting
  fields use the left value. The left graph supplies the name and layout
  configuration. Use `graph.join-edges` when the matching key is an edge-level
  statement rather than half-edge metadata.

  `graph.cycles(g)` returns subgraph objects for a cycle basis.
  `graph.forests(g)` returns subgraph objects for spanning forests. Both return
  arrays of the same topology-bound dictionaries accepted by `subgraph`, graph
  queries, `layout`, and `draw`, not arrays of raw selection bytes.
]

#let layout-concepts = [
  === Default diagram layout

  The shared renderer used by Python graph rendering, Feynman diagrams and
  `just draw` defaults to `"impred"`. Direct Typst can request the same pipeline:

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

  This runs EC-constrained planarization, then constrained ImPrEd relaxation.
  Both stages execute inside the bundled `linnest.wasm` plugin. No Python
  process or external layout service is needed. The seed keeps incoming and
  outgoing exterior groups consecutive; individually optimal edge insertions
  introduce necessary crossings. Their sequence is a heuristic for the complete
  graph's crossing number. All-incoming and all-outgoing diagrams use radial
  placement. A box whose incoming legs sit on opposite corners cannot keep
  both incoming legs together without one crossing:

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

  Relaxation preserves the carrier's crossing configuration while respecting
  native pins and coordinate groups. Topology-normalized outward pull can
  lengthen external legs, and long external segments may gain route points.
  Parallel internal edges receive attraction divided by their multiplicity
  raised to `impred-parallel-balance`; its default `1` enlarges self-energy
  bundles relative to bridge edges. `0` disables that correction.

  The final drawing uses Hobby through each complete physical route, then the
  usual particle styling and joint momentum-arrow/label placement. Graph springs
  and graph annealing are not additional default passes. Hobby smoothing and
  decorative coils do not themselves carry the polyline crossing certificate.

  By default ImPrEd relaxes no labels itself, so in every `label-layout` its
  internal particle labels follow their carriers: the shared label annealing
  step slides each along its edge and chooses a side. Their clearance is at
  least the edge's `label-gap` (default `0.15`) and clears a coil or wave band,
  `0.06` plus its amplitude. The `label-layout` relaxation models apply only
  to the force solvers. With `impred-labels: true`, ImPrEd also lays out each
  measured internal label as a point tethered beside its carrier, so the
  drawing makes room for it, and the annotation search then prefers that side.

  `impred-steps` sets the nominal cooling budget. The first 20% uses fine
  integration steps; afterward `impred-step-scale` permits a larger stride,
  scaling both the force displacement and movement cap. Strides stop at the
  original 25-tick geometry/refinement checkpoints and 100-tick progress
  checkpoints. Every movement still passes the native constraint certificate.
  The native report's `iterations` counts actual solves; progress callbacks use
  nominal ticks. `impred-step-scale: 1` retains the reference schedule, while
  the default `2` reduces work with small numerical layout differences.

  Distance-based forces cannot turn a drawing, and the weak outward pull turns
  it only slowly; a long schedule mostly waits for that rotation. With mixed
  incoming and outgoing legs, `impred-level` therefore rotates the whole drawing
  about its vertex centroid to the exact external-pull optimum at every
  refinement checkpoint, so the legs settle horizontally and the default budget
  is `500` steps. A rotation is halved until directed coordinates and crossing
  witnesses remain valid. Pinned or aligned coordinates define the frame and
  skip levelling; `impred-level: false` restores the unrotated schedule.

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
    [`impred-contract-chord-ratio`], [`1.25`], [External contraction threshold; must be below the split threshold.],
    [`impred-edge-clearance`], [`0.4`], [Node-to-edge clearance scale.],
    [`impred-node-edge-strength`], [`4`], [Node-to-edge force multiplier.],
    [`impred-edge-repulsion`], [`1`], [Edge-point repulsion multiplier: bubble width and angular spread around vertices.],
    [`impred-steps`], [`500`], [Nominal cooling budget.],
    [`impred-step-scale`], [`2`], [Positive maximum integration stride; `1` uses the reference schedule.],
    [`impred-level`], [`true`], [Rotate mixed-flow drawings to the external-pull optimum at checkpoints.],
  )

  The same names work through CLI input overrides:

  ```sh
  just draw --input impred-parallel-balance=1 --input impred-pull=0.45 --input impred-step-scale=1
  ```

  Explicit `"force"`, `"anneal"`, `"stochastic-fire"`, `"tree"`, `"dot"`, and `"stable-layered"`
  layouts remain available. The low-level `layout(g)` function retains its
  force default; the shared drawing renderer selects ImPrEd explicitly.
  ImPrEd currently lays out the complete graph. For a partial layout pass using
  `layout(..., subgraph: ...)`, select one of the existing algorithms below.
  Drawing or highlighting a subgraph still uses the complete graph layout.

  === Unified layout knobs

  A few dimensionless multipliers apply across algorithms, so a drawing can be
  tuned without learning each solver's internal coefficients. `1` keeps the
  active solver's baseline and `auto` leaves it untouched:

  #table(
    columns: (auto, 1fr),
    table.header([Knob], [Effect]),
    [`algorithm`], [Same selector as `layout-algo` and `solver.algorithm`.],
    [`spacing`], [Overall edge spacing; `1.3` adds 30% room. All iterative and layered algorithms.],
    [`external-length`], [Preferred length of external legs, without tightening the core.],
    [`attraction`], [Edge attraction or spring stiffness.],
    [`spread`], [Vertex-vertex repulsion.],
    [`pull`], [Outward pull on external legs.],
    [`edge-clearance`], [Vertex-edge clearance.],
    [`edge-repulsion`], [Edge-edge repulsion: the width of parallel bubbles and the angular spread around vertices.],
    [`label-room`], [Reserve layout room for measured labels.],
    [`iterations`], [Iteration budget: `impred-steps` on ImPrEd, `steps` on the force solvers.],
  )

  Apart from `spacing`, `label-room`, and `algorithm`, they act on `"impred"`,
  `"force"`, `"anneal"`, and `"stochastic-fire"`. Here three parallel edges
  open up with `edge-repulsion`, the whole drawing grows with `spacing`, and
  `external-length` lengthens only the legs:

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

  === Spring and annealing layout model

  The `"force"`, `"anneal"`, and `"stochastic-fire"` algorithms start from a traversal-tree placement, then optimize the positions of
  graph nodes and edge control points. The initial tree spacing is

  $ L = lambda sqrt((W H) / max(n, 1)) $,

  with horizontal spacing $tau_x L$ and vertical spacing $tau_y L$. Here
  $lambda$ is `length-scale`, $W$ is `viewport-w`, $H$ is `viewport-h`, $tau_x$
  is `tree-dx`, and $tau_y$ is `tree-dy`. These fields set the geometry scale for
  both layout modes. Isolated subgraph layout uses the number of selected incident
  nodes for $n$; other layouts use the full graph node count.

  For deterministic, non-iterative placement, use `layout-algo: "tree"` or
  `layout-algo: "dot"`. `"tree"` places a traversal forest by levels. `"dot"`
  uses a directed layered placement for acyclic inputs, falling back to tree
  placement when the selected edges contain a cycle. `"stable-layered"`
  is a layered placement that keeps the input order within each rank:

  #example(```typ
  #let g = parse("digraph { a -> b; a -> c; b -> d; c -> d; c -> e; e -> d }").first()
  #grid(
    columns: 3,
    gutter: 2em,
    align: bottom,
    ..("tree", "dot", "stable-layered").map(algo => [
      #draw(layout(g, layout-algo: algo), node-label: node => str(node.name))
      #raw(algo)
    ]),
  )
  ```)

  Both `"tree"` and `"dot"` also work on a subgraph:

  #example(```typ
  #let g = parse("digraph partial { a -> b; b -> c; c -> d; d -> a }").at(0)
  #let tree = graph.forests(g).at(0)
  #let g = layout(g, layout-algo: "tree", subgraph: tree)
  #draw(g)
  ```)

  Only nodes touched by the selected subgraph are placed. Edge control points are
  then resolved from the current node positions, so edges outside the selected
  subgraph are drawn as straight lines unless their own position constraints say
  otherwise.

  `layout-algo: "force"`, `"anneal"`, and `"stochastic-fire"` also accept `subgraph`.
  The default `solver.subgraph-mode: "fixed-boundary"` keeps nodes and edge
  control points outside the selection fixed while retaining their spring,
  repulsion, centroid, and crossing interactions. Set
  `solver: (subgraph-mode: "isolated")` to omit unselected half edges, nodes,
  control points, and labels from those interactions. Selected halves of otherwise paired edges become dangling
  boundaries of the isolated solver domain. Complement coordinates and labels
  remain unchanged, and an empty selection is a no-op. An isolated selection
  cannot split a grouped coordinate; expand the selection or remove that group.

  Set `layout-nodes: "fixed"` to keep every node at its current `pos` for this
  layout pass and move only edge control points. With `subgraph`, only edges in
  the selected subgraph are moved; all other edge control points keep their
  current positions. The fixed-node policy is temporary; the returned graph stores
  the resulting coordinates as `pos`, but it does not turn them into persistent
  `pin` constraints. This is useful after one node-placement pass when a later pass
  should route or relax selected edges without disturbing the node layout. Here
  the long edge passes straight through `b`; a fixed-node pass over just that edge
  routes it around the node and leaves everything else in place:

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

  Related controls can be supplied as shallow semantic records. These records
  only name graph-layout concepts; they do not select a drawing domain or style:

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

  `layouts.options` performs a sparse update: the second spring record above
  changes `length` without losing the inherited `strength`. Grouped fields
  override their corresponding flat arguments. Flat arguments remain useful for
  numerical experiments and controls that do not have a semantic grouping.

  An edge may carry any number of intermediate route points, independently of
  other edges. Set `route-points` on `graph.source(...)` or `graph.sink(...)`,
  or on a half-edge through `graph.map`. Each list runs from its incident node
  toward the edge's central layout point, excluding those two endpoints.
  In Python, use `half_edge.drawing.route_points = [(x, y), ...]`.
  Coordinates use the same layout units as node and edge positions.

  Force and annealing layouts retain these points as movable coordinates.
  Springs measure the complete half-route length; adding collinear points does
  not change the spring's preferred length or stiffness. The edge's repulsion
  charge is shared equally between its central point and active route points,
  so extra bends do not multiply its total charge. This retains the existing
  local edge--edge, edge--vertex and vertex--vertex interactions. Fixed edge
  axes freeze the corresponding bend coordinates; unselected half-routes stay
  fixed. Grouped placement constraints still refer to the central edge point.
  The annealing solvers always evaluate the full energy, route points included.

  A full layout records its solved geometry. Subsequent force or annealing
  passes start from those node positions, central edge points and half-routes;
  they do not restart the traversal-tree initializer. The representation is
  shared by layered layouts, manual geometry and solver refinement. Route
  point counts may differ between edges, but stay fixed during each solver run.

  Rendering fits a Hobby curve through the resulting points. Empty route lists
  retain the usual single-point layout and curve construction. An explicitly
  requested force pass may refine an ImPrEd result, but does not retain the
  ImPrEd carrier's crossing certificate. A native
  `ForceLayoutStream` can start from a routed `TypstGraph`; its frames include
  complete source-to-sink `paths`, as well as node and central edge positions.

  `spring-length-scale` (also `spring.rest-length-scale`) multiplies preferred
  incidence spring lengths independently of repulsive strengths. It must be
  positive and finite, defaults to `1`, and combines multiplicatively with each
  edge's `spring-length`. This changes the graph's geometry rather than zooming
  its rendering. In contrast, `length-scale` (also `spring.length`) sets the
  common length scale $L$, which also determines charges and numerical scales.
  Use the drawing `unit` to resize a finished diagram without changing layout.

  The shared spring/charge model uses the following coefficients:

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

  The unified `edge-repulsion` multiplier (default `1`) scales `gamma-ee` on
  `"force"`, `"anneal"`, and `"stochastic-fire"`, and `impred-edge-repulsion`
  on `"impred"`. It changes only how strongly edges repel one another, which
  widens bubbles of parallel edges and spreads incident edges and legs around a
  vertex, independently of `spread` (vertex-vertex) and `edge-clearance`
  (vertex-edge). `0` disables edge-edge repulsion.

  `external-pull` (also `constraints.external-pull`) sets a base force
  $F_0 = k L a$, where $a$ is this parameter. When both momentum directions
  occur, incoming endpoints pull left and outgoing endpoints pull right. There
  is no finite target position: a longer chain of interactions can stretch
  farther. If every external momentum is incoming, or every one is outgoing,
  the force instead points radially away from the node centroid. This display
  rule uses momentum flow, independently of particle or fermion-arrow
  orientation.

  Connected components containing both directions normalize their pull by the
  load carried through their springs. A unit total pull on each side is divided
  equally among that side's external legs. A linear spring-network solve then
  estimates the internal loads, accounting for parallel routes and cancellation
  where incoming and outgoing legs share a node. The reciprocal of the largest
  load, including the dangling springs, gives a width $W$. Each endpoint uses
  the baseline multiplier $W / N_("side")$, where $N_("side")$ counts the
  component's external legs with that endpoint's direction. Components with
  only one external direction keep $w_e = 1$.

  Endpoints constrained to move together in X can attach at different places
  along the internal network. Their common external line must clear the
  furthest attachment, rather than the average attachment. Let $u_v$ be the
  unit-load spring-network displacement at an attachment node, and let $s$
  be $-1$ for incoming legs and $+1$ for outgoing legs. Within each movable
  X group, connected component, and direction, the multiplier is
  $w_e = W / N_("side") + c W "mean"_i ("max"_j(s u_j) - s u_i)$.
  The mean counts external legs, including repeated attachments at a node.
  Independent endpoints and groups whose attachments have the same displacement
  retain the baseline. Fixed X coordinates receive no group correction.
  This uses connectivity and coordinate constraints, without measuring the
  current drawing or adding a target position. The correction can exceed one,
  and opposite sides need not receive equal total pull.

  `external-pull-attachment` (also `constraints.external-pull-attachment`)
  controls $c$, the strength of this distributed-attachment correction. Its
  default is `1`. Set it to `0` to retain only bottleneck balancing, or above
  `1` to increase pull where a shared external line spans distinct network
  displacements. It accepts finite non-negative values. Unlike increasing the
  balancing exponent, increasing this setting never decreases the corrected
  multiplier, even when it is below one. Terminal groups, independent endpoints,
  fixed X coordinates and one-direction radial pull receive no extra force.

  A series chain with one external leg at each end keeps its original pull
  regardless of its length. Parallel routes share the internal load, while
  dangling springs still limit the normalization. For example, two incoming
  and two outgoing legs separated by one internal bridge each receive $F_0 / 2$;
  three parallel internal edges with one external leg on each side keep $F_0$
  on those legs. Distributed attachments sharing an external line can need
  more pull than these terminal attachments. This linear estimate does not
  guarantee equal strain or outward endpoints in the nonlinear layout with
  repulsion, curvature, and pins.

  `external-pull-balance` (also `constraints.external-pull-balance`) controls
  the strength of the topology adjustment. Its default is `1`, retaining the
  balancing above. Set it to `0` for uniform pull per external endpoint,
  a value between `0` and `1` for weaker balancing, or a value above `1` for
  stronger balancing. It accepts finite non-negative values; combinations
  whose effective force overflows are rejected. For example,
  `2` gives the bridge example above one quarter of the base force per leg;
  the Higgs sunset with one leg on each side keeps its base force.
  This setting does not change one-direction radial pull or a series chain
  with one external leg at each end. Values above `1` decrease multipliers
  below one further and increase multipliers above one further. The reaction
  on the nodes prevents translational drift.

  Writing this balance as $b$, the endpoint force is
  $F_e = F_0 w_e^b$. Using an exponent keeps the pull non-negative.
  Its contribution to energy is
  $-sum_e F_e s_e (x_e - overline(x))$ in the mixed case, where $s_e$ is $-1$
  for incoming and $+1$ for outgoing; in the radial case it is
  $-sum_e F_e d(e, overline(v))$. The weights depend on active topology and
  coordinate groups, so moving points or changing per-edge rest lengths does
  not change them.
  The opposite reaction is shared over the nodes; pins are respected by every
  force solver. The generic `external-pull` default is zero (disabled).
  The shared physics template uses `external-pull: 1` and
  `spring-length-scale: 0.75`.

  The force solvers `"force"`, `"anneal"`, and `"stochastic-fire"` minimize one energy:

  $ E = &sum_(i < j) 1/2 c_("vv") / (d(v_i, v_j) + epsilon)
  + sum_(i, e) c_("ev") / (d(v_i, e) + epsilon)
  + sum_((v, e) " incident") 1/2 k (ell_e - d(v, e))^2 \
  &+ sum_("local edge pairs") 1/2 c_("ee") / (d(e_i, e_j) + epsilon)
  + sum_("dangling pairs") 1/2 c_("dangling") / (d(e_i, e_j) + epsilon) \
  &+ sum_("dangling" e) c_("dangling-centroid") / (d(e, overline(v)) + epsilon)
  + sum_(i) 1/2 c_("center") d(v_i, 0)^2
  + E_("pull") + p_("cross") N_("cross"). $

  Here $overline(v)$ is the mean node position. The centroid term pushes every
  dangling endpoint away from that mean; its equal-and-opposite reaction is
  shared over the nodes so it introduces no net force. $p_("cross")$ is
  `crossing-penalty` and $N_("cross")$ is the number of detected edge crossings.
  $E_("pull")$ is the constant external-pull contribution defined above.
  The quadratic center term pulls nodes toward the origin at every radius.

  `layout-algo: "anneal"` (alias `"basin-hopping"`) hops between relaxed basins
  of this energy. Each of its `steps` hops perturbs the layout, mostly by
  exchanging or reflecting the ends of a crossing pair of edges or by reordering
  a constrained line, otherwise by kicking vertices up to `step` natural lengths
  away. A short planar force run relaxes the candidate, and a Metropolis test at
  temperature `temp` keeps it. The temperature cools by `cool` once per epoch,
  with the `epochs` spread over the hops, and the best basin seen is the result.
  `layout-algo: "stochastic-fire"` runs the force integration below with thermal
  kicks at temperature `temp`, a Metropolis test that rejects steps creating
  crossings, and crossing-escape moves; all three cool away with `cool`, so the
  run ends as a plain force descent. Both price a crossing at `crossing-penalty`
  and measure `temp` in units of $L^2$, so a temperature near the penalty lets
  crossings come and go. `crossing-penalty` also contributes to the discrete
  reordering steps of every force solver, described below.

  A triangular prism is planar, yet a plain force descent can settle into a
  crossed basin. Basin hopping and stochastic FIRE price that crossing and
  leave it:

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

  In `layout-algo: "force"`, linnest applies the direct forces corresponding to
  the same vertex-vertex, edge-vertex, incidence spring, local edge-edge,
  dangling-edge, dangling-centroid, constant external-pull, and center terms.
  `step` is the integration step, `delta` clamps per-step movement, and `steps`
  and `epochs` set the iteration budget. `cool` shrinks the step after each epoch. `early-tol` can stop the
  run when movement is small only after effective depth reaches zero and
  repulsion reaches its final strength; small movement or a cooled-to-zero step
  cannot skip either schedule.

  During planar relaxation, force layout can exchange the free coordinates of
  adjacent points on the same constrained line. This allows a crossed ordering
  to change without forcing repelling points through one another. Nodes and
  edge control points use the same rule: their common coordinate must be fixed
  or grouped, and the coordinate being exchanged must be free. Fully pinned
  points, groups on the exchanged axis, and inactive points cannot be swapped.
  A swap is accepted only when it lowers the current planar layout energy,
  including `crossing-penalty`. The solver tries these moves at epoch boundaries
  and before stopping, then continues the same force run. There is no continuous
  crossing force, and nonplanar graphs may retain crossings.

  The force-only `initial-repulsion` and `repulsion-growth` controls produce a
  single compact-to-relaxed run, without restarting or cycling. Both are finite
  fractions in `0..=1` and can also be set in the `solver` record. For normalized
  progress `u` across the `repulsion-growth` fraction of the iteration budget,
  the multiplier is `initial-repulsion + (1 - initial-repulsion) * u^2 * (3 - 2*u)`.
  It grows to exactly one, and the remaining iterations settle with the final
  forces. It scales vertex-vertex, edge-vertex, local edge-edge, dangling-pair,
  and dangling-centroid repulsion; springs, constant pull, and center gravity
  retain their requested strengths. Cooling independently reduces the step size.

  Generic defaults are `initial-repulsion: 1` and `repulsion-growth: 0.7`; setting
  the initial fraction to one or the growth fraction to zero starts at full
  strength. The physics template starts at `0.15` and reaches full repulsion
  after `0.7` of the budget. A growth fraction of one still evaluates the last
  iteration with full repulsion. These controls do not affect the anneal and
  stochastic-fire modes.
  The one-way change from attraction-dominated organization to stronger
  repulsion is inspired by
  #link("https://arxiv.org/abs/1509.05265")[Toosi and Nikolov's Sync-and-Burst]
  (2015); this solver retains its own force laws, integration, and cooling,
  rather than implementing their complete algorithm.

  The `depth-scale` (default `1.0`) and `flattening-end` (default `0.5`) of
  `"force"` and `"stochastic-fire"` control auxiliary depth. `depth-scale` must be finite and non-negative;
  `flattening-end` must be finite and in `0..=1`. They can be supplied as flat
  arguments or in `solver: (depth-scale: 1.0, flattening-end: 0.5)`; grouped
  values override flat ones. The old depth-spring controls are not aliases.

  Effective depth is `scale * raw-z`. The integrator starts with auxiliary raw
  depths to break overlaps and smoothly reduces `scale` from `depth-scale` to
  zero over the initial `flattening-end` fraction of the total `steps` × `epochs`
  iteration budget. For normalized progress `u` from 0 to 1 over that interval,
  the smoothstep scale is `depth-scale * (1 - u)^2 * (1 + 2 * u)`. The remaining
  iterations relax projected overlaps with effective depth exactly zero, so
  repulsion cannot be satisfied by invisible separation. `flattening-end: 0`
  or `depth-scale: 0` starts in 2D; `flattening-end: 1` still evaluates the final
  iteration on the exact plane. The extra dimension lets a cube's faces pass
  through one another before the drawing becomes planar:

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

  There is a single original iteration budget and cooling schedule: flattening
  neither adds a second phase nor restarts `step`. Unpinned raw depths stay
  bounded by the initial spread and supplied depth magnitudes; hard raw-depth
  pins remain fixed even after their effective depth has flattened to zero.
  XY pins, shared coordinates, and fixed subgraph boundaries apply throughout;
  label layout runs only after this single graph pass. Output positions remain
  2D, and auxiliary z does not alter draw order. Flattening is exact, while force
  convergence remains limited by the iteration budget and movement tolerance.

  `directional-force` is applied by every force solver as an extra bias derived
  from pin/port direction constraints.

  After every force solver, labels are relaxed separately. If $L_l$ is the
  label target distance and $q_l$ is the label repulsion strength, then
  $L_l = alpha_l L$ and $q_l = beta_l L^2$. The Typst names are
  `internal-label-length-scale` for $alpha_l$ on paired edges,
  `external-label-length-scale` on dangling edges, and `label-charge` for $beta_l$.
  The semantic `labels` dictionary exposes these as `internal-distance` and
  `external-distance`; changing either leaves the other target distance unchanged.
  `label-spring` is the spring constant pulling each label toward its target.
  `label-layout: "normal"` uses a perpendicular offset target. With
  `label-layout: "dangling-tangent"`, paired edges still use that perpendicular
  target, but dangling half-edge labels are offset along the edge direction away
  from the attached node. With `label-layout: "fixed-length"`, relaxation keeps
  the label at distance $L_l$ from the edge point and only rotates it under
  repulsive forces. `label-steps`, `label-step`, `label-early-tol`, and
  `label-max-delta-scale` control the label relaxation iteration.

  `graph.style` measures node and label sizes before layout; those sizes enter
  repulsion during label relaxation. For labels with measured width and height,
  a subsequent box-collision pass starts from the relaxed positions. It keeps
  each position when its box clears node boxes and previously placed label
  boxes, otherwise searching nearby candidates. This correction may change the
  distance from the edge point, including in `"fixed-length"` mode.

  Repulsion considers edge layout points, and box correction considers nodes
  and labels; neither guarantees clearance from complete edge curves or drawing
  layers such as momentum arrows. `draw` may move attached path labels again to
  keep them clear of those layers.
]

#let subgraph-concepts = [
  === Subgraphs

  A subgraph is a dictionary containing half-edge membership, a topology
  signature, subgraph-wide `data`, and per-half-edge `hedge-data`. Annotations
  remain Typst values: content and callbacks are not serialized through Wasm.
  Independent selections can annotate the same hedge without changing its graph
  data or each other.

  - `subgraph.select(g, nodes: (), edges: (), source: (), sink: (), hedges: ())`
    selects the union of the supplied references. Node and edge references are
    Typst labels or numeric IDs, supplied in arrays. `nodes` selects incident
    hedges, `edges` selects both available halves, and `source` / `sink` selects
    the named edges' structural halves, independently of drawing orientation.
    `hedges` selects exact numeric hedge IDs. Unknown references and missing
    requested halves are errors; an isolated node contributes no hedges.
  - `subgraph.label(g, label)` constructs a subgraph from a base62 label.
  - `subgraph.bits(g, bits)` constructs a subgraph from a boolean hedge array.
  - `subgraph.compass(g, compass)` selects half edges with a DOT compass point.
  - `subgraph.hedges(sg)`, `subgraph.contains(sg, hedge)`, and
    `subgraph.contains-edge(sg, edge)` inspect membership. The last checks whether
    either half of an edge record is selected.
  - `subgraph.complement(g, sg)` selects all other hedges. It preserves
    subgraph-wide data, but the newly selected hedges have no annotations.

  `subgraph.with-data(g, sg, data: value, hedge: updater)` returns an annotated
  selection. `data: auto` preserves subgraph-wide data and `hedge: none` preserves
  hedge annotations. A non-function `hedge` value replaces every selected
  hedge's annotation. A callback receives its original endpoint record plus
  `edge`, `edge-name`, and `flow`; `data` holds the existing selection annotation
  and `graph-data` holds the graph's half-edge data. Its return value replaces
  the annotation, even when it is `none`. To store a callback as an annotation,
  return it from the updater rather than passing it as the updater itself.
  `subgraph.hedge-data(sg, h)` reads one selected hedge's annotation.

  Graph-aware consumers check a signature of IDs, names, and source/sink
  incidence, not graph identity or placement. Selections survive layout and
  drawing/data changes, but incompatible topology or names are rejected.
  Re-select on a cut view rather than reusing its master's selections.

  *Breaking change:* raw subgraph bytes are no longer accepted by public APIs.
  Use the constructors above, or the wrapped results of `graph.cycles` and
  `graph.forests`, and pass the whole object, not its internal `bytes` field.
  `subgraph.to-label(sg)` exports membership only: rebuilding with
  `subgraph.label(g, label)` binds it to that graph but does not restore annotations
  or the old topology signature. Keep the object to preserve Typst sidecar data;
  a base62 label is not a complete serialization of an annotated selection.

  Passing `subgraph: sg` to `draw` highlights half-edges, while `layout` restricts
  placement or optimization. Neither opens edges; use `graph.cut` for that.

  === Directed Cut Views

  `graph.cut(g, left: left, right: right, boundary: patch)` opens *one weighted
  directed cut* and leaves `g` unchanged. The two selections are its drawing
  sides, not separate cuts or a partition of the vertices. They must be disjoint
  and contain exactly opposite halves of every selected paired edge in `g`.
  Already dangling edges cannot be selected for opening.

  Think of the drawing boundaries as L and R, with a positive seam passage from
  R to L. Selecting an edge's source on R and sink on L follows that positive
  direction; swapping them reverses it. This is independent of superficial
  drawing orientation, including reversed fermion arrows. Side names do not
  place endpoints automatically: `boundary` supplies the view's geometry.

  An annotation `(winding: n)` on either selected half requests a positive integer
  number of same-direction passages; it defaults to one. If both halves specify
  winding, they must agree. Each selected edge becomes a source stub, a sink
  stub, and `n - 1` middle segments. Thus winding two produces three segments
  without separate named seams or a caller-supplied ordering of cut objects.
  Winding is not a net count of cancelling back-and-forth crossings.

  This small example stores content on
  the original edge and endpoints, annotates the cut sides, and opens one edge
  with winding two. The boundary callback places both ordinary free endpoints
  and the generated middle endpoints using the same record interface:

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

  Fragments are named `<link.0>` through `<link.n>` in underlying source-to-sink
  order, irrespective of L/R or drawing arrows. Unnamed edges use the native
  prefix `__linnest_cut_edge_ID`; generated name collisions are errors. Prefer
  explicit edge names when patching a view. Node, edge, and hedge `origin` refer
  to the immediate input graph, including on repeated cuts. Edge origins contain
  the input `edge` ID and `name`, plus `segment` and `winding`; uncut edges have
  `segment: none` and `winding: 0`. Node and hedge origins are input IDs; newly
  generated nodes have `origin: none`.

  Physical graph, node, edge, and half-edge Typst data are remapped, including
  content and callbacks. Middle source hedges inherit the original sink hedge's
  data, and middle sink hedges inherit the original source's data, following the
  boundary side they continue. The cut resets fragment geometry for re-layout,
  rather than copying an old midpoint pin to new endpoints. Apply view-specific
  bends, placement, labels, and `crossing-under` targets with `graph.map`; a
  reference to a split edge needs the appropriate fragment name.

  The `boundary` callback runs only on newly created endpoints, receiving a node
  or dangling-edge record and returning ordinary `graph.map`-style placement/data
  patches. Its `record.boundary` has
  output `edge` and optional `node` IDs, the original side's `hedge`, `side`
  (`"left"` or `"right"`), zero-based `crossing` along underlying flow, `data`
  from that hedge's annotation, `cut-data` from that side's subgraph-wide data,
  and the fragment's `origin` at creation. For example, the code above preserves
  each endpoint caption in `boundary.data.caption`.

  On subsequent cuts, `boundary.origin` and `boundary.hedge` still refer to the
  input to the cut that created the endpoint; `side`, `crossing`, `data`, and
  `cut-data` are retained. Only `boundary.edge` and `boundary.node` remap to
  current anchors. Inherited boundaries retain their placements and annotations
  without invoking the callback again.

  `graph.boundaries(view)` returns these descriptors plus current `pos`, not
  coordinates cached at cut time. A dangling endpoint uses its edge position
  and has `node: none`; a middle endpoint uses its auxiliary node position.
  Query after layout, or inside `draw-after`, to group solved endpoints into
  background boxes with existing CeTZ primitives. Auxiliary boundary nodes are
  automatically zero-sized and unpainted, including their labels and custom
  node-drawing callbacks; they remain addressable anchors for incident edges.
]

#let overlays-concepts = [
  === Declarative Overlays and Annulus Embeddings

  The `overlays` module provides visual-alphabet overlays backed by shared Rust
  geometry kernels (`linnest.wasm` in Typst and `linnest::svg` in native
  Rust/Python). Pass overlay callbacks to `draw-after:` to paint them, and pass
  the same callback (or a `(boxes: (...), elements: (...))` dictionary) to
  `label-avoid:` so cut curves, seam rays, flags, and punctures participate as
  collision strokes and obstacle boxes *before* label and momentum-arrow
  optimization runs.

  - `overlays.cut-edge-style(base, cut-edges, gap: 0.40, dashed-gap: auto, open-gap: 0.0, endpoint: "none")`
    wraps a base style into `source-style` and `sink-style` callbacks, spread
    into `draw(..)`, so cut propagators render with a clean negative-space
    split (butt caps on solid strokes; round caps preserved and gap
    auto-widened to `0.78` on dashed/dotted strokes). Dangling initial-state
    legs run flush into open strip seams (`open-gap: 0.0`) and automatically
    split symmetrically across glued annulus seams. Set `endpoint:` to
    `"hairline"`, `"bar"`, `"slash"`, `"diamond"`, `"diamond-solid"`, `"bead"`,
    or a custom mark dictionary to add explicit end caps.
  - `overlays.half-edge-style(base, endpoint: "hairline")` marks standalone
    free half-edges that do not meet a cut ray with a subtle perpendicular
    hairline tick.
  - `overlays.cut-through(sg, edges, root: "bottom", color: ..., flag: true)`
    threads a dashed final-state cut curve through the ordered cut propagators
    with an oriented puncture (`⊗` / `⊙`) and pennant flag.
  - `overlays.seam-cuts(sg, bounds, color: ..., flags: true)` draws blue
    initial-state seam rays along the left/right boundaries of an opened
    cross-section strip.
  - `overlays.to-annulus(g, canonical: true, conformal: true, external-stretch: 2.0)`
    and `overlays.draw-annulus(g, ...)` map a periodic flat-strip cross-section
    onto a circular annulus with the initial-state seam glued at the bottom
    (`-90deg`), inward `⊗` central puncture, automatic vertical orientation, and
    proportional external-leg stretching. Use `overlays.annulus-cut(info, edges)`
    or `draw-annulus(..., cuts: ...)` for radial final-state cuts emanating
    from the central puncture.
  - `overlays.puncture(at, orientation: "in" | "out")` and
    `overlays.counterterm(at, scheme: "ms-bar" | "on-shell" | "unspecified")`
    add standalone oriented punctures and UV counterterm bold saltires.

  ==== Final-state cuts

  A final-state cut through a bubble splits both cut propagators with negative
  space and threads one dashed curve through them, rooted at an oriented
  puncture. Passing the same callback to `label-avoid` keeps the edge labels
  clear of the cut:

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

  ==== Periodic strips and annulus embeddings

  `graph.cut-edges` opens a forward-scattering diagram along its initial-state
  lines. The result is a periodic strip whose left and right boundaries are
  the same seam: `overlays.seam-cuts` marks both copies, while
  `overlays.draw-annulus` glues them into one rooted seam ray, with the
  final-state cut radiating from the central puncture:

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

  ==== Punctures and counterterms

  Punctures and counterterm insertions are drawn in physical units, so they
  keep their size at any `unit`. Place them on a bare CeTZ canvas, or inside
  `draw-after` at solved node positions:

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
]

#let legend-concepts = [
  === Data-Driven Legends

  The `legend` module builds compact, publication-ready diagram keys directly
  from swatch descriptors (`legend.key`, `legend.swatch`, `legend.edge-swatch`,
  and `legend.under-crossing-swatch`). Edge swatches are drawn by `draw` with
  the same style callbacks as the figure, so a key cannot drift from the
  diagram it explains. `legend.key` shares its width between the sections;
  give it a width when its container has none:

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

  Swatches are inline boxes aligned to the text baseline, so they also work
  in running text: a #_inline-output(legend.edge-swatch(edge-style: _ => (
    stroke: rgb("#3d2645") + 1.1pt,
    pattern: "wave",
    pattern-amplitude: 0.14,
    pattern-wavelength: 0.55,
  ))) line is a photon.
]

#let _show-example-source(code, ..args) = {
  let displayed-code = code
    .text
    .split("\n")
    .filter(line => not line.starts-with(">>>"))
    .map(line => line.trim("<<<", at: start))
    .join("\n")
  block(raw(displayed-code, lang: "typ", block: true))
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
  let _ = style.insert("show-example", _show-example-source)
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
  // Examples are printed, not evaluated, so descriptions need no other binding.
  // Tidy hashes its scope and style on every call: modules in them slow it down.
  let docs = tidy.parse-module(
    source,
    name: if target() == "paged" and print-name != none { print-name } else { name },
    scope: (api-link: _prelude.api-link),
  )
  for (index, function-doc) in docs.functions.enumerate() {
    if function-doc.name in function-aliases {
      function-doc.name = function-aliases.at(function-doc.name)
      docs.functions.at(index) = function-doc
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
  print-name: "Layout functions",
  function-aliases: (sequence: "layout-sequence"),
)
#let drawing-reference = _show-reference(
  read("../src/draw.typ"),
  "Reference",
  print-name: "Drawing functions",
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

  The entries below come from the documentation comments in Linnest's sources, one
  section per module. Each function starts with its description and examples,
  followed by its signature and parameters.

  #graph-reference
  #layout-reference
  #drawing-reference
  #subgraph-reference
  #overlays-reference
  #legend-reference
]

// Standalone PDF. Importers such as the website take only the bindings above:
// everything from here on styles and lays out this file when compiled itself.
#let repository = "https://github.com/alphal00p/gammaloop"
#let online-docs = "https://alphal00p.github.io/gammaloop/products/linnet/latest/"
#let accent = rgb("#2e4f7e")
#let pale-accent = rgb("#eef3fa")
#let rule-color = rgb("#cdd8e6")
#let muted = rgb("#5b6472")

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
#show raw: set text(font: "DejaVu Sans Mono")
#show raw.where(block: true): set block(
  width: 100%,
  fill: luma(250),
  inset: 8pt,
  radius: 3pt,
)

// Two parts hold chapters: 1, 2, ... in the guide and A, B, ... in the reference.
#set heading(numbering: (part, ..levels) => if levels.pos().len() > 0 {
  numbering(if part == 1 { "1.1" } else { "A.1" }, ..levels)
})
#show heading: set text(fill: accent)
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

#align(center)[
  #v(25mm)
  #text(size: 35pt, weight: "bold", fill: accent)[Linnest]
  #v(5mm)
  #text(size: 16pt, fill: muted)[Graph layout and diagrams inside Typst]
  #v(13mm)
  #text(size: 11pt)[User manual · version #package-version]
  #v(14mm)
  #block(width: 76%, inset: 14pt, radius: 5pt, fill: pale-accent)[
    Build half-edge graphs or parse DOT, lay them out automatically, and draw them
    with CeTZ, complete with cuts, overlays, and legends.
  ]
  #v(25mm)
  #link(repository)[Repository] ·
  #link(repository + "/blob/main/crates/linnest/typst/LICENSE")[License] ·
  #link(online-docs + "guides/linnest/")[Online guide] ·
  #link(online-docs + "reference/typst/")[API reference]
]

#pagebreak()
#text(size: 22pt, weight: "bold", fill: accent)[Contents]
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
