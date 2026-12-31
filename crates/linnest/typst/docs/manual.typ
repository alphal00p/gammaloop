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

  Suppose you want to draw a line that ends in midair. Which vertex should
  you put at its free end? With Linnet you can leave that end open.

  The Rust crate `linnet` describes a graph using a set of vertices $V$ and a
  set of _half-edges_ $H$. To see how they fit together, let's follow the
  three half-edges at $v$ in the drawing below.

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
    caption: [Follow the blue lines out of $v$. Together, $h_1$, $h_3$, and
      $h_4$ form its crown. Only $h_1$ meets a partner, $h_2$, at $w$.],
  )

  Two maps describe the whole graph.

  - $partial : H --> V$ tells us which vertex a half-edge belongs to.
    The preimage of a vertex $v$ is called its _crown_.
  - $iota : H --> H$ glues half-edges together. It's an involution, so if
    $h_1$ takes us to $h_2$, applying it again takes us back to $h_1$.

  Notice that $h_3$ and $h_4$ each map to themselves. We call these _external_
  half-edges. They let us describe graphs with open ends that an ordinary
  graph of vertices and paired endpoints can't express directly.

  #_note("How much of an edge can you select?", [
    A subgraph is just a set of half-edges. You can pick out one end of a
    line, or take the union of the crowns of several vertices to get a
    vertex-induced subgraph.
  ])


  == Linnest

  Let's draw our first graph. Linnest brings Linnet's DOT parser, layout
  algorithms, and selected graph algorithms into Typst through WebAssembly.
  Everything runs inside Typst, so there's no separate process to start.

  If you already have a graph in DOT, give it to `parse`. We'll use a triangle
  with a fourth node attached to it.

  #example(```typ
  #let g = parse("digraph { a -> b; b -> c; c -> a; c -> d }").first()
  #draw(layout(g))
  ```)

  Notice the `.first()`. You can pass several DOT digraphs to `parse` at once,
  so it always gives you an array. We take the first graph, let `layout` place
  its nodes and edges on the canvas, and ask `draw` to draw it.

  You can also build a graph directly in Typst. Let's use the Fletcher-inspired
  syntax of `build` to draw the two external legs we saw earlier.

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

  Compare the three calls to `edge`. The first joins a source to a sink.
  Each of the others has just one endpoint, so you get a single external
  half-edge. We can even use Typst math for its label.

  In both examples `type(g)` is `dictionary`. The dictionary wraps an archived
  Linnet graph and your native Typst data. Rust looks after the topology,
  layout state, statement metadata, and internal opaque payload bytes.
  Your data stays in Typst and rejoins the records when you query the graph.

  To give a series of figures the same look, you can share ordinary Typst
  data and callbacks between `graph.style` and `draw`. You choose what the
  data means. Linnest reserves no particular domain and exports no physics
  module.

  === Quick reference

  Here's where to start in each of Linnest's six modules and function groups.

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

  Try changing `layout-algo` in `layout` to suit the graph you're drawing.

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

  You'll need Typst 0.15.0 or newer. For a version published on Typst
  Universe, put these imports at the top of your document. Typst downloads
  Kurvst, the package Linnest uses to draw curves, for you.

  #raw(
    "#import \"@preview/cetz:0.5.1\" as cetz\n"
      + "#import \"@preview/linnest:" + package-version + "\": *\n"
      + "#import graph: *\n"
      + "#let options = layouts.options",
    lang: "typ",
    block: true,
  )

  The first `*` brings in Linnest's modules and top-level functions. The
  second lets us write `build`, `parse`, `info`, and `edges` directly, along
  with all the other constructors and queries in `graph`. We'll use `cetz`
  for custom overlays and `options` as a short name for `layouts.options`.

  #_note("A note about names", [
    The first wildcard also replaces Typst's own `layout` and `curve`.
    If you need those functions, import only the Linnest names you use.
  ])

  Every example in the guide and API reference assumes these bindings. In a
  GammaLoop checkout, the website's live examples and this manual both use
  `crates/linnest/typst/docs/example-scope.typ` for the equivalent prelude.
  With the repository as your project root (`typst compile --root .`), you
  can write it like this.

  ```typ
  #import "@preview/cetz:0.5.1" as cetz
  #import "/crates/linnest/typst/src/lib.typ": curve, draw, edge-halves, graph, layout, layout-sequence, layouts, legend, overlays, subgraph, to-cetz-edge-halves
  #import graph: *
  #let options = layouts.options
  ```

  Working on a Clinnet template? Clinnet writes its bundled Linnest and
  Kurvst trees under `build/templates/`. From a custom template there,
  import `"crates/linnest/typst/src/lib.typ"`. When you copy a template,
  keep both package directories and their `.wasm` files together.

  === Minimal build example

  Let's give the two ends of an edge different colors. We'll attach the
  source to the east of `<a>` and the sink to the west of `<c>`. Then we'll
  select just the east-facing half and ask which edges it touches.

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

  Notice that the query still lists `<a-c>`. Selecting either half is enough
  to find the edge. All three colors come from its statements, so you can
  change a color without changing the selection.

  === Graph objects

  Want to keep working with `g` after you've drawn it? The
  #context if target() == "html" {
    link("reference/typst/graph/#graph-object-api")[focused graph reference]
  } else {
    link(<graph-object-api>)[focused graph reference]
  }
  shows you how to build, transform, query, and update graph objects.
]

#let graph-objects = [
  // The website links this section by its heading id. Only paged output
  // carries a label, because a documentation bundle holds both outputs.
  #context if target() != "html" [#metadata(none) <graph-object-api>]
  === Graph object API

  Once you have a graph you can pass it back to `graph` or `subgraph` at
  any point, even after `layout`. Here's a quick tour of what you can do.

  ==== Build or import a graph

  - `graph.parse(input)` reads one or more DOT digraphs into an array of
    graph objects. Its `eval-graph-fields`, `eval-node-fields`,
    `eval-edge-fields`, `eval-source-fields`, and `eval-sink-fields` let
    you apply `graph.eval-fields` as you import.
  - `graph.build(..)` builds one graph from a stream of items. Use `node(..)`
    for a node and `edge(..)` for an edge. Give each edge a `source(..)`,
    a `sink(..)`, or both, and optionally a name.

  ==== Read and change data

  - `graph.node-data(graph, <name>)` and `graph.edge-data(graph, <name>)`
    look up the data for a single node or edge.
  - `graph.update-node-data(graph, <name>, data)` and
    `graph.update-edge-data(graph, <name>, data)` accept either a replacement
    value or a Typst callback that receives `(data, record)`.
  - `graph.eval-fields(graph, ..)` evaluates selected fields into data entries
    on both built and parsed graphs.
  - `graph.map(graph, ..)` lets you change data or structural fields on graph,
    node, edge, source, and sink records while preserving topology. For `node`
    and `edge`, pass a callback or a dictionary keyed by current names.
    Each entry can be a patch, a callback receiving the full record, or `none`.
    Unlisted records stay as they are, and unknown names raise an error.
    You can set `spring-length` directly in an edge patch. Linnest validates
    it and stores it as a layout statement.

  ==== Make a view or a drawing

  - `graph.cut(graph, left: left, right: right, boundary: patch)` opens a
    weighted directed cut in a new graph. It keeps your Typst data and
    records where each part came from. Use `graph.boundaries(view)` to find
    the current boundary endpoints.
  - `layout(graph, ..)` places the graph in a separate step. Each option has
    a name so you can look it up individually in the Tidy reference.
  - `draw(graph, ..)` draws the result with CeTZ.
  - `dot(graph)` gives you a DOT string to inspect or export.

  #_note("What's in the dictionary?", [
    A graph wraps archived Rust bytes and native Typst data arrays for the
    graph, nodes, edges, sources, and sinks. Only the wrapper uses the optional
    opaque Rust payload. It never appears in public records.

    A subgraph wraps an archived half-edge selection, a topology signature,
    and Typst annotations. Pass the whole dictionary to functions that take
    a subgraph. They no longer accept raw bytes.
  ])
]

#let graph-concepts = [
  === Graph specs

  Let's build an edge whose two halves have different styles. First create
  the nodes, then use `source` and `sink` to attach a half-edge to each one.
  You can give `graph.build` the resulting node and edge items as separate
  arguments or collect them in a Typst code block as we do here.

  We'd like a default for all edges, too. Both `graph.build` and `graph.parse`
  accept `default-node-data`, `default-edge-data`, `default-source-data`, and
  `default-sink-data`. We'll set a default `kind`, then give one edge its own
  value and let the drawing callbacks read `data.style` from each endpoint.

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

  The red stroke belongs to the source and the blue one to the sink.
  Extra named arguments on nodes, edges, sources, and sinks become native
  data on that item. So `style` belongs to each endpoint, while
  `kind: "dependency"` overrides `"propagator"` on the edge.

  You can see the distinction even in a single call. In
  `edge(source(<a>, style: (stroke: red + 0.7pt)), sink(<b>), kind: "link")`,
  the source keeps `(style: ..)` and the edge keeps `(kind: "link")`.

  ==== Names and indices

  Use Typst labels like `<a>`, `<h1>`, and `<e1>` to refer to nodes, half-edges,
  and edges. You'll get node and edge names back as labels from `nodes(g)`
  and `edges(g)`. A numeric `id` chooses an index or ordering. On a node
  it fixes the actual node index, so it must be unique and in bounds.

  Typst resolves names before sending the graph to the Rust plugin. A small
  opaque payload lets Typst match the indices Rust assigns to the graph,
  nodes, edges, and half-edges with the data in its own arrays. Your values
  stay in Typst. The queries `graph.info`, `graph.nodes`, and `graph.edges`
  merge them back into the records you see.

  #_note("A label or a statement?", [
    Give a node or edge `label: [A]` for display content the default drawing
    style can use. For a flat DOT string, use `statements: (label: "A")`.
    Statements accept strings, numbers, and booleans. Use native data for
    nested values or Typst content.
  ])

  ==== Turning DOT strings into labels

  Suppose the labels are already in your DOT file. Rust reads the topology
  and statements first. Typst then applies your defaults and evaluates the
  strings you select in the scope of each record's merged `fields` dictionary.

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

  Notice how the edge label becomes a typeset $p$. The endpoint strings
  `"out"` and `"in"` go into the source and sink data. If you want to display
  a node's name, use `#str(name)` to turn its Typst label into text.

  You can do the same thing after building a graph. Let's write the formula
  for a squared momentum once and use it on two different edges.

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

  The same `display-label` gives us $p^2$ and $q^2$ because `graph.eval-fields`
  sees the local `mom` of each edge.

  ==== Updating a single item

  When you know the name of a node or edge, you can update it directly.
  Let's replace the data on `<a>` and use a callback to look up the source
  of `<e1>`.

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

  The callback receives `(data, record)`. Here we only need the record, but
  you can also use `data` to keep part of the old value.

  ==== Leaving one end open

  Both `source(..)` and `sink(..)` take a node reference and optional `name`,
  `id`, `statement`, and `compass` arguments. Let's give one half-edge a Typst
  label for its name and a numeric ID, then add two external legs.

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

  Look for the missing entries in the table. The incoming edge only has a
  sink and the outgoing edge only a source. The constructor determines the
  side, so there's no public `flow` argument.

  ==== Giving one edge more room

  Suppose one side of a ring needs a little more space. Let's change just
  the preferred spring length of the edge from `<a>` to `<b>`.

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

  On the right we asked for a factor of `2.5`. The other springs and the
  repulsion still act on the ring, so the factor doesn't guarantee a particular
  length on the page.

  #_note("Which length changes?", [
    In every force solver, `graph.edge(..., spring-length: 1.5)` multiplies
    each node-to-control-point rest length on this edge by `1.5`, including
    the doubled length on dangling edges. The factor must be positive, finite,
    and dimensionless. It leaves the global `spring.length` and the `"tree"`,
    `"dot"`, and `"stable-layered"` layouts alone.

    An explicit value overrides local and default `spring-length` statements.
    The default `none` keeps those statements. If neither supplies a value,
    the factor is `1`.
  ])

  ==== Combining local and default statements

  Rust leaves the statement strings in `graph.build` as you wrote them.
  Use `graph.eval-fields` or `graph.map` to turn them into Typst content
  or structured data. Let's combine a shared label format with a local color.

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

  The local blue overrides the default black. The default `display-label`
  can still use the local `label` because evaluation sees the merged fields.
]

#let placement-concepts = [
  === Placements

  Suppose you know where two vertices should go, but you're happy to let
  Linnest place the third. Give the first two a position with `graph.pos`.
  For the third, let's suggest a starting point and see where it ends up.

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

  The default `mode: "pin"` fixes each coordinate you give it. Here `<c>`
  stays four units to the right of `<a>`, and we've even pinned the control
  point of `<a-c>`. Only `<d>` has `mode: "start"`, so it's free to move.

  #_note("One axis at a time", [
    You can mix `graph.pin(value)` and `graph.start(value)` in the same
    position. They override `mode` for just that axis. Pinned x and y
    coordinates also give you a position you can draw immediately.
  ])

  ==== Starting in three dimensions

  Two points that start on top of one another can be hard to separate.
  Let's give the force solver a little depth to work with. Both `graph.build`
  and `graph.map` accept `z` on nodes and edge control points.

  #example(```typ
  #let g = parse("digraph { a -> b; b -> c; c -> d; d -> a; a -> c }").first()
  #let lifted = graph.map(g,
    node: node => (pos: graph.pos(z: graph.start(if node.name in (<a>, <b>) { 2 } else { -2 }))),
    edge: edge => (pos: graph.pos(z: graph.start(-1))),
  )
  #draw(layout(lifted, layout-algo: "force"))
  ```)

  Here `<a>` and `<b>` start at depth `2`, the other nodes at `-2`, and the
  edges at `-1`. All can move. A patch with only `z` leaves the x and y
  coordinates, constraints, partial-position flags, and automatic edge
  midpoint seeds alone. Likewise an x or y patch that omits `z` preserves
  the depth metadata.

  Use `graph.pos(z: graph.pin(2))` to fix the raw depth and
  `graph.pos(z: graph.start(2))` for a movable seed. A bare `graph.pos(z: 2)`
  follows `mode`, which defaults to `"pin"`. Like x and y, depth takes a
  finite number in layout units, never a Typst length.

  Node and edge `statements` store your input as `"pos-z"` (finite numeric
  text) and `"pos-z-mode"` (`"pin"` or `"start"`). The options `ref`, `dx`,
  and `dy` apply only to x and y. Depth groups, relative depth references,
  and `dz` aren't supported.

  #_note("Why is the drawing still flat?", [
    The force solver multiplies raw depth by a global scale that falls to
    zero. Even a fixed raw depth ends up with zero effective depth. The
    resulting `pos` has only x and y. Other layout backends ignore `z`, and
    it never changes the drawing order or decides which line passes on top.
  ])

  ==== Keeping rows and columns together

  What if two endpoints should line up, but you don't yet know where?
  Use `graph.group` to share an x or y coordinate between nodes or edge
  control points. Here's how GammaLoop keeps incoming and outgoing external
  legs in opposite columns while pairing them by row.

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

  Notice that `<p1>` and `<p3>` share the `"top"` group for y, even though
  their x groups differ. With `side: "-"` the shared coordinate stays on the
  non-positive side, and `side: "+"` keeps it on the non-negative side.

  In force and annealing layouts a group has just one degree of freedom
  along that axis. Springs and repulsion act on it together. You can give
  the group a movable `start`. If several members do, their mean gives
  the initial coordinate.

  ==== Specifying positions in DOT

  You can use the same placements in the DOT `pos` attribute. In the usual
  Graphviz notation, `pos="x,y"` gives a starting point and `pos="x,y!"`
  pins it. Linnest also lets you refer to another point or choose a mode
  for each axis separately.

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

  Compare `c` and `d`. Both have a fixed x coordinate. Only `d` has a
  starting y coordinate. In axis form the `!` applies to just the axis
  it follows. Without it, a number is a starting value.

  #_note("Referring to a point in DOT", [
    Use an explicit node `id` in `ref(node:0)` and an explicit edge `id`
    in `ref(edge:0)`. Bare names and implicit edge order won't work here.
    A group such as `@edge0` always needs the constraint marker `!`.
    Use `@+name` or `@-name` to keep the group on one side of zero.
  ])

  Here's a quick way to check where the exclamation marks go.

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

  Let's color the two halves of each edge separately and give each label
  its own color. You can pass a style dictionary to `draw` when the style
  is the same everywhere. To pick a color from each edge, use a callback.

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

  Notice how the labels change color even though both edges start in red
  and end in blue. The `edge-label` callback can read `edge.color` because
  the drawing record combines the `scope`, edge statements, source and sink
  half-edge records, and edge index.

  CeTZ anchors the label at the position found by layout. For example,
  `edge-label-style: (anchor: "south")` puts the bottom of the label there.
  You can also return the style dictionary from a callback on the edge data.

  ==== Drawing around a graph

  Let's put a dashed frame around our drawing. With `draw-after` we can
  wait until we know exactly how much room the graph takes up.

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

  The rectangle extends `0.2` graph units past each side. In
  `draw-after: (g, bounds) => { ... }`, you get the positioned graph
  and its bounds before overlays and canvas padding.

  The numeric fields `left`, `right`, `top`, `bottom`, `width`, and
  `height` all use graph units. Here `top` is the greatest y coordinate.

  The bounds include shapes, curves, and label boxes. As usual in CeTZ,
  extra stroke thickness doesn't count. For an empty drawing all six values
  are zero. You can also give `draw-after` an array of CeTZ elements or `none`.
  Overlays share `unit` and can enlarge the canvas without moving the graph.

  #_note("Leaving room for an overlay", [
    Pass the same callback to `label-avoid` and `draw-after` to let labels
    and momentum arrows avoid cuts, seam rays, punctures, and counterterms.
    You can also give `label-avoid` an obstacle dictionary. We'll try this
    in the section on overlays.
  ])

  For coils and waves, automatic label and momentum-arrow placement allows
  a default offset of `0.48 + amplitude`. Two edge style fields give you
  more control.

  - `label-arrow-avoid-edges` checks arrow shafts against neighboring edge
    strokes. It defaults to `false`.
  - `label-gap-tiers` lists additional offsets along the normal to try
    before accepting an overlap. It defaults to `()`.

  The physics edge style enables both for momentum arrows.

  ==== Following the orientation of an edge

  Can we use the same arrow style for every edge, even if some run
  backwards? Let's put the same mark layer on both halves and set
  `mark-orientation: "edge"`.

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

  Follow the two edges that start at `<a>`. The default orientation puts
  the mark on the source half. The reversed orientation picks the sink half
  and flips the mark. The undirected edge has no mark at all.

  With `mark-position: "center-if-dangling"` the external leg gets a centered
  mark, while each paired edge keeps its mark at the source/sink split.
  To choose a position on a straight or patterned path, use `mark-position: "center"` or
  a ratio from `0` to `1`. Then use `mark-shift` to move along the derived
  path by a signed arc length.

  #_note("How a head follows a bend", [
    A head spans a chord of the full carrier curve. For triangle and
    straight heads, the tip and the center of the back sit on the curve.
    Other marks use their declared tip and base anchors. A centered head
    straddles the requested arc position, so its chord midpoint can lie
    a little off the curve.
  ])

  Near an endpoint the sampling interval moves inward. On a short carrier
  the head compresses lengthwise, keeping its width and stroke thickness.
  Interior marks sit on the unshortened curve. When you enable shortening,
  a filled end head meets the shaft at its inward contact, while a straight
  open head keeps the shaft running all the way to its tip.
]

#let domain-style-concepts = [
  === Domain styles and templates

  Suppose you draw the same kinds of connections in several diagrams.
  Let's give events an arrow and dependencies a plain blue line. We'll store
  a `kind` on each edge and look up its style whenever we draw the graph.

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

  Only the edge from _queued_ to _running_ gets an arrow. The words
  `"event"` and `"dependency"` have meaning only in our callback. You can
  use any node, edge, or half-edge data to build reusable `draw` callbacks
  without changing the topology or adding options to Linnest.

  ==== A style for Feynman diagrams

  Let's use the same idea to draw particles. We'll put a `particle` name
  and `momentum` content on the edges as ordinary Typst data.

  #_note("Trying these examples in your own document", [
    The Typst Universe download leaves out the Feynman example style.
    Copy `crates/linnest/typst/examples/map-style.typ` from the GammaLoop
    repository beside your document and import `"map-style.typ"`.
    Here we're in the package's `docs/` directory, so we use
    `"../examples/map-style.typ"`.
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

  Notice that we set the line widths *before* layout. The function
  `feynman.graph-style` gives `graph.style` the options it needs for
  measurement. After layout, `draw` inherits the configuration. We just
  pass it `feynman.draw-style`, a dictionary of drawing callbacks and defaults.

  For the default look, call `feynman.graph-style()`. If you used the
  former dictionary spread `..feynman.graph-style`, change it to
  `..feynman.graph-style()`.

  - `unit: 1.35` sets the length of one graph unit. A number multiplies the
    current `1em`. You can also give an absolute length such as `10pt`.
  - `node-radius: 0.08` gives the visible radius in graph units.
  - `line-width: 0.5pt` sets the thickness of ordinary particle lines.
  - `node-line-width: auto` uses `line-width` for the node outline.
  - `massive-line-width: auto` uses `2 * line-width` for scalars and ghosts.
  - `fermion-arrow-line-width: auto` uses `0.4 * line-width` for the outline
    of a fermion arrowhead.
  - `momentum-line-width: auto` uses `0.8 * line-width` for both the momentum
    shaft and its arrowhead.

  Widths are Typst lengths, independent of the graph unit and node radius.
  With the defaults, you get `0.5pt` node and ordinary edge strokes, `1pt`
  scalar and ghost strokes, `0.2pt` fermion arrowheads, and `0.4pt` momentum
  strokes.

  The constructor stores the resolved `node-style`, `fermion`, `particles`,
  `momentum-stroke`, and `momentum-mark` presets in `scope.feynman`. Each
  style has its own configuration. If you call the exported `feynman.node-style`
  or `feynman.edge-style` directly without a scope, you get the original defaults.

  Try changing `"a"` to `"photon"` in the example. They name the same preset,
  as do `"g"` and `"gluon"`, or `"scalar"` and `"ghG"`. Other particle names
  use the fermion preset. Hidden nodes always have zero radius and no fill
  or stroke.

  ==== Placing momenta

  Now let's give the gluon a shorter momentum arrow, put the quark's
  momentum on the right, and leave the outgoing momentum off the page.
  The `momentum` helper lets you change just the options you need.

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

  Notice that the outgoing propagator and its fermion arrow are still
  there. With `show-momentum: false` on an `edge(...)` or in a `graph.map`
  edge patch, only the momentum arrow and its label disappear.

  #_note("Showing just a few momenta", [
    `show-momentum` defaults to `true`. To reverse the choice, give
    `graph.build` `default-edge-data: (show-momentum: false)` and set
    `show-momentum: true` on the edges you want to label. Cut fragments
    inherit this flag. Keep `..feynman.draw-style` as it is. The
    `edge-style` callback no longer takes a `show-momentum` argument.

    Your physical momentum data stays intact. Hidden layout labels still
    take part in layout, so toggling visibility leaves the solved geometry
    unchanged.
  ])

  By default the shared physics renderer uses `momentum-arrow-offset: 0.35`,
  `momentum-arrow-length: 1.4`, and `momentum-arrow-ratio: 0.5`. On a short
  edge the arrow can therefore occupy at most half the arc length of the
  offset curve. Set the ratio to `none` to request an absolute length
  without that fractional cap.

  The shared label annealing step slides the arrow and text together along
  the full edge. It keeps the offset and relative arc shift fixed, can
  switch an automatic side, and can move neighboring annotations together
  when space is tight. The whole arrow stays on the carrier, so its length
  affects how far the pair can slide.

  - Choose `side: "left"` or `"right"` to fix the side and still allow sliding.
  - Use `label: (slide: false)` or an explicit label anchor to pin the
    requested positions.
  - To move the label relative to its arrow, give `momentum-label-shift` a
    value of its own. It defaults to `momentum-arrow-shift`. The search adds
    the same displacement to both, unless `momentum-label-slide: false`
    pins them.

  For a shorter spelling, import `momentum as mom` from `examples/map-style.typ`.
  For example, `mom(side: "right", length: .7, shift: -.4,
  label: (gap: .2, shift: -.75, anchor: "south-west"))` expands to
  `momentum-arrow-*` and `momentum-label-*` fields.

  Arrow options are `side`, `offset`, `length`, `ratio`, and `shift`.
  Inside `label` you can set `gap`, `shift`, `anchor`, `slide`, and `side`.
  Only supplied fields override inherited edge data. So `mom(label: (gap: .2))`
  keeps the arrow offset and label shift you already have. Add the patch
  to another dictionary or spread it into `edge(..)`. These placement
  options are independent of the line widths above.

  ==== Labels at free ends

  How far should an ordinary label sit beyond an external leg? If a dangling
  edge has no stored `label-pos`, Linnest measures the text box with its
  anchor, padding, and rotation. It slides the box along the outward tangent
  at the rendered endpoint until the nearest projection clears it by
  `external-label-gap`, by default `0.25` canvas units.

  Try `draw(..., external-label-gap: 0.65)` in Typst for a larger gap.
  The gap must be non-negative. At zero the box still sits outside the
  endpoint. Explicit and layout-generated positions and labels attached
  to a path keep their placement.

  This rule also applies to Python graphs, Feynman diagrams, and process
  schematics. The native SVG renderer for these Python displays always
  uses the default clearance and rejects the option.

  ==== Drawing several strokes on one edge

  Sometimes you'd like to draw a second stroke alongside the first. Set
  `edge-offset` on `draw` or `offset` in a `source-style` or `sink-style`
  dictionary for a fitted parallel path. A callback can return an array
  of dictionaries to draw the layers in order on a single graph edge.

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

  The short green stroke and its _active_ label belong to the same edge
  as the gray line. The offset applies to the base curve before patterns
  and decorations. Node outsets then trim the shifted path so it still
  clears the fitted node circles.

  #_note("Which curve are we measuring?", [
    Follow the outside of a bend and you'll travel farther than on the
    inside. Linnest measures lengths and shortening distances *after*
    offsetting. We call the path that carries a decoration its _carrier_.
  ])

  Use `edge-length` (on a layer, `length`) to trim the path symmetrically
  to a fixed arc length. With `edge-ratio` or `ratio` you can limit it to
  a fraction of the full offset path. When you give both, `edge-resolve-length`
  or `resolve-length` chooses how to combine them.

  - `"min"` or `"shorter"` takes the shorter length by default.
  - `"max"` or `"longer"` takes the longer one.
  - `"length"` or `"fixed"` uses the absolute length.
  - `"ratio"` or `"relative"` uses the fraction.
  - `"none"` or `"full"` keeps the full path.
  - A function receives `(offset-path-length, length, ratio)`.

  On a finite layer, `shift` moves the stroke along the full offset path
  by a signed arc length. Positive values move it toward the end, stopping
  at the endpoint. When compatible source and sink layers request a centered
  mark, the whole layer gets one mark that moves with `shift`.

  To keep a parallel stroke on the side chosen for the edge label, use
  `offset-side: "label"`. Linnest then chooses the sign of `offset` for you.

  ==== Attaching text to a stroke

  In the example we gave the green layer its own `label`. Use `label-shift`
  (default `0`) to move just the label's reference point along this derived
  path. The stroke stays put. The distance from the start is
  `clamp(path-length / 2 + label-shift, 0, path-length)`, so positive values
  move the label toward the end.

  Choose `label-side: "left"` or `"right"` relative to the path direction
  at that point. With `auto` you get the side chosen by ordinary edge-label
  layout. The attached label replaces the painted edge label. The ordinary
  label can still supply the size for layout and side selection, so you
  don't get a second collision constraint.

  #_note("Is a centered label the same as a center anchor?", [
    With `label-style.anchor` omitted, `auto`, or `"auto"`, Linnest centers
    the label and moves it along the normal until its measured CeTZ box
    clears the finite path by `label-gap`. Text bounds, wrapping, padding,
    and rotation all count.

    An explicit anchor, even `"center"`, goes directly at the reference point
    plus `label-gap` along the chosen normal. This skips box correction and
    may let the text overlap the path. Both modes clamp negative gaps to zero.
  ])

  Other `label-style` settings go straight to CeTZ content drawing. In the
  Feynman style, `momentum-label-anchor` gives you the same choice. Leave it
  out or use `auto` for box clearance, or try `"east"` for direct placement.
  `momentum-label-gap` gives the distance in graph units.

  Clearance uses an adaptive approximation of the curves. Momentum text
  clears both the finite arrow and its finite parent edge. When the parent
  edge limits placement, the arrow gap can be larger. Imaginary extensions
  past either endpoint don't push the text away.

  Collision checks treat text boxes, rendered shafts, and arrowheads
  separately. Fixed offset arrows are obstacles too. Momentum annotations
  use the same collision padding and debug boxes as ordinary edge labels.

  An ordinary edge only counts where its painted path intersects the
  measured text box. This test leaves out `label-collision-padding` and
  adds no repulsion band. Node boxes, neighboring labels, and self-loop
  bends keep their clearances. The test allows for stroke width with a
  conservative envelope around the box and treats dashes as continuous,
  so changing the dash phase won't move your label.

  ==== Overriding a style locally

  To change a few settings on one edge, give it `style: (...)` or compute
  the patch from the complete post-layout drawing record in a callback.
  Use `auto` to delegate to the `edge-style` passed to `draw`, or `none`
  to hide the paint while keeping the edge in the graph.

  A custom template can collect these choices in its required `render(config)`
  export. The application that selects the template defines the schema
  and meaning of any extra options.

  ==== Keeping a pattern continuous

  Imagine changing the color halfway along a coil. You'd like the next
  turn to pick up exactly where the last one left off. Linnest makes the
  pattern over the whole continuous path before dividing the paint by
  color or cutting gaps.

  Internal curve segments, source and sink colors, and crossing gaps leave
  the phase, endpoint taper, and fitted coil intact. Split positions use
  distances along the underlying carrier, even where a coil doubles back.

  Source and sink styles share the decoration when they share carrier and
  pattern geometry. Different patterns or carrier offsets give you independent
  decorations on the two halves. For a shared pattern with `offset-side: "label"`,
  the full carrier picks one signed offset for both halves and their marks.

  ==== Fitting a coil to its endpoints

  The gluon preset in `examples/map-style.typ` enables `pattern-natural-endpoints`.
  This option defaults to `false` in Linnest. Turn it on for a built-in
  `"coil"`, `"helix"`, or `"spring"` on a complete, continuous path with both
  ends anchored.

  Typst builds a fitted `kurvst.coil` dictionary from the path length and
  pattern settings and applies it once with `kurvst.pattern`. A half-integer
  number of periods gives full amplitude, inward endpoint phases, and exact
  endpoints without a taper, stubs, or connectors.

  #_note("When the fit chooses the phase", [
    Natural endpoints override `pattern-phase`, skip integer `pattern-fit`
    fitting, and ignore `pattern-endpoint-slope` (`endpoint-ramp: false`).
    On a curved carrier the coil uses local tangent and normal offsets
    rather than sampling at a corrected arc distance.
  ])

  You only need a built-in string for automatic construction. You can also
  pass a fitted dictionary directly as `pattern` with matching `pattern-*`
  settings and leave the flag off. See _Path Patterns_ in the Kurvst manual
  for fitting and applying a pattern in one pass.

  To restore the gluon preset's earlier taper, set `pattern-natural-endpoints: false`.
  The taper covers 75% of a wavelength, capped at half the path length,
  with a squared longitudinal envelope and no straight end sections.
  Without automatic fitting you can also adjust the following settings.

  - `pattern-fit: true` adjusts `pattern-wavelength` to fit the nearest
    whole number of periods on a complete edge.
  - `pattern-phase` is in radians. Try `calc.pi / 2` for matching coil
    phases at the endpoints.
  - `pattern-endpoint-slope` defaults to `0` for a tangential endpoint.
    Try `1` for an angled end. Values from `0` to `3` control the taper
    envelope. The final angle also depends on phase, amplitude, and
    wavelength. The endpoints stay attached.

  ==== Opening a gap at a crossing

  A paired edge is a Kurvst path split at `edge.pos`. To open a centered
  arc-length gap there, set `edge-split-gap` on `draw`. A source or sink
  layer can override it with `split-gap`. Waves and coils keep their phase
  across the hidden span. Both `edge-halves` and `to-cetz-edge-halves`
  accept `split-gap`. If either half is too short, read the effective gap
  from the dictionary returned by `edge-halves`.

  What if the crossing is somewhere else? Let's tell the coil to pass
  under `<bridge>` wherever the two centerlines cross.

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

  Notice that the coil continues in phase on the far side of the straight
  line. Kurvst finds proper intersections on the carrier, then removes
  those intervals from the finished decoration. A mark still appears once
  on the original uncut carrier.

  Give the interrupted layer `crossing-under: <bridge>` or an integer edge
  ID such as `crossing-under: 5`. Edge order doesn't matter. The optional
  `crossing-gap` defaults to `0.55`. You can use a dangling layer or a
  paired layer whose halves share carrier and pattern geometry. Both halves
  must specify the same target and gap, but their paints may differ.

  #_note("When there's no gap", [
    Two edges that only share an endpoint have no proper interior
    intersection, so nothing changes. A self-reference, unknown target,
    or invisible target raises an error. A cut layer can't take part in
    a subgraph underlay.
  ])

  ==== Choosing the direction at an endpoint

  To make an external leg leave its free end horizontally or vertically,
  set `edge-dangling-tangent` to `"horizontal"` or `"vertical"`.
  You can still use `bend`. The layer override is `dangling-tangent`,
  `auto` keeps the usual bent route, and `anchor-control-distance` sets the
  constrained handle length.

  Only dangling edges use `bend`. A paired edge follows its source node,
  `edge.pos`, and sink node, with `edge-omega` controlling the Hobby curve.
  For anchored ends choose the tangent directions with `source-anchor` and
  `sink-anchor` in `edge-style`.

  The handle distance is in graph units. Changing it leaves the endpoint
  in place. Try `source-style: (anchor-control-distance: 4)` and
  `sink-style: (anchor-control-distance: 1.5)` for different ends.
  A shared `edge-style: (anchor-control-distance: 2)` supplies both defaults.
  Each override affects only its own end, and `auto` resolves separately
  at each end.

  Let's combine a horizontal tangent with a gap and exempt one stroke
  from the gap.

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

  The wavy edge and the bent external leg both have a gap. The plain
  stroke stays whole because its layer sets `split-gap: 0`. Notice the
  horizontal tangent at the leg's free end.

  ==== Sharing defaults across a graph

  Suppose every source should be red and every sink blue, with just one
  exception. Let's put the common styles in the data defaults and set
  the exception on the endpoint itself.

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

  The sink at `<a>` is green. You can override defaults on any node, edge,
  source, or sink with named arguments, or change them later with `graph.map`
  or `graph.eval-fields`. The evaluated values stay in Typst, so Rust needs
  no special evaluation fields in its topology description.

  Now let's build with comma-separated items and see what travels with
  the graph when we export it to DOT.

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

  Look for `full_num` in the DOT output. That's the statement we set on
  the graph itself. The label in the picture comes from evaluating the
  default `display-label` with the edge's own fields.
]

#let _selection-panel(g, s) = draw(g,
  unit: 2, subgraph: s, edge-stroke: accent + 0.85pt,
  subgraph-edge-style: (stroke: rgb("#ffcc7a") + 5pt),
  node-stroke: accent + 0.8pt,
)

#let graph-query-concepts = [
  === Graph queries

  Want to know which edges touch a selection? Start with `edges(g)` and
  pass `subgraph: sg` to filter the results. Either half is enough to include
  an edge, and you still get both available endpoints in its record.

  The same filter on `nodes(g)` gives you the nodes incident to a selected
  half-edge. Both queries return names as Typst labels when present, and
  neither extracts or opens the graph. For graph metadata, use `graph.info(g)`.

  ==== Following a cut

  After `graph.cut`, each node, edge, and half-edge has an `origin` relative
  to the immediate input. Boundary nodes and dangling cut edges also have a
  `boundary`. Ask `graph.boundaries(view)` for all those endpoints with their
  current positions, even after placement or layout.

  #_note("Counting the original nodes", [
    `graph.nodes(view)` includes auxiliary nodes. Filter with
    `node.boundary == none` to leave them out.
  ])

  ==== Joining two graphs

  If two dangling half-edges have opposite flows, you can join them by a
  shared value. In `graph.join(left, right, key: "statement")`, choose
  `"statement"`, `"compass"`, `"port-label"`, or `"id"`. For a statement
  on the whole edge, use `graph.join-edges`.

  Matches must be unique within each input, and node and edge names must
  be distinct across the two graphs. Unmatched half-edges stay open, so
  a partial join is fine.

  You keep the graph, node, edge, and endpoint data. In a dictionary the
  left value wins a conflict and fields unique to the right survive. The
  left graph also supplies the name and layout configuration.

  ==== Finding cycles and forests

  Try `graph.cycles(g)` for a cycle basis or `graph.forests(g)` for spanning
  forests. Both return arrays of subgraph dictionaries tied to this topology.
  Pass each one directly to `subgraph` functions, queries, `layout`, or `draw`.
  You don't need to unpack any selection bytes.

  #context if target() == "paged" {
    let g = _prelude.samples.diamond
    let loops = _prelude.cycles(g)
    let tree = _prelude.forests(g).first()
    figure(
      _prelude.samples.compare((..loops, tree), _selection-panel.with(g),
        captions: ("First cycle", "Second cycle", "Spanning tree")),
      caption: [Try tracing a loop along the highlighted edges. In the last
        drawing you can still reach every node, but there's no loop left.],
    )
  }
]

#let layout-concepts = [
  === Default diagram layout

  If you're drawing a diagram from Python, using the shared Feynman renderer,
  or running `just draw`, you're already using `"impred"` by default. In
  Typst, `layout(g)` defaults to `"force"`. Let's ask for `"impred"` explicitly
  and see how it handles two parallel propagators.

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

  Notice the space between the two lines joining `b` and `d`. ImPrEd divides
  the attraction on parallel internal edges by their multiplicity raised to
  `impred-parallel-balance`. The default `1` gives self-energy bundles more
  room relative to bridges. Try `0` to turn this correction off.

  Two steps run inside the bundled `linnest.wasm` plugin, with no Python
  process or external layout service. EC-constrained planarization first
  finds a starting drawing. Constrained ImPrEd relaxation then improves
  the spacing while keeping the carrier's crossings, pins, and coordinate
  groups intact.

  ==== Why some crossings remain

  The starting drawing keeps the incoming legs together around the outside
  and the outgoing legs together too. What if the two incoming legs attach
  at opposite corners of a box?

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

  Here the incoming legs can only stay together if we allow a crossing.
  Each edge insertion is optimal on its own, but the sequence is a heuristic
  for the crossing number of the whole graph. If all legs are incoming or
  all are outgoing, Linnest places them radially.

  During relaxation a topology-normalized outward pull can lengthen external
  legs. Long external segments may gain route points.

  #_note("Which crossings are guaranteed?", [
    ImPrEd certifies the crossings of the piecewise linear carrier.
    For the final picture Linnest fits a Hobby curve through each complete
    physical route, applies the particle styles, and places momentum arrows
    and labels together. Smoothing and decorative coils don't carry the
    polyline certificate. The default pipeline adds no graph spring or
    graph annealing pass.
  ])

  ==== Making room for labels

  By default ImPrEd leaves internal particle labels to the shared label
  annealing step. In every `label-layout` it slides them along their carriers
  and chooses a side. The clearance is at least `label-gap` (default `0.15`)
  and clears a coil or wave band of `0.06` plus its amplitude.

  To make space during layout, set `impred-labels: true`. ImPrEd then treats
  each measured internal label as a point tethered beside its carrier. The
  annotation search prefers that side afterward. The relaxation models in
  `label-layout` apply only to the force solvers.

  ==== How long does relaxation take?

  `impred-steps` sets a nominal cooling budget of `500` ticks by default.
  The first 20% use fine steps. Then `impred-step-scale` allows a longer
  stride, scaling both the force displacement and the movement cap. Its
  default `2` saves work with small numerical differences. Use `1` for the
  reference schedule.

  Strides stop at the original geometry and refinement checkpoints every
  25 ticks and progress checkpoints every 100 ticks. Every movement still
  passes the native constraint certificate. The native report counts actual
  solves in `iterations`, while progress callbacks count nominal ticks.

  Distance-based forces can't rotate a drawing, and a weak outward pull
  turns it only slowly. For mixed incoming and outgoing legs, `impred-level`
  helps them settle horizontally within the default budget.

  At each refinement checkpoint the solver tries rotating the whole drawing
  about the vertex centroid to the exact external-pull optimum. It halves
  the rotation until directed coordinates and crossing witnesses remain
  valid. Pins or aligned coordinates already define the frame, so they
  skip leveling. Use `impred-level: false` for the unrotated schedule.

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
    [`impred-contract-chord-ratio`], [`1.25`], [Keep the external contraction threshold below the split threshold.],
    [`impred-edge-clearance`], [`0.4`], [Node-to-edge clearance scale.],
    [`impred-node-edge-strength`], [`4`], [Node-to-edge force multiplier.],
    [`impred-edge-repulsion`], [`1`], [Edge-point repulsion controls bubble width and angular spread around vertices.],
    [`impred-steps`], [`500`], [Nominal cooling budget.],
    [`impred-step-scale`], [`2`], [Use a positive maximum stride. With `1` you get the reference schedule.],
    [`impred-level`], [`true`], [Rotate mixed-flow drawings to the external-pull optimum at checkpoints.],
  )

  You can use the same names on the command line. For example, let's keep
  the default balance and pull but use the reference integration schedule.

  ```sh
  just draw --input impred-parallel-balance=1 --input impred-pull=0.45 --input impred-step-scale=1
  ```

  #_note("Working on just part of a graph", [
    ImPrEd needs the full graph. You can still draw or highlight a subgraph
    on it. To lay out just a selection with `layout(..., subgraph: ...)`,
    choose another algorithm. We'll look at `"force"`, `"anneal"`,
    `"stochastic-fire"`, `"tree"`, `"dot"`, and `"stable-layered"` below.
  ])

  === Unified layout knobs

  Would you like a little more space between the lines, or a larger
  drawing overall? Several algorithms share the same controls. For the
  dimensionless multipliers, `1` keeps the solver's baseline and `auto`
  leaves it untouched.

  #table(
    columns: (auto, 1fr),
    table.header([Knob], [Effect]),
    [`algorithm`], [Same selector as `layout-algo` and `solver.algorithm`.],
    [`spacing`], [With `1.3` you get 30% more room between edges in all iterative and layered algorithms.],
    [`external-length`], [Preferred length of external legs, without tightening the core.],
    [`attraction`], [Edge attraction or spring stiffness.],
    [`spread`], [Vertex-vertex repulsion.],
    [`pull`], [Outward pull on external legs.],
    [`edge-clearance`], [Vertex-edge clearance.],
    [`edge-repulsion`], [Edge–edge repulsion controls bubble width and the angular spread around vertices.],
    [`label-room`], [Reserve layout room for measured labels.],
    [`iterations`], [Sets `impred-steps` on ImPrEd and `steps` on the force solvers.],
  )

  Apart from `spacing`, `label-room`, and `algorithm`, these controls apply
  to `"impred"`, `"force"`, `"anneal"`, and `"stochastic-fire"`. Let's vary
  just one at a time on a graph with three parallel edges.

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

  Compare the space inside the bubble with the length of the two legs.
  `edge-repulsion` opens up the parallel edges, `spacing` grows the whole
  drawing, and `external-length` lengthens just the legs.

  === Spring and annealing layout model

  Imagine a spring joining each node to a point on each incident edge.
  Where will the points settle if they also repel one another? The
  `"force"`, `"anneal"`, and `"stochastic-fire"` solvers all start with a
  traversal tree and then move the nodes and edge control points.

  The initial tree has a characteristic length

  $ L = lambda sqrt((W H) / max(n, 1)). $

  The horizontal spacing is $tau_x L$ and the vertical spacing is $tau_y L$.
  Use `length-scale` for $lambda$, `viewport-w` and `viewport-h` for $W$
  and $H$, and `tree-dx` and `tree-dy` for $tau_x$ and $tau_y$.
  These settings determine the geometry scale for spring and annealing
  layouts. For an isolated subgraph, $n$ counts nodes incident to the
  selection. Otherwise it counts all nodes in the graph.

  ==== Drawing by levels

  You can also stop at a deterministic placement without iterating.
  Let's compare three ways of arranging the same nodes in levels.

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

  Look at `d` and `e` on the bottom row. With `"stable-layered"` they
  stay in the order we wrote them, so two edges cross. The `"dot"` layout
  puts `e` first to untangle them. It uses directed layers for an acyclic
  graph and falls back to `"tree"` if the selected edges contain a cycle.
  The `"tree"` layout follows a traversal forest. Can you spot where it
  puts the open end at `c`?

  Both `"tree"` and `"dot"` can follow just a subgraph. Let's choose a
  spanning tree of a cycle and see what happens to the remaining edge.

  #example(```typ
  #let g = parse("digraph partial { a -> b; b -> c; c -> d; d -> a }").at(0)
  #let tree = graph.forests(g).at(0)
  #let g = layout(g, layout-algo: "tree", subgraph: tree)
  #draw(g)
  ```)

  Only the nodes touched by the selection get placed. Linnest resolves
  edge control points from the current node positions, so the remaining
  edge runs straight unless it has its own position constraints.

  ==== Moving only part of the drawing

  The three force solvers also accept `subgraph`. What should the rest
  of the graph do while the selected points move?

  - With the default `solver.subgraph-mode: "fixed-boundary"`, the other
    nodes and control points stay put but still take part in springs,
    repulsion, centroid forces, and crossing interactions.
  - With `solver: (subgraph-mode: "isolated")`, unselected half-edges,
    nodes, control points, and labels drop out of those interactions.
    Selecting just one half of a pair gives the solver a dangling boundary.
    The other coordinates and labels stay unchanged. An empty selection
    does nothing.

  #_note("Keep coordinate groups together", [
    An isolated selection can't split a shared coordinate. Include the
    other group members in your selection or remove the group.
  ])

  Suppose you like the node positions but a long edge passes right through
  `b`. Let's keep every node in place with `layout-nodes: "fixed"` and
  reroute just that edge.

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

  Compare the short edges in the two pictures. Only the selected control
  point was free to move. Without `subgraph` all the edge control points
  could move. The nodes keep their current `pos` for this pass only. The
  new graph stores the resulting positions without adding persistent `pin`
  constraints.

  ==== Reusing layout options

  If you draw several graphs with similar settings, group related options
  into shallow dictionaries. Let's prepare two layouts that share the same
  spring stiffness. These groups describe layout independently of any
  drawing style or application.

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

  Notice that `spacious` changes `spring.length` but keeps `spring.strength`
  from `common`. With `layouts.options` you only have to supply the fields
  you want to change. Grouped fields override their flat counterparts.
  The flat arguments are handy for numerical experiments and for settings
  outside the groups.

  ==== Giving an edge extra bends

  Add as many intermediate `route-points` as you need to `graph.source(...)`
  or `graph.sink(...)`, or patch the half-edge with `graph.map`. List them
  from the incident node toward the edge's central layout point, leaving
  out both endpoints. In Python use
  `half_edge.drawing.route_points = [(x, y), ...]`. The coordinates use the
  same layout units as node and edge positions.

  Force and annealing layouts can move these points. Springs measure the
  complete half-route, so inserting a collinear point leaves the preferred
  length and stiffness unchanged. The central point and active route points
  share the edge's charge equally, keeping the total charge and the local
  edge–edge, edge–vertex, and vertex–vertex interactions intact.

  A fixed edge axis also freezes that coordinate on its bends. Unselected
  half-routes stay fixed. Groups still refer to the central edge point.
  Annealing always evaluates the full energy, including all route points.

  #_note("Where does a second pass start?", [
    A full layout saves the solved node positions, central edge points, and
    half-routes. A later force or annealing pass starts there, skipping tree
    initialization. Manual geometry, layered layouts, and solver refinement
    share this representation. Edges can have different numbers of route
    points, but the counts stay fixed during a solver run.
  ])

  Drawing fits a Hobby curve through the resulting points. An empty list
  gives you the usual single control point and curve. You can refine an
  ImPrEd result with an explicit force pass, but then you lose the crossing
  certificate for the ImPrEd carrier.

  In native code you can start a `ForceLayoutStream` from a routed
  `TypstGraph`. Each frame includes full source-to-sink `paths` along with
  the node and central edge positions.

  ==== Choosing a length scale

  Three controls can make an edge look longer. Which one you want depends
  on what else should change.

  - Use `unit` when drawing to resize the finished picture with its layout
    intact.
  - Use `spring-length-scale` (`spring.rest-length-scale`) to multiply the
    preferred incidence spring lengths independently of repulsion. This
    positive, finite factor defaults to `1` and multiplies each edge's own
    `spring-length`. It changes the geometry.
  - Use `length-scale` (`spring.length`) to set the common length $L$,
    including the scale of charges and numerical terms.

  Here's how $L$ enters the shared spring and charge model.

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

  If parallel edges look crowded, try increasing `edge-repulsion`. It widens
  bubbles and spreads incident edges and legs around a vertex independently
  of `spread` (vertex–vertex) and `edge-clearance` (vertex–edge).

  The multiplier defaults to `1`. It scales `gamma-ee` for `"force"`,
  `"anneal"`, and `"stochastic-fire"`, and `impred-edge-repulsion` for
  `"impred"`. With `0` you switch off edge–edge repulsion.

  ==== Pulling external legs apart

  Let's give incoming and outgoing momenta some room on opposite sides
  of the drawing. Set `external-pull` (or `constraints.external-pull`) to
  $a$ for a base force $F_0 = k L a$. The generic default is zero, which
  disables the pull. The shared physics template uses `external-pull: 1`
  and `spring-length-scale: 0.75`.

  #_note("Which way is out?", [
    With both momentum directions present, incoming endpoints pull left
    and outgoing endpoints pull right. If all momenta are incoming or all
    are outgoing, the pull points radially away from the node centroid.
    Only momentum flow matters here. You can reverse a particle or fermion
    arrow without changing the pull.
  ])

  There's no finite target position, so a longer chain can stretch farther.
  To see how much force each leg gets, let's follow the load through a
  connected component.

  For a component with both directions, we first estimate how much load
  its springs carry.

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

  Suppose several endpoints share an x coordinate but attach to different
  nodes along the network. Their line needs to clear even the furthest
  attachment. An average position alone could leave it inside the graph.

  Let $u_v$ be the unit-load spring-network displacement at an attachment
  node, with $s$ equal to $-1$ for incoming legs and $+1$ for outgoing legs.
  For each movable x group, connected component, and direction, we use

  $w_e = W / N_("side") + c W "mean"_i ("max"_j(s u_j) - s u_i)$.

  Count each leg in the mean, including repeated attachments at a node.
  Independent endpoints and groups whose attachments all have the same
  displacement keep the baseline. Fixed x coordinates get no correction.

  Only connectivity and coordinate constraints enter this calculation.
  There's no measurement of the current drawing and no target position.
  The correction can exceed one, and the two sides can receive different
  total pulls.

  Use `external-pull-attachment` (or `constraints.external-pull-attachment`)
  to set the finite, non-negative coefficient $c$. Its default is `1`.

  - With `0` you keep only the balancing due to the bottleneck load.
  - Above `1` you increase the pull where a shared line spans different
    network displacements. Increasing this setting never decreases the
    corrected multiplier, even when it's below one.

  Terminal groups, independent endpoints, fixed x coordinates, and
  one-direction radial pull receive no extra force.

  ==== Balancing the pull

  Call the balancing exponent $b$. The endpoint force is
  $F_e = F_0 w_e^b$. The exponent keeps the pull non-negative.
  Set $b$ with `external-pull-balance` or `constraints.external-pull-balance`.

  - `0` gives every external endpoint the same pull.
  - Values between `0` and `1` weaken the balancing. The default `1`
    uses the multiplier as calculated above.
  - Above `1`, multipliers below one decrease further and multipliers
    above one increase further.

  The exponent must be finite and non-negative. Linnest rejects combinations
  that overflow the effective force.

  #_note("Try counting the legs", [
    With two incoming and two outgoing legs separated by a single internal
    bridge, each leg gets $F_0 / 2$ by default. With `external-pull-balance: 2`,
    each gets a quarter of the base force.

    A Higgs sunset with three parallel internal edges and one leg on each
    side keeps $F_0$ on both legs. The internal routes share the load, but
    the dangling springs still limit the normalization.
  ])

  A series chain with one leg at each end keeps its base pull whatever its
  length. Like one-direction radial pull, it's unaffected by the exponent.
  Distributed attachments sharing a line can need more pull than terminal
  attachments. This linear estimate can't guarantee equal strain or outward
  endpoints once repulsion, curvature, and pins enter the nonlinear layout.

  For mixed directions the contribution to the energy is
  $-sum_e F_e s_e (x_e - macron(x))$, with $s_e$ equal to $-1$ for
  incoming and $+1$ for outgoing legs. For radial pull it is
  $-sum_e F_e d(e, macron(v))$.

  The weights depend on active topology and coordinate groups. Moving points
  or changing individual rest lengths leaves them unchanged. The nodes
  share the opposite reaction to prevent translational drift, and every
  force solver respects pins.

  ==== The energy of a drawing

  Now we can put the terms together. The solvers `"force"`, `"anneal"`,
  and `"stochastic-fire"` all minimize the same energy.

  $ E = &sum_(i < j) 1/2 c_("vv") / (d(v_i, v_j) + epsilon)
  + sum_(i, e) c_("ev") / (d(v_i, e) + epsilon)
  + sum_((v, e) " incident") 1/2 k (ell_e - d(v, e))^2 \
  &+ sum_("local edge pairs") 1/2 c_("ee") / (d(e_i, e_j) + epsilon)
  + sum_("dangling pairs") 1/2 c_("dangling") / (d(e_i, e_j) + epsilon) \
  &+ sum_("dangling" e) c_("dangling-centroid") / (d(e, macron(v)) + epsilon)
  + sum_(i) 1/2 c_("center") d(v_i, 0)^2
  + E_("pull") + p_("cross") N_("cross"). $

  Here $macron(v)$ is the mean node position. The centroid term pushes
  each dangling endpoint away from that mean. The nodes share the opposite
  reaction, so there's no net force. The quadratic center term pulls nodes
  toward the origin at every radius.

  $E_("pull")$ is the constant external-pull contribution above.
  $p_("cross")$ is `crossing-penalty`, and $N_("cross")$ counts detected
  edge crossings.

  ==== Escaping a crossed layout

  A triangular prism is planar. Even so, a plain force descent can settle
  into a drawing with a crossing. Let's try the same prism and seed with
  all three solvers.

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

  Notice how the last two solvers escape the crossed arrangement. Both
  charge `crossing-penalty` for each crossing and measure `temp` in units
  of $L^2$. At a temperature near the penalty, crossings can come and go.

  *Basin hopping.* With `layout-algo: "anneal"` (alias `"basin-hopping"`)
  each of the `steps` hops starts by perturbing the drawing. Most moves
  exchange or reflect the ends of a crossing pair or reorder a constrained
  line. Other moves kick vertices by up to `step` natural lengths.

  A short planar force run relaxes each candidate. A Metropolis test at
  temperature `temp` decides whether to keep it. The temperature drops by
  `cool` per epoch, with `epochs` spread over the hops. You get the best
  basin visited.

  *Stochastic FIRE.* With `layout-algo: "stochastic-fire"` the force
  integration below gains thermal kicks at temperature `temp`, a Metropolis
  test that can reject steps creating crossings, and crossing-escape moves.
  All three cool away with `cool`, leaving plain force descent at the end.

  *Force descent.* With `layout-algo: "force"` Linnest applies the direct
  forces for vertex–vertex and edge–vertex interactions, incidence springs,
  local edge–edge interactions, dangling edges and their centroid term,
  constant external pull, and centering. Each epoch reduces the integration
  step `step` by `cool`. Use `delta` to cap movement per step and `steps`
  and `epochs` to set the budget.

  #_note("When can a run finish early?", [
    `early-tol` can stop the run for small movements only once effective
    depth is zero and repulsion is at full strength. Even a step that
    cools to zero can't skip either schedule.
  ])

  During planar relaxation, two adjacent points on a constrained line can
  swap their free coordinates. This lets them change order without pushing
  through one another. Nodes and edge control points follow the same rules.

  - The common coordinate must be fixed or grouped, and the exchanged
    coordinate must be free. Fully pinned points, points grouped on the
    exchanged axis, and inactive points can't swap.
  - A swap must lower the current planar energy, including `crossing-penalty`.
    Every force solver uses that penalty for discrete reordering.

  The solver tries swaps at epoch boundaries and before stopping, then
  continues the same run. There's no continuous force against crossings,
  and nonplanar graphs may keep some.

  ==== Starting with a compact graph

  To let springs organize the graph before repulsion spreads it out, try
  the physics template's `initial-repulsion: 0.15` and `repulsion-growth: 0.7`.
  This starts at 15% strength and reaches full repulsion after 70% of
  the budget, in one run without restarts or cycles.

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

  The one-way shift from attraction to stronger repulsion takes inspiration
  from #link("https://arxiv.org/abs/1509.05265")[Toosi and Nikolov's Sync-and-Burst]
  (2015). Linnest keeps its own force laws, integration, and cooling and
  implements only this idea from the algorithm.

  ==== Letting points pass one another

  Imagine trying to untangle a cube on a sheet of paper. It helps if one
  face can lift off the page while another slides past. Let's compare a
  flat start with a start that allows a little depth.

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

  Both pictures end up in two dimensions. On the right, the solver can
  initially separate points in depth to break overlaps. Halfway through
  the budget it has to resolve all remaining overlaps in the plane.

  For `"force"` and `"stochastic-fire"` you can give `depth-scale` and
  `flattening-end` directly or as `solver: (depth-scale: 1.0, flattening-end: 0.5)`.
  Grouped values take precedence. The old depth-spring controls aren't aliases.

  - `depth-scale` defaults to `1.0` and must be finite and non-negative.
  - `flattening-end` defaults to `0.5`. It gives the fraction of the total
    `steps` × `epochs` budget spent flattening and must be finite and in `0..=1`.
  - Set either to `0` to start in 2D. With `flattening-end: 1` the final
    iteration still runs exactly in the plane.

  Effective depth is `scale * raw-z`. For normalized progress `u` from zero
  to one over the flattening interval, the scale falls smoothly as
  `depth-scale * (1 - u)^2 * (1 + 2 * u)`. It stays exactly zero afterward,
  so invisible separation can no longer satisfy repulsion.

  #_note("One budget, one cooling schedule", [
    Flattening adds no extra phase and never restarts `step`. It reaches
    the plane exactly, but force convergence still depends on the iteration
    budget and movement tolerance. Label layout runs once the graph pass
    is complete.
  ])

  The initial spread and supplied depth magnitudes bound unpinned raw depths.
  A raw depth pin stays fixed even at zero effective depth. Pins in x and y,
  shared coordinates, and fixed subgraph boundaries apply throughout.
  Output positions stay 2D, and depth never changes the drawing order.

  All force solvers also use `directional-force` for an extra bias in the
  directions specified by pins and ports.

  ==== Where do the labels go?

  After each force solver the labels relax separately. For target distance
  $L_l$ and repulsion strength $q_l$ we have $L_l = alpha_l L$ and
  $q_l = beta_l L^2$. Set $beta_l$ with `label-charge` and the spring
  constant pulling a label toward its target with `label-spring`.

  You can choose $alpha_l$ independently for paired and dangling edges.
  Use `internal-label-length-scale` and `external-label-length-scale`, or
  `internal-distance` and `external-distance` inside `labels`.

  Choose the target with `label-layout`.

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

  #_note("Why did a fixed-length label move?", [
    `graph.style` measures nodes and labels before layout. These sizes
    enter repulsion. For labels with measured width and height, a second
    pass checks each relaxed box against nodes and previously placed labels.
    If it overlaps, the search tries nearby positions and may change even
    a `"fixed-length"` distance.
  ])

  Repulsion sees edge layout points and box correction sees nodes and labels.
  Neither guarantees clearance from full edge curves or layers such as
  momentum arrows. At drawing time `draw` may move attached path labels
  again to clear those layers.
]

#let subgraph-concepts = [
  === Subgraphs

  Suppose you want to highlight just the source end of an edge. You can
  do this with a _subgraph_, a selection of half-edges. You'll also see
  the short name _hedge_ for a half-edge in the API.

  Pass `subgraph: sg` to `draw` to highlight the selection or to `layout`
  to restrict placement or optimization. Both leave the edges connected.
  We'll open them with `graph.cut` in the next section.

  ==== Making a selection

  Start with `subgraph.select(g, nodes: (), edges: (), source: (), sink: (), hedges: ())`.
  The result is the union of everything you select. Give node and edge
  references as arrays of Typst labels or numeric IDs.

  - `nodes` includes all half-edges incident to the nodes. An isolated
    node contributes none.
  - `edges` includes both available halves of each edge.
  - `source` and `sink` pick the corresponding structural halves, regardless
    of how you orient the arrows in your drawing.
  - `hedges` picks exact numeric half-edge IDs.

  An unknown reference or a request for a missing half raises an error.
  If you already have a base62 label, a boolean array, or a DOT compass
  point, try `subgraph.label(g, label)`, `subgraph.bits(g, bits)`, or
  `subgraph.compass(g, compass)` respectively.

  List the selected indices with `subgraph.hedges(sg)` or test one with
  `subgraph.contains(sg, hedge)`. For an edge record,
  `subgraph.contains-edge(sg, edge)` checks whether either half belongs.
  To pick all the others, use `subgraph.complement(g, sg)`. It keeps
  the subgraph-wide data and gives the newly selected halves no annotations.

  #context if target() == "paged" {
    let g = _prelude.samples.diamond
    let pick = _prelude.subgraph.select.with(g)
    let selections = (pick(source: (<ab>,)), pick(edges: (<ab>,)), pick(nodes: (<a>,)))
    figure(
      _prelude.samples.compare(selections, _selection-panel.with(g),
        captions: ("One half", "Both halves", "The crown of a")),
      caption: [Start at `a` and follow the line to `b`. Selecting the whole
        edge takes you all the way there. Selecting the crown takes you
        halfway along each line from `a`.],
    )
  }

  ==== Annotating the same half-edge twice

  You can give a half-edge a different caption in two selections. Each
  subgraph dictionary carries its own membership, topology signature,
  shared `data`, and per-half-edge `hedge-data`. Even content and callbacks
  stay in Typst, separate from the graph and from other selections.
  Nothing needs to serialize these annotations through WebAssembly.

  Use `subgraph.with-data(g, sg, data: value, hedge: updater)` to get an
  annotated selection. Leave `data: auto` to keep the shared value and
  `hedge: none` to keep existing annotations. Any other non-function
  `hedge` value replaces every selected half-edge's annotation.

  A callback receives the original endpoint record plus `edge`, `edge-name`,
  and `flow`. Read `data` for the existing annotation and `graph-data` for
  the half-edge data from the graph. Whatever you return replaces the
  annotation, even `none`. To store a function, return it from the updater.
  Read the result with `subgraph.hedge-data(sg, h)`.

  #_note("Can I reuse a selection?", [
    Yes, after layout, styling, or data changes. The signature checks IDs,
    names, and source/sink incidence independently of graph identity or
    placement. A change to names or incompatible topology invalidates a
    selection. Make a new selection on a cut view.
  ])

  If you're updating older code, public functions no longer accept raw
  selection bytes. Pass the whole object from a constructor, `graph.cycles`,
  or `graph.forests`, leaving its internal `bytes` field alone.

  `subgraph.to-label(sg)` saves membership only. With `subgraph.label(g, label)`
  you bind that membership to `g`. Keep the original object if you also
  need its annotations or old topology signature.

  === Directed cut views

  Let's open one edge and draw its ends on opposite sides of a strip.
  With `graph.cut(g, left: left, right: right, boundary: patch)` we get a
  new graph and can still use `g` for the uncut picture.

  The two selections describe *one weighted directed cut*. They give the
  sides of the drawing, so you don't need separate cuts or a partition of
  the vertices. Select opposite halves of each paired edge, one on each
  side. The selections must be disjoint, and you can't open an edge that's
  already dangling.

  #_note("Which way do we cross the seam?", [
    Picture the right boundary R glued to the left boundary L. We count
    R to L as positive. Put the source on R and the sink on L to follow
    that direction, or swap them to reverse it. Reversing a drawn fermion
    arrow has no effect. The names `left` and `right` alone don't place
    anything. Use `boundary` for the geometry.
  ])

  What if the edge crosses twice in the same direction? Annotate either
  half with `(winding: 2)`. In general, use `(winding: n)` with a
  positive integer `n`. The default is one. If both halves supply it, they must agree.
  It counts same-direction passages, never a net count of crossings that
  cancel.

  Let's give each endpoint a caption and put the winding on the left
  half. We'll use one callback to place both the free ends and the new
  endpoints between successive crossings.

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

  Count the segments. Our one edge has become three segments with four
  boundary endpoints. In general you get a source stub, a sink
  stub, and `n - 1` middle segments. You don't have to name several seams
  or put cut objects in order.

  ==== Finding a fragment

  The fragments run from `<link.0>` through `<link.n>` in source-to-sink
  order regardless of the boundary sides and drawn arrows. Unnamed edges
  use the prefix `__linnest_cut_edge_ID`. Give an edge a name if you plan
  to patch its fragments. Generated name collisions raise an error.

  Notice that `<link.1>` still has the label _connection_. Linnest remaps
  graph, node, edge, and half-edge data, including content and callbacks.
  A middle source inherits the original sink's data and a middle sink
  inherits the original source's data, following the side each continues.

  The fragments start with fresh geometry for layout. An old midpoint pin
  won't move a new endpoint. Use `graph.map` for view-specific bends,
  positions, labels, and `crossing-under` targets. If a target edge split,
  refer to the appropriate fragment by name.

  ==== Placing the boundary

  The `boundary` callback receives a node or dangling-edge record for each
  newly created endpoint. Return a placement or data patch as you would
  for `graph.map`. In the example `record.boundary.side` chooses the column
  and `record.boundary.crossing` chooses the row.

  Here's what you can read from `record.boundary`.

  - `edge` and the optional `node` are IDs in the output graph.
  - `hedge` identifies the original half-edge on this side. The `side` is
    `"left"` or `"right"`, and `crossing` counts from zero along the
    underlying flow.
  - `data` holds the annotation on that half-edge. In our example you can
    read the caption as `boundary.data.caption`. The side's subgraph-wide
    data appears in `cut-data`.
  - `origin` records the fragment's origin at creation.

  #_note("What happens if I cut the view again?", [
    On an ordinary node, edge, or half-edge record, `origin` always refers
    to the immediate input. On a boundary, `boundary.origin` and
    `boundary.hedge` keep referring to the input of the cut that created
    it. Only `boundary.edge` and `boundary.node` move to the current anchors.
  ])

  For nodes and half-edges the record's `origin` is an input ID. Generated
  nodes have `origin: none`. Edge origins give the input `edge` ID and
  `name` plus `segment` and `winding`. An uncut edge has `segment: none`
  and `winding: 0`.

  Inherited boundaries keep their placements, `side`, `crossing`, `data`,
  and `cut-data`. The callback won't run again for them.

  To draw a CeTZ box around a group of endpoints, call `graph.boundaries(view)`
  after layout or inside `draw-after`. It adds the *current* `pos` to each
  descriptor. A dangling endpoint has `node: none` and uses its edge position.
  A middle endpoint uses the position of its auxiliary node.

  You can attach edges to these auxiliary nodes even though they have zero
  size. Linnest skips their paint, labels, and custom node-drawing callbacks.
]

#let overlays-concepts = [
  === Declarative overlays and annulus embeddings

  Sometimes you just want to show where a cut goes. Let's draw it over a
  bubble, leaving a gap in each propagator it crosses. We can do all of
  this on the positioned graph.

  The `overlays` module uses the same Rust geometry in Typst (`linnest.wasm`)
  and in native Rust and Python (`linnest::svg`).

  ==== Final-state cuts

  We'll use `overlays.cut-edge-style` to open the gaps and
  `overlays.cut-through` to thread a dashed curve through them. Watch for
  the two places we pass `cut` to `draw`.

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

  The dashed curve starts at an oriented puncture (⊗ or ⊙) and ends in a
  pennant. In `overlays.cut-through(sg, edges, root: "bottom", color: ..., flag: true)`
  you give the propagators to cross. Their solved positions determine the
  course of the curve.

  #_note("Why pass the callback twice?", [
    `draw-after` paints the cut. `label-avoid` sees it *before* placement,
    so labels and momentum arrows can avoid the strokes and boxes of cut
    curves, seam rays, flags, and punctures. You can also pass
    `(boxes: (...), elements: (...))` to `label-avoid`.
  ])

  Spread `overlays.cut-edge-style(base, cut-edges, gap: 0.40, dashed-gap: auto,
  open-gap: 0.0, endpoint: "none")` into `draw(..)` to get the matching
  `source-style` and `sink-style` callbacks.

  - Solid strokes end in butt caps. Dashed and dotted strokes keep round
    caps and the automatic gap widens to at least `0.78`.
  - For explicit end marks, try `"hairline"`, `"bar"`, `"slash"`,
    `"diamond"`, `"diamond-solid"`, `"bead"`, or a custom mark dictionary.
  - For a free half-edge that doesn't meet a cut ray,
    `overlays.half-edge-style(base, endpoint: "hairline")` gives you a
    small perpendicular tick.

  ==== Periodic strips and annulus embeddings

  Now imagine opening a forward-scattering diagram along its initial-state
  lines with `graph.cut-edges`. The result is a periodic strip. Let's draw
  it twice, first flat and then wrapped around a circle.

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

  The blue lines on the left and right of the strip are two copies of
  the same seam. `overlays.seam-cuts(sg, bounds, color: ..., flags: true)`
  marks both. In the annulus they meet in one rooted ray at the bottom
  (`-90deg`), and the final-state cut radiates from the central puncture.

  With initial-state styling, dangling legs reach the open seam flush
  (`open-gap: 0.0`). On the glued annulus they split symmetrically across
  the seam.

  #_note("Keeping the wrapped graph", [
    `overlays.draw-annulus(g, ...)` draws the result directly. Use
    `overlays.to-annulus(g, canonical: true, conformal: true, external-stretch: 2.0)`
    to keep the transformed graph and its mapping information. These settings
    give you an inward ⊗, automatic vertical orientation, and proportional
    stretching of the external legs.
  ])

  You can add radial final-state cuts with `overlays.annulus-cut(info, edges)`
  or pass them directly as `draw-annulus(..., cuts: ...)`.

  ==== Punctures and counterterms

  Let's draw the symbols on a bare CeTZ canvas, then place one of them
  on a graph. The marks use physical units, so changing `unit` leaves
  their size alone.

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

  Compare the first two marks. In `overlays.puncture(at, orientation: "in" | "out")`
  the orientation determines whether you'll see a cross or a dot inside
  the circle.

  The next three marks are bold crosses (saltires) for UV counterterms.
  They show the three schemes in
  `overlays.counterterm(at, scheme: "ms-bar" | "on-shell" | "unspecified")`.
  In the second drawing,
  `draw-after` places the on-shell cross right at the solved position of `<x>`.
]

#let legend-concepts = [
  === Data-driven legends

  How do you keep the photon in your legend looking just like the photon
  in your figure? Give `legend.edge-swatch` the same style callback. It
  draws a small edge with `draw`, so a change to the style reaches both.

  Let's collect the propagators in one section of `legend.key` and the
  topological symbols in another.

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

  Notice the three ways we made a sample. A cut edge still uses our
  `line` helper, `legend.under-crossing-swatch` shows the crossing, and
  `legend.swatch` lets us draw the cut ray ourselves with CeTZ.

  #_note("How wide is the key?", [
    `legend.key` shares the available width between sections. If the
    surrounding container has no width, wrap the key in a block with
    a width of its own, as we did with `12cm` here.
  ])

  Swatches are inline boxes aligned to the text baseline. You can even
  use them in a sentence. For example, a #_inline-output(legend.edge-swatch(edge-style: _ => (
    stroke: rgb("#3d2645") + 1.1pt,
    pattern: "wave",
    pattern-amplitude: 0.14,
    pattern-wavelength: 0.55,
  ))) line is a photon.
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

  Look up a function in its module below. Each entry starts with a short
  description and examples, followed by the signature and parameters.
  Tidy builds these entries from the documentation comments in Linnest's
  sources.

  In the shorter examples, `g` stands for the graph in the picture. A
  pair of drawings usually changes just one setting. Try the values under
  the pictures as arguments to the function beside them.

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
  #v(13mm)
  #draw(layout(_prelude.samples.bubble, algorithm: "impred", impred-steps: 120),
    unit: 2.7, node-fill: accent, node-stroke: accent,
    edge-style: e => if e.edge.name == <top> {
      (stroke: accent + 1.3pt, pattern: "wave", pattern-wavelength: 0.55, pattern-amplitude: 0.12)
    } else {
      (stroke: accent + 1.3pt, mark: (end: ">"), mark-position: "center", mark-orientation: "edge")
    },
    draw-after: (g, _) => _prelude.overlays.cut-through(g, (<bot>, <top>), color: rgb("#b45232")),
  )
  #v(15mm)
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
