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

#let _example-code(code) = {
  set par(justify: false, leading: 0.42em)
  // Measure the listing at its natural width, without the manual's raw panel.
  show raw.where(block: true): set block(
    width: auto, inset: 0pt, outset: 0pt, fill: none, above: 0pt, below: 0pt,
  )
  show raw: set text(size: 8.5pt)
  code
}

#let _example-listing(code, above: 0pt, below: 0pt) = block(
  width: 100%, above: above, below: below,
  outset: 0.5em, radius: 4pt,
  fill: gradient.linear(
    dir: ltr,
    (rgb("#f4f7fb"), 0%), (rgb("#f4f7fb"), 55%),
    (white, 84%), (white, 100%),
  ),
  code,
)

#let _example-layout(source, output) = block(
  width: 100%, breakable: false, above: 1.3em, below: 1.5em,
  {
    set text(font: "Libertinus Serif", size: 10pt)
    set par(justify: false, leading: 0.42em)
    let code = _example-code(raw(source, lang: "typ", block: true))
    std.layout(size => {
      let gap = 1.2em.to-absolute()
      let code-width = measure(code).width
      let output-width = calc.max(
        measure(output).width,
        measure(width: size.width, output).width,
      )
      let beside = output-width <= 0.52 * size.width and (
        code-width + output-width + gap <= size.width
      )
      grid(
        columns: if beside { (1fr, auto) } else { (1fr,) },
        align: horizon, gutter: gap,
        _example-listing(code),
        align(center, if output-width > size.width {
          scale(size.width / output-width * 100%, reflow: true, output)
        } else { output }),
      )
    })
  },
)

// Show a fenced example and the result of evaluating exactly that text with
// the prelude bindings. Browser cells import the same prelude before running
// it, so the displayed source is the complete runnable program.
#let example(code) = {
  let output = eval(code.text, mode: "markup", scope: dictionary(_prelude))
  context if target() == "html" {
    code
    _output(output)
  } else {
    _example-layout(code.text, output)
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

  In an ordinary edge list, both parallel edges between $u$ and $y$ below
  reduce to the same pair $(u, y)$, which leaves no clean way to address or
  cut one without affecting the other. Moreover, cutting an edge leaves
  free ends attached to only a single vertex—as in the external lines
  carrying momentum into a diagram—which an edge list cannot naturally
  represent.

  Linnet resolves both problems by making each _half-edge_ a first-class
  object that can carry its own port name, orientation, and drawing style.
  Formally, a graph $(V, H, partial, iota)$ consists of a vertex set $V$, a
  half-edge set $H$, and two maps:

  - The _incidence map_ $partial : H --> V$ attaches each half-edge to a
    single vertex. The half-edges incident to $v$ form its _crown_
    $partial^(-1)(v)$.
  - The _involution_ $iota : H --> H$ satisfies $iota(iota(h)) = h$. Each
    two-cycle pairs two half-edges into an internal edge—allowing arbitrary
    parallel edges between the same vertices—while each fixed point forms an
    external leg.

  #figure(
    _output({
      import _prelude: pos, nodes, edges, edge-halves, curve, cetz, subgraph
      let g = build({
        node(<v>, label: [$v$], pos: pos(x: 0, y: 2))
        node(<w>, label: [$w$], pos: pos(x: 5.6, y: 2))
        node(<x>, label: [$x$], pos: pos(x: 9, y: 0))
        node(<y>, label: [$y$], pos: pos(x: 5.6, y: -2))
        node(<u>, label: [$u$], pos: pos(x: 0, y: -2))
        edge(source(<v>), <pair>, sink(<w>))
        edge(source(<v>), pos: pos(x: -2.3, y: 3.2))
        edge(source(<v>), sink(<u>))
        edge(source(<w>), sink(<x>))
        edge(source(<y>), sink(<x>))
        edge(source(<w>), sink(<y>))
        for rise in (-1.05, 1.05) {
          edge(source(<u>), sink(<y>), pos: pos(x: 2.8, y: -2 + rise))
        }
        edge(source(<u>), pos: pos(x: -2.3, y: -3.2))
        edge(source(<x>), pos: pos(x: 11.6, y: 0))
      })
      let rust = rgb("#a84323")
      let ink(n) = if n.name == <v> { accent } else { muted }
      // Use the same arc-length gap for the strokes and the sockets.
      let gap(e) = if e.sink == none { 0 } else if e.name == <pair> { 1.02 } else { 0.83 }
      let join = (paint: rust, thickness: 1.05pt, dash: (array: (1.6pt, 1.1pt), phase: 0pt))
      let socket(p, color) = cetz.draw.circle(p, radius: 0.14,
        stroke: color + 1pt, fill: white)
      draw(g, unit: 14.5pt, padding: 0.22,
        node-style: n => (radius: 0.51, stroke: ink(n) + 1.05pt,
          fill: if n.name == <v> { accent } else { white }),
        node-label: n => text(size: 10pt, fill: if n.name == <v> { white } else { muted }, n.label),
        subgraph: subgraph.select(g, nodes: (<v>,)),
        subgraph-edge-style: (stroke: (paint: pale-accent.darken(3%), thickness: 7pt, cap: "round")),
        edge-style: e => (stroke: muted + 1.15pt, split-gap: gap(e.edge)),
        source-style: e => (stroke: ink(e.source-node) + 1.15pt),
        draw-after: (g, _) => {
          let vs = nodes(g)
          for e in edges(g) {
            let color = ink(vs.at(e.source.node))
            if e.sink == none {
              socket((e.pos.x, e.pos.y), color)
            } else {
              let halves = edge-halves(e, vs, split-gap: gap(e))
              let a = curve.points(halves.source).last()
              let b = curve.points(halves.sink).first()
              cetz.draw.line(a, b, stroke: join)
              socket(a, color)
              socket(b, muted)
              if e.name == <pair> {
                cetz.draw.bezier((a.first(), 2.32), (b.first(), 2.32), (2.8, 3.23),
                  stroke: rust + 0.8pt, mark: (start: "<", end: ">", fill: rust, scale: 0.52))
              }
            }
          }
          for (p, name, color) in (
            ((2.8, 3.2), [$iota$], rust),
            ((1.65, 2.61), [$h_1$], accent), ((3.95, 2.61), [$h_2$], muted),
            ((-3, 3.2), [$h_3$], accent), ((-0.74, 0.96), [$h_4$], accent),
            ((-3, -3.2), [$h_5$], muted), ((12.3, 0), [$h_6$], muted),
          ) {
            cetz.draw.content(p, text(size: 9.5pt, fill: color, name))
          }
        },
      )
    }),
    alt: "The crown of v contains h1, h3, and h4. A double arrow pairs h1 with h2. "
      + "The external legs h3, h5, and h6 end in single circles. Two edges join u and y.",
    caption: [The blue half-edges form the crown $partial^(-1)(v) = {h_1, h_3, h_4}$.
      A dashed bridge marks a pair exchanged by $iota$, while a lone socket marks
      a fixed point such as $iota(h_3) = h_3$.],
  )

  On the top edge, $partial(h_1) = v$ and $partial(h_2) = w$, with
  $iota(h_1) = h_2$ and $iota(h_2) = h_1$. Cutting that edge leaves $V$, $H$,
  and $partial$ untouched and changes only $iota$ so that $h_1$ and $h_2$
  become fixed points—one external leg at $v$ and another at $w$.

  #_note("Subgraphs as half-edge sets", [
    Any subset of $H$ is a valid subgraph. The crown of $v$, for instance,
    includes $h_1$ without its partner $h_2$, and any set of vertices induces
    the union of their crowns.
  ])

  == Linnest

  Linnest brings Linnet's graph model to Typst through a bundled WebAssembly
  plugin. Because comparing a cycle basis, a spanning tree, and a cut is much
  easier when every vertex stays in the same place, Linnest separates graph
  construction, coordinate layout, and CeTZ rendering into three composable
  stages.

  A workflow begins by creating a graph with `parse` (from Graphviz DOT) or
  `build` (directly in Typst). Even before computing any coordinates,
  Linnest can extract a cycle basis with `cycles`, enumerate spanning
  forests with `forests`, select arbitrary half-edge sets with
  `subgraph.select`, or open edges along a seam with `cut`. Passing the
  graph to `layout` then assigns coordinates using `dot` or
  `stable-layered` for directed layers, `tree` for hierarchies, or `force`
  and `impred` for general diagrams. Finally, `draw` renders the positioned
  graph on a CeTZ canvas, so multiple views can share one layout while
  applying completely independent styles.

  #block(sticky: true)[
    `parse` accepts one or more DOT digraphs and returns an array, so
    `.first()` extracts the single graph below. With `layout-algo: "dot"`,
    Linnest arranges the DAG from left to right and routes $B --> E$ and
    $C --> F$ cleanly around $D$.
  ]

  #example(```typ
  #let g = parse("digraph {
    A -> B -> E -> G; A -> C -> F -> G;
    B -> D -> F; C -> D -> E
  }").first()
  #let (ink, teal) = (rgb("#24466c"), rgb("#007d7c"))
  #let dag = layout(g, layout-algo: "dot",
    layout-direction: "right", tree-dx: 2, tree-dy: 1.4)
  #draw(dag, unit: 14pt, node-radius: 0.5,
    node-label: n => text(white, strong(str(n.name))),
    node-style: n => (stroke: none,
      fill: if n.name in (<A>, <G>) { ink } else { teal }),
    edge-style: (stroke: ink + 1.1pt,
      mark: (end: ">", fill: ink, scale: 0.7),
      mark-position: "center", mark-orientation: "edge"))
  ```)

  When a diagram needs mathematical labels, parallel edges, or programmatic
  loops, `build` lets you declare vertices and half-edges directly in Typst.
  Omitting either `source` or `sink` produces an external leg, which the
  style callback below distinguishes via `e.ext` to draw as a wavy line.

  #example(```typ
  #let g = build({
    node(<a>, label: [$v_1$])
    node(<b>, label: [$v_2$])
    node(<c>, label: [$v_3$])
    edge(sink(<a>), label: [$h_"in"$])
    for (u, v) in ((<a>, <b>), (<b>, <c>)) {
      edge(source(u), sink(v)); edge(source(v), sink(u))
    }
    edge(source(<c>), label: [$h_"out"$])
  })
  #let leg = (stroke: rgb("#b45232") + 1.1pt,
    pattern: "wave", pattern-wavelength: 0.4)
  #let arc = (stroke: navy + 1.1pt,
    mark: (end: ">", fill: navy, scale: 0.7),
    mark-position: "center", mark-orientation: "edge")
  #let g = layout(g, layout-algo: "impred",
    spacing: 0.75, edge-repulsion: 2.5)
  #draw(g, unit: 15.5pt, node-radius: 0.46,
    node-fill: rgb("#e2f4f1"), edge-label: e => e.label,
    node-stroke: rgb("#007d7c") + 1pt,
    edge-style: e => if e.ext { leg } else { arc })
  ```)

  #_note("Linnest and Fletcher", [
    Linnest borrows its declarative `node` and `edge` syntax from
    #link("https://typst.app/universe/package/fletcher")[Fletcher].
    Whereas Fletcher is suited for manual grid coordinates and explicit
    arrow bends, Linnest computes positions and routing automatically from
    the graph topology. Both packages render through
    #link("https://typst.app/universe/package/cetz")[CeTZ], so they compose
    cleanly in the same document.
  ])

  Internally, both `parse` and `build` return a Typst dictionary pairing
  a serialized Rust archive (holding topology, layout state, and DOT
  statements) with native Typst arrays for rich content and callbacks.
  Opaque identifiers link the two sides directly, allowing domain
  templates such as the Feynman style to share a single specification across
  `graph.style` and `draw`.

  === Quick reference

  #block(breakable: false, table(
    columns: (auto, 1fr, auto, 1fr),
    stroke: none, fill: none, inset: (x: 3pt, y: 4pt),
    table.header([*Module*], [*Common operations*], [*`layout-algo`*], [*Use for*]),
    [`graph`], [Build, parse, query and cut], [`force`], [General graphs (default)],
    [`layout`], [Position nodes and labels], [`impred`], [External legs, few crossings],
    [`draw`], [Style edges and arrows], [`anneal`], [Persistent crossings],
    [`subgraph`], [Select and annotate ends], [`stochastic-fire`], [Cooling a force layout],
    [`overlays`], [Add cuts, seams and marks], [`tree`], [Trees and spanning forests],
    [`legend`], [Create keys and swatches], [`dot`], [Directed acyclic graphs],
    [], [], [`stable-layered`], [Layers in input order],
  ))

  === Choose an import path

  #block(sticky: true)[
    Linnest requires Typst 0.15.0 or later. When you import it from Typst
    Universe, Typst automatically downloads Kurvst to handle curve
    construction and path decorations.
  ]

  #[
    #show raw.where(block: true): set block(width: auto, fill: none, inset: 0pt)
    #show raw.where(block: true): it => context if target() == "html" {
      it
    } else {
      _example-listing(_example-code(it), above: 1.1em, below: 1.3em)
    }

    #raw(
      "#import \"@preview/cetz:0.5.1\" as cetz\n"
        + "#import \"@preview/linnest:" + package-version + "\": *\n"
        + "#import graph: *\n"
        + "#let options = layouts.options",
      lang: "typ",
      block: true,
    )

    Importing `graph: *` brings constructors and queries such as `build`,
    `parse`, `info`, and `edges` into scope without the module prefix. The
    examples throughout this guide also import `cetz` for custom overlays and
    define `options` as shorthand for `layouts.options`.

    #_note("Wildcard imports", [
      The wildcard import shadows Typst's built-in `layout` and `curve`
      functions. Import individual names from Linnest if you need both in the
      same scope.
    ])

    Inside a GammaLoop checkout, the manual and live examples share the
    bindings in `crates/linnest/typst/docs/example-scope.typ`. Compile from
    the repository root with `typst compile --root .` using the local path
    below.

    ```typ
    #import "@preview/cetz:0.5.1" as cetz
    #import "/crates/linnest/typst/src/lib.typ": (
      curve, draw, edge-halves, graph, layout, layout-sequence, layouts,
      legend, overlays, subgraph, to-cetz-edge-halves,
    )
    #import graph: *
    #let options = layouts.options
    ```
  ]

  #block(sticky: true)[
    === Selecting ports by direction

    Compass points attach directional tags to individual half-edges rather
    than whole edges. Walking clockwise around the four-node loop below, the
    east-facing port sits on the source at `a` along the outbound edge, but
    on the sink at `d` along the return edge. Because `subgraph.compass`
    operates directly on half-edges, a single query matches both.
  ]

  #example(```typ
  #let g = build({
    node(<a>, pos: pos(x: 0, y: 3))
    node(<b>, pos: pos(x: 6, y: 3))
    node(<c>, pos: pos(x: 6, y: 0))
    node(<d>, pos: pos(x: 0, y: 0))
    edge(source(<a>, compass: "e"), <ab>,
      sink(<b>, compass: "w"), statements: (label: "outbound →"))
    edge(source(<b>, compass: "s"), <bc>, sink(<c>, compass: "n"))
    edge(source(<c>, compass: "w"), <cd>,
      sink(<d>, compass: "e"), statements: (label: "← return"))
    edge(source(<d>, compass: "n"), <da>, sink(<a>, compass: "s"))
  })
  #let east = subgraph.compass(g, "e")
  #let teal = rgb("#087e78")
  #draw(g, unit: 18pt, node-radius: 0.4, padding: 0.2,
    node-fill: navy, node-stroke: none,
    node-label: n => text(white, strong(str(n.name))),
    source-style: (stroke: navy + 1.2pt),
    sink-style: (stroke: teal + 1.2pt), subgraph: east,
    subgraph-edge-style: (stroke: rgb("#ffcf73") + 5pt),
    edge-label: e => e.label,
    edge-label-style: (anchor: "south", padding: 0.28))
  #let hits = edges(g, subgraph: east).map(e => str(e.name))
  #text(navy)[*Source*] · #text(teal)[*Sink*] ·
  On #hits.join(" and ")
  ```)

  The amber highlight stops halfway along each matched edge, marking only
  the half-edge tagged `"e"`. Even so, `edges(g, subgraph: east)` returns
  both `ab` and `cd`, because an edge query includes any paired edge
  whenever at least one of its halves belongs to the selection.

  === Graph objects

  Layout preserves every piece of topology and user data attached to a graph.
  The
  #context if target() == "html" {
    link("reference/typst/graph/#graph-object-api")[graph object reference]
  } else {
    link(<graph-object-api>)[graph object reference]
  }
  summarizes the constructors, queries, and immutable update operations that
  work identically before and after layout.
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

  `graph.build` accepts nodes and edges either as separate positional
  arguments or collected inside a Typst code block. Any extra named
  argument becomes native data on that node, edge, source, or sink. Both
  `graph.build` and `graph.parse` also accept `default-node-data`,
  `default-edge-data`, `default-source-data`, and `default-sink-data`,
  letting you define shared metadata once and override it selectively on
  individual elements.

  #example(```typ
  #let g = build({
    node(<a>, label: [a], pos: pos(x: 0, y: 0))
    node(<b>, label: [b], pos: pos(x: 6, y: 1.5))
    node(<c>, label: [c], pos: pos(x: 6, y: -1.5))
    edge(source(<a>), sink(<b>))
    edge(source(<a>, style: (stroke: navy + 1.2pt)),
      sink(<c>, style: (stroke: rgb("#087e78") + 1.2pt)),
      kind: "dependency")
  }, default-edge-data: (kind: "propagator"))
  #draw(g, unit: 18pt, node-radius: 0.4, node-stroke: navy + 1pt,
    edge-stroke: gray + 1pt, edge-label: e => e.kind,
    edge-label-style: e => (
      anchor: if e.eid == 0 { "south" } else { "north" },
      padding: 0.4))
  ```)

  Here the upper branch inherits the default `"propagator"` kind and gray
  stroke, whereas the lower branch overrides `kind` with `"dependency"` and
  attaches distinct endpoint strokes directly to its source and sink.

  ==== Names and indices

  Nodes, half-edges, and edges are identified with Typst labels such as
  `<a>`, `<h1>`, and `<e1>`, which queries like `nodes(g)` and `edges(g)`
  return directly as labels. When you need deterministic numbering, an
  explicit numeric `id` fixes the underlying index or ordering (node IDs
  must be unique and in bounds). Before handing topology to Rust, Typst
  resolves all labels to indices and links them through an opaque payload
  to the native Typst data arrays, so `graph.info`, `graph.nodes`, and
  `graph.edges` always present a unified record.

  #_note("Display labels and DOT statements", [
    `label: [A]` supplies native Typst display content, whereas
    `statements: (label: "A")` stores a plain DOT attribute. Statements
    accept strings, numbers, and booleans; use native data for nested
    structures, callbacks, and formatted Typst content.
  ])

  ==== Turning DOT strings into labels

  Graphviz DOT files carry all metadata as plain strings, yet diagrams often
  need typeset mathematics. When `parse` imports a DOT graph, Rust reads
  the topology and statements while Typst merges your data defaults and
  evaluates any fields listed in `eval-*-fields` inside each record's
  merged `fields` scope.

  #example(```typ
  #let g = parse("digraph {
    a [label=\"$A$\"]; b [label=\"$B_1$\"]; c [label=\"$B_2$\"]
    a -> b [label=\"$p_1$\", source=\"out\", sink=\"in\"]
    a -> c [label=\"$p_2$\", source=\"out\", sink=\"in\"]
  }", eval-node-fields: ("label",), eval-edge-fields: ("label",),
    eval-source-fields: ("statement",),
    eval-sink-fields: ("statement",),
  ).first()
  #draw(layout(g, layout-algo: "dot", tree-dx: 2.4, tree-dy: 1.8),
    unit: 16pt, node-radius: 0.52,
    node-stroke: navy + 1pt, edge-stroke: rgb("#087e78") + 1.2pt,
    edge-label: e => box(fill: white, inset: 2.5pt, e.label))
  #let e = edges(g).first()
  #let end(h) = [#nodes(g).at(h.node).data.label
    (#h.data.statement)]
  #end(e.source) $arrow.r$ #end(e.sink)
  ```)

  Evaluating `label` turns the DOT strings into mathematical subscripts for
  $B_1$, $B_2$, $p_1$, and $p_2$, while evaluating `statement` exposes
  `"out"` and `"in"` on the half-edge records inspected on the last line.
  To interpolate a node's own label inside an expression, convert it to
  text with `#str(name)`.

  Fields can also be evaluated after construction with `graph.eval-fields`,
  allowing one formatting formula to be shared across every edge and
  instantiated against each edge's local statements.

  #example(```typ
  #let g = build({
    for v in (<a>, <b>, <c>) { node(v, label: str(v)) }
    edge(source(<a>), sink(<b>), statements: (mom: "p"))
    edge(source(<b>), sink(<c>), statements: (mom: "q"))
    edge(source(<c>), sink(<a>), statements: (mom: "r"))
  }, default-edge-statements: (display-label: "$#mom^2$"))
  #let g = graph.eval-fields(g,
    eval-edge-fields: ("display-label",))
  #draw(layout(g), unit: 16pt, node-radius: 0.45,
    node-stroke: navy + 1pt,
    edge-stroke: rgb("#087e78") + 1.1pt,
    edge-label: e => e.display-label)
  ```)

  Because each edge supplies its own `mom` statement, the single default
  template `"$#mom^2$"` expands cleanly to $p^2$, $q^2$, and $r^2$.

  #block(sticky: true)[
    ==== Updating a single item

    Graphs in Linnest are immutable, so editing a node or edge returns a
    derived graph while leaving the original intact for side-by-side
    comparison. Both `update-node-data` and `update-edge-data` accept either
    a replacement dictionary or a callback `(data, record) => ...` that can
    inspect the current data alongside structural fields.
  ]

  #example(```typ
  #let g = build({
    node(<a>, label: [a], pos: pos(x: 0, y: 0))
    node(<b>, label: [b], pos: pos(x: 4, y: 1.4))
    node(<c>, label: [c], pos: pos(x: 4, y: -1.4))
    edge(source(<a>), <ab>, sink(<b>), label: [$p$])
    edge(source(<a>), <ac>, sink(<c>), label: [$q$])
  })
  #let next = update-node-data(g, <b>, (label: [B]))
  #let next = update-edge-data(next, <ab>, (data, e) => (
    label: [#data.label$'$], ink: rgb("#087e78"),
  ))
  #let panel(g) = draw(g, unit: 21pt, node-radius: 0.34,
    node-stroke: navy + 1pt,
    edge-style: e => (stroke: e.at("ink", default: navy) + 1.2pt),
    edge-label: e => e.label, edge-label-style: (anchor: "south", padding: 0.4))
  #grid(columns: 3, align: horizon, gutter: 1.5em, panel(g), [$arrow.r$], panel(next))
  ```)

  In `next`, the upper vertex displays `B` while keeping its identifier
  `<b>`, and `<ab>` primes its original label to $p'$ and turns teal—while
  `g` remains completely unchanged.

  #block(sticky: true)[
    ==== External half-edges

    Both `source(..)` and `sink(..)` accept a node reference together with
    optional `name`, `id`, `statement`, and `compass` arguments; because the
    constructor itself records direction, no separate `flow` flag is needed.
    Omitting one half creates an external leg whose missing endpoint appears
    as `none` when you inspect `edges(g)`.
  ]

  #example(```typ
  #let g = build({
    node(<a>, pos: pos(x: 0, y: 0))
    node(<b>, pos: pos(x: 4, y: 1.4))
    node(<c>, pos: pos(x: 4, y: -1.4))
    edge(<in>, sink(<a>), pos: pos(x: -2.4, y: 0))
    edge(source(<a>, name: <h1>, id: 0), <ab>, sink(<b>, id: 1))
    edge(source(<a>), <ac>, sink(<c>))
    edge(source(<b>), <out>, pos: pos(x: 6.4, y: 1.4))
  })
  #let id(h) = if h == none [–] else [$h_(#h.hedge)$]
  #grid(columns: 2, gutter: 1em, align: horizon,
    draw(g, unit: 18pt, node-radius: 0.4,
      node-label: n => str(n.name), node-stroke: navy + 1pt,
      edge-label: e => str(e.edge.name),
      edge-label-style: e => if e.ext { (:) } else {
        (anchor: "south", padding: 0.45)
      },
      source-style: (stroke: navy + 1.2pt),
      sink-style: (stroke: rgb("#087e78") + 1.2pt)),
    table(columns: 3, align: center, inset: 4pt, stroke: 0.4pt + silver,
      [*Edge*], [*Source*], [*Sink*],
      ..edges(g).map(e => (str(e.name), id(e.source), id(e.sink))).flatten()))
  ```)

  Reading across the table shows the exact correspondence: `<in>` arrives
  at `a` with only a sink, `<out>` leaves `b` with only a source, and the
  dashes mark the absent endpoints (`none`).

  ==== Edge-specific spring lengths

  When a force layout needs extra room along one connection—for example to
  accommodate a long momentum label or emphasize a bridge—the per-edge
  `spring-length` factor multiplies that edge's preferred rest length
  without altering the rest of the graph.

  #example(```typ
  #let ring(stretch) = build({
    for v in (<a>, <b>, <c>, <d>) { node(v, label: str(v)) }
    edge(source(<a>), <ab>, sink(<b>), spring-length: stretch)
    edge(source(<b>), sink(<c>))
    edge(source(<c>), sink(<d>))
    edge(source(<d>), sink(<a>))
  })
  #grid(columns: 2, column-gutter: 2em, row-gutter: 0.55em, align: center + horizon,
    ..(1, 2.5).map(factor => draw(layout(ring(factor)), unit: 12pt, node-radius: 0.6,
      node-stroke: navy + 1pt, edge-style: e => (
        stroke: if e.edge.name == <ab> { rgb("#c46a10") + 1.2pt } else { navy + 1pt },
      ))),
    [Rest length × 1], [Rest length × 2.5])
  ```)

  Although the spring on `<ab>` prefers 2.5 times its baseline length, the
  final separation reflects the balance between that spring, the three
  neighboring edges, and repulsive forces.

  #_note("Spring length and precedence", [
    In every force solver, `graph.edge(..., spring-length: 1.5)` multiplies
    each node-to-control-point rest length on that edge by `1.5`, including
    the doubled rest length on dangling edges. The factor must be positive,
    finite, and dimensionless, and leaves the global `spring.length` as well
    as `"tree"`, `"dot"`, and `"stable-layered"` layouts unchanged.

    An explicit factor takes precedence over a local `spring-length`
    statement, which in turn overrides a default statement; when neither is
    set, the factor defaults to `1`.
  ])

  #block(sticky: true)[
    ==== Combining local and default statements

    Like native data, DOT statements support graph-wide defaults that
    individual edges can selectively override. `graph.build` preserves
    statement strings verbatim until evaluated or transformed with
    `graph.eval-fields` or `graph.map`.
  ]

  #example(```typ
  #let g = build({
    for v in (<a>, <b>, <c>, <d>) { node(v, label: str(v)) }
    edge(source(<a>), sink(<b>), statements: (label: "1"))
    edge(source(<a>), sink(<c>),
      statements: (label: "2", color: "087e78"))
    edge(source(<a>), sink(<d>), statements: (label: "3"))
  }, default-edge-statements: (
    color: "183858", display-label: "$p_(#label)$",
  ))
  #let g = graph.eval-fields(g,
    eval-edge-fields: ("display-label",))
  #draw(layout(g, layout-algo: "dot", spacing: 1.5),
    unit: 16pt, node-radius: 0.45, node-stroke: navy + 1pt,
    edge-style: e => (stroke: rgb(e.color) + 1.2pt),
    edge-label: e => box(fill: white, inset: (x: 4pt, y: 3pt),
      text(fill: rgb(e.color), e.display-label)))
  ```)

  All three branches inherit the shared `display-label` formula, while only
  the middle edge overrides `color`, turning both its stroke and its label
  teal.
]

#let placement-concepts = [
  === Placements

  Automatic layout is often most useful when combined with a few geometric
  anchors. `graph.pos` attaches absolute coordinates or relative offsets to
  any node or edge control point: by default (`mode: "pin"`), the solver
  holds those coordinates fixed, whereas `mode: "start"` supplies an initial
  guess that relaxation is free to move.

  #example(```typ
  #let g = build({
    node(<a>, pos: pos(x: -2.5, y: 0))
    node(<c>, pos: pos(ref: <a>, dx: 5, dy: 0))
    node(<d>, pos: pos(x: -1, y: -1.5, mode: "start"))
    edge(source(<a>), <ac>, sink(<c>), pos: pos(x: 0, y: 1.2))
    edge(source(<c>), sink(<d>))
    edge(source(<d>), sink(<a>))
  })
  #let panel(g) = draw(g, unit: 18pt, node-radius: 0.4,
    node-label: n => str(n.name),
    node-stroke: navy + 1pt, edge-stroke: navy + 1pt,
    node-style: n => (fill: if n.name == <d> { rgb("#ffcf73") } else { white }),
    subgraph: subgraph.select(g, edges: (<ac>,)),
    subgraph-edge-style: (stroke: rgb("#a3e4d7") + 5pt))
  #grid(columns: 2, align: center + top, gutter: 1em,
    [Initial positions], [After relaxation],
    panel(layout(g, steps: 0, epochs: 0)), panel(layout(g)))
  ```)

  Because `c` is anchored five units right of `a` and `<ac>` has a pinned
  control point, the upper arch stays locked in place while the force
  solver centers the unpinned vertex `d` below it.

  #_note("Per-axis constraints", [
    `graph.pin(value)` and `graph.start(value)` override `mode` for one
    axis at a time. Pinning both x and y on every element supplies complete
    coordinates that `draw` can render directly without a layout pass.
  ])

  #block(sticky: true)[
    ==== Starting in three dimensions

    When two parts of a graph start on top of one another in the plane, a
    force solver can get trapped in an unnecessary crossing. Giving vertices
    or edge control points an initial `z` coordinate lets them pass over one
    another in three dimensions before flattening smoothly back into the
    plane.
  ]

  #example(```typ
  #let g = parse("digraph {
    a [pos=\"-3,0\"]; b [pos=\"3,0\"]; c [pos=\"-2,-1\"]; d [pos=\"2,-1\"]
    a -> b; b -> d; d -> c; c -> a
  }").first()
  #let upper(n) = n.name in (<a>, <b>)
  #let lifted = graph.map(g,
    node: n => (pos: pos(z: start(if upper(n) { 2 } else { -2 }))))
  #let profile = graph.map(lifted, node: n => (
    pos: pos(x: n.pos.x, y: float(n.statements.pos-z))))
  #let panel(g) = draw(g, unit: 16pt, node-radius: 0.45,
    node-label: n => str(n.name),
    node-stroke: navy + 1pt, edge-stroke: navy + 1pt,
    node-style: n => (fill: if upper(n) { rgb("#a3e4d7") } else { rgb("#ffcf73") }))
  #grid(columns: 2, align: center + horizon, gutter: 1em,
    panel(layout(profile, steps: 0, epochs: 0)), panel(layout(lifted)),
    [Profile at $z = plus.minus 2$], [Final $x,y$ view])
  ```)

  To visualize the starting depth, the left panel plots `pos-z` along the
  vertical axis, while the solver itself runs on `lifted` and flattens the
  teal ($z = +2$) and amber ($z = -2$) pairs cleanly into a single plane.

  A patch specifying only `z` preserves existing x and y coordinates,
  constraints, partial-position flags, and automatic midpoint estimates;
  conversely, a patch omitting `z` leaves depth untouched. Use
  `graph.pos(z: graph.pin(2))` to fix the raw depth or
  `graph.pos(z: graph.start(2))` for a movable initial value—a bare
  `graph.pos(z: 2)` follows `mode`, which defaults to `"pin"`. All three
  axes require finite numbers in layout units.

  In DOT statements, depth is stored as `"pos-z"` (numeric text) and
  `"pos-z-mode"` (`"pin"` or `"start"`). Relative options (`ref`, `dx`,
  `dy`) apply only to x and y; depth groups, relative depth references, and
  `dz` are unsupported.

  #_note("Effective depth", [
    During relaxation the force solver smoothly scales the effective depth
    down to zero, even for pinned raw depths, so the final `pos` always
    contains only x and y. Depth never affects drawing order or crossing
    styles, and non-force layout backends ignore `z`.
  ])

  #block(sticky: true)[
    ==== Coordinate groups

    Diagrams frequently require vertices or external legs to line up
    horizontally or vertically without hard-coding exact coordinates.
    `graph.group` ties nodes or edge control points together on a single
    axis while leaving the shared coordinate free for the solver to
    optimize—suited for aligning incoming and outgoing scattering legs into
    aligned columns and rows.
  ]

  #example(```typ
  #let leg(col, row) = pos(
    x: group(col, side:
      if col == "in" { "-" } else { "+" }),
    y: group(row),
  )
  #let g = build({
    for v in (<a>, <b>, <c>, <d>) { node(v) }
    edge(<p1>, sink(<a>), pos: leg("in", "top"),
      label: [$p_1$])
    edge(<p2>, sink(<b>), pos: leg("in", "bottom"),
      label: [$p_2$])
    edge(source(<c>), <p3>, pos: leg("out", "top"),
      label: [$p_3$])
    edge(source(<d>), <p4>, pos: leg("out", "bottom"),
      label: [$p_4$])
    edge(source(<a>), sink(<c>))
    edge(source(<b>), sink(<d>))
    edge(source(<a>), sink(<b>))
    edge(source(<c>), sink(<d>))
  })
  #draw(layout(g, external-pull: 1, spacing: 0.5),
    unit: 15pt, node-radius: 0.48,
    node-label: n => str(n.name),
    node-stroke: navy + 1pt,
    edge-style: e => (
      stroke: if e.ext { rgb("#087e78") + 1.2pt }
        else { navy + 1pt },
    ), draw-after: (g, _) => {
      let tips = edges(g).filter(e =>
        e.source == none or e.sink == none)
      for e in tips {
        let side = if e.source == none { "east" }
          else { "west" }
        cetz.draw.content((e.pos.x, e.pos.y),
          e.data.label, anchor: side, padding: 0.35)
      }
      let (a, b) = (tips.first().pos, tips.last().pos)
      cetz.draw.rect((a.x, a.y), (b.x, b.y),
        stroke: (paint: rgb("#c46a10"),
          dash: "dotted", thickness: 0.7pt))
    })
  ```)

  The dotted rectangle highlights the alignment: both incoming legs share
  one x coordinate on the left (`side: "-"` restricts the group to
  non-positive values), both outgoing legs share one on the right
  (`side: "+"` restricts it to non-negative values), and each matching pair
  ($p_1, p_3$ and $p_2, p_4$) shares a horizontal row.

  In force and annealing layouts each group contributes a single degree of
  freedom along its axis, so springs and repulsion act on the group as a
  whole. When several members specify a `start` value, their mean sets the
  group's initial position.

  #block(sticky: true)[
    ==== Specifying positions in DOT

    In Graphviz DOT, `pos="x,y"` provides a starting coordinate and
    `pos="x,y!"` pins it. Linnest extends this syntax with relative
    references and independent per-axis pins or groups:
  ]

  ```dot
  digraph {
    a [id=0 pos="0,0!"]
    b [id=1 pos="ref(node:0)+4,0!"]
    a -> b [id=0 pos="ref(node:1)+0,1!"]
    b -> c [id=1 pos="ref(edge:0)+1,0!"]
    c [id=2 pos="x:2!"]
    d [id=3 pos="x:2!,y:1"]
    ext [style=invis]
    ext -> a [id=2 pos="x:@-left!,y:@edge0!"]
  }
  ```

  In the per-axis form, `!` pins only the coordinate it immediately
  follows, so `x:2!,y:1` fixes x at 2 while leaving y free to relax from 1.

  #_note("DOT references and groups", [
    `ref(node:0)` and `ref(edge:0)` require explicit numeric IDs; neither
    names nor implicit edge order can serve as references. A group such as
    `@edge0` requires the constraint marker `!`, and the prefixes `@+name`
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

  Every style option on `draw` accepts either a static dictionary for a
  uniform look or a callback that computes styles from each node or edge
  record. Because source and sink half-edges have separate style hooks,
  their strokes can vary independently of the edge label and its color.

  #example(```typ
  #let g = build({
    node(<a>, pos: pos(x: 0, y: 0))
    node(<b>, pos: pos(x: 4, y: 1.8))
    node(<c>, pos: pos(x: 4, y: -1.8))
    node(<d>, pos: pos(x: 8, y: 0))
    edge(source(<a>), sink(<b>), label: [$p$],
      statements: (color: "ae5608"))
    edge(source(<b>), sink(<d>), label: [$p'$],
      statements: (color: "ae5608"))
    edge(source(<a>), sink(<c>), label: [$q$],
      statements: (color: "6743a5"))
    edge(source(<c>), sink(<d>), label: [$q'$],
      statements: (color: "6743a5"))
  })
  #draw(g, unit: 16pt, node-radius: 0.45,
    node-stroke: navy + 1pt,
    node-label: n => str(n.name),
    source-style: (stroke: navy + 1.2pt),
    sink-style: (stroke: rgb("#087e78") + 1.2pt),
    edge-label: e => text(fill: rgb(e.color), e.label),
    edge-label-style: e => (
      anchor: if e.eid < 2 { "south" } else { "north" },
      padding: 0.4,
    ))
  ```)

  Every edge record merges `scope`, DOT statements, half-edge records, and
  the edge index `eid`, so `edge-label` can read the `color` statement
  directly as `e.color` while the source and sink callbacks color the
  two halves of each edge navy and teal. CeTZ aligns each label's `anchor`
  with its layout position, so returning `"south"` for the upper path and
  `"north"` for the lower path keeps both pairs outside the diamond.

  ==== Drawing bounds and overlays

  To frame a diagram or attach annotations that adapt automatically to the
  solved layout, pass a callback to `draw-after`. Linnest calls it with
  the positioned graph and its bounding box before applying overlays or
  canvas padding.

  #example(```typ
  #let g = parse("digraph { a -> b; a -> c; b -> d; c -> d }").first()
  #let frame(g, bounds) = cetz.draw.rect(
    (bounds.left - 0.4, bounds.bottom - 0.4),
    (bounds.right + 0.4, bounds.top + 0.4),
    stroke: (paint: rgb("#087e78"), thickness: 1pt, dash: "dashed"),
    radius: 0.25,
  )
  #grid(columns: 2, gutter: 1em, align: center + horizon,
    ..("dot", "force").map(algo => draw(layout(g, layout-algo: algo),
      unit: 14pt, node-radius: 0.51,
      node-label: n => str(n.name), node-stroke: navy + 1pt,
      edge-stroke: navy + 1pt, draw-after: frame)),
    [Ranked], [Force-directed])
  ```)

  The fields `left`, `right`, `top`, `bottom`, `width`, and `height` are
  measured in graph units with `top` at the largest y coordinate. They
  enclose all node shapes, edge curves, and label boxes (excluding extra
  stroke thickness), and all six fields are zero for an empty drawing.
  `draw-after` also accepts an array of CeTZ elements or `none`; overlays
  share the graph's `unit` and may enlarge the canvas without shifting the
  diagram.

  #_note("Overlay clearance", [
    Pass the same callback to `label-avoid` and `draw-after` to reserve
    space for cuts, seam rays, punctures, and counterterms during label and
    momentum arrow placement. `label-avoid` also accepts an explicit
    obstacle dictionary.
  ])

  For coils and waves, automatic placement of labels and momentum arrows
  defaults to an offset of `0.48 + amplitude`. Two additional edge-style
  fields refine the search for uncluttered positions:

  - `label-arrow-avoid-edges` checks arrow shafts against neighboring edge
    strokes (default `false`).
  - `label-gap-tiers` lists fallback normal offsets tested before accepting
    an overlap (default `()`).

  The physics edge style enables both for momentum arrows.

  #block(sticky: true)[
    ==== Mark orientation

    In a half-edge graph, an edge can be directed forward, reversed, or left
    undirected. Setting `mark-orientation: "edge"` lets a single mark
    definition adapt automatically to all three cases when applied to both
    halves of a paired edge.
  ]

  #example(```typ
  #let g = build({
    node(<a>, pos: pos(x: 0, y: 0))
    node(<b>, pos: pos(x: 5, y: 2))
    node(<c>, pos: pos(x: 5, y: -2))
    edge(source(<a>), <default>, sink(<b>),
      orientation: "default")
    edge(source(<a>), <reversed>, sink(<c>),
      orientation: "reversed")
    edge(source(<b>), <undirected>, sink(<c>),
      orientation: "undirected")
    edge(source(<b>), <out>, pos: pos(x: 8, y: 2))
  })
  #let arrow = (
    stroke: rgb("#087e78") + 1.2pt,
    mark: (end: (symbol: ">", fill: navy,
      anchor: "center"), scale: 0.85),
    mark-position: "center-if-dangling",
    mark-orientation: "edge",
  )
  #draw(g, unit: 15pt, node-radius: 0.48,
    node-label: n => str(n.name), node-stroke: navy + 1pt,
    source-style: arrow, sink-style: arrow,
    edge-label: e => str(e.edge.name),
    edge-label-style: e => (
      anchor: ("south", "north", "west", "west").at(e.eid),
      padding: 0.55,
    ))
  ```)

  Default edges place the arrowhead on the source half, reversed edges move
  it onto the sink half pointing backward, and undirected edges suppress it
  entirely. Using `mark-position: "center-if-dangling"` keeps paired-edge
  marks at the midpoint split while centering marks on external legs; for
  arbitrary placement along a straight or patterned path, pass `"center"`
  or a ratio in `0..1`, optionally shifted by a signed arc length
  `mark-shift`.

  #_note("Arrowheads on curved paths", [
    Each arrowhead spans a chord of the underlying curve, or _carrier_. For
    triangle and straight heads, the tip and base center lie directly on
    the curve, while other marks use their declared tip and base anchors. A
    centered head straddles the requested arc position, so its chord
    midpoint can sit slightly off the curve on tight bends.
  ])

  Near an endpoint the sampling window shifts inward, and on a very short
  carrier the head compresses lengthwise while preserving its width and
  stroke thickness. Interior marks draw over the unshortened curve; when
  shortening is enabled, the shaft terminates at the inner contact of a
  filled head or at the tip of a straight open head.
]

#let domain-style-concepts = [
  #block(sticky: true)[
    === Domain styles and templates

    Rather than repeating stroke and arrow dictionaries on every figure, a
    style callback can translate semantic domain data into a uniform visual
    language across an entire document. In the pipeline below, a single
    `kind` attribute separates triggering events from completion dependencies.
  ]

  #example(```typ
  #let kinds = (
    dependency: (stroke: (paint: navy, dash: "dashed",
      thickness: 1pt)),
    event: (stroke: rgb("#087e78") + 1.2pt, mark: (end: ">"),
      mark-position: "center", mark-orientation: "edge"),
  )
  #let g = build({
    for v in (<push>, <build>, <test>, <ship>) {
      node(v, label: str(v))
    }
    edge(source(<push>), sink(<build>), kind: "event")
    edge(source(<push>), sink(<test>), kind: "event")
    edge(source(<build>), sink(<ship>), kind: "dependency")
    edge(source(<test>), sink(<ship>), kind: "dependency")
  })
  #context {
    let styled = graph.style(g, unit: 15pt,
      node-style: (stroke: navy + 1pt),
      edge-style: e => kinds.at(e.kind))
    draw(layout(styled, layout-algo: "stable-layered",
      tree-dx: 1.6, tree-dy: 1.1))
  }
  ```)

  A `push` triggers both jobs along solid teal arrows, while `ship` waits
  on both prerequisites along dashed navy lines. Because styling reads
  directly from edge data, changing a relationship's `kind` updates its
  visual role without touching the topology.

  ==== A style for Feynman diagrams

  Linnest's physics template maps a `particle` field to propagator curves
  (fermions, wavy photons, coiled gluons, or dashed scalars) and turns a
  `momentum` field into a parallel momentum arrow with an automatically
  placed label.

  #_note("Feynman template imports", [
    The Typst Universe bundle excludes the example templates. Copy
    `crates/linnest/typst/examples/map-style.typ` from the GammaLoop
    repository next to your document and import `"map-style.typ"`. This
    manual imports `"../examples/map-style.typ"` relative to `docs/`.
  ])

  In the vertex correction below, a fermion enters with momentum $p$ and
  leaves with $q$, while a wavy photon carrying $k$ bridges vertices `a`
  and `c` across the emission of an external photon with momentum $p - q$
  at `b`.

  #example(```typ
  #import "../examples/map-style.typ" as feynman
  #let g = build({
    for v in (<a>, <b>, <c>) { node(v) }
    edge(<in>, sink(<a>), momentum: [$p$])
    edge(source(<a>), sink(<b>), momentum: [$p - k$])
    edge(source(<b>), sink(<c>), momentum: [$q - k$])
    edge(source(<a>), sink(<c>), particle: "a", momentum: [$k$])
    edge(source(<b>), <photon>, particle: "a",
      momentum: [$p - q$])
    edge(source(<c>), <out>, momentum: [$q$])
  })
  #context {
    let styled = graph.style(g, ..feynman.graph-style(
      unit: 13pt, line-width: 1pt, node-radius: 0.54,
      momentum-line-width: 0.6pt,
    ))
    draw(layout(styled, layout-algo: "impred", spacing: 1.35),
      node-label: n => text(white, str(n.name)),
      ..feynman.draw-style, padding: 0.25)
  }
  ```)

  Calling `feynman.graph-style(...)` records measurements and stroke widths
  on the graph before layout so that `draw` can reuse them alongside
  `..feynman.draw-style`. Because `feynman.graph-style` is a function, the
  parentheses are required even when accepting all defaults:

  - `unit: 1.35` sets one graph unit to `1.35em` in the current text style
    (an absolute length such as `13pt` also works).
  - `node-radius: 0.08` sets the visible vertex radius in graph units.
  - `line-width: 0.5pt` sets the stroke thickness of ordinary particle lines.
  - `node-line-width: auto` matches `line-width` for vertex outlines.
  - `massive-line-width: auto` uses `2 * line-width` for scalars and ghosts.
  - `fermion-arrow-line-width: auto` uses `0.4 * line-width` for the
    fermion arrowhead outline.
  - `momentum-line-width: auto` uses `0.8 * line-width` for both the
    momentum shaft and its arrowhead.

  Stroke widths are physical Typst lengths independent of `unit` and
  `node-radius`, producing `0.5pt` ordinary strokes, `1pt` scalar/ghost
  strokes, `0.2pt` fermion arrowheads, and `0.4pt` momentum strokes by
  default. Each configuration stores its resolved presets (`node-style`,
  `fermion`, `particles`, `momentum-stroke`, and `momentum-mark`) under
  `scope.feynman`, while bare calls to `feynman.node-style` or
  `feynman.edge-style` fall back to the defaults. Particle names `"a"` /
  `"photon"`, `"g"` / `"gluon"`, and `"scalar"` / `"ghG"` select photon,
  gluon, and scalar styles; all other names default to fermions, and hidden
  nodes take zero radius with no fill or stroke.

  ==== Momentum annotations

  The `momentum` helper fine-tunes arrow and label geometry on individual
  edges while inheriting every unspecified field. You can also toggle
  `show-momentum: false` on an edge—or patch it after layout with
  `graph.map`—to hide an annotation without disturbing the solved geometry,
  since hidden labels still participate in layout.

  #example(```typ
  #import "../examples/map-style.typ" as feynman: momentum
  #let g = build({
    for v in (<a>, <b>, <c>) { node(v) }
    edge(<in>, sink(<a>), momentum: [$p$])
    edge(source(<a>), sink(<b>), momentum: [$p - k$], ..momentum(side: "right"))
    edge(source(<b>), sink(<c>), momentum: [$q - k$])
    edge(source(<a>), sink(<c>), particle: "g", momentum: [$k$],
      ..momentum(offset: 0.5, length: 1.2, label: (gap: 0.2)))
    edge(source(<b>), particle: "a", momentum: [$p - q$])
    edge(source(<c>), <out>, momentum: [$q$])
  })
  #context {
    let placed = layout(graph.style(g, ..feynman.graph-style(
      unit: 13pt, line-width: 1pt, node-radius: 0.54, momentum-line-width: 0.6pt,
    )),
      layout-algo: "impred", spacing: 1.35)
    let panel(g) = draw(g, node-label: n => text(white, str(n.name)),
      ..feynman.draw-style, padding: 0.25)
    let quiet = graph.map(placed, edge: (out: (show-momentum: false)))
    grid(columns: 2, align: center + horizon, gutter: 1em,
      panel(placed), panel(quiet),
      [All momenta], [Hide the outgoing $q$])
  }
  ```)

  #_note("Selective momentum labels", [
    `show-momentum` defaults to `true`. To annotate only a few edges, set
    `default-edge-data: (show-momentum: false)` on `graph.build` and enable
    `show-momentum: true` on those edges. Cut fragments inherit the flag as
    part of their edge data, and `feynman.draw-style`'s `edge-style`
    callback no longer accepts a `show-momentum` parameter.
  ])

  By default the shared physics style uses `momentum-arrow-offset: 0.35`,
  `momentum-arrow-length: 1.4`, and `momentum-arrow-ratio: 0.5`, capping
  arrows on short edges at half the offset curve's arc length (pass
  `ratio: none` for an uncapped absolute length). During label annealing,
  each arrow and its text slide together along the carrier; the solver can
  flip an automatic side or adjust neighboring annotations simultaneously,
  subject to keeping the entire arrow on the carrier:

  - Set `side: "left"` or `"right"` to fix the side while still allowing
    the pair to slide.
  - Set `label: (slide: false)` or specify an explicit label anchor to pin
    both positions.
  - Set `momentum-label-shift` independently of `momentum-arrow-shift` to
    offset text relative to its arrow; unless `momentum-label-slide: false`
    pins them, the search adds the same displacement to both.

  Importing `momentum as mom` from `examples/map-style.typ` offers a
  concise shorthand—for example,
  `mom(side: "right", length: .7, shift: -.4, label: (gap: .2, shift: -.75, anchor: "south-west"))`
  expands directly into the corresponding `momentum-arrow-*` and
  `momentum-label-*` fields. Arrow options are `side`, `offset`, `length`,
  `ratio`, and `shift`, while the nested `label` dictionary accepts `gap`,
  `shift`, `anchor`, `slide`, and `side`. Partial patches such as
  `mom(label: (gap: .2))` merge cleanly into `edge(..)` and compute
  placement independently of stroke width.

  ==== Labels at free ends

  On a dangling edge without an explicit `label-pos`, Linnest measures the
  label box (accounting for anchor, padding, and rotation) and slides it
  along the outward tangent until its nearest edge clears the rendered tip
  by `external-label-gap` (default `0.25` canvas units). The gap must be
  non-negative, and even at `0` the box remains outside the endpoint;
  explicit positions, layout-generated coordinates, and path-attached
  labels always take precedence. Python graphs, Feynman diagrams, and
  process schematics follow the same rule, though the native SVG renderer
  for Python displays uses the default clearance and rejects custom
  `external-label-gap` values.

  ==== Multiple strokes on one edge

  When an edge needs more than a single curve—such as a momentum arrow, a
  highlight band, or a double-line propagator—an edge-style callback can
  return an array of style dictionaries drawn in order. Setting `offset`
  on a layer (or `edge-offset` globally on `draw`) builds a parallel
  carrier along the bend.

  #example(```typ
  #let g = build({
    node(<a>, pos: pos(x: 0, y: 0))
    node(<b>, pos: pos(x: 6, y: 0))
    node(<c>, pos: pos(x: 3, y: -1.6))
    edge(source(<a>), <ab>, sink(<b>), pos: pos(x: 3, y: 1.2))
    edge(source(<a>), sink(<c>))
    edge(source(<c>), sink(<b>))
  })
  #let base = (stroke: navy + 1pt)
  #let active = (
    offset: 0.35, length: 2.8, ratio: 0.5,
    resolve-length: "min", shift: 0.3,
    stroke: rgb("#087e78") + 1.2pt, mark: (end: ">"),
    label: [active], label-side: "left", label-gap: 0.25,
  )
  #draw(g, unit: 18pt, node-radius: 0.4,
    node-label: n => str(n.name), node-stroke: navy + 1pt,
    edge-style: e => if e.edge.name == <ab> {
      (base, active)
    } else { base })
  ```)

  On the upper arc, the navy base curve runs from `a` to `b` while the
  shorter teal arrow rides a parallel curve shifted toward `b` by
  `shift: 0.3`. Linnest computes the parallel offset before applying
  patterns or marks and trims the shifted path to clear the fitted node
  circles.

  #_note("Arc length on offset paths", [
    Offsetting a curved edge changes its arc length. Linnest measures
    trims, shifts, and shortening distances along the offset carrier—the
    curve that actually carries the decoration.
  ])

  On any layer, `length` (global `edge-length`) trims symmetrically to a
  fixed arc length while `ratio` (global `edge-ratio`) requests a fraction
  of the full offset path. When both are set, `resolve-length` (global
  `edge-resolve-length`) chooses between them:

  - `"min"` or `"shorter"` takes the shorter target (the default).
  - `"max"` or `"longer"` takes the longer target.
  - `"length"` or `"fixed"` uses the absolute length.
  - `"ratio"` or `"relative"` uses the fractional length.
  - `"none"` or `"full"` retains the entire offset path.
  - A custom function receives `(offset-path-length, length, ratio)`.

  A signed `shift` slides a finite layer along its offset carrier toward
  the end (clamped at the endpoints), and compatible source and sink layers
  with a centered mark share a single mark that moves with `shift`. Passing
  `offset-side: "label"` chooses the sign of `offset` automatically so the
  parallel stroke sits on the same side as the edge label.

  ==== Labels attached to strokes

  A layer's `label-shift` (default `0`) moves its attached label along the
  derived path independently of the stroke, placing the reference point at
  arc length `clamp(path-length / 2 + label-shift, 0, path-length)`.
  `label-side: "left"` and `"right"` are oriented relative to the path
  direction at that point, while `auto` inherits the side selected by
  ordinary edge-label layout. An attached label replaces the visible edge
  label, though the ordinary label can still inform layout sizing and side
  selection without introducing a duplicate collision constraint.

  #_note("Automatic clearance and explicit anchors", [
    When `label-style.anchor` is omitted, `auto`, or `"auto"`, Linnest
    centers the label and pushes it outward along the normal until its
    measured CeTZ box clears the finite path by `label-gap`, accounting for
    text bounds, wrapping, padding, and rotation.

    Supplying an explicit anchor (including `"center"`) places that anchor
    directly at `label-gap` along the chosen normal, bypassing box
    correction and potentially allowing overlap. Both modes clamp negative
    gaps to zero.
  ])

  Remaining `label-style` entries pass straight to CeTZ. In the Feynman
  template, `momentum-label-anchor` follows the same rules (`auto` for
  measured box clearance, or an explicit anchor such as `"east"`), and
  `momentum-label-gap` sets the clearance in graph units.

  Clearance tests approximate each curve adaptively and ensure that
  momentum text clears both its finite arrow and its parent edge (when the
  parent edge dominates, the gap to the arrow may exceed the nominal
  value; extensions past the endpoints are ignored). Collision checks treat
  text boxes, shafts, and arrowheads separately, include fixed offset
  arrows as obstacles, and share collision padding and debug boxes with
  ordinary edge labels. For ordinary edges, only genuine intersections
  between the painted stroke envelope and the measured text box count as
  collisions—excluding `label-collision-padding` and adding no repulsion
  band—while node boxes, neighboring labels, and self-loop bends keep their
  clearances. Dashed strokes are treated as continuous so dash phase never
  perturbs label placement.

  ==== Overriding a style locally

  Individual edges accept a local `style: (...)` patch or a callback over
  the full post-layout drawing record. Setting `style: auto` delegates to
  the `edge-style` passed to `draw`, while `style: none` suppresses
  rendering without removing the edge from the graph. Custom templates can
  bundle these conventions inside a `render(config)` export, whose extra
  options are interpreted by the calling application.

  ==== Keeping a pattern continuous

  Linnest applies waves, zigzags, and coils to the entire continuous edge
  before splitting by half-edge color or cutting crossing gaps. Because
  split positions are measured in arc length along the carrier—even where
  a coil loops backward—segment joins, color changes, and gaps all preserve
  phase, endpoint taper, and coil fit. Source and sink halves share one
  decoration whenever their carrier and pattern geometry match (including
  a single shared sign for `offset-side: "label"`); differing patterns or
  offsets generate independent curves.

  ==== Fitting a coil to its endpoints

  The gluon preset in `examples/map-style.typ` turns on
  `pattern-natural-endpoints` (which defaults to `false` in Linnest). On
  any complete, continuous `"coil"`, `"helix"`, or `"spring"` with both
  ends anchored, Typst constructs a fitted `kurvst.coil` dictionary for the
  path length and applies it in one pass: a half-integer number of periods
  maintains full amplitude with inward-facing endpoint phases and exact
  joins, requiring no taper, stubs, or connectors.

  #_note("Phase and endpoint constraints", [
    Natural endpoints override `pattern-phase`, bypass integer `pattern-fit`,
    and ignore `pattern-endpoint-slope` (`endpoint-ramp: false`). On curved
    carriers, the coil applies local tangent and normal offsets without
    resampling at a corrected arc distance.
  ])

  Automatic fitting requires a built-in pattern name; alternatively, leave
  the flag off and pass a pre-fitted dictionary directly as `pattern` with
  matching `pattern-*` settings (see _Path Patterns_ in the Kurvst manual).
  To restore the older tapered gluon look, set
  `pattern-natural-endpoints: false`: the taper spans 75% of a wavelength
  (capped at half the path length) with a squared longitudinal envelope and
  no straight end stubs, governed by three options:

  - `pattern-fit: true` adjusts `pattern-wavelength` to fit the nearest
    whole number of periods along a complete edge.
  - `pattern-phase` sets the starting phase in radians (`calc.pi / 2`
    matches the coil phase at both endpoints).
  - `pattern-endpoint-slope` ranges from `0` (tangential join, the default)
    to `3` (`1` yields an angled join); the exact exit angle also depends
    on phase, amplitude, and wavelength, while the endpoints stay fixed.

  ==== Opening a gap at a crossing

  Because every paired edge is a Kurvst path split at `edge.pos`, setting
  `edge-split-gap` on `draw` (or `split-gap` on a layer) opens a centered
  gap at the midpoint while keeping waves and coils in phase across the
  break. Both `edge-halves` and `to-cetz-edge-halves` accept `split-gap`,
  and `edge-halves` reports the effective gap if either half is too short.

  When two edges cross away from their midpoints, `crossing-under` names
  the bridge edge that passes over the interrupted layer.

  #example(```typ
  #let g = build({
    node(<a>, pos: pos(x: 0, y: 0))
    node(<b>, pos: pos(x: 5, y: 2.5))
    node(<c>, pos: pos(x: 0, y: 2.5))
    node(<d>, pos: pos(x: 5, y: 0))
    edge(source(<a>), <bridge>, sink(<b>))
    edge(source(<c>), <tunnel>, sink(<d>))
  })
  #let panel(gap) = draw(g, unit: 18pt, node-radius: 0.4,
    node-label: n => str(n.name), node-stroke: navy + 1pt,
    edge-style: e => if e.edge.name == <bridge> { (stroke: navy + 1.2pt) }
      else { (stroke: rgb("#087e78") + 1pt, pattern: "coil",
        pattern-amplitude: 0.15, pattern-wavelength: 0.45,
        crossing-under: <bridge>, crossing-gap: gap) })
  #grid(columns: 2, align: center, gutter: 1em,
    panel(0), panel(0.9), [No gap], [Coil passes underneath])
  ```)

  Kurvst locates each transverse intersection of the carriers and removes
  the corresponding arc-length interval from the finished decoration,
  keeping the coil phase uninterrupted across the gap while placing any
  edge mark once on the uncut carrier. `crossing-under` accepts either an
  edge label such as `<bridge>` or a numeric edge ID regardless of draw
  order, with a default `crossing-gap` of `0.55`. Both dangling and paired
  layers are supported; on a paired edge, the two halves may use different
  paints as long as they share the carrier, pattern geometry, target, and
  gap.

  #_note("Crossing requirements", [
    A shared vertex alone never creates a gap. Self-references, unknown
    targets, or invisible targets raise an error, and a layer with a
    crossing gap cannot participate in a subgraph underlay.
  ])

  ==== Endpoint tangents

  External legs follow a bent route by default (`edge-dangling-tangent: auto`),
  but setting `edge-dangling-tangent` (or a layer's `dangling-tangent`) to
  `"horizontal"` or `"vertical"` aligns the free tip cleanly with the axes
  without disabling `bend`. Only dangling edges use `bend`; paired edges
  follow a Hobby curve through source, `edge.pos`, and sink controlled by
  `edge-omega`, with optional exit directions via `source-anchor` and
  `sink-anchor` in `edge-style` and handle lengths via
  `anchor-control-distance` (overridable per half in `source-style` and
  `sink-style`, or `auto`).

  Tangent constraints and midpoint gaps act independently, so an individual
  branch can suppress a global `edge-split-gap` with `split-gap: 0`.

  #example(```typ
  #let g = build({
    node(<a>, pos: pos(x: 0, y: 0))
    node(<b>, pos: pos(x: 4, y: 1.3))
    node(<c>, pos: pos(x: 4, y: -1.3))
    edge(source(<a>), <wave>, sink(<b>))
    edge(source(<a>), <whole>, sink(<c>), gap: 0)
    edge(source(<b>), pos: pos(x: 7, y: 0.6), bend: 0.6)
    edge(source(<c>), pos: pos(x: 7, y: -0.6), bend: -0.6)
  })
  #let half(e) = if e.ext or "gap" in e {
    (stroke: navy + 1.2pt, split-gap: e.at("gap", default: 0))
  } else {
    (stroke: rgb("#087e78") + 1pt, pattern: "wave",
      pattern-amplitude: 0.13, pattern-wavelength: 0.5)
  }
  #let panel(tangent) = draw(g, unit: 16pt, node-radius: 0.45,
    node-label: n => str(n.name),
    node-stroke: navy + 1pt, edge-split-gap: 0.6, edge-dangling-tangent: tangent,
    source-style: half, sink-style: half)
  #grid(columns: 2, align: center, gutter: 1em,
    panel(auto), panel("horizontal"), [Free tangent], [Horizontal tangent])
  ```)

  Comparing the two forks isolates the effect: only the approach of the
  right-hand legs changes, while the upper wavy branch keeps its midpoint
  gap and the lower branch closes it with `gap: 0`.

  #block(sticky: true)[
    ==== Sharing defaults across a graph

    Setting `default-source-data` and `default-sink-data` styles all sources
    and sinks consistently across a graph while allowing exceptional
    endpoints to be overridden locally.
  ]

  #example(```typ
  #let g = build({
    node(<a>, pos: pos(x: 0, y: 0))
    node(<b>, pos: pos(x: 5, y: 1.6))
    node(<c>, pos: pos(x: 5, y: 0))
    node(<d>, pos: pos(x: 5, y: -1.6))
    edge(source(<a>), sink(<b>))
    edge(source(<a>),
      sink(<c>, style: (stroke: rgb("#c46a10") + 1.2pt)))
    edge(source(<a>), sink(<d>))
  }, default-source-data: (style: (stroke: navy + 1.2pt)),
     default-sink-data: (
       style: (stroke: rgb("#087e78") + 1.2pt)))
  #draw(g, unit: 20pt, node-radius: 0.36,
    node-stroke: navy + 1pt, node-label: n => str(n.name))
  ```)

  All three branches inherit navy on their source half and teal on their
  sink half, except for the sink at `c`, whose local `style` turns it
  amber. The same precedence applies to node and edge data, and both
  `graph.map` and `graph.eval-fields` can update these entries after
  construction.

  When exporting with `dot(g)`, graph, node, and edge statements survive
  the round trip verbatim, whereas native Typst content—such as math labels
  or evaluated fields—lives only in the Typst graph and falls back to the
  underlying DOT statement strings upon re-import.

  #example(```typ
  #let g = build({
    for v in (<a>, <b>, <c>) { node(v) }
    edge(source(<a>), sink(<b>), statements: (label: "p"), label: [$p^2$])
    edge(source(<a>), sink(<c>), statements: (label: "q"), label: [$q^2$])
  }, name: "fork", default-edge-statements: (color: "087e78"))
  #let copy = parse(dot(g)).first()
  #let panel(g) = draw(layout(g, layout-algo: "dot", tree-dx: 2.4, tree-dy: 1.8),
    unit: 16pt, node-radius: 0.45,
    node-label: n => str(n.name), node-stroke: navy + 1pt,
    edge-style: e => (stroke: rgb(e.color) + 1.2pt),
    edge-label: e => box(fill: white, inset: 2.5pt, e.label))
  #grid(columns: 2, align: center, gutter: 1em,
    panel(g), panel(copy), [Native labels], [After DOT export and import])
  ```)

  Here the teal strokes persist across `dot(g)` and `parse` because `color`
  is a DOT statement, while the superscripted Typst labels $p^2$ and $q^2$
  revert to the plain DOT strings `"p"` and `"q"`.
]

#let _selection-panel(g, s) = draw(g,
  unit: 2, subgraph: s, edge-stroke: accent + 0.85pt,
  subgraph-edge-style: (stroke: rgb("#ffcc7a") + 5pt),
  node-stroke: accent + 0.8pt,
)

#let graph-query-concepts = [
  === Graph queries

  Filtering a graph by a subgraph preserves its full topology while
  narrowing what you inspect: `edges(g, subgraph: sg)` includes every
  edge with at least one half in `sg` (keeping both available endpoint
  records), and `nodes(g, subgraph: sg)` returns the vertices incident to
  those selected half-edges. Both queries report names as Typst labels when
  present, while `graph.info(g)` returns graph-level metadata.

  ==== Cut origins and boundaries

  After `graph.cut`, every node, edge, and half-edge carries an `origin`
  pointing back to the immediate input graph, and boundary nodes or
  dangling cut edges also carry a `boundary` record. Calling
  `graph.boundaries(view)` returns every boundary endpoint along with its
  current coordinates, reflecting any subsequent layout pass.

  #_note("Auxiliary nodes", [
    `graph.nodes(view)` includes auxiliary boundary nodes. Filter by
    `node.boundary == none` when counting or iterating over only the
    original vertices.
  ])

  ==== Joining two graphs

  `graph.join(left, right, key: "statement")` glues two graphs together by
  pairing dangling half-edges that have opposite flows and matching keys
  (any of `"statement"`, `"compass"`, `"port-label"`, or `"id"`); use
  `graph.join-edges` to match a statement attached to the whole edge
  instead. Matches must be unique within each input and node/edge names
  must not collide across the two graphs, while unmatched half-edges stay
  open. All graph, node, edge, and endpoint data survive the join, with
  values from `left` winning on dictionary key conflicts and supplying the
  resulting name and layout configuration.

  ==== Finding cycles and forests

  Topological queries return ready-to-use subgraph objects bound to the
  graph's structure: `graph.cycles(g)` produces a cycle basis and
  `graph.forests(g)` enumerates spanning forests. Pass any element directly
  to queries, `subgraph` helpers, `layout`, or `draw`.

  #{
    let g = _prelude.samples.diamond
    let loops = _prelude.cycles(g)
    let tree = _prelude.forests(g).first()
    figure(
      _output(_prelude.samples.compare((..loops, tree), _selection-panel.with(g),
        captions: ("First cycle", "Second cycle", "Spanning tree"))),
      caption: [A cycle basis and a spanning tree of the same graph.
        The tree connects every vertex without closing a loop.],
    )
  }
]

#let layout-concepts = [
  === Default diagram layout

  In Typst, `layout(g)` defaults to the general-purpose `"force"` solver,
  whereas Python diagrams, the shared Feynman renderer, and `just draw`
  default to `"impred"`. Passing `layout-algo: "impred"` gives the same
  planarization-first pipeline inside Typst: `linnest.wasm` first builds an
  EC-constrained planar embedding and then runs constrained ImPrEd
  relaxation to refine spacing without breaking crossings, pins, or
  coordinate groups.

  When two vertices are joined by multiple parallel propagators, naive
  attraction pulls them artificially close together. ImPrEd scales the
  attraction on each parallel internal edge by $m^(-b)$, where $m$ is the
  multiplicity and $b$ is `impred-parallel-balance` (default `1`, so a
  doubled edge shares the pull equally; `0` disables the balance).

  #example(```typ
  #let g = build({
    for v in (<a>, <b>, <c>, <d>) { node(v, label: str(v)) }
    edge(<in>, sink(<a>))
    edge(source(<a>), sink(<b>))
    edge(source(<a>), sink(<c>))
    edge(source(<b>), sink(<c>))
    for i in range(2) { edge(source(<b>), sink(<d>), parallel: true) }
    edge(source(<c>), sink(<d>))
    edge(source(<d>), <out>)
  })
  #let panel(balance) = draw(layout(g, layout-algo: "impred",
    impred-parallel-balance: balance, impred-pull: 0.45),
    unit: 14pt, node-radius: 0.51,
    node-stroke: navy + 1pt, edge-style: e => (
      stroke: if "parallel" in e { rgb("#087e78") + 1.2pt } else { navy + 1pt },
    ))
  #grid(columns: 2, align: center + horizon, gutter: 1em,
    panel(0), panel(1), [Full pull ($2 times 1$)], [Shared pull ($2 times 1/2$)])
  ```)

  ==== External ordering and crossings

  During planarization, ImPrEd groups incoming legs on one side of the
  outer face and outgoing legs on the opposite side. Even when the internal
  graph is planar, grouping mixed flows can force a crossing whenever
  incoming legs attach at non-adjacent corners of the box.

  #example(```typ
  #let box-graph(inputs) = build({
    for v in (<a>, <b>, <c>, <d>) {
      node(v, label: str(v))
      if v in inputs { edge(sink(v), ink: rgb("#087e78")) }
      else { edge(source(v), ink: rgb("#c46a10")) }
    }
    edge(source(<a>), sink(<b>))
    edge(source(<b>), sink(<d>))
    edge(source(<d>), sink(<c>))
    edge(source(<c>), sink(<a>))
  })
  #let panel(inputs) = draw(layout(box-graph(inputs), layout-algo: "impred"),
    unit: 14pt, node-radius: 0.51,
    node-stroke: navy + 1pt, edge-style: e => if e.ext {
      (stroke: e.ink + 1.2pt, mark: (end: ">", fill: e.ink, scale: 0.7),
        mark-position: "center-if-dangling", mark-orientation: "edge")
    } else { (stroke: navy + 1pt) })
  #grid(columns: 2, gutter: 1em, align: center + horizon,
    panel((<a>, <c>)), panel((<a>, <d>)), [Adjacent inputs], [Opposite inputs])
  ```)

  Both panels share the exact same internal cycle, yet routing the two teal
  inputs together forces a crossing once they attach at opposite corners
  `a` and `d`. Each edge insertion locally minimizes crossings for the
  current embedding (a heuristic for the global crossing number), and when
  all external legs share one flow direction, Linnest arranges them
  radially instead. During relaxation, a topology-dependent outward pull
  can lengthen external legs and subdivide long external routes.

  #_note("Crossing guarantees", [
    ImPrEd certifies the crossings of the piecewise-linear carrier rather
    than the smooth Hobby curves or coil decorations fitted afterward. The
    default pipeline passes straight from ImPrEd to particle styling and
    joint placement of momentum arrows and labels, without a separate force
    or annealing pass.
  ])

  ==== Making room for labels

  After ImPrEd finishes, a dedicated annealing pass places internal
  particle labels by sliding each label along its carrier and choosing the
  clearer side, enforcing at least `label-gap` (default `0.15`) and
  clearing any coil or wave band of `0.06` plus its amplitude. Enabling
  `impred-labels: true` asks ImPrEd to reserve space earlier during graph
  relaxation by tethering a point beside each measured internal label so
  the annotation pass can favor that side; the `label-layout` models apply
  only to the force solvers.

  ==== Relaxation and cooling

  ImPrEd runs for a nominal budget of `impred-steps` (default `500` ticks),
  using fine steps over the first 20% before scaling displacement and the
  movement cap by `impred-step-scale` (default `2` for faster convergence
  with minor numerical differences; set `1` for the reference schedule).
  Every move respects native constraints, with geometry and refinement
  checkpoints every 25 ticks and progress checkpoints every 100 ticks (the
  native report counts actual solves in `iterations`, while progress
  callbacks report nominal ticks).

  Because distance-based forces produce no net torque, `impred-level`
  accelerates horizontal alignment on mixed-flow graphs when outward pull
  is gentle: at each refinement checkpoint, the solver tests a rotation
  about the vertex centroid that maximizes external pull, halving the angle
  until all directed coordinates and crossing witnesses remain valid. Pins
  or aligned coordinate groups already fix the frame and disable rotation
  automatically, or you can pass `impred-level: false`.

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

  Inside a generated drawing directory, `just draw` accepts the same
  option names—for instance, selecting the reference schedule with default
  balance and pull:

  ```sh
  just draw \
    --input impred-parallel-balance=1 \
    --input impred-pull=0.45 \
    --input impred-step-scale=1
  ```

  #_note("Subgraph layout", [
    ImPrEd always lays out the full graph (though you can still highlight
    any subgraph when drawing). For partial layout with
    `layout(..., subgraph: ...)`, choose `"force"`, `"anneal"`,
    `"stochastic-fire"`, `"tree"`, `"dot"`, or `"stable-layered"`.
  ])

  === Shared layout options

  To keep switching between algorithms consistent, Linnest exposes a common
  set of high-level controls across solvers. For dimensionless multipliers,
  `1` preserves the solver's baseline and `auto` leaves the underlying
  parameter untouched.

  #table(
    columns: (auto, 1fr),
    table.header([Option], [Effect]),
    [`algorithm`], [Same selector as `layout-algo` and `solver.algorithm`.],
    [`spacing`], [Scales the characteristic spacing in iterative and layered layouts. A value of `1.3` increases it by 30%.],
    [`external-length`], [Preferred length of external legs; relaxation may adjust internal vertex positions in response.],
    [`attraction`], [Edge attraction or spring stiffness.],
    [`spread`], [Vertex-vertex repulsion.],
    [`pull`], [Outward pull on external legs.],
    [`edge-clearance`], [Vertex-edge clearance.],
    [`edge-repulsion`], [Edge–edge repulsion controls bubble width and the angular spread around vertices.],
    [`label-room`], [Reserve layout room for measured labels.],
    [`iterations`], [Sets `impred-steps` on ImPrEd and `steps` on the force solvers.],
  )

  Aside from `spacing`, `label-room`, and `algorithm`, these controls apply
  across `"impred"`, `"force"`, `"anneal"`, and `"stochastic-fire"`. The
  four panels below vary one parameter at a time on a sunset graph with
  three parallel internal edges.

  #example(```typ
  #let g = build({
    node(<l>, label: [L])
    node(<r>, label: [R])
    edge(<in>, sink(<l>))
    for e in (<top>, <mid>, <bot>) { edge(source(<l>), e, sink(<r>)) }
    edge(source(<r>), <out>)
  })
  #let knobs = ((:), (edge-repulsion: 3), (spacing: 1.5), (external-length: 2))
  #grid(
    columns: 2,
    gutter: 1.5em,
    align: center + bottom,
    ..knobs.map(knob => [
      #draw(layout(g, layout-algo: "impred", ..knob), unit: 14pt, node-radius: 0.51,
        node-stroke: navy + 1pt, edge-stroke: navy + 1.1pt)
      #raw(if knob == (:) { "defaults" } else { repr(knob).slice(1, -1) })
    ]),
  )
  ```)

  Raising `edge-repulsion` widens the bubble of parallel edges, `spacing`
  scales the diagram uniformly, and `external-length` sets the preferred
  length of the incoming and outgoing legs, which can also adjust internal
  vertex positions during relaxation.

  === Spring and annealing layout model

  #block(breakable: false)[
    The `"force"`, `"anneal"`, and `"stochastic-fire"` solvers model each
    edge as a pair of springs connecting its control point to its incident
    nodes, allowing both vertices and edge bends to settle under spring
    tension and mutual repulsion. Starting from a traversal tree with
    characteristic length

    $ L = lambda sqrt((W H) / max(n, 1)), $

    the initial horizontal and vertical spacings are $tau_x L$ and $tau_y L$,
    governed by `length-scale` ($lambda$), `viewport-w` and `viewport-h`
    ($W, H$), and `tree-dx` and `tree-dy` ($tau_x, tau_y$). For an isolated
    subgraph layout, $n$ counts only the vertices incident to the selection;
    otherwise it counts every vertex in the graph.
  ]

  ==== Drawing by levels

  When a graph is naturally hierarchical or acyclic, `"tree"`, `"dot"`, and
  `"stable-layered"` assign deterministic level coordinates in one pass
  without iterative relaxation, differing only in how they rank levels and
  order siblings within each level.

  #example(```typ
  #let g = parse("digraph {
    a; b; c; d; e;
    a -> b; a -> c; b -> e; c -> d;
  }").first()
  #grid(
    columns: 3,
    gutter: 2em,
    align: center + bottom,
    ..("tree", "dot", "stable-layered").map(algo => [
      #draw(layout(g, layout-algo: algo, tree-dx: 1.4), unit: 18pt,
        node-radius: 0.4, node-label: n => str(n.name),
        node-stroke: navy + 1pt, edge-stroke: navy + 1.1pt)
      #raw(algo)
    ]),
  )
  ```)

  `"stable-layered"` preserves the input declaration order (`d` before `e`),
  accepting a crossing that `"dot"` eliminates by swapping the two nodes.
  For cyclic inputs, `"dot"` falls back to the traversal forest used by
  `"tree"`.

  Both `"tree"` and `"dot"` can also take a `subgraph` to drive placement—for
  example, laying out a cycle along one of its spanning trees:

  #example(```typ
  #let g = parse("digraph {
    a -> b -> c -> d -> a
  }").first()
  #let tree = graph.forests(g).at(1)
  #let placed = layout(g, layout-algo: "tree",
    subgraph: tree, tree-dx: 2.7)
  #draw(placed, unit: 16pt, node-radius: 0.45,
    subgraph: tree,
    subgraph-edge-style: (stroke: rgb("#a3e4d7") + 5pt),
    node-label: n => str(n.name), node-stroke: navy + 1pt,
    edge-stroke: navy + 1.1pt)
  ```)

  Only vertices incident to the selected tree receive new positions;
  Linnest updates control points from the resulting vertex positions, so
  the unselected chord closes cleanly as a straight line unless constrained.

  ==== Partial force layouts

  When optimizing only a subgraph with a force solver, `solver.subgraph-mode`
  controls how the surrounding graph participates:

  - `"fixed-boundary"` (the default) holds unselected nodes and control
    points in place while letting them exert spring, repulsion, centroid,
    and crossing forces on the active selection.
  - `"isolated"` excludes unselected elements from every force, treating a
    single selected half of an internal edge as a dangling boundary and
    leaving outside coordinates and labels untouched (an empty selection is
    a no-op).

  #_note("Coordinate groups in isolated layouts", [
    An isolated selection must contain either all members of a coordinate
    group or none of them. Remove the group if you want to relax its
    members independently.
  ])

  Combining `subgraph` with `layout-nodes: "fixed"` lets you reroute a
  single overlapping edge around vertices that are already positioned.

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
  #let panel(g, highlight: false) = draw(g, unit: 20pt, node-radius: 0.36,
    node-label: n => str(n.name), node-stroke: navy + 1pt,
    subgraph: if highlight { long } else { none },
    subgraph-edge-style: (stroke: rgb("#a3e4d7") + 6pt),
    edge-style: e => if e.edge.name == <ac> {
      (stroke: (paint: rgb("#087e78"), thickness: 1.2pt,
        dash: if highlight { "dashed" } else { none }))
    } else { (stroke: navy + 1pt) })
  #grid(columns: 2, align: center + horizon, column-gutter: 1.5em, row-gutter: 0.5em,
    panel(g, highlight: true),
    panel(layout(g, layout-nodes: "fixed", subgraph: long)),
    [Before rerouting], [After rerouting])
  ```)

  Restricting the pass to `<ac>` bows only the teal arc out of `b`'s way
  while keeping every vertex and the other two edges fixed; because
  `layout-nodes: "fixed"` applies only to the current pass, the returned
  graph stores the updated positions without adding permanent `pin`
  constraints.

  #block(sticky: true)[
    ==== Reusing layout options

    Rather than repeating long parameter lists across figures,
    `layouts.options` bundles related controls into shallow dictionaries and
    supports inheritance through `base`. Overriding one key inside a group
    preserves every sibling key from `base`, and grouped fields take
    precedence over flat keywords except for explicit `impred-*` arguments,
    which override their grouped equivalents for `"impred"`.
  ]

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
  #let g = parse("digraph {
    in [style=invis]; out [style=invis]
    in -> a -> b -> c -> a; c -> d -> e -> c; e -> out
  }").first()
  #let panel(opts) = draw(layout(g, ..opts), unit: 6pt, node-radius: 1.2,
    node-label: n => str(n.name), node-stroke: navy + 1pt, edge-stroke: navy + 1.1pt)
  #grid(columns: 2, align: center + horizon, gutter: 1.5em,
    panel(common), panel(spacious), [Common], [Spacious])
  ```)

  Here `spacious` widens `spring.length` from `0.5` to `0.7` and boosts
  `repulsion.dangling-centroid`, while automatically inheriting
  `spring.strength` and the rest of `common`.

  ==== Intermediate route points

  When a single midpoint control point is not expressive enough to steer
  an edge around obstacles, `route-points` adds intermediate waypoints
  along a half-edge (passed to `graph.source(...)` or `graph.sink(...)`,
  patched with `graph.map`, or assigned in Python via
  `half_edge.drawing.route_points = [(x, y), ...]`). Points are ordered
  from the incident node toward the central edge point, excluding both
  endpoints, in standard layout units.

  Force and annealing solvers optimize these bends naturally: springs
  measure the full half-route (so inserting a collinear point leaves rest
  length and stiffness unchanged), and the central point splits its edge
  charge evenly across the active route points so local interactions stay
  balanced. A fixed edge axis freezes that coordinate on its bends too,
  unselected half-routes stay fixed, coordinate groups continue to refer to
  the central edge point, and annealing evaluates the complete energy over
  all route points.

  #_note("Initialization of subsequent passes", [
    Every full layout preserves solved node positions, central edge points,
    and half-routes, so a follow-up force or annealing pass resumes from
    those coordinates instead of rebuilding a traversal tree. Manual
    geometry, layered layouts, and solver refinement all share this format;
    different edges may carry different numbers of route points, though
    those counts stay fixed during a solve.
  ])

  At draw time, Linnest fits a smooth Hobby curve through all route points
  (reducing to the standard three-point curve when the list is empty). You
  can refine an ImPrEd drawing with an explicit force pass, though doing so
  forfeits ImPrEd's crossing certificate. In native Rust, a
  `ForceLayoutStream` can initialize from a routed `TypstGraph` and emits
  complete source-to-sink `paths` on every frame.

  ==== Choosing a length scale

  Three distinct controls govern scale in Linnest, and keeping them
  separate makes diagrams much easier to tune:

  - `unit` scales the final rendered drawing without altering layout.
  - `spring-length-scale` (`spring.rest-length-scale`, default `1`) scales
    incidence spring rest lengths independently of repulsion, multiplying
    each edge's individual `spring-length`.
  - `length-scale` (`spring.length`) sets the characteristic length $L$
    that sets the scale of charges and interaction terms:

  $ c_("vv") = beta L^3, quad
    c_("ev") = beta gamma_("ev") L^3, quad
    c_("ee") = beta gamma_("ee") L^3, $
  $ c_("center") = beta g_("center"), quad
    c_("dangling") = beta gamma_("dangling") L^3, quad
    c_("dangling-centroid") = beta gamma_("dangling-centroid") L^3. $

  In Typst these correspond to `beta`, `gamma-ev`, `gamma-ee`, `g-center`,
  `gamma-dangling`, and `gamma-dangling-centroid`, alongside spring
  stiffness `k-spring` ($k$), softening distance $epsilon = #raw("eps") L$,
  and crossing weight $p_("cross") = #raw("crossing-penalty") L^2$.
  The shared `edge-repulsion` multiplier (default `1`, or `0` to disable)
  scales `gamma-ee` in the force solvers and `impred-edge-repulsion` in
  ImPrEd, letting you open parallel-edge bubbles and widen vertex angles
  independently of `spread` and `edge-clearance`.

  ==== External pull

  Setting `external-pull` (or `constraints.external-pull`) to $a$ applies
  a base outward force $F_0 = k L a$ to external endpoints (the generic
  default is `0`; the shared physics template uses `external-pull: 1` with
  `spring-length-scale: 0.75`).

  #_note("Direction of the force", [
    When a component has both incoming and outgoing legs, the pull points
    left for incoming legs and right for outgoing legs; when all legs share
    one direction, it points radially outward from the node centroid.
    Reversing a drawn particle or fermion arrow never changes the momentum
    flow or the direction of this pull.
  ])

  Because a uniform constant force would overstretch a narrow bridge while
  barely tugging a wide bundle of parallel routes, Linnest normalizes the
  pull on each mixed-flow component by solving a linear spring estimate:

  + Distribute one unit of pull on each side evenly across its external legs.
  + Solve the linear spring network for internal edge loads (parallel
    routes share load, and opposite legs on the same vertex can cancel).
  + Let $W$ be the reciprocal of the maximum load across all internal and
    dangling springs.

  Each endpoint then receives baseline multiplier $w_e = W / N_("side")$,
  where $N_("side")$ is the number of legs on its side in that component
  (one-direction components keep $w_e = 1$).

  ==== Sharing an external line

  When several external legs are grouped onto a shared vertical line, their
  attachment vertices may sit at different depths inside the graph. Let
  $u_v$ denote the displacement of attachment vertex $v$ under unit load,
  with $s = -1$ for incoming legs and $s = +1$ for outgoing legs. For each
  movable x group, connected component, and direction, Linnest adds an
  attachment correction

  $ w_e = W / N_("side") + c W "mean"_i ("max"_j (s u_j) - s u_i), $

  where the mean counts each leg (including repeated attachments to one
  vertex) and $c$ is `external-pull-attachment` (default `1`, finite and
  non-negative). At `0`, only the bottleneck load matters; values above
  `1` add extra pull wherever a shared line spans unequal network
  displacements. Because the estimate depends solely on connectivity and
  coordinate constraints, independent endpoints, fixed x coordinates,
  terminal groups, and radial pull remain unaffected.

  ==== Balancing the pull

  The final endpoint force is $F_e = F_0 w_e^b$, where
  `external-pull-balance` (or `constraints.external-pull-balance`) sets the
  finite, non-negative exponent $b$:

  - `0` applies the exact same force $F_0$ to every external endpoint.
  - Values in `(0, 1)` soften the normalization, while the default `1` uses
    $w_e$ directly.
  - Values above `1` amplify the spread, shrinking multipliers below one
    and boosting multipliers above one (overflowing combinations are
    rejected).

  #_note("Bridges and parallel paths", [
    With two incoming and two outgoing legs separated by a single bridge,
    each leg receives $F_0 / 2$ at the default `external-pull-balance: 1`
    and $F_0 / 4$ at `2`. In contrast, a Higgs sunset with three parallel
    internal edges and one leg on each side keeps $F_0$ on both legs
    because the dangling springs themselves set the bottleneck.
  ])

  A series chain with one leg at each end retains $F_0$ at any length,
  regardless of $b$. Because repulsion, curvature, and pins make the full
  layout nonlinear, the linear load estimate serves as a well-scaled guide
  rather than a guarantee of equal strain. Mixed-flow pull contributes
  $-sum_e F_e s_e (x_e - macron(x))$ to the energy (with $s_e = plus.minus 1$)
  and radial pull contributes $-sum_e F_e d(e, macron(v))$; the vertices
  share the equal-and-opposite reaction so the drawing never drifts, and
  every force solver honors pins.

  ==== The energy of a drawing

  The `"force"`, `"anneal"`, and `"stochastic-fire"` solvers all minimize
  the same objective function:

  $ E = &sum_(i < j) 1/2 c_("vv") / (d(v_i, v_j) + epsilon)
  + sum_(i, e) c_("ev") / (d(v_i, e) + epsilon)
  + sum_((v, e) " incident") 1/2 k (ell_e - d(v, e))^2 \
  &+ sum_("local edge pairs") 1/2 c_("ee") / (d(e_i, e_j) + epsilon)
  + sum_("dangling pairs") 1/2 c_("dangling") / (d(e_i, e_j) + epsilon) \
  &+ sum_("dangling" e) c_("dangling-centroid") / (d(e, macron(v)) + epsilon)
  + sum_(i) 1/2 c_("center") d(v_i, 0)^2
  + E_("pull") + p_("cross") N_("cross"). $

  Here $macron(v)$ is the mean vertex position; the centroid repulsion
  pushes dangling legs outward with an equal-and-opposite reaction
  distributed across vertices, while the quadratic centering term keeps the
  whole graph near the origin. $E_("pull")$ is the external-pull energy,
  $epsilon = #raw("eps") L$ is the scaled softening distance,
  $p_("cross") = #raw("crossing-penalty") L^2$ is the scaled crossing
  weight, and $N_("cross")$ is the number of detected crossing edge pairs.

  #block(sticky: true)[
    ==== Crossings and local minima

    Even on a small planar graph such as the complete four-vertex graph $K_4$,
    deterministic force descent can settle into a tangled local minimum.
    Stochastic methods such as `"anneal"` and `"stochastic-fire"` can escape
    local minima by pairing thermal exploration with discrete crossing
    penalties.
  ]

  #example(```typ
  #let k4 = parse("digraph {
    a -> b; b -> c; c -> d; d -> a; a -> c; b -> d
  }").first()
  #let algorithms = ("force", "anneal", "stochastic-fire")
  #grid(columns: 3, gutter: 1.5em, align: center + horizon,
    ..algorithms.map(algo => draw(layout(k4,
      layout-algo: algo, crossing-penalty: 30, seed: 3),
      unit: 14pt, node-radius: 0.51, node-label: n => str(n.name),
      node-stroke: navy + 1pt, edge-stroke: navy + 1.1pt)),
    ..algorithms.map(raw))
  ```)

  Both stochastic solvers charge `crossing-penalty` per crossing and
  measure temperature `temp` in units of $L^2$, allowing occasional
  uphill moves when `temp` is comparable to the penalty:

  - *Basin hopping (`"anneal"`, alias `"basin-hopping"`).* Over `steps`
    hops, each proposal perturbs the layout—mostly by exchanging or
    reflecting endpoints of a crossing pair, reordering a constrained line,
    or displacing vertices by up to `step` natural lengths—followed by a
    short planar relaxation and a Metropolis test at temperature `temp`
    (cooled by `cool` over `epochs`). The lowest-energy basin wins.
  - *Stochastic FIRE (`"stochastic-fire"`).* Combines force integration
    with thermal noise at temperature `temp`, a Metropolis filter on
    crossing-creating steps, and untangling moves, smoothly reducing to
    plain force descent as `cool` lowers the temperature.
  - *Force descent (`"force"`).* Integrates all direct spring, repulsion,
    pull, and centering forces, multiplying `step` by `cool` each epoch
    with per-step movement capped by `delta` over `steps` × `epochs`.

  #_note("Early termination", [
    The movement tolerance `early-tol` can stop a run only after both
    effective depth reaches zero and repulsion reaches full strength, even
    if the step size has already cooled to zero.
  ])

  At epoch boundaries and before termination, every force solver also tests
  discrete order swaps between adjacent nodes or control points sharing a
  fixed or grouped axis (provided the swapped axis is free and active),
  accepting any swap that lowers planar energy including `crossing-penalty`.
  Because crossings add a discrete penalty rather than a continuous force,
  nonplanar graphs may still retain unavoidable crossings.

  ==== Gradual increase in repulsion

  Starting with full repulsion can push connected vertices apart before
  springs have pulled the topology into shape. Inspired by
  #link("https://arxiv.org/abs/1509.05265")[Toosi and Nikolov's Sync-and-Burst]
  (2015), `"force"` supports ramping repulsion up smoothly via
  `initial-repulsion` and `repulsion-growth` (both finite fractions in
  `0..=1`, flat or inside `solver`; the generic defaults are `1` and `0.7`,
  while the physics template uses `0.15` and `0.7` so repulsion starts at
  15% and reaches full strength 70% through the budget).

  Over normalized progress `u` from `0` to `1` across the `repulsion-growth`
  fraction of iterations, the repulsion multiplier follows the smoothstep
  `initial-repulsion + (1 - initial-repulsion) * u^2 * (3 - 2*u)` and stays
  at `1` thereafter (even when `repulsion-growth` is `1`, the final step
  uses full repulsion). It scales all five repulsion terms while leaving
  springs, external pull, center gravity, and step cooling untouched.

  #block(sticky: true)[
    ==== Depth and flattening

    Giving `"force"` or `"stochastic-fire"` a temporary third dimension lets
    vertices and edges pass over one another early in the solve before
    flattening into the plane. Comparing the two triangular-prism layouts
    below with the same random seed shows how a 3D start reduces two
    crossings to one.
  ]

  #example(```typ
  #let prism = parse("digraph {
    a -> b -> c -> a; d -> e -> f -> d
    a -> d; b -> e; c -> f
  }").first()
  #let panel(..opts) = draw(layout(prism, layout-algo: "force", seed: 1, ..opts),
    unit: 16pt, node-radius: 0.45, node-label: n => str(n.name),
    node-stroke: navy + 1pt, edge-stroke: navy + 1.1pt)
  #grid(columns: 2, gutter: 1.5em, align: center + horizon,
    panel(depth-scale: 0), panel(depth-scale: 1, flattening-end: 0.5),
    [Flat start (2 crossings)], [3D start (1 crossing)])
  ```)

  Both `"force"` and `"stochastic-fire"` accept `depth-scale` (default
  `1.0`, finite and non-negative) and `flattening-end` (default `0.5`, the
  fraction of `steps` × `epochs` spent flattening, in `0..=1`), either flat
  or inside `solver` (grouped values win; the older depth-spring controls
  are unsupported). Setting either to `0` starts directly in 2D, and even
  at `flattening-end: 1` the final iteration runs strictly in the plane.
  Over normalized progress `u` in `0..1`, effective depth `scale * raw-z`
  decays smoothly via `depth-scale * (1 - u)^2 * (1 + 2 * u)` and stays
  zero for the remainder of the budget.

  #_note("Flattening and convergence", [
    Flattening follows the existing cooling schedule without restarting
    `step`. Although the finished coordinates are always 2D, convergence
    still depends on the iteration budget and movement tolerance, and label
    placement runs afterward.
  ])

  Unpinned raw depths are bounded by the initial spread and supplied depth
  magnitudes, whereas a pinned raw depth stays fixed even once effective
  depth hits zero; x/y pins, coordinate groups, and fixed subgraph
  boundaries remain active throughout, and all force solvers also honor
  `directional-force` for extra directional bias from pins and ports.

  ==== Label relaxation

  After placing vertices and edges, each force solver runs a separate
  relaxation pass for labels with target distance $L_l = alpha_l L$ and
  repulsion charge $q_l = beta_l L^2$ (controlled by `label-charge` for
  $beta_l$ and `label-spring` for spring stiffness). Paired and dangling
  edges can use separate scales $alpha_l$ via `internal-label-length-scale`
  and `external-label-length-scale` (or `internal-distance` and
  `external-distance` inside `labels`), tuned by `label-steps`,
  `label-step`, `label-early-tol`, and `label-max-delta-scale`.

  The `label-layout` option selects the target geometry:

  - `"normal"` offsets every label perpendicular to its edge.
  - `"dangling-tangent"` keeps perpendicular offsets on internal edges while
    pushing dangling labels outward along their legs.
  - `"fixed-length"` holds each label at distance $L_l$ from the edge point
    and lets repulsion rotate it around that circle.
  - `"fixed-gap"` slides internal labels along the curve at uniform box
    clearance while relaxing dangling labels along the outward tangent.

  #_note("Box correction after relaxation", [
    `graph.style` measures node and label dimensions ahead of layout so
    repulsion accounts for their sizes. A post-pass then checks each
    measured label box against nodes and previously placed labels,
    adjusting even a `"fixed-length"` distance when needed to prevent
    overlap.
  ])

  Because graph-pass repulsion sees layout points rather than full curves
  or extra stroke layers, `draw` may nudge path-attached labels further at
  render time to keep them clear of momentum arrows and overlays.
]

#let subgraph-concepts = [
  === Subgraphs

  Because Linnest builds graphs out of half-edges, a _subgraph_ is simply
  a subset of half-edges (abbreviated _hedge_ in API names). That finer
  granularity lets a selection include just one half of an internal edge—for
  example, all ports on one side of a cut—without pulling in its partner.
  Pass `subgraph: sg` to `draw` to highlight the selection or to `layout`
  to scope optimization, while keeping the full topology intact; when
  selected edges need to be split open, use `graph.cut`.

  ==== Selecting half-edges

  `subgraph.select(g, nodes: (), edges: (), source: (), sink: (), hedges: ())`
  returns the union of whatever selectors you provide, accepting arrays of
  Typst labels or numeric IDs:

  - `nodes` selects the crown of every listed vertex (isolated vertices
    contribute nothing).
  - `edges` selects all available halves of each listed edge.
  - `source` and `sink` pick structural halves independently of drawn
    arrow orientation.
  - `hedges` selects exact numeric half-edge IDs.

  Unknown references or requests for missing halves raise an error. You can
  also construct subgraphs from a compact base62 label (`subgraph.label`),
  a boolean bitmask (`subgraph.bits`), or a DOT compass point
  (`subgraph.compass`). Inspect membership with `subgraph.hedges(sg)`,
  `subgraph.contains(sg, hedge)`, and `subgraph.contains-edge(sg, edge)`,
  or invert a selection with `subgraph.complement(g, sg)` (which preserves
  subgraph-wide data while leaving newly selected halves unannotated).

  #{
    let g = _prelude.samples.diamond
    let pick = _prelude.subgraph.select.with(g)
    let selections = (pick(source: (<ab>,)), pick(edges: (<ab>,)), pick(nodes: (<a>,)))
    figure(
      _output(_prelude.samples.compare(selections, _selection-panel.with(g),
        captions: ("One half", "Both halves", "The crown of a"))),
      caption: [The source half of `<ab>` belongs to both the edge
        and the crown of `a`, whereas the sink half belongs only to the edge.],
    )
  }

  ==== Selection-specific annotations

  Each subgraph dictionary bundles its membership with a topology
  signature, shared `data`, and per-half-edge `hedge-data`. Because
  annotations live purely in Typst—no WebAssembly serialization needed—two
  different subgraphs can attach completely independent content, weights,
  or callbacks to the very same half-edge.

  Attach or update annotations with
  `subgraph.with-data(g, sg, data: value, hedge: updater)`. Its defaults
  `data: auto` and `hedge: none` preserve existing annotations, while any
  non-function `hedge` value replaces every selected half-edge annotation.
  When `hedge` is a callback, it receives each endpoint record (`edge`,
  `edge-name`, `flow`, current annotation `data`, and original
  `graph-data`), and its return value becomes the new annotation. Return a
  function from the updater to store a callback, and read stored
  annotations with `subgraph.hedge-data(sg, h)`.

  #_note("Selection validity", [
    The topology signature checks IDs, names, and source/sink incidence
    independently of coordinates, so selections remain valid across layout,
    styling, and data updates. Renaming elements or altering topology
    invalidates a selection—always construct a fresh selection on a cut
    view.
  ])

  Always pass the full subgraph dictionary returned by a constructor,
  `graph.cycles`, or `graph.forests` (`bytes` is internal). If you need a
  compact string encoding of membership alone, `subgraph.to-label(sg)` and
  `subgraph.label(g, label)` round-trip the bitset, though keeping the
  original dictionary preserves annotations and the topology signature.

  === Directed cut views

  To open a diagram along a seam—for instance, unwrapping a periodic
  forward-scattering graph onto a strip—`graph.cut(g, left: left, right: right, boundary: patch)`
  slices selected paired edges and returns a new graph while keeping `g`
  intact. The disjoint `left` and `right` subgraphs specify *one weighted
  directed cut*: every cut edge must be paired with one half in each
  selection (the selections need not partition the vertices, and
  already-dangling edges cannot be cut).

  #_note("Seam orientation", [
    Gluing the right boundary R back to the left boundary L defines a
    positive crossing from R to L: a source on R paired with a sink on L
    gives positive orientation, and swapping them reverses it, regardless
    of drawn fermion arrows. The `boundary` callback positions both sides.
  ])

  Annotating either half with `(winding: n)` (a positive integer, default
  `1`, matching if set on both halves) specifies how many times the edge
  crosses the seam in the same direction (opposite crossings never cancel).
  An edge of winding $n$ splits into $n + 1$ segments—two outer stubs plus
  $n - 1$ intermediate strips—and $2n$ boundary endpoints. In the winding-2
  view below, the teal edge exits `a` at R0, re-enters at L0, crosses
  diagonally to R1, and resumes at L1 to reach `b`, while the navy edge
  from `c` to `a` stays whole.

  #example(```typ
  #let master = build({
    node(<c>, pos: pos(x: -2.5, y: 1.5))
    node(<a>, pos: pos(x: 0, y: 0))
    node(<b>, pos: pos(x: 0, y: -3))
    edge(source(<c>), <feed>, sink(<a>))
    edge(<link>, source(<a>, caption: [output]),
      sink(<b>, caption: [input]), label: [connection])
  })
  #let left = subgraph.with-data(master,
    subgraph.select(master, sink: (<link>,)),
    data: [left boundary],
    hedge: h => (winding: 2,
      caption: h.graph-data.caption))
  #let right = subgraph.with-data(master,
    subgraph.select(master, source: (<link>,)),
    data: [right boundary],
    hedge: h => (caption: h.graph-data.caption))
  #let view = graph.cut(master, left: left, right: right,
    boundary: record => {
      let b = record.boundary
      let x = if b.side == "left" { -4 } else { 4 }
      (pos: pos(x: x, y: -3 * b.crossing))
    })
  #let view = layout(view, layout-algo: "tree")
  #assert(edges(master).len() == 2 and
    edges(view).len() == 4)
  #assert(edge-data(view, <link.1>).label == [connection])
  #assert(graph.boundaries(view).len() == 4)
  #draw(view, unit: 15pt, node-radius: 0.48, padding: 0.2,
    node-label: n => str(n.name), node-stroke: navy + 1pt,
    edge-style: e => (mark: (end: ">"),
      mark-position: "center-if-dangling",
      mark-orientation: "edge",
      stroke: if e.edge.name == <feed> { navy + 1pt }
        else { rgb("#087e78") + 1.2pt }),
    draw-after: (g, _) => {
      for b in graph.boundaries(g) {
        let left = b.side == "left"
        let tag = if left { "L" } else { "R" }
        cetz.draw.content((b.pos.x, b.pos.y),
          [*#tag#b.crossing*], padding: 0.3,
          anchor: if left { "east" } else { "west" })
      }
    })
  ```)

  ==== Finding a fragment

  Cut fragments are named `<link.0>` through `<link.n>` in source-to-sink
  order regardless of boundary sides or drawn arrows (unnamed edges use
  `__linnest_cut_edge_ID`, so giving edges explicit names makes follow-up
  patches far clearer; generated name collisions raise an error). Every
  fragment inherits the original edge label and Typst data, and on each
  intermediate strip the source inherits the original sink's data while the
  sink inherits the original source's data to match the sides they
  continue. Because fragments have fresh geometry (old midpoint pins are
  not carried over), use `graph.map` to customize view-specific bends,
  labels, or `crossing-under` fragment targets.

  ==== Placing the boundary

  For each newly created boundary endpoint, `boundary` receives a node or
  dangling-edge record and returns a placement or data patch following the
  same schema as `graph.map` (inherited boundaries from earlier cuts keep
  their placement and metadata without re-invoking the callback). Its
  `record.boundary` field exposes everything needed to position the seam:

  - `edge` and the optional `node` identify the endpoint in the cut view.
  - `hedge` names the original half-edge on this side, `side` is `"left"`
    or `"right"`, and `crossing` counts from zero along the flow.
  - `data` holds the half-edge annotation (such as `caption` above) and
    `cut-data` holds the subgraph-wide data for that side.
  - `origin` records the fragment's origin when it was created.

  #_note("Origins after successive cuts", [
    Ordinary node, edge, and half-edge `origin` fields always point to the
    immediate input graph. On a boundary record, `boundary.origin` and
    `boundary.hedge` stay anchored to the cut that originally created that
    boundary, while `boundary.edge` and `boundary.node` track its current
    view anchors.
  ])

  On ordinary records, `origin` is an input ID for nodes and half-edges
  (`none` for generated auxiliary nodes), and for edges it holds the input
  `edge` ID, `name`, `segment`, and `winding` (`segment: none, winding: 0`
  when uncut). After layout, `graph.boundaries(view)` supplies each
  endpoint's solved `pos`—from the dangling edge position or from its
  zero-size auxiliary node (which Linnest omits from painting, labels, and
  custom node callbacks)—ready for overlays in `draw-after`.
]

#let overlays-concepts = [
  === Declarative overlays and annulus embeddings

  When you want to annotate a physical cut or insertion without splitting
  the underlying graph topology, the `overlays` module draws curves,
  seams, punctures, counterterms, and annulus embeddings directly from the
  solved coordinates using the exact same Rust geometry shared by
  `linnest.wasm` and native `linnest::svg`.

  ==== Final-state cuts

  Pair `overlays.cut-edge-style` with `overlays.cut-through` to draw a
  unitarity cut: the edge style opens clean gaps in the chosen propagators,
  and the overlay threads a dashed curve from an oriented puncture (⊗ or ⊙)
  through those gaps to a pennant flag.

  #example(```typ
  #let g = build({
    node(<a>, pos: pos(x: -2.5, y: 1.3))
    node(<b>, pos: pos(x: -2.5, y: -1.3))
    node(<c>, pos: pos(x: 2.5, y: 1.3))
    node(<d>, pos: pos(x: 2.5, y: -1.3))
    edge(source(<a>), <top>, sink(<c>), label: [$k$])
    edge(source(<b>), <bot>, sink(<d>), label: [$p - k$])
    edge(source(<a>), sink(<b>))
    edge(source(<c>), sink(<d>))
    edge(sink(<a>), pos: pos(x: -4.5, y: 1.3),
      label: [$p$])
    edge(source(<d>), pos: pos(x: 4.5, y: -1.3),
      label: [$p$])
  })
  #let lines = (<bot>, <top>)
  #let cut = (g, _) => overlays.cut-through(g, lines)
  #draw(g, unit: 16pt, node-radius: 0.45,
    node-stroke: navy + 1pt, node-label: n => str(n.name),
    ..overlays.cut-edge-style((stroke: navy + 1.2pt),
      lines, gap: 0.65),
    edge-label: e => e.label,
    label-avoid: cut, draw-after: cut,
    edge-label-style: e => if e.ext { (:) } else {
      (anchor: "south-east", padding: 0.45)
    })
  ```)

  The dashed cut curve passes right through the gaps in $k$ and $p - k$
  while the upright sides of the box remain continuous. Customize its
  appearance with
  `overlays.cut-through(sg, edges, root: "bottom", color: ..., flag: true)`.

  #_note("Overlay placement and rendering", [
    Passing the same callback to `label-avoid` and `draw-after` both
    reserves clearance around cut curves, seam rays, flags, and punctures
    during label placement and paints the overlay on top. `label-avoid`
    also accepts an explicit `(boxes: (...), elements: (...))` dictionary.
  ])

  Spreading
  `overlays.cut-edge-style(base, cut-edges, gap: 0.40, dashed-gap: auto, open-gap: 0.0, endpoint: "none")`
  into `draw(..)` generates matching `source-style` and `sink-style`
  callbacks:

  - Solid strokes get crisp butt caps, while dashed and dotted strokes keep
    round caps with an automatic gap of at least `0.78`.
  - Cut endpoints accept `"hairline"`, `"bar"`, `"slash"`, `"diamond"`,
    `"diamond-solid"`, `"bead"`, or a custom mark dictionary.
  - To add a perpendicular tick on a free half-edge away from a cut ray,
    use `overlays.half-edge-style(base, endpoint: "hairline")`.

  ==== Periodic strips and annulus embeddings

  Opening a forward-scattering diagram along its initial-state lines with
  `graph.cut-edges` creates a periodic strip whose left and right seams
  represent the same line. Mapping that strip conformally onto an annulus
  glues the two blue seam copies back together along a single radial ray at
  `-90deg`, sending the upper teal vertices onto the outer ring and the
  lower amber vertices onto the inner ring.

  #example(```typ
  #let box = build({
    node(<a>, pos: pos(x: -1, y: 0.7))
    node(<b>, pos: pos(x: -1, y: -0.7))
    node(<c>, pos: pos(x: 1, y: 0.7))
    node(<d>, pos: pos(x: 1, y: -0.7))
    edge(<t>, source(<a>), sink(<c>))
    edge(<u>, source(<b>), sink(<d>))
    edge(<l>, source(<a>), sink(<b>))
    edge(<r>, source(<c>), sink(<d>))
    edge(<p1>, source(<c>), sink(<a>))
    edge(<p2>, source(<d>), sink(<b>))
  })
  #let strip = layout(graph.cut-edges(box,
    (p1: (group: "p1", y: 0.7), p2: (group: "p2", y: -0.7)),
    x: (left: -2.2, right: 2.2)), steps: 0, epochs: 0)
  #let paint = (unit: 18pt, node-radius: 0.4, node-stroke: navy + 1pt,
    node-label: n => str(n.name), edge-stroke: navy + 1pt,
    node-style: n => (fill: if n.name in (<a>, <c>) { rgb("#a3e4d7") }
      else { rgb("#ffcf73") }))
  #grid(columns: 2, gutter: 1em, align: center + horizon,
    draw(strip, ..paint, draw-after: (g, bounds) => {
      overlays.seam-cuts(g, bounds)
      overlays.cut-through(g, (<t>, <u>))
    }),
    overlays.draw-annulus(strip, ..paint, canonical: true, conformal: true,
      cuts: ((<t>, <u>),)),
    [Two seam copies], [One joined seam])
  ```)

  In the strip, `overlays.seam-cuts(sg, bounds, color: ..., flags: true)`
  draws both blue seam copies; in the annulus, the final-state cut extends
  radially from the central puncture. With initial-state styling, dangling
  legs meet the strip boundary cleanly (`open-gap: 0.0`) and split
  symmetrically across the joined seam on the annulus.

  #_note("Annulus geometry", [
    `overlays.draw-annulus(g, ...)` renders the embedding directly, while
    `overlays.to-annulus(g, canonical: true, conformal: true, external-stretch: 2.0)`
    returns both the transformed graph and its mapping metadata—giving an
    inward ⊗ puncture, canonical vertical alignment, and proportionally
    stretched external legs.
  ])

  Pass radial final-state cuts via `overlays.annulus-cut(info, edges)` or
  the `cuts` argument on `draw-annulus`.

  ==== Punctures and counterterms

  Punctures and UV counterterm symbols are sized in physical lengths so
  they stay visually consistent regardless of `unit`. You can draw them on
  a standalone CeTZ canvas or anchor them to a hidden vertex inside
  `draw-after`.

  #example(```typ
  #let schemes = ("ms-bar", "on-shell", "unspecified")
  #let propagator = build({
    node(<a>, pos: pos(x: -2, y: 0))
    node(<x>, pos: pos(x: 0, y: 0))
    node(<b>, pos: pos(x: 2, y: 0))
    edge(source(<a>), sink(<x>))
    edge(source(<x>), sink(<b>))
  })
  #let panel(scheme) = draw(propagator, unit: 20pt, node-radius: 0.36,
    edge-stroke: navy + 1pt,
    node-stroke: navy + 1pt, node-label: n => if n.name != <x> { str(n.name) },
    node-style: n => if n.name == <x> { (radius: 0, stroke: none) } else { (:) },
    draw-after: (g, _) => {
      let x = nodes(g).find(n => n.name == <x>).pos
      overlays.counterterm((x.x, x.y), scheme: scheme)
    })
  #grid(columns: 3, align: center, gutter: 1em, ..schemes.map(panel), ..schemes)
  #cetz.canvas(length: 20pt, {
    for (x, direction) in ((0, "in"), (3, "out")) {
      overlays.puncture((x, 0), orientation: direction, color: rgb("#087e78"))
      cetz.draw.content((x + 0.4, 0), direction + "ward", anchor: "west")
    }
  })
  ```)

  `overlays.counterterm` distinguishes `"ms-bar"`, `"on-shell"`, and
  `"unspecified"` schemes, while `overlays.puncture` renders an inward (⊗)
  or outward (⊙) puncture via `orientation: "in"` or `"out"`.
]

#let legend-concepts = [
  #block(sticky: true)[
    === Data-driven legends

    To keep a diagram and its key strictly in sync, `legend.edge-swatch`
    draws each sample stroke using the same `edge-style` callback passed to
    `draw`, and `legend.key` arranges swatches and captions into clean
    titled sections.
  ]

  #example(```typ
  #let ink = rgb("#3d2645")
  #let line(..style) = legend.edge-swatch(
    unit: 5mm,
    length: 2.3,
    edge-style: _ => (stroke: ink + 1.1pt) + style.named(),
  )
  #block(width: 14.5cm, legend.key(
    title: [Diagram key],
    font-size: 9.5pt,
    header-size: 10pt,
    title-size: 11pt,
    column-gutter: 12pt,
    (
      (
        title: [Propagators],
        items: (
          (line(), [fermion]),
          (line(pattern: "wave", pattern-amplitude: 0.14, pattern-wavelength: 0.52), [photon]),
          (line(pattern: "coil", pattern-amplitude: 0.14, pattern-wavelength: 0.52), [gluon]),
          (line(stroke: (paint: ink, thickness: 1.1pt, dash: "dashed")), [scalar]),
        ),
      ),
      (
        title: [Topology],
        items: (
          (line(split-gap: 0.5), [cut edge]),
          (legend.under-crossing-swatch(color: ink, length: 5mm, width: 1.5), [crossing]),
          (legend.swatch(width: 1.8, length: 5mm, {
            overlays.rooted-cut-ray((-1.2, 0.0), angle: 0deg, length: 1.8)
          }), [final-state cut]),
        ),
      ),
    ),
  ))
  ```)

  `legend.under-crossing-swatch` draws a ready-made crossing mark, while
  `legend.swatch` wraps arbitrary CeTZ elements such as a rooted cut ray.

  #_note("Legend width", [
    `legend.key` distributes available width across its sections, so inside
    an unsized container wrap it in a block with an explicit width such as
    `14.5cm`.
  ])

  Swatches also align cleanly with the text baseline for inline prose—for
  example, the wavy stroke #_inline-output(legend.edge-swatch(edge-style: _ => (
    stroke: rgb("#3d2645") + 1.1pt,
    pattern: "wave",
    pattern-amplitude: 0.14,
    pattern-wavelength: 0.55,
  ))) represents a photon within running text.
]

#let _displayed-code(code) = {
  code
    .text
    .split("\n")
    .filter(line => not line.starts-with(">>>"))
    .map(line => line.trim("<<<", at: start))
    .join("\n")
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

#let _show-example-source(code, ..args) = {
  block(raw(_displayed-code(code), lang: "typ", block: true))
  _output(_example-output(code))
}

#let _show-example-visual(code, ..args) = {
  _example-layout(_displayed-code(code), _example-output(code))
}

// Keep Tidy's parameter text and spacing, with the same white paper as the guide.
#let _reference-parameter(render, name, ..args) = {
  let entry = render(name, ..args)
  block(width: 100%, inset: entry.inset, breakable: name == "source-style", entry.body)
}

// Keep a docstring's standalone bold subheadings with the text below them.
// A `show par` rule can't do this: Typst has already resolved `strong` there.
#let _eval-docstring(docstring, style-args) = {
  let parts = docstring.split("```")
  for index in range(0, parts.len(), step: 2) {
    parts.at(index) = parts.at(index).replace(
      regex("(?m)^ *(\\*[^*\n]+\\*) *$"),
      found => "#block(sticky: true, above: 1.1em, below: 0.55em)[" + found.captures.first() + "]",
    )
  }
  tidy.utilities.eval-docstring(parts.join("```"), style-args)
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
    let _ = style.insert("show-parameter-block",
      _reference-parameter.with(style.show-parameter-block))
    let _ = style.insert("show-function", (fn, style-args) => {
      if style-args.colors == auto { style-args.colors = tidy.styles.default.colors }
      let desc = fn.description
      let fence = desc.position("```")
      let (lead, rest) = if fence != none and fence <= 450 {
        (desc.slice(0, fence), desc.slice(fence))
      } else {
        let split = desc.position("\n\n")
        if split == none or desc.len() <= 450 {
          (desc, "")
        } else {
          (desc.slice(0, split), desc.slice(split))
        }
      }
      block(sticky: true, width: 100%, above: 1.4em, below: 0.4em)[
        #heading(fn.name, level: style-args.first-heading-level + 1)
        #if style-args.enable-cross-references {
          label(style-args.label-prefix + fn.name + "()")
        }
        #if lead.trim() != "" {
          _eval-docstring(lead, style-args)
        }
      ]
      if rest.trim() != "" {
        _eval-docstring(rest, style-args)
      }
      block(breakable: style-args.break-param-descriptions, {
        heading(
          tidy.utilities.get-local-name("parameters", style-args: style-args),
          level: style-args.first-heading-level + 2,
        )
        (style-args.style.show-parameter-list)(fn, style-args: style-args)
      })
      for (name, info) in fn.args {
        if style-args.omit-private-parameters and name.starts-with("_") {
          continue
        }
        let types = info.at("types", default: ())
        let description = info.at("description", default: "")
        if description == "" and style-args.omit-empty-param-descriptions { continue }
        (style-args.style.show-parameter-block)(
          name, types, _eval-docstring(description, style-args),
          style-args,
          show-default: "default" in info,
          default: info.at("default", default: none),
          function-name: style-args.label-prefix + fn.name,
        )
      }
      v(4.8em, weak: true)
    })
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
  #graph-concepts
  #graph-objects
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

  Reference listings run against Linnest's shared prelude (`cetz`, the
  Linnest bindings, and the reusable `samples` fixture module). Each
  listing sets up any graph it uses and ends with a representative
  rendering or evaluation call; where a figure shows paired or multi-panel
  drawings, it compares variations of that displayed call (with panel
  captions or visual equations distinguishing the variants).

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
#show raw.where(block: true): set text(size: 8.5pt)
#show raw.where(block: true): set par(justify: false, leading: 0.42em)
#show selector.or(
  raw.where(block: true, lang: "typ"),
  raw.where(block: true, lang: "dot"),
  raw.where(block: true, lang: "text"),
  raw.where(block: true, lang: "sh"),
): set block(
  width: 100%,
  breakable: false,
  above: 1.2em,
  below: 1.4em,
  outset: 0.5em,
  inset: 0pt,
  radius: 4pt,
  fill: gradient.linear(
    dir: ltr,
    (rgb("#f4f7fb"), 0%), (rgb("#f4f7fb"), 55%),
    (white, 84%), (white, 100%),
  ),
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
