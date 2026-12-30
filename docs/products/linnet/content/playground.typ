#import "../../shared.typ": source-link

#let playground = [
= Linnet playground

Edit the DOT source or drag the drawing, and Linnest lays the graph out live.

#context if target() == "html" {
  html.elem("div", attrs: (
    class: "linnet-playground",
    "data-linnet-playground": "true",
    "aria-label": "Linnet playground",
  ))[
    #html.elem("p", attrs: (class: "linnet-playground-fallback"))[
      The playground needs JavaScript and WebAssembly. Without them, run the
      #source-link("crates/linnet-py/examples/layout_stream.py", label: "Python layout example")
      locally or start with the #link("quickstart/python/")[Python quickstart].
    ]
  ]
} else {
  [The online documentation embeds the playground here. To watch a layout run locally, open the
  #source-link("crates/linnet-py/examples/layout_stream.py", label: "Python layout example").]
}

With ImPrEd, Force, or Anneal, drag a vertex, an edge, or a leg while the solver runs, and
double-click a vertex to pin it. ImPrEd keeps every move free of new crossings.

A source can hold several graphs, such as a DOT file of GammaLoop diagrams. The _Graph_ bar then
switches between them, keeping the solver and its settings, and exports contain only the selected
graph. _Grid_ shows an overview of all graphs: click a card to open that graph, or its line number
to jump to its source. Moving the cursor through the source selects the graph under it, and the
line numbers mark its lines.

The page runs Linnest's Rust code as WebAssembly in your browser. Your graph never leaves the
page, and there is no Python runtime to download.

== Four solvers

*ImPrEd* starts from an embedding with as few crossings as Linnest finds, then relaxes it without
adding any. *Force* starts in three dimensions and flattens the drawing as it cools, which suits
dense or symmetric graphs. *Anneal* adds thermal moves to the force energy that untangle
crossings, each priced at _Crossing penalty_; its _Method_ hops between relaxed layouts
(_Basin-hopping_) or kicks the force integration as it cools (_Stochastic FIRE_). *Layered* ranks
the vertices along the arrows and suits workflows and dependency graphs.

_Solver controls_ shows the settings of the selected solver. _Spacing_, _Leg length_,
_Attraction_, _Spread_, _Leg pull_, _Edge clearance_, and _Edge repulsion_ are the unified
arguments of Linnest's `layout`: each multiplies the solver's own default, so `1` is the default
everywhere, and a value stays when you switch solvers. _Edge repulsion_ sets how strongly edges
push one another apart, which widens bubbles of parallel edges and spreads the edges around a
vertex; `0` turns it off. ImPrEd divides all of its forces by the largest of _Attraction_,
_Spread_, _Spread_ times _Edge repulsion_, and _Leg pull_ when that exceeds `1`, and again by
_Edge clearance_ when that exceeds `1`, which keeps their balance and its steps stable; _Copy
Typst_ writes the divided values.

== Cross sections

Two edge attributes turn a graph into a cross section, as in the _Cross-section & annulus_
example. An incoming and an outgoing leg with the same `is_cut` value are two ends of one
initial-state edge. Edges with the same `cut` value are the propagators crossed by one final
state, drawn as a cut through them. _Annulus_ glues the initial state and rolls the strip into a
ring. Dragging one end of a glued leg moves its partner too.

== Take the drawing with you

_Styled SVG_ shows the drawing as Linnest exports it, with details on hover and a selection that
can be copied. _Copy Typst_ gives a document that lays out and draws the same graph with
#link("guides/linnest/")[Linnest], so it can go into a paper. If Linnest cannot start from your
pinned vertices, or would not settle where you dragged the drawing, the document holds every
position instead. _Copy DOT_ keeps the pinned vertices as `pos` attributes at the points shown,
in place of their `shift`.

== Continue in Python

The #source-link("crates/linnet-py/examples/layout_stream.py", label: "Python layout example")
streams the force solver into a local Marimo notebook.

The #link("quickstart/python/")[Python quickstart] has an editable notebook containing its graph
example. Edit the Python cell and use its play button to inspect the resulting graph.

The #link("guides/python-rendering/")[Python rendering guide] provides a complete editable
workflow with custom styles and arbitrary Python payloads.

The #link("reference/python/")[Python reference] documents the full API. Its examples can depend
on earlier definitions, local files, or rendering dependencies, so they are not all runnable
as independent notebook cells yet.
]
