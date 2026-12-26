#import "../../../../crates/linnest/typst/src/lib.typ": graph, subgraph
#import "../../../../crates/linnest/typst/src/render/layout.typ" as renderer
#import "../../../../assets/embedded/drawing/templates/layout-core.typ": (
  bind-layout,
)
#import "../../../../assets/embedded/drawing/templates/physics-edge-style.typ" as physics
#import "edge-style.typ" as edge-style
#import "../theme.typ": palette

#let portal-node-style(node) = if (
  node.at("hidden", default: false) in (true, "true")
) {
  (radius: 0, fill: none, stroke: none)
} else {
  (:)
}

// Drawing options shared by every portal graph. A figure may extend them, for
// example with a `draw-after` overlay; `layout(diagram-options: ...)` replaces
// the bound options, so extensions merge onto these.
#let portal-diagram-options = (
  title: none,
  node-fill: none,
  node-stroke: palette.ink + 1.45pt,
  node-style: portal-node-style,
)

// Website adapter: GammaLoop supplies the same particle and external-edge
// policy as save-dot; Linnest owns layout and the transparent presentation.
#let layout = bind-layout(
  graph: graph,
  subgraph: subgraph,
  renderer: renderer,
  physics: physics,
  edge-style: edge-style,
  diagram-options: portal-diagram-options,
)
