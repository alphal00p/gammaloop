#import "layout.typ": layout, portal-diagram-options
#import "../theme.typ": palette
#import "../../../../assets/embedded/drawing/templates/physics-edge-style.typ": (
  momentum-arrow-defaults,
)

// Portal variant of GammaLoop's generated figure template. The graph source,
// family and optional momentum-arrow treatment live in each asset's `.typ`
// file; layout and particle drawing remain Linnest's responsibility. A figure
// may add particle styles (`edge-map`) and drawing options such as Linnest
// overlays (`diagram-options`) on top of the portal defaults.
#let render(
  input,
  amplitude-mode: false,
  cross-section-mode: false,
  momentum-arrows: false,
  unit: 1.5,
  edge-map: (:),
  diagram-options: (:),
) = {
  set page(width: auto, height: auto, margin: (x: 2mm, y: 2mm), fill: none)
  set text(fill: palette.ink)

  context layout(
    input,
    columns: 1,
    unit: unit,
    typst-fields: "plain",
    diagram-options: portal-diagram-options + diagram-options,
    edge-style-options: (
      momentum-arrows: momentum-arrows,
      show-edge-index: false,
      show-momentum: false,
      show-particle: auto,
      label-fill: palette.ink,
      momentum-arrow-stroke: momentum-arrow-defaults.stroke
        + (paint: palette.ink),
      map: edge-map,
    ),
    style-options: (node-label: none),
    amplitude-mode: amplitude-mode,
    cross-section-mode: cross-section-mode,
    additional-data: (
      seed: 42,
    ),
  )
}
