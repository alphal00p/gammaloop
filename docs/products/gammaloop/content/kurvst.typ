#import "../../shared.typ": boundary
#import "/crates/kurvst/typst/docs/manual.typ": manual as kurvst-manual

#let kurvst = [
= Kurvst curve and path API

Kurvst wraps Rust's #link("https://github.com/linebender/kurbo")[Kurbo] 2D curve
geometry library in WebAssembly for Typst and CeTZ. The full Kurvst manual below
covers the path operations and patterns used in GammaLoop diagrams.

#boundary("Geometry rather than topology", [
  Kurvst transforms curve geometry. Linnet and Linnest own graph topology and layout;
  GammaLoop's drawing templates combine those results with Kurvst paths and styles.
])

#kurvst-manual
]
