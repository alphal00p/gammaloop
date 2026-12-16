// Standalone example demonstrating `linnest.overlays`, `linnest.legend`, and
// GammaLoop's selective physics `visual-alphabet.typ` template.

#set page(width: 17.2cm, height: auto, margin: 10mm, fill: white)
#set text(size: 9pt)

#import "../src/lib.typ" as linnest
#import "../../../../assets/embedded/drawing/templates/visual-alphabet.typ" as alphabet

= Linnest Visual Alphabet & Cut Overlays

== Full Physics Visual Vocabulary

#alphabet.vocabulary(linnest)

#v(8pt)
== Selective Subset (Propagators Only, Custom Particle List)

#alphabet.vocabulary(
  linnest,
  groups: ("propagators",),
  particles: (("d", [quark]), ("a", [photon]), ("g", [gluon]), ("plain", [scalar line])),
  title: [QED / QCD Propagator Key],
  divider-height: 48pt,
)
