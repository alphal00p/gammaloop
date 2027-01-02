#import "crates/linnest/typst/src/lib.typ": graph
#import "crates/linnest/typst/src/render/layout.typ" as renderer
#import "gamma-physics-edge-style.typ" as physics
#import "gamma-layout-core.typ": bind-render
#set page(width: auto, height: auto)

#let render = bind-render(
  graph: graph,
  renderer: renderer,
  physics: physics,
  edge-style: (default-edge: physics.default-edge, map: physics.default-map),
)

// Imported endpoint data is untrusted: the templates print only validated
// half-edge IDs and ordinals and never evaluate imported strings. The payload
// aborts the render if it ever reaches Typst's `eval` in an index source.
#let payload = "1) #panic(sys.version) ("
#let index = physics.half-edge-index
#let gluon = (particle: "g")
#let photon = (particle: "a")
#let styles = ("alphabet", "graph", "raw")

// JSON port statements whose index entries carry a string, negative or
// fractional hedge, or a string, zero or fractional ordinal are no index
// metadata: the half-edge keeps its derived indices.
#for entry in (
  "{\"kind\": \"lorentz\", \"hedge\": \"" + payload + "\"}",
  "{\"kind\": \"lorentz\", \"hedge\": \"2\"}",
  "{\"kind\": \"lorentz\", \"hedge\": -1}",
  "{\"kind\": \"lorentz\", \"hedge\": 1.5}",
  "{\"kind\": \"adjoint\", \"ordinal\": \"" + payload + "\"}",
  "{\"kind\": \"adjoint\", \"ordinal\": \"2\"}",
  "{\"kind\": \"adjoint\", \"ordinal\": 0}",
  "{\"kind\": \"adjoint\", \"ordinal\": 1.5}",
) {
  let statement = "{\"indices\": [\"bispinor\", " + entry + "]}"
  for style in styles {
    assert.eq(
      physics.half-edge-tensor-indices(
        (hedge: 2, side: "source", statement: statement),
        gluon,
        index-style: style,
      ),
      (index("lorentz", 2, index-style: style), index("adjoint", 2, index-style: style)),
      message: statement + " " + style,
    )
  }
}
// Valid entries still override the derived indices.
#assert.eq(
  physics.half-edge-tensor-indices(
    (hedge: 2, side: "source", statement: "{\"indices\": [{\"kind\": \"adjoint\", \"hedge\": 0, \"ordinal\": 2}]}"),
    gluon,
  ),
  (index("adjoint", 0, ordinal: 2),),
)

// Endpoint `tensor-indices` strings, in every style and dimension setting or
// as a bare string, are ignored instead of evaluated.
#let untrusted = (
  alphabet: ("false": (payload,), "true": (payload,)),
  graph: ("false": (payload,), "true": (payload,)),
  raw: ("false": (payload,), "true": (payload,)),
)
#for tensor-indices in (untrusted, payload) {
  for style in styles {
    for show-dimensions in (false, true) {
      let options = (index-style: style, show-dimensions: show-dimensions)
      assert.eq(
        physics.half-edge-tensor-indices(
          (hedge: 9, side: "source", data: (diagram-hedge: 4, tensor-indices: tensor-indices)),
          photon,
          ..options,
        ),
        (index("lorentz", 4, ..options),),
        message: repr((style, show-dimensions)),
      )
    }
  }
}

// A string diagram half-edge or inspection identity is no half-edge ID, so it
// carries no derived indices; the drawn half-edge never stands in for it.
#assert.eq(
  physics.half-edge-tensor-indices((hedge: 9, side: "source", data: (diagram-hedge: payload)), photon),
  (),
)
#assert.eq(
  physics.half-edge-tensor-indices(
    (hedge: 9, side: "sink", edge: (inspection: (sink-hedge: payload))),
    photon,
  ),
  (),
)
#assert.eq(
  physics.half-edge-tensor-indices((hedge: 9, side: "source", data: (diagram-hedge: -1)), photon),
  (),
)

// Explicit index families without their own `hedge` take the half-edge ID
// only when it is one: with an invalid inherited ID they carry no index, as
// derived ones, instead of aborting. Literal entries and families with their
// own valid `hedge` remain, in JSON port statements and native data alike.
#for style in styles {
  assert.eq(
    physics.half-edge-tensor-indices(
      (hedge: 2, side: "source", data: (diagram-hedge: -1), statement: "{\"indices\":[\"lorentz\"]}"),
      gluon,
      index-style: style,
    ),
    (),
    message: style,
  )
  let kept = ([#"x"], index("adjoint", 4, index-style: style))
  assert.eq(
    physics.half-edge-tensor-indices(
      (
        hedge: 2,
        side: "source",
        data: (diagram-hedge: -1),
        statement: "{\"indices\":[\"lorentz\", \"x\", {\"kind\": \"adjoint\", \"hedge\": 4}, {\"kind\": \"adjoint\", \"ordinal\": 2}]}",
      ),
      gluon,
      index-style: style,
    ),
    kept,
    message: style,
  )
  assert.eq(
    physics.half-edge-tensor-indices(
      (
        hedge: 2,
        side: "source",
        data: (
          diagram-hedge: -1,
          indices: ("lorentz", "x", (kind: "adjoint", hedge: 4), (kind: "adjoint"), $rho$),
        ),
      ),
      gluon,
      index-style: style,
    ),
    kept + ($rho$,),
    message: style,
  )
}

// Native `indices` whose families carry a string, negative or fractional
// hedge, a string, zero or fractional ordinal, or an unknown kind are no index
// metadata either: the half-edge keeps its derived indices.
#for entry in (
  (kind: "lorentz", hedge: payload),
  (kind: "lorentz", hedge: "1"),
  (kind: "lorentz", hedge: -1),
  (kind: "lorentz", hedge: 1.5),
  (kind: "adjoint", ordinal: payload),
  (kind: "adjoint", ordinal: "2"),
  (kind: "adjoint", ordinal: 0),
  (kind: "adjoint", ordinal: 1.5),
  (kind: payload),
  (hedge: 1),
  1,
) {
  for style in styles {
    assert.eq(
      physics.half-edge-tensor-indices(
        (hedge: 9, side: "source", data: (diagram-hedge: 4, indices: ("bispinor", entry))),
        photon,
        index-style: style,
      ),
      (index("lorentz", 4, index-style: style),),
      message: repr(entry) + " " + style,
    )
  }
}

// Only math content counts as a trusted label: strings in the render option
// are ignored as well, and leave the derived indices.
#for labels in (("4": untrusted), ("4": (alphabet: ("false": payload))), ("4": payload), payload) {
  assert.eq(
    physics.half-edge-tensor-indices(
      (hedge: 4, side: "source"),
      photon,
      tensor-index-labels: labels,
    ),
    (index("lorentz", 4),),
    message: repr(labels),
  )
}

// A full render of imported DOT with such port statements keeps its derived
// indices, and the trusted labels of the render option reach the stored
// half-edge label callback.
#let trusted = ("0": (alphabet: ("false": ($italic(ρ)_(7)$,))))
#context render(
  (
    options: (show-half-edge-ids: true, show-tensor-indices: true, tensor-index-labels: trusted),
    layouts: ((steps: 0, label-steps: 0),),
    draw: (
      title: none,
      draw-after: (g, _) => {
        let label = graph.info(g).data.at("linnest-style").at("half-edge-label")
        let half-edge = (hedge: 0, side: "source", edge: photon)
        assert.eq(
          label(half-edge),
          physics.half-edge-label(
            half-edge,
            show-half-edge-ids: true,
            show-tensor-indices: true,
            tensor-index-labels: trusted,
          ),
        )
        assert.eq(
          physics.half-edge-tensor-indices(half-edge, photon, tensor-index-labels: trusted),
          ($italic(ρ)_(7)$,),
        )
        ()
      },
    ),
  ),
  input: ```dot
  digraph {
    a [pos="0,0!"]; b [pos="4,0!"];
    a -> b [particle=a];
    a -> b [particle=g, source="{\"indices\": [{\"kind\": \"lorentz\", \"hedge\": \"1) #panic(sys.version) (\"}]}", sink="{\"indices\": [{\"kind\": \"adjoint\", \"ordinal\": \"2) #panic(sys.version) (\"}]}"];
  }
  ```.text,
)
