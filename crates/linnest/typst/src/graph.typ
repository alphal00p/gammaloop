// Public graph API.
//
// Keep user-facing constructors, queries, and modifiers here. The
// serialization-heavy implementation lives in `impl/graph.typ`.

#import "impl/graph.typ" as _impl

#let graph-bytes(graph) = _impl.graph-bytes(graph)
#let with-bytes(graph, graph-bytes) = _impl.with-bytes(graph, graph-bytes)

/// Construct a graph from a versioned Linnest graph-spec CBOR document.
///
/// This is the native renderer boundary. Unlike @parse, it does not parse DOT.
/// -> dictionary
#let from-spec(input) = _impl.from-spec(input)

/// Build one graph object from a stream of node and edge items.
///
/// Use @node, @source, @sink, and @edge to create graph items. Positional items
/// may be passed as comma-separated arguments or yielded from a Typst code
/// block.
/// -> dictionary
#let build(
  /// Node and edge items returned by @node and @edge.
  /// The best way to use these is to use a code scope, so that the edges and nodes append each other:
  ///
  /// ```example
  /// #let g = build({
  ///   node(<a>, label: [a])
  ///   node(<b>, label: [b])
  ///   node(<c>, label: [c])
  ///   edge(source(<a>), sink(<b>))
  ///   edge(source(<b>), sink(<c>))
  ///   edge(source(<a>), sink(<c>))
  /// })
  /// >>>#align(center+horizon, draw(layout(g)))
  /// ```
  /// -> array
  ..items,
  /// Graph name.
  /// ```example
  /// #let g = build(name: "My Graph", {
  /// })
  /// #info(g).name
  /// ```
  ///  -> none | string
  name: none,
  /// Native Typst graph data.
  ///
  /// ```example
  /// #let g = build(data: (a:(b:(1, ))), {
  /// })
  /// #info(g).data
  /// ```
  /// -> any
  data: none,
  /// Flat graph statements, that get turned into a string to string dictionary in rust. Used by DOT parsing; values cannot nest.
  /// ```example
  /// #let g = build(statements: (a:1), {
  /// })
  /// #info(g).global-statements
  /// ```
  ///  -> dictionary
  statements: (:),
  /// Flat default node statements. Used by DOT; values cannot nest. -> dictionary
  default-node-statements: (:),
  /// Flat default edge statements. Used by DOT parsing; values cannot nest. These are applied/delegated to all edges.
  /// ```example
  /// #let g = build(default-edge-statements: (a:1), {
  ///    node(<a>)
  ///    edge(source(<a>))
  ///    edge(sink(<a>))
  /// })
  /// #edges(g).map(e=>e.statements)
  /// ```
  ///-> dictionary
  default-edge-statements: (:),
  /// Default data merged into every node data. Captured node data fields override it.
  /// ```example
  /// #let g = build(default-node-data: (a:1), {
  ///    node(<a>)
  ///    node(<b>,a:2)
  ///    node(<c>,b:(a:1))
  /// })
  /// #nodes(g).map(n=>n.data)
  /// ```
  ///  -> any
  default-node-data: none,
  /// Default data merged into every edge data. Captured edge data fields override it.
  /// ```example
  /// #let g = build(default-edge-data: (a:1,b:[$m_mu$]), {
  ///    node(<a>,id:0)
  ///    edge(source(<a>),id:1)
  ///    edge(sink(<a>),<e>,id:0,b:[#set text(font: "DejaVu Sans Mono")
  ///    This is a test: ])
  /// })
  /// #edges(g).map(e=>e.data.b).join()
  /// ```
  /// -> any
  default-edge-data: none,
  /// Default data merged into every source half-edge data. Captured source data fields override it.
  /// ```example
  /// #let g = build(default-source-data: (a:1), {
  ///    node(<a>)
  ///    edge(source(<a>))
  ///    edge(sink(<a>))
  /// })
  /// #edges(g).map(e=>if e.source != none {e.source.data} else {none})
  /// ```
  /// -> any
  default-source-data: none,
  /// Default data merged into every sink half-edge data. Captured sink data fields override it.
  /// ```example
  /// #let g = build(default-sink-data: (a:1), {
  ///    node(<a>)
  ///    edge(source(<a>))
  ///    edge(sink(<a>))
  /// })
  /// #edges(g).map(e=>if e.sink != none {e.sink.data} else {none})
  /// ```
  /// -> any
  default-sink-data: none,
) = _impl.build(
  (
    name: name,
    data: data,
    statements: statements,
    default-edge-statements: default-edge-statements,
    default-node-data: default-node-data,
    default-edge-data: default-edge-data,
    default-source-data: default-source-data,
    default-sink-data: default-sink-data,
    default-node-statements: default-node-statements,
    nodes: (),
    edges: (),
  ),
  ..items,
)

/// Parse one or more DOT graphs into graph objects.
///
/// Default data are applied before `eval-*` fields are evaluated, so
/// default data strings can refer to parsed record fields such as `#str(name)`.
/// Parsed fields take precedence over default data fields, so DOT
/// `label="..."` overrides `default-node-data: (label: ...)`.
///
/// Linnest uses Linnet's DOT parser for DOT syntax and then gives special meaning to a
/// small set of attributes. Every other attribute is preserved as a flat string
/// statement. Preserved statements are visible through @info, @nodes, @edges,
/// @map, and @eval-fields, but they do not become native Typst `data` unless a
/// matching `eval-*` argument is passed.
///
/// ````example
/// #let src = ```dot
/// digraph { a [label="A"]; }
/// ```
/// #let n = nodes(parse(src.text).first()).first()
/// #n.statements.label
/// #n.data
/// ````
///
/// Graph-level handling:
///
/// - The DOT graph name becomes `graph.info(g).name`. A graph-level `name`
///   attribute can name an anonymous graph; a named `graph`/`digraph` header
///   takes precedence.
///
/// ````example
/// #let src = ```dot
/// digraph header_wins { graph [name="ignored"]; a }
/// ```
/// #info(parse(src.text).first()).name
/// ````
///
/// - Top-level `key=value` statements and `graph [key=value]` attributes become
///   `graph.info(g).global-statements`, except for the consumed `name`. They do
///   not configure layout, even when a key looks like a layout option; pass
///   layout options directly to #api-link("layout-", "layout").
///
/// ````example
/// #let src = ```dot
/// digraph { steps=1; graph [subtitle="nested"]; a }
/// ```
/// #let statements = info(parse(src.text).first()).global-statements
/// #statements.steps
/// #statements.subtitle
/// ````
///
/// - `node [key=value]` and `edge [key=value]` become
///   `default-node-statements` and `default-edge-statements`. They are merged
///   into each parsed node or edge before local attributes, so local attributes
///   override defaults.
///
/// ````example
/// #let src = ```dot
/// digraph { node [color=gray]; edge [particle=g]; a [color=red]; a -> b }
/// ```
/// #let g = parse(src.text).first()
/// #nodes(g).first().statements.color
/// #edges(g).first().statements.particle
/// ````
///
/// Node handling:
///
/// - The DOT node id becomes the node `name` returned by @nodes. If the DOT node
///   id is numeric, it is consumed as the node index instead and the public
///   `name` is `none`.
///
/// ````example
/// #let src = ```dot
/// digraph { alpha; 1; }
/// ```
/// #nodes(parse(src.text).first()).map(n => n.name)
/// ````
///
/// - `id=<n>` is also consumed as an explicit node index. Explicit node indexes
///   must be unique and in bounds after parsing.
///
/// ````example
/// #let src = ```dot
/// digraph { a [id=1]; b [id=0]; }
/// ```
/// #nodes(parse(src.text).first()).map(n => n.name)
/// ````
///
/// - `style=invis` marks the DOT node as a dangling external endpoint. It is
///   not returned by @nodes. Its remaining attributes are copied onto the
///   external edge that touches it, except `shape` and `label`; `style` and
///   `id` are consumed.
///
/// ````example
/// #let src = ```dot
/// digraph { ext [style=invis, column=left, label=skip]; ext -> a [id=0]; }
/// ```
/// #let g = parse(src.text).first()
/// #nodes(g).map(n => n.name)
/// #edges(g).first().statements.column
/// #edges(g).first().statements.at("label", default: none)
/// ````
///
/// - Node `style` is consumed for every node; only `style=invis` has special
///   behavior. Use another attribute name for drawing style metadata that must
///   survive parsing.
///
/// ````example
/// #let src = ```dot
/// digraph { a [style=filled, "draw-style"=filled]; }
/// ```
/// #nodes(parse(src.text).first()).first().statements
/// ````
///
/// - `pos` is parsed as node placement. Simple numeric values are exposed as
///   `node.pos`; extended placement values are used by
///   #api-link("layout-", "layout"). `pin` is an explicit layout constraint and
///   is not exposed as a public statement. The `pos-x-set` and `pos-y-set`
///   record fields say which axes were explicitly supplied, including for
///   partial placements whose resolved `pos` contains both coordinates. @dot
///   preserves them as canonical Linnest DOT extension attributes.
///
/// ````example
/// #let src = ```dot
/// digraph { a [id=0, pos="0,0!"]; b [id=1, pos="ref(node:0)+2,0!"]; }
/// ```
/// #let parsed-nodes = nodes(parse(src.text).first())
/// #parsed-nodes.map(n => n.pos)
/// #parsed-nodes.map(n => n.statements.at("pin", default: none))
/// ````
///
/// - `shift` is parsed as a drawing shift and also remains available as a
///   statement. `eval` is retained for legacy round-tripping. Other node
///   attributes are preserved as node statements.
///
/// ````example
/// #let src = ```dot
/// digraph { a [shift="0.1,0", eval=legacy, label=A]; }
/// ```
/// #let n = nodes(parse(src.text).first()).first()
/// #n.shift
/// #n.statements
/// ````
///
/// Edge handling:
///
/// - `id=<n>` is consumed as the edge index. It is not preserved as a statement;
///   drawing callbacks expose the resulting stable edge index as `eid`.
///   Explicit edge indexes must be unique and in bounds. Without explicit ids,
///   edge order is parser-internal, not DOT input order.
///
/// ````example
/// #let src = ```dot
/// digraph { a -> b [id=1, label=later]; b -> c [id=0, label=first]; }
/// ```
/// #let parsed-edges = edges(parse(src.text).first())
/// #parsed-edges.map(e => e.edge)
/// #parsed-edges.map(e => e.statements.label)
/// #parsed-edges.map(e => e.statements.at("id", default: none))
/// ````
///
/// - `dir=forward`, `dir=back`, and `dir=none` become edge orientations
///   `"default"`, `"reversed"`, and `"undirected"`. If omitted, directed DOT
///   edges are `"default"` and undirected DOT edges are `"undirected"`.
///
/// ````example
/// #let src = ```dot
/// digraph { a -> b [id=0]; b -> c [id=1, dir=back]; c -> d [id=2, dir=none]; }
/// ```
/// #edges(parse(src.text).first()).map(e => e.orientation)
/// ````
///
/// - `source="..."` and `sink="..."` are consumed as endpoint `statement`
///   values and removed from edge statements. On an external edge, use the
///   attribute matching the real endpoint side in the DOT edge: `ext -> a`
///   uses `sink=...`, while `a -> ext` uses `source=...`.
///
/// ````example
/// #let src = ```dot
/// digraph { ext [style=invis]; ext -> a [id=0, sink=in]; a -> ext [id=1, source=out]; }
/// ```
/// #let endpoint-statement(endpoint) = if endpoint == none { none } else { endpoint.at("statement", default: none) }
/// #let parsed-edges = edges(parse(src.text).first())
/// #parsed-edges.map(e => endpoint-statement(e.source))
/// #parsed-edges.map(e => endpoint-statement(e.sink))
/// #parsed-edges.map(e => e.statements.at("source", default: none))
/// ````
///
/// - `pos` is parsed as the edge control-point placement. `pin` is an explicit
///   edge layout constraint. `shift`, `label-pos`, `label-angle`, and `bend`
///   are parsed into edge geometry fields; except for `pin`, they also remain
///   available as statements. The `pos-x-set` and `pos-y-set` record fields
///   identify explicitly supplied axes, including partial placements; @dot
///   preserves them as canonical Linnest DOT extension attributes. The
///   `label-pos-set` record field is `true` when `label-pos` was authored and
///   `false` when layout computed it; @dot preserves it the same way. Other
///   edge attributes are preserved as edge statements.
///
/// ````example
/// #let src = ```dot
/// digraph { a -> b [id=0, pos="0,1!", pin="x:@edge", shift="0.1,0", "label-pos"="0,1.2", "label-angle"="0.3rad", bend="0.4rad", particle=g]; }
/// ```
/// #let e = edges(parse(src.text).first()).first()
/// #e.pos
/// #e.shift
/// #e.label-pos
/// #e.label-angle
/// #e.bend
/// #e.statements.particle
/// #e.statements.at("pin", default: none)
/// ````
///
/// - Attributes copied from an invisible endpoint node are merged into the
///   external edge statements unless their keys are `shape` or `label`.
///
/// ````example
/// #let src = ```dot
/// digraph { ext [style=invis, column=left, shape=none, label=skip]; ext -> a [id=0]; }
/// ```
/// #edges(parse(src.text).first()).first().statements
/// ````
///
/// Port and half-edge handling:
///
/// - DOT ports of the form `node:port` and `node:port:compass` are preserved on
///   source/sink endpoint records. Numeric ports also assign explicit half-edge
///   ids. Non-numeric ports are exposed only as `port-label`.
///
/// ````example
/// #let src = ```dot
/// digraph { a:left:e -> b:0:w [id=0]; }
/// ```
/// #let e = edges(parse(src.text).first()).first()
/// #e.source.port-label
/// #e.sink.hedge
/// ````
///
/// - Compass values are exposed as `compass`; valid DOT compass names include
///   `n`, `ne`, `e`, `se`, `s`, `sw`, `w`, `nw`, `c`, and `_`.
///
/// ````example
/// #let src = ```dot
/// digraph { a:n -> b:sw [id=0]; }
/// ```
/// #let e = edges(parse(src.text).first()).first()
/// #e.source.compass
/// #e.sink.compass
/// ````
///
/// - Explicit half-edge ids from numeric ports must be unique and in bounds.
///   They are retained for half-edge ordering and for @join with `key: "id"`;
///   query and eval records expose the resulting half-edge index as `hedge`.
///
/// ````example
/// #let src = ```dot
/// digraph { a:1 -> b:0 [id=0]; }
/// ```
/// #let e = edges(parse(src.text).first()).first()
/// #e.source.hedge
/// #e.sink.hedge
/// ````
///
/// Placement fields:
///
/// - `pos="x,y"` gives a starting coordinate; `pos="x,y!"` pins both axes.
///
/// ````example
/// #let src = ```dot
/// digraph { a [id=0, pos="0,0"]; b [id=1, pos="2,0!"]; a -> b; }
/// ```
/// #let parsed = parse(src.text).first()
/// #nodes(parsed).map(n => n.pos)
/// #nodes(layout(parsed, steps: 10, seed: 1)).map(n => n.pos)
/// ````
///
/// - `pos="ref(node:<id>)+dx,dy!"` and `pos="ref(edge:<id>)+dx,dy!"` reference
///   explicit DOT node or edge ids, not names and not implicit parse order.
///
/// ````example
/// #let src = ```dot
/// digraph { a [id=0, pos="1,1!"]; b [id=1, pos="ref(node:0)+2,0!"]; a -> b [id=0, pos="ref(node:1)+0,1!"]; }
/// ```
/// #let g = parse(src.text).first()
/// #nodes(g).at(1).pos
/// #edges(g).first().pos
/// ````
///
/// - Axis form accepts `x:<coord>` and `y:<coord>` entries. `!` applies to the
///   individual axis, for example `pos="x:2!,y:0"`.
///
/// ````example
/// #let src = ```dot
/// digraph { a [id=0, pos="x:2!,y:0"]; }
/// ```
/// #nodes(parse(src.text).first()).first().pos
/// ````
///
/// - Group coordinates use `@name`, `@+name`, or `@-name` in axis form and must
///   be pinned with `!`, for example `pos="x:@-left!,y:@row!"`.
///
/// ````example
/// #let src = ```dot
/// digraph { ext [style=invis]; ext -> a [id=0, pos="x:@-left!,y:@row!"]; }
/// ```
/// #edges(layout(parse(src.text).first(), layout-algo: "tree")).first().pos
/// ````
///
/// - `pin` accepts numeric point constraints, `x:<coord>`, `y:<coord>`, and
///   grouped constraints such as `x:@left`, `x:@+right`, or `@row`.
///
/// ````example
/// #let src = ```dot
/// digraph {
///   a -> b [id=0, pin="x:@+side"];
///   a -> c [id=1, pin="x:@-side"];
///   b -> c [id=2];
/// }
/// ```
/// #let g = layout(parse(src.text).first(), layout-algo: "tree")
/// #draw(g)
/// #edges(g).slice(0, 2).map(e => calc.round(e.pos.x, digits: 3))
/// ````
/// -> array
#let parse(
  /// DOT source text containing one or more `graph` or `digraph` definitions. -> string | bytes
  input,
  /// Default data merged into every node data. Captured node data fields override it, but bare dot statements don't set data fields. To turn statements into data fields, use `eval-node-fields`.
  ///
  /// ````example
  /// #let a = ```dot
  /// digraph {
  /// a -> b -> c -> d -> a
  /// a -> a
  /// b -> d
  /// c [particle="q"]
  /// }
  /// ```
  /// #let g = parse(a.text,default-node-data:(particle:"g")).at(0)
  /// #nodes(g).map(n=>n.data.particle)
  /// ````
  ///   -> any
  default-node-data: none,
  /// Node fields to evaluate into node data. The eval scope includes node
  /// statements plus `node`, `name`, and `pos`.
  ///
  /// ````example
  /// #let src = ```dot
  /// digraph { a [label="#str(name)"]; }
  /// ```
  /// #nodes(parse(src.text, eval-node-fields: "label").first()).first().data.label
  /// ````
  /// -> string | array
  eval-node-fields: (),
  /// Default data merged into every edge data. Captured edge data fields override it, but bare dot statements don't set data fields. To turn statements into data fields, use `eval-edge-fields`.
  ///
  /// -> any
  default-edge-data: none,
  /// Edge statement fields to evaluate into `graph.edges(g).at(i).data`. The eval
  /// scope includes edge statements plus `edge`, `orientation`, endpoint records,
  /// placement fields, and existing edge data. Drawing callbacks later expose the
  /// edge index as `eid`.
  ///
  /// ````example
  /// #let src = ```dot
  /// digraph { a -> b [id=0, label="#orientation"]; }
  /// ```
  /// #edges(parse(src.text, eval-edge-fields: "label").first()).first().data.label
  /// ````
  /// -> string | array
  eval-edge-fields: (),
  /// Default data merged into every source half-edge data. Captured source data fields override it. -> any
  default-source-data: none,
  /// Source half-edge fields to evaluate into `edge.source.data`. The eval scope
  /// includes source endpoint fields `statement`, `port-label`, `compass`, `node`,
  /// and `hedge`, plus the surrounding edge fields.
  ///
  /// ````example
  /// #let src = ```dot
  /// digraph { a:left:e -> b [id=0, source="#port-label"]; }
  /// ```
  /// #edges(parse(src.text, eval-source-fields: "statement").first()).first().source.data.statement
  /// ````
  /// -> string | array
  eval-source-fields: (),
  /// Default data merged into every sink half-edge data. Captured sink data fields override it. -> any
  default-sink-data: none,
  /// Sink half-edge fields to evaluate into `edge.sink.data`. The eval scope
  /// includes sink endpoint fields `statement`, `port-label`, `compass`, `node`,
  /// and `hedge`, plus the surrounding edge fields.
  ///
  /// ````example
  /// #let src = ```dot
  /// digraph { a -> b:0:w [id=0, sink="#str(hedge)"]; }
  /// ```
  /// #edges(parse(src.text, eval-sink-fields: "statement").first()).first().sink.data.statement
  /// ````
  /// -> string | array
  eval-sink-fields: (),
  /// Graph statement fields to evaluate into `graph.info(g).data`. The eval scope
  /// includes graph statements and direct graph record fields.
  ///
  /// ````example
  /// #let src = ```dot
  /// digraph {
  ///   title = "Strong graph";
  /// }
  /// ```
  /// #info(parse(src.text, eval-graph-fields: "title").first()).data.title
  /// ````
  /// -> string | array
  eval-graph-fields: (),
  /// Typst `eval` mode used for string field values. -> string
  eval-mode: "markup",
  /// Additional Typst names available while evaluating field values. -> dictionary
  scope: (:),
) = _impl.parse(input, (
  default-node-data: default-node-data,
  default-edge-data: default-edge-data,
  default-source-data: default-source-data,
  default-sink-data: default-sink-data,
  eval-graph-fields: eval-graph-fields,
  eval-node-fields: eval-node-fields,
  eval-edge-fields: eval-edge-fields,
  eval-source-fields: eval-source-fields,
  eval-sink-fields: eval-sink-fields,
  eval-mode: eval-mode,
  scope: scope,
))

/// Create a graph node item for @build.
///
/// A Typst label is the node name used by @source, @sink, and @pos. The
/// optional numeric `id` fixes the resulting graph node index. Extra named
/// arguments are captured as node data fields, so
/// `node(<a>, label: [A], color: red)` stores `(label: [A], color: red)`.
/// The default draw style uses `data.label` as the visible node label when
/// present.
/// -> array
#let node(
  /// Optional positional node name. Must be a Typst label when provided; extra named arguments become data fields. -> label
  ..args,
  /// Typst node name for references. -> none | label
  name: none,
  /// Numeric graph node index. Must be unique and in bounds when provided. -> none | int
  id: none,
  /// Node placement. -> none | dictionary
  pos: none,
  /// Drawing shift stored as a statement. -> none | string | array | dictionary
  shift: none,
  /// Additional flat node statements. Used by DOT; values cannot nest. -> dictionary
  statements: (:),
) = _impl.node(
  (
    name: name,
    id: id,
    pos: pos,
    shift: shift,
    statements: statements,
  ),
  ..args,
)

/// Create a source half-edge endpoint.
///
/// `node` may be a node name like `<a>` or a numeric node index. `name` gives
/// the half-edge a Typst name; `id` is a numeric half-edge order/index override.
/// Extra named arguments are captured as source data fields.
/// -> dictionary
#let source(
  /// Referenced node, either by Typst label name or numeric node index. -> label | int
  node,
  /// Extra named arguments become source data fields. -> any
  ..args,
  /// Optional half-edge name used for later references. -> none | label
  name: none,
  /// Optional numeric half-edge index/order override. -> none | int
  id: none,
  /// DOT-ish flat statement used for matching/joining dangling half edges. -> none | string
  statement: none,
  /// DOT compass point such as `"n"`, `"s"`, `"e"`, or `"w"`. -> none | string
  compass: none,
  /// Interior route points ordered from this node toward the edge position.
  /// Points accept two-item arrays or `(x:, y:)` dictionaries. They are drawing
  /// geometry, not additional graph vertices. -> array
  route-points: (),
) = {
  _impl.source(
    node,
    (name: name, id: id, statement: statement, compass: compass, route-points: route-points),
    ..args,
  )
}

/// Create a sink half-edge endpoint.
///
/// `node` may be a node name like `<a>` or a numeric node index. `name` gives
/// the half-edge a Typst name; `id` is a numeric half-edge order/index override.
/// Extra named arguments are captured as sink data fields.
/// -> dictionary
#let sink(
  /// Referenced node, either by Typst label name or numeric node index. -> label | int
  node,
  /// Extra named arguments become sink data fields. -> any
  ..args,
  /// Optional half-edge name used for later references. -> none | label
  name: none,
  /// Optional numeric half-edge index/order override. -> none | int
  id: none,
  /// DOT-ish flat statement used for matching/joining dangling half edges. -> none | string
  statement: none,
  /// DOT compass point such as `"n"`, `"s"`, `"e"`, or `"w"`. -> none | string
  compass: none,
  /// Interior route points ordered from this node toward the edge position.
  /// Points accept two-item arrays or `(x:, y:)` dictionaries. They are drawing
  /// geometry, not additional graph vertices. -> array
  route-points: (),
) = {
  _impl.sink(
    node,
    (name: name, id: id, statement: statement, compass: compass, route-points: route-points),
    ..args,
  )
}

/// Create a graph edge item for @build.
///
/// Positional arguments may contain one @source, one @sink, and optionally one
/// Typst label used as the edge name. The numeric `id` chooses the edge order.
/// Extra named arguments are captured as edge data fields, so
/// `edge(source(<a>), sink(<b>), weight: 3)` stores `(weight: 3)`. `style` is
/// first-class drawing metadata: `auto` asks `draw` for its configured/default
/// style, a dictionary or callback patches that style, and `none` hides the
/// painted edge. The default draw style uses
/// `data.label` as the visible edge label when present.
/// -> array
#let edge(
  /// Source/sink half-edges and optional edge name; extra named arguments become data fields. -> any
  ..args,
  /// Typst edge name. -> none | label
  name: none,
  /// Numeric edge order/index override. -> none | int
  id: none,
  /// Edge orientation: `"default"`, `"reversed"`, or `"undirected"`. -> string
  orientation: "default",
  /// Edge placement. -> none | dictionary
  pos: none,
  /// Drawing shift stored as a statement. -> none | string | array | dictionary
  shift: none,
  /// Edge label position stored as a statement. -> none | string | array | dictionary
  label-pos: none,
  /// Edge label angle stored as a statement. -> none | int | float | string
  label-angle: none,
  /// Edge bend stored as a statement. -> none | int | float | string
  bend: none,
  /// Positive finite dimensionless multiplier of each incidence's preferred
  /// spring length in force/anneal layout, including dangling-edge doubling.
  /// `none` preserves statements/defaults; a missing statement means `1`.
  /// Does not set rendered length or change global `spring.length`.
  /// -> none | int | float
  spring-length: none,
  /// Static logical-edge style, callback, `auto` fallback, or `none` to hide. -> auto | dictionary | array | function | none
  style: auto,
  /// Additional flat edge statements. Used by DOT; values cannot nest. -> dictionary
  statements: (:),
) = _impl.edge(
  (
    name: name,
    id: id,
    orientation: orientation,
    pos: pos,
    shift: shift,
    label-pos: label-pos,
    label-angle: label-angle,
    bend: bend,
    spring-length: spring-length,
    style: style,
    statements: statements,
  ),
  ..args,
)

/// Create a grouped placement coordinate.
///
/// `side: "+"` keeps the solved coordinate non-negative and `side: "-"`
/// keeps it non-positive. `start` supplies an initial value without fixing the
/// coordinate; multiple starts for one group are averaged. Groups are layout
/// constraints and therefore require pin placement, which is the @pos default.
/// Node and edge coordinates with the same group name and side share one axis
/// coordinate throughout layout.
///
/// ```example
/// #group("right", side: "+", start: 4)
/// ```
/// -> dictionary
#let group(
  /// Group identifier shared by positions constrained to the same coordinate. -> string | int | bool
  name,
  /// Optional sign constraint: `"+"`, `"-"`, `"positive"`, or `"negative"`. -> none | string
  side: none,
  /// Optional initial coordinate; unlike @pin, this remains movable. -> none | int | float
  start: none,
) = _impl.group(name, side, start)

/// Mark one coordinate as a layout constraint.
/// -> dictionary
#let pin(
  /// Coordinate value to constrain. -> int | float | dictionary
  value,
) = _impl.pin(value)

/// Mark one coordinate as an initial layout value only.
/// -> dictionary
#let start(
  /// Coordinate value to use as the layout seed. -> int | float
  value,
) = _impl.start(value)

/// Create a first-class graph placement.
///
/// The default `mode: "pin"` turns numeric coordinates into layout constraints
/// and also makes the XY coordinates immediately drawable without a layout pass.
/// Use `start(value)` for an individual coordinate that should only seed the
/// layout, or `pin(value)` to pin an individual numeric coordinate when
/// `mode: "start"` is used. Grouped coordinates are always layout constraints
/// for their axis.
///
/// `z` is auxiliary depth for force-based layout only, in the same numeric
/// layout units as x and y (not Typst lengths). Use `pos(z: pin(2))` for a
/// hard raw-depth pin or `pos(z: start(2))` for a movable initial depth.
/// A bare `pos(z: 2)` follows `mode`, defaulting to `"pin"`. The global depth
/// scale and flattening schedule may reduce effective depth to zero without
/// changing a hard raw-depth pin. This is not a rendered third coordinate:
/// node/edge output `pos` and drawing remain 2D. Statements retain the configured
/// raw pin/seed, not the solved free depth, as `"pos-z"` (finite numeric text)
/// and `"pos-z-mode"` (`"pin"` or `"start"`). Other layout backends do not use z.
///
/// Both @build and @map accept z placements on nodes and edge control points.
/// A z-only placement leaves XY placement and constraints alone, including
/// automatic edge midpoint seeds. Omitting z preserves existing depth metadata.
/// Z groups, relative depth references, `dz`, and non-finite values are not
/// supported; `ref`, `dx`, and `dy` continue to affect XY only.
///
/// ```example
/// #pos(x: group("right", side: "+"), y: start(10), z: pin(2))
/// ```
/// -> dictionary
#let pos(
  /// Absolute or grouped x coordinate. -> none | int | float | dictionary
  x: none,
  /// Absolute or grouped y coordinate. -> none | int | float | dictionary
  y: none,
  /// Auxiliary force-layout depth, numeric or wrapped in @pin / @start. -> none | int | float | dictionary
  z: none,
  /// Node reference for relative XY placement, by name or numeric index. -> none | label | int
  ref: none,
  /// Relative x offset from `ref`. -> none | int | float
  dx: none,
  /// Relative y offset from `ref`. -> none | int | float
  dy: none,
  /// Placement mode: `"pin"` constrains layout, `"start"` only seeds it. -> string
  mode: "pin",
) = {
  _impl.pos((x: x, y: y, z: z, ref: ref, dx: dx, dy: dy, mode: mode))
}

/// Map graph records with native-data and structural patches.
/// Position patches merge supplied axes: omitted coordinates retain their
/// existing values, pin/start modes and coordinate groups.
///
/// `node` and `edge` accept either a callback for every record or a name-keyed
/// dictionary. Dictionary keys are exact string names: `a` matches `<a>`, and
/// `"D1.0"` matches the `<D1.0>` fragment produced by @cut. Each entry is a
/// constant patch dictionary, a callback, or `none`. Unlisted records and
/// unnamed records are skipped by name-keyed dictionaries. Every supplied name
/// must exist, even when its entry is `none`. Unknown names and invalid mapper,
/// entry, or callback return types are errors. There are no numeric-ID keys,
/// array selectors, wildcard/default selectors, or recursive merges.
/// `graph`, `source`, and `sink` still accept only a callback or `none`.
///
/// The callbacks receive the same full decoded records in either form, plus a
/// `fields` dictionary merging native dictionary data, statements, and direct
/// record fields, with later sources taking precedence. A callback returns `none` to
/// leave the record unchanged, `(data: value)` to set new native data, or
/// structural fields such as `pos`, `shift`, `spring-length`, and `statements`
/// to patch data seen by later layout calls. `spring-length` is validated as a
/// positive finite multiplier and stored in the edge statements used by the layout
/// engine. Structural patches are applied separately from native Typst data, so
/// content and stored functions in the existing `data` value are preserved.
/// Unchanged fields in a returned full record are not reapplied; this preserves partial XY placements when patching z or data.
/// Source and sink callbacks may likewise patch `statement`, `port-label`, and
/// `compass`, and `route-points` before subgraph and layout operations run.
///
/// Constant patches and callback results use identical semantics. Node structural
/// keys are `pos`, `shift`, and `statements`; edges also accept `label-pos`,
/// `label-angle`, `bend`, and `spring-length`. Half-edge structural fields include
/// `route-points`; an empty array clears its interior route. With no `data` key,
/// other keys shallow-merge into
/// existing native dictionary data (or replace non-dictionary data with that
/// patch). An explicit `data` key instead replaces native data, ignoring other
/// non-structural keys; `data: none` leaves native data unchanged. Native Typst
/// content and stored functions are preserved, not serialized or invoked.
/// A mapper or entry of `none`, an empty name map, an empty patch, or a callback
/// returning `none` leaves the corresponding records unchanged.
///
/// ```example
/// #let g = build({ node(<a>) })
/// #let g = map(g, node: node => (data: (label: [A])))
/// #nodes(g).first().data.label
/// ```
///
/// ```example
/// #let g = build({
///   node(<a>); node(<b>)
///   edge(<D1>, source(<a>), sink(<b>), weight: 2)
/// })
/// #let g = map(g,
///   node: (a: (label: [A]), b: none),
///   edge: (D1: e => (weight: e.fields.weight + 1)),
/// )
/// #edge-data(g, <D1>).weight
/// ```
/// -> dictionary
#let map(
  /// Graph object to transform. -> dictionary
  graph_,
  /// Callback for graph metadata records. -> none | function
  graph: none,
  /// Callback for all node records, or name-keyed patches/callbacks/no-ops. -> none | function | dictionary
  node: none,
  /// Callback for all edge records, or name-keyed patches/callbacks/no-ops. -> none | function | dictionary
  edge: none,
  /// Callback for source half-edge records. -> none | function
  source: none,
  /// Callback for sink half-edge records. -> none | function
  sink: none,
) = {
  _impl.map(graph_, (
    graph: graph,
    node: node,
    edge: edge,
    source: source,
    sink: sink,
  ))
}

/// Attach layout-relevant drawing style to a graph.
///
/// Node style is measured immediately and stored as `layout-width` /
/// `layout-height` statements for later layout calls. Edge labels are measured
/// as `label-width` / `label-height` statements for label placement. `draw`
/// uses the stored node, edge, endpoint, and label styles by default.
/// -> dictionary
#let style(
  /// Graph object to style. -> dictionary
  graph_,
  /// Extra scope visible to label/style callbacks. -> dictionary
  scope: (:),
  /// Coordinate length for one graph-layout unit. Numbers are interpreted as em.
  /// -> int | float | length | ratio
  unit: 1,
  /// Node label content or callback. `auto` uses node data/statement label or
  /// node name. -> auto | content | string | function | none
  node-label: auto,
  /// CeTZ content style for node labels. Its padding contributes to measured
  /// node size. -> dictionary | function
  node-label-style: (:),
  /// CeTZ node shape style or callback. Explicit numeric radii contribute to
  /// measured node size. -> dictionary | function | none
  node-style: (:),
  /// Logical-edge style dictionary, layers, or callback used as drawing defaults.
  /// Explicit draw and record styles override these defaults. `none` hides edges.
  /// -> dictionary | array | function | none
  edge-style: (:),
  /// Source endpoint defaults, composed before explicit draw and record styles.
  /// -> dictionary | array | function | none
  source-style: (:),
  /// Sink endpoint defaults, composed before explicit draw and record styles.
  /// -> dictionary | array | function | none
  sink-style: (:),
  /// Edge label content or callback. `none` leaves edge labels unstyled and
  /// unmeasured. -> content | string | function | none
  edge-label: none,
  /// CeTZ content style for edge labels. Its padding contributes to measured
  /// edge-label size. -> dictionary | function
  edge-label-style: (:),
  /// Half-edge label content or callback used as the `draw` default. A callback
  /// receives the half-edge record extended with `side` and `edge`. Half-edge
  /// labels are not measured for layout.
  /// -> none | content | string | function
  half-edge-label: none,
  /// Half-edge label style or callback used as the `draw` default; see
  /// `draw(half-edge-label-style:)` for its placement keys.
  /// -> dictionary | function | none
  half-edge-label-style: (:),
) = {
  _impl.style(graph_, (
    scope: scope,
    unit: unit,
    node-label: node-label,
    node-label-style: node-label-style,
    node-style: node-style,
    edge-style: edge-style,
    source-style: source-style,
    sink-style: sink-style,
    edge-label: edge-label,
    edge-label-style: edge-label-style,
    half-edge-label: half-edge-label,
    half-edge-label-style: half-edge-label-style,
  ))
}

/// Evaluate selected fields into native data entries.
///
/// Each selected field is read from the record's merged `fields` dictionary,
/// evaluated in a scope containing those fields, and written to `data.<field>`.
///
/// ```example
/// #let g = build({
///   node(<a>)
///   node(<b>)
///   edge(source(<a>), sink(<b>), statements: (mom: "p"))
/// }, default-edge-statements: (display-label: "$#mom$"))
/// #let g = eval-fields(g, eval-edge-fields: ("display-label",))
/// #edges(g).first().data.at("display-label")
/// ```
/// -> dictionary
#let eval-fields(
  /// Graph object whose selected statement fields should be evaluated. -> dictionary
  graph_,
  /// Graph statement fields to evaluate into `graph.info(g).data`. -> string | array
  eval-graph-fields: (),
  /// Node statement fields to evaluate into node data. -> string | array
  eval-node-fields: (),
  /// Edge statement fields to evaluate into edge data. -> string | array
  eval-edge-fields: (),
  /// Source half-edge fields to evaluate into source data. -> string | array
  eval-source-fields: (),
  /// Sink half-edge fields to evaluate into sink data. -> string | array
  eval-sink-fields: (),
  /// Typst `eval` mode used for string field values. -> string
  eval-mode: "markup",
  /// Additional Typst names available while evaluating field values. -> dictionary
  scope: (:),
) = _impl.eval-fields(graph_, (
  eval-graph-fields: eval-graph-fields,
  eval-node-fields: eval-node-fields,
  eval-edge-fields: eval-edge-fields,
  eval-source-fields: eval-source-fields,
  eval-sink-fields: eval-sink-fields,
  eval-mode: eval-mode,
  scope: scope,
))

/// Return graph metadata.
///
/// The result has `name`, `global-statements`, `default-edge-statements`, and
/// `default-node-statements`.
///
/// ```example
/// #let g = build({ node(<a>) }, name: "demo")
/// #info(g).name
/// ```
/// -> dictionary
#let info(
  /// Graph object returned by @build, @parse, #api-link("layout-", "layout"), or another graph API. -> dictionary
  graph,
) = _impl.info(graph)

/// Serialize a graph object to DOT.
///
/// ```example
/// #let g = build({
///   node(<a>)
///   node(<b>)
///   edge(source(<a>), sink(<b>))
/// }, name: "demo")
/// #dot(g).contains("digraph demo")
/// ```
/// -> string
#let dot(
  /// Graph object to serialize. -> dictionary
  graph,
) = _impl.dot(graph)

/// Return node records, optionally filtered by a subgraph object.
///
/// Node `name` values are Typst labels when present.
///
/// ```example
/// #let g = build({
///   node(<a>)
///   node(<b>)
/// })
/// #nodes(g).map(node => str(node.name)).join(", ")
/// ```
/// -> array
#let nodes(
  /// Graph object to inspect. -> dictionary
  graph,
  /// Optional subgraph filter; only nodes incident to selected half edges are returned. -> none | dictionary
  subgraph: none,
) = _impl.nodes(graph, subgraph)

/// Return edge records, optionally filtered by a subgraph object.
///
/// Edge `name` values are Typst labels when present.
///
/// ```example
/// #let g = build({
///   node(<a>)
///   node(<b>)
///   edge(source(<a>, compass: "e"), sink(<b>))
/// })
/// #edges(g).len()
/// ```
/// -> array
#let edges(
  /// Graph object to inspect. -> dictionary
  graph,
  /// Optional subgraph filter; selected edges retain their full endpoint records. -> none | dictionary
  subgraph: none,
) = _impl.edges(graph, subgraph)

/// Return one named node's native data.
///
/// `name` is a Typst label such as `<a>` or the corresponding string name.
///
/// ```example
/// #let g = build({ node(<a>, label: [A]) })
/// #node-data(g, <a>).label
/// ```
/// -> any
#let node-data(
  /// Graph object to inspect. -> dictionary
  graph_,
  /// Node name as a Typst label or its string form. -> label | string
  name,
) = _impl.node-data(graph_, name)

/// Return one named edge's native data.
///
/// `name` is a Typst label such as `<e>` or the corresponding string name.
///
/// ```example
/// #let g = build({
///   node(<a>)
///   node(<b>)
///   edge(source(<a>), <e>, sink(<b>), label: [$p$])
/// })
/// #edge-data(g, <e>).label
/// ```
/// -> any
#let edge-data(
  /// Graph object to inspect. -> dictionary
  graph_,
  /// Edge name as a Typst label or its string form. -> label | string
  name,
) = _impl.edge-data(graph_, name)

/// Update one named node's native data.
///
/// `update` may be a replacement data value or a function
/// `(data, node) => new-data`.
///
/// ```example
/// #let g = build({ node(<a>) })
/// #let g = update-node-data(g, <a>, (label: [A]))
/// #nodes(g).first().data.label
/// ```
/// -> dictionary
#let update-node-data(
  /// Graph object to update. -> dictionary
  graph_,
  /// Node name as a Typst label or its string form. -> label | string
  name,
  /// Replacement data or `(data, node) => new-data` callback. -> any | function
  update,
) = _impl.update-node-data(graph_, name, update)

/// Update one named edge's native data.
///
/// `update` may be a replacement data value or a function
/// `(data, edge) => new-data`.
///
/// ```example
/// #let g = build({
///   node(<a>)
///   node(<b>)
///   edge(source(<a>), <e>, sink(<b>))
/// })
/// #let g = update-edge-data(g, <e>, (label: [$p$]))
/// #edges(g).first().data.label
/// ```
/// -> dictionary
#let update-edge-data(
  /// Graph object to update. -> dictionary
  graph_,
  /// Edge name as a Typst label or its string form. -> label | string
  name,
  /// Replacement data or `(data, edge) => new-data` callback. -> any | function
  update,
) = _impl.update-edge-data(graph_, name, update)

/// Open paired edges along a weighted directed half-edge cut.
///
/// `left` and `right` are disjoint subgraphs containing opposite halves of each
/// cut edge. Their names identify boundary sides, not underlying source/sink flow
/// or superficial drawing orientation. A half-edge annotation `(winding: n)`
/// requests `n` same-direction seam passages; absent winding defaults to one.
/// If both sides specify a winding they must agree. Net counts of cancelling
/// recrossings are not a supported description of an opening.
///
/// The input is unchanged. Every cut edge yields source and sink stubs plus
/// `n - 1` middle segments on auxiliary, unpainted boundary nodes. Fragment
/// names are `<original.0>` through `<original.n>` in underlying source-to-sink
/// order. Unnamed edges use `__linnest_cut_edge_ID` as the prefix; name collisions
/// are errors.
/// Cut geometry is reset for re-layout, while physical data and orientation are
/// retained. Arbitrary Typst data, including content and callbacks, is remapped
/// without serialization. Generated middle endpoint hedges inherit the data of
/// the opposite original hedge, corresponding to the joined boundary side.
///
/// Output node/edge/half-edge records have `origin` relative to the input graph.
/// Edge origins contain `(edge, name, segment, winding)`; uncut segments are
/// `none`. Generated nodes have no original node. Boundary nodes and dangling
/// cut edges also have `boundary`: `(edge, node, hedge, side, crossing, data,
/// cut-data, origin)`, where `data` is the side's hedge annotation and `cut-data`
/// its subgraph-wide data. `crossing` counts from zero along underlying flow.
/// Boundary `hedge` and `origin` describe the input to the cut that created that
/// boundary, even after subsequent cuts; `edge` and `node` always locate its
/// current anchor. This differs from each record's immediate-input `origin`.
/// The optional callback patches only endpoints created by this operation,
/// exactly like @map; earlier boundary placements and annotations are retained.
///
/// ```example
/// #let g = build({
///   node(<a>)
///   node(<b>)
///   edge(source(<a>), <e>, sink(<b>), label: [$k$])
/// })
/// #let left = subgraph.select(g, sink: (<e>,))
/// #let left = subgraph.with-data(g, left, hedge: (winding: 2))
/// #let right = subgraph.select(g, source: (<e>,))
/// #let opened = cut(g, left: left, right: right)
/// #edges(opened).len()
/// ```
/// -> dictionary
#let cut(
  /// Graph to open, without modifying it. -> dictionary
  graph_,
  /// Selected left half-edges, optionally annotated with winding. -> dictionary
  left: none,
  /// Involution partners defining the right side. -> dictionary
  right: none,
  /// Placement/data patch for each newly created boundary node or dangling edge. -> none | dictionary | function
  boundary: none,
) = _impl.cut(graph_, left, right, boundary)

/// Open paired edges along a periodic cut using a declarative edge list or map.
///
/// Shorthand for building mirrored `left`/`right` @subgraph.select selections,
/// attaching crossing metadata (`winding`, `group`, `y`), and pinning boundary
/// positions via @cut. By default each cut edge places its `sink` half on
/// `"left"` and its `source` half on `"right"`; pass `reverse: true` globally
/// or on an individual edge entry to flip sides.
///
/// ```example
/// #let g = build({
///   node(<a>, pos: pos(x: -1, y: 0))
///   node(<b>, pos: pos(x: 1, y: 0))
///   edge(<p1>, source(<b>), sink(<a>))
/// })
/// #let opened = cut-edges(g, (p1: (group: "p1", y: 0)), x: (left: -2, right: 2))
/// #boundaries(opened).len()
/// ```
/// -> dictionary
#let cut-edges(
  /// Graph to open, without modifying it. -> dictionary
  graph_,
  /// Array of edge names/IDs to cut, or a dictionary mapping edge name strings
  /// to a crossing spec `(group:, y:, winding:, reverse:)` or an array of
  /// per-crossing specs for multi-winding edges. -> array | dictionary
  edges,
  /// Optional `(left: ..., right: ...)` x-axis placements (numbers, @pin, @start,
  /// or @group) applied to the generated boundary endpoints. -> none | dictionary
  x: none,
  /// Flip left/right sides globally (`source` on `"left"`, `sink` on `"right"`). -> bool
  reverse: false,
  /// Optional additional boundary patch dictionary or callback merged on top of
  /// automatic `x`/`y` placement. -> none | dictionary | function
  boundary: none,
) = _impl.cut-edges(graph_, edges, x, reverse, boundary)

/// Inspect all generated cut endpoints with their current solved positions.
///
/// Returns the boundary records described by @cut plus `pos`. For a dangling
/// endpoint, `node` is `none` and `pos` is its edge position; for a middle
/// segment endpoint it is the auxiliary node position. This makes boundary
/// annotations independent of their internal node/edge representation.
/// -> array
#let boundaries(
  /// Graph returned by @cut, optionally styled, patched, or laid out. -> dictionary
  graph_,
) = _impl.boundaries(graph_)

/// Join two graphs by matching dangling half-edge metadata on `key`.
///
/// Supported key values are `"statement"`, `"compass"`, `"port-label"`, and `"id"`. The join is partial: unmatched dangling half-edges remain. Matching identities must be unique within each flow, and node/edge names must not collide across the inputs. Native Typst data is preserved; when both sides provide a dictionary, right-only fields are retained and left-side fields take precedence.
///
/// ```example
/// #let left = build({
///   node(<a>)
///   edge(sink(<a>, statement: "j"))
/// })
/// #let right = build({
///   node(<b>)
///   edge(source(<b>, statement: "j"))
/// })
/// #edges(join(left, right, key: "statement")).len()
/// ```
/// -> dictionary
#let join(
  /// Left graph object. -> dictionary
  left,
  /// Right graph object. -> dictionary
  right,
  /// Dangling half-edge match key: `"statement"`, `"compass"`, `"port-label"`, or `"id"`. -> string
  key: "statement",
) = _impl.join(left, right, key)

/// Join two graphs by matching dangling edge records on an edge statement key.
///
/// This is distinct from graph.join: it matches edge-level statements rather than
/// half-edge metadata. The same partial-join, collision, and data-merge rules
/// apply. -> dictionary
#let join-edges(
  /// Left graph object. -> dictionary
  left,
  /// Right graph object. -> dictionary
  right,
  /// Nonempty edge statement key used for matching. -> string
  key: "statement",
) = _impl.join-edges(left, right, key)

/// Return subgraph objects for the graph's cycle basis.
///
/// ```example
/// #let g = build({
///   node(<a>)
///   node(<b>)
///   edge(source(<a>), sink(<b>))
/// })
/// #cycles(g).len()
/// ```
/// -> array
#let cycles(
  /// Graph object to analyze. -> dictionary
  graph,
) = _impl.cycles(graph)

/// Return subgraph objects for the graph's spanning forests.
///
/// ```example
/// #let g = build({
///   node(<a>)
///   node(<b>)
///   edge(source(<a>), sink(<b>))
/// })
/// #forests(g).len()
/// ```
/// -> array
#let forests(
  /// Graph object to analyze. -> dictionary
  graph,
) = _impl.forests(graph)
