// Public graph API.
//
// Keep user-facing constructors, queries, and modifiers here. The
// serialization-heavy implementation lives in `impl/graph.typ`.

#import "impl/graph.typ" as _impl

/// Returns the archived layout and topology. Native Typst data, including
/// labels, remains in the graph object and must be retained separately.
///
/// ```illustration
/// #let g = samples.link-graph()
/// #let saved = graph-bytes(g)
/// #draw(with-bytes(g, saved))
/// ```
/// -> bytes
#let graph-bytes(graph) = _impl.graph-bytes(graph)

/// Replaces the archive while preserving native Typst data. The topology
/// must match so indices continue to identify the same nodes and edges.
///
/// ```illustration
/// #let g = samples.link-graph()
/// #let bent = map(g, edge: _ => (pos: pos(x: 0, y: 1)))
/// #draw(with-bytes(g, graph-bytes(bent)))
/// ```
/// -> dictionary
#let with-bytes(graph, graph-bytes) = _impl.with-bytes(graph, graph-bytes)

/// Builds a graph from a versioned Linnest graph-spec CBOR document.
///
/// Use this for input from the native renderer. For DOT text, see @parse.
///
/// ```illustration
/// #let spec = (schema: "linnest-graph-spec", version: 1,
///   graph: (nodes: ((name: "a"), (name: "b"), (name: "c")),
///     edges: ((source: (node: 0), sink: (node: 1)),
///             (source: (node: 0), sink: (node: 2)),
///             (source: (node: 1), sink: (node: 2)))))
/// #draw(layout(from-spec(cbor.encode(spec)), algorithm: "dot"),
///   unit: 1.8, node-label: n => str(n.name))
/// ```
/// -> dictionary
#let from-spec(input) = _impl.from-spec(input)

/// Builds a graph from a sequence of nodes and edges.
///
/// Each @edge specifies a @source, a @sink, or both. Supply @node and
/// @edge items as separate arguments or in a Typst code block.
/// -> dictionary
#let build(
  /// A sequence of @node and @edge items. A code block can contain
  /// one item per line.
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
  /// <<<#draw(layout(g))
  /// >>>#align(center+horizon, draw(layout(g)))
  /// ```
  /// -> array
  ..items,
  /// Graph name returned by `info(g).name`.
  /// ```example
  /// #let g = build(name: "Exchange", {
  ///   node(<a>, label: [a]); node(<b>, label: [b]); node(<c>, label: [c])
  ///   edge(sink(<a>)); edge(source(<a>), sink(<b>))
  ///   edge(source(<a>), sink(<c>)); edge(source(<b>), sink(<c>))
  /// })
  /// #draw(layout(g, algorithm: "impred"), unit: 1.4, title: auto)
  /// ```
  ///  -> none | string
  name: none,
  /// Native graph data of any Typst type, including nested dictionaries.
  ///
  /// ```example
  /// #let g = build(data: (run: (id: 3,)), node(<a>))
  /// #info(g).data.run.id
  /// ```
  /// -> any
  data: none,
  /// Graph statements for DOT. Rust stores the keys and values as strings,
  /// so the dictionary must be flat.
  /// ```example
  /// #let g = build(statements: (order: 2), node(<a>))
  /// #info(g).global-statements
  /// ```
  ///  -> dictionary
  statements: (:),
  /// Flat dictionary of default DOT statements for nodes.
  ///
  /// ```illustration
  /// #let g = build(node(<a>), node(<b>),
  ///   default-node-statements: (species: "q"))
  /// #nodes(g).map(n => n.statements.species)
  /// ```
  /// -> dictionary
  default-node-statements: (:),
  /// Flat dictionary of default DOT statements for edges.
  /// ```example
  /// #let g = build(default-edge-statements: (mass: 1), {
  ///   node(<a>); edge(source(<a>)); edge(sink(<a>))
  /// })
  /// #edges(g).map(e => e.statements.mass)
  /// ```
  ///-> dictionary
  default-edge-statements: (:),
  /// Data to merge into each node. Fields on the node take precedence.
  /// ```example
  /// #let g = build(default-node-data: (label: [$v$]), {
  ///   node(<a>); node(<b>, label: [B]); node(<c>)
  ///   edge(source(<a>), sink(<b>)); edge(source(<a>), sink(<c>))
  ///   edge(source(<b>), sink(<c>))
  /// })
  /// #draw(layout(g, algorithm: "dot"), unit: 1.7)
  /// ```
  ///  -> any
  default-node-data: none,
  /// Data to merge into each edge. Fields on the edge take precedence.
  /// ```example
  /// #let g = build(default-edge-data: (label: [$k$]), {
  ///   node(<a>, label: [a]); node(<b>, label: [b]); node(<c>, label: [c])
  ///   edge(source(<a>), sink(<b>), label: [$q$])
  ///   edge(source(<a>), sink(<c>)); edge(source(<b>), sink(<c>))
  /// })
  /// #draw(layout(g, algorithm: "dot"), unit: 1.7,
  ///   edge-label: e => box(fill: white, inset: 1.5pt, e.label))
  /// ```
  /// -> any
  default-edge-data: none,
  /// Data to merge into each source half-edge. Fields on the source take precedence.
  /// ```example
  /// #let g = build(default-source-data: (style: (stroke: teal + 1.5pt),), {
  ///   node(<a>, label: [a]); node(<b>, label: [b]); node(<c>, label: [c])
  ///   edge(source(<a>, style: (stroke: navy + 1.5pt)), sink(<b>))
  ///   edge(source(<a>), sink(<c>)); edge(source(<b>), sink(<c>))
  /// })
  /// #draw(layout(g, algorithm: "dot"), unit: 1.7)
  /// ```
  /// -> any
  default-source-data: none,
  /// Data to merge into each sink half-edge. Fields on the sink take precedence.
  /// ```example
  /// #let g = build(default-sink-data: (style: (stroke: orange + 1.5pt),), {
  ///   node(<a>, label: [a]); node(<b>, label: [b]); node(<c>, label: [c])
  ///   edge(source(<a>), sink(<b>, style: (stroke: navy + 1.5pt)))
  ///   edge(source(<a>), sink(<c>)); edge(source(<b>), sink(<c>))
  /// })
  /// #draw(layout(g, algorithm: "dot"), unit: 1.7)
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

/// Parses one or more DOT graphs and returns them in an array.
///
/// For a single graph, `.first()` extracts the graph object. A DOT label
/// remains a string in `statements` until evaluated into native `data`.
///
/// ````example
/// #let src = ```dot
/// digraph { a [label="A"]; }
/// ```
/// #let n = nodes(parse(src.text).first()).first()
/// #n.statements.label
/// #repr(n.data)
/// ````
///
/// The `dir` attribute controls mark orientation. A DOT node with
/// `style=invis` represents the free end of an external edge.
///
/// ```illustration
/// #let g = parse("digraph {
///   ext [style=invis]; ext -> a; a -> b [dir=back]
///   b -> c [dir=none]; c -> ext
/// }").first()
/// #draw(layout(g, algorithm: "dot", layout-direction: "right"),
///   unit: 2, edge-style: (mark: (end: ">"), mark-orientation: "edge", stroke: navy))
/// ```
///
/// Linnet interprets the attributes described below and preserves other
/// attributes as flat string statements. The statements are available to
/// @info, @nodes, @edges, @map, and @eval-fields. The `eval-*` arguments
/// select fields to evaluate into native Typst `data`.
///
/// Defaults apply before evaluation, so a default expression such as
/// `#str(name)` can reference parsed fields. Parsed values take precedence
/// over defaults, including `label` in `default-node-data`.
///
/// *Graph names and defaults*
///
/// - `graph.info(g).name` returns the name in the `graph` or `digraph`
///   header. For an anonymous graph, the `name` attribute supplies the name.
///
/// ````example
/// #let src = ```dot
/// digraph header_wins { graph [name="ignored"]; a }
/// ```
/// #info(parse(src.text).first()).name
/// ````
///
/// - `graph.info(g).global-statements` contains top-level `key=value`
///   statements and `graph [key=value]` attributes, excluding the consumed
///   `name`. These attributes are metadata, even when their names match
///   options of #api-link("layout-", "layout"). Pass layout options directly
///   to the layout function.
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
/// - `node [key=value]` and `edge [key=value]` set `default-node-statements`
///   and `default-edge-statements`. Local node or edge attributes override
///   these defaults.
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
/// *Nodes*
///
/// - @nodes returns the DOT node ID as `name`. A numeric ID sets the node
///   index instead, leaving the public `name` as `none`.
///
/// ````example
/// #let src = ```dot
/// digraph { alpha; 1; }
/// ```
/// #nodes(parse(src.text).first()).map(n => n.name)
/// ````
///
/// - An explicit `id=<n>` sets the index independently of the name.
///   Indices must be unique and in bounds after parsing.
///
/// ````example
/// #let src = ```dot
/// digraph { a [id=1]; b [id=0]; }
/// ```
/// #nodes(parse(src.text).first()).map(n => n.name)
/// ````
///
/// - A node with `style=invis` denotes a free endpoint and is absent from
///   @nodes. Linnest consumes `style` and `id` and copies the remaining
///   attributes to the external edge, except for `shape` and `label`.
///
/// ````example
/// #let src = ```dot
/// digraph { ext [style=invis, column=left, label=skip]; ext -> a [id=0]; }
/// ```
/// #let g = parse(src.text).first()
/// #nodes(g).map(n => n.name)
/// #edges(g).first().statements.column
/// #repr(edges(g).first().statements.at("label", default: none))
/// ````
///
/// - The parser consumes `style` on every node, although only `style=invis`
///   affects parsing. Store custom styling information under another key.
///
/// ````example
/// #let src = ```dot
/// digraph { a [style=filled, "draw-style"=filled]; }
/// ```
/// #nodes(parse(src.text).first()).first().statements
/// ````
///
/// - Simple `pos` coordinates appear in `node.pos`. The
///   #api-link("layout-", "layout") function resolves extended placements.
///   Public statements omit the `pin` constraint.
/// - The flags `pos-x-set` and `pos-y-set` identify the supplied coordinates,
///   even when a partial placement resolves to a complete `pos`. The @dot
///   function preserves these flags as Linnest DOT extension attributes.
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
/// - `shift` moves the drawing and stays available as a statement. Linnest
///   keeps `eval` for round trips with older files and preserves other node
///   attributes as statements.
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
/// *Edges*
///
/// - Explicit `id=<n>` values assign stable edge indices and must be unique
///   and in bounds. The parser consumes `id` and drawing callbacks expose
///   the index as `eid`. Without explicit IDs, indices may differ from DOT
///   input order.
///
/// ````example
/// #let src = ```dot
/// digraph {
///   a -> b [id=1, label=later];
///   b -> c [id=0, label=first];
/// }
/// ```
/// #let parsed-edges = edges(parse(src.text).first())
/// #parsed-edges.map(e => e.edge)
/// #parsed-edges.map(e => e.statements.label)
/// #parsed-edges.map(e => e.statements.at("id", default: none))
/// ````
///
/// - `dir=forward`, `dir=back`, and `dir=none` select `"default"`, `"reversed"`,
///   and `"undirected"` respectively. Omit `dir` to get `"default"` for a
///   directed DOT edge and `"undirected"` for an undirected one.
///
/// ````example
/// #let src = ```dot
/// digraph {
///   a -> b [id=0];
///   b -> c [id=1, dir=back];
///   c -> d [id=2, dir=none];
/// }
/// ```
/// #edges(parse(src.text).first()).map(e => e.orientation)
/// ````
///
/// - `source="..."` and `sink="..."` set the corresponding endpoint's
///   `statement` and are absent from the edge statements. External edges
///   accept only the attached endpoint, `sink=...` for `ext -> a` and
///   `source=...` for `a -> ext`.
///
/// ````example
/// #let src = ```dot
/// digraph {
///   ext [style=invis];
///   ext -> a [id=0, sink=in];
///   a -> ext [id=1, source=out];
/// }
/// ```
/// #let endpoint-statement(endpoint) = if endpoint == none { none } else {
///   endpoint.at("statement", default: none)
/// }
/// #let parsed-edges = edges(parse(src.text).first())
/// #parsed-edges.map(e => endpoint-statement(e.source))
/// #parsed-edges.map(e => endpoint-statement(e.sink))
/// #parsed-edges.map(e => e.statements.at("source", default: none))
/// ````
///
/// - Place the edge control point with `pos` or constrain it with `pin`.
///   Linnest reads `shift`, `label-pos`, `label-angle`, and `bend` into the
///   edge geometry. Of these attributes, only `pin` is absent from the
///   resulting statements.
/// - As on nodes, `pos-x-set` and `pos-y-set` identify the supplied axes,
///   even for partial placements. The @dot function preserves the flags as canonical
///   Linnest DOT extension attributes.
/// - The flag `label-pos-set` is `true` when you supplied `label-pos` and `false`
///   when layout computed it. @dot preserves it the same way.
///
/// ````example
/// #let src = ```dot
/// digraph {
///   a -> b [
///     id=0, pos="0,1!", pin="x:@edge", shift="0.1,0",
///     "label-pos"="0,1.2", "label-angle"="0.3rad",
///     bend="0.4rad", particle=g
///   ];
/// }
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
/// digraph {
///   ext [style=invis, column=left, shape=none, label=skip];
///   ext -> a [id=0];
/// }
/// ```
/// #edges(parse(src.text).first()).first().statements
/// ````
///
/// *Ports and half-edges*
///
/// - Ports written as `node:port` or `node:port:compass` appear on the
///   source or sink record as `port-label`. A numeric port also sets the
///   half-edge ID.
///
/// ````example
/// #let src = ```dot
/// digraph { a:left:e -> b:0:w [id=0]; }
/// ```
/// #let e = edges(parse(src.text).first()).first()
/// #e.source.port-label
/// #e.sink.hedge
/// >>>#let g = map(parse(src.text).first(),
/// >>>  node: (a: (pos: pos(x: -0.85, y: 0)), b: (pos: pos(x: 0.85, y: 0))))
/// >>>#draw(g, unit: 5.2, node-label: n => str(n.name),
/// >>>  subgraph: subgraph.compass(g, "e"), show-half-edge-ids: true)
/// ````
///
/// - The `compass` field holds the DOT compass point. Valid names include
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
/// - Numeric ports must specify unique, in-bounds half-edge IDs. They
///   determine half-edge order and support @join with `key: "id"`. Query
///   and evaluation records expose the resulting index as `hedge`.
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
/// *Placements*
///
/// - Use `pos="x,y"` for a starting point or `pos="x,y!"` to pin both axes.
///
/// ````example
/// #let src = ```dot
/// digraph { a [id=0, pos="0,0"]; b [id=1, pos="2,0!"]; a -> b; }
/// ```
/// #let parsed = parse(src.text).first()
/// #nodes(parsed).map(n => n.pos)
/// #let relaxed = layout(parsed, steps: 10, seed: 1)
/// #draw(relaxed, unit: 1.6)
/// ````
///
/// - To place an item relative to another, use `pos="ref(node:<id>)+dx,dy!"`
///   or `pos="ref(edge:<id>)+dx,dy!"`. References require an explicit
///   DOT ID. Names and implicit parse order are invalid.
///
/// ````example
/// #let src = ```dot
/// digraph {
///   a [id=0, pos="1,1!"];
///   b [id=1, pos="ref(node:0)+2,0!"];
///   a -> b [id=0, pos="ref(node:1)+0,1!"];
/// }
/// ```
/// #let g = parse(src.text).first()
/// #nodes(g).at(1).pos
/// #edges(g).first().pos
/// ````
///
/// - In axis form, `!` applies to the individual `x:<coord>` or `y:<coord>`
///   entry. For example, `pos="x:2!,y:0"` fixes x at 2 and initializes y at 0.
///
/// ````example
/// #let src = ```dot
/// digraph { a [id=0, pos="x:2!,y:0"]; }
/// ```
/// #nodes(parse(src.text).first()).first().pos
/// ````
///
/// - Group coordinates with `@name`, `@+name`, or `@-name`. Always include
///   the `!` in axis form, as in `pos="x:@-left!,y:@row!"`.
///
/// ````example
/// #let src = ```dot
/// digraph {
///   ext [style=invis];
///   ext -> a [id=0, pos="x:@-left!,y:@row!"];
/// }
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
///
/// Source and sink defaults can supply independent strokes during import.
///
/// ```illustration
/// #let g = parse("digraph { a:e -> b:w }",
///   default-node-data: (label: [$v$]),
///   default-edge-data: (label: [$k$]),
///   default-source-data: (style: (stroke: teal + 1.4pt),),
///   default-sink-data: (style: (stroke: navy + 1.4pt),)).first()
/// #draw(layout(g), edge-label: e => e.label)
/// ```
/// -> array
#let parse(
  /// DOT source text containing one or more `graph` or `digraph` definitions. -> string | bytes
  input,
  /// Default node data. Local fields take precedence. Use `eval-node-fields`
  /// to evaluate DOT statements into native data.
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
  /// #let g = parse(src.text, eval-node-fields: "label").first()
  /// #draw(layout(g))
  /// ````
  /// -> string | array
  eval-node-fields: (),
  /// Default edge data. Local fields take precedence. Use `eval-edge-fields`
  /// to evaluate DOT statements into native data.
  ///
  /// -> any
  default-edge-data: none,
  /// Fields to evaluate into `graph.edges(g).at(i).data`. The scope includes
  /// edge statements, `edge`, `orientation`, endpoints, placement fields,
  /// and existing edge data. Drawing callbacks expose the edge index as `eid`.
  ///
  /// ````example
  /// #let src = ```dot
  /// digraph { a -> b [id=0, label="#orientation"]; }
  /// ```
  /// #let g = parse(src.text, eval-edge-fields: "label").first()
  /// #draw(layout(g, algorithm: "dot"), edge-label: e => e.label,
  ///   edge-label-style: (anchor: "west", padding: 0.25))
  /// ````
  /// -> string | array
  eval-edge-fields: (),
  /// Defaults for each source half-edge. Local source data takes precedence. -> any
  default-source-data: none,
  /// Source half-edge fields to evaluate into `edge.source.data`. The eval scope
  /// includes source endpoint fields `statement`, `port-label`, `compass`, `node`,
  /// and `hedge`, plus the surrounding edge fields.
  ///
  /// ````example
  /// #let src = ```dot
  /// digraph { a:left:e -> b [id=0, source="#port-label"]; }
  /// ```
  /// #let g = parse(src.text, eval-source-fields: "statement").first()
  /// #draw(layout(g, algorithm: "dot"),
  ///   edge-label: e => e.source-half-edge.data.statement,
  ///   edge-label-style: (anchor: "west", padding: 0.3))
  /// ````
  /// -> string | array
  eval-source-fields: (),
  /// Defaults for each sink half-edge. Local sink data takes precedence. -> any
  default-sink-data: none,
  /// Sink half-edge fields to evaluate into `edge.sink.data`. The eval scope
  /// includes sink endpoint fields `statement`, `port-label`, `compass`, `node`,
  /// and `hedge`, plus the surrounding edge fields.
  ///
  /// ````example
  /// #let src = ```dot
  /// digraph { a -> b:0:w [id=0, sink="#str(hedge)"]; }
  /// ```
  /// #let g = parse(src.text, eval-sink-fields: "statement").first()
  /// #draw(layout(g, algorithm: "dot"),
  ///   edge-label: e => e.sink-half-edge.data.statement,
  ///   edge-label-style: (anchor: "west", padding: 0.3))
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
  /// #let g = parse(src.text, eval-graph-fields: "title").first()
  /// #draw(layout(g), title: info(g).data.title)
  /// ````
  /// -> string | array
  eval-graph-fields: (),
  /// Typst `eval` mode used for string field values.
  ///
  /// ```illustration
  /// #let g = parse("digraph { a [label=title] }",
  ///   eval-mode: "code", scope: (title: [$mu$]),
  ///   eval-node-fields: "label").first()
  /// #draw(layout(g))
  /// ```
  /// -> string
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

/// Creates a node for @build.
///
/// A Typst label identifies the node in @source, @sink, and @pos.
/// The optional numeric `id` fixes its graph index.
///
/// Extra named arguments become node data. For example,
/// `node(<a>, label: [A], color: red)` stores `(label: [A], color: red)`.
/// The default drawing style uses `data.label` for the visible label when present.
///
/// The `shift` field offsets the drawing relative to the specified position,
/// even when layout runs with zero solver steps.
///
/// ```illustration
/// #let g = build({
///   node(<a>, pos: pos(x: 0, y: 0))
///   node(<b>, pos: pos(x: 3, y: 0), shift: (0, 1))
///   edge(source(<a>), sink(<b>))
/// })
/// #draw(layout(g, steps: 0, epochs: 0), unit: 1.5,
///   node-label: n => str(n.name))
/// ```
/// -> array
#let node(
  /// An optional positional name, given as a Typst label.
  /// Extra named arguments become data fields. -> label
  ..args,
  /// Typst node name for references. -> none | label
  name: none,
  /// Numeric graph node index. Must be unique and in bounds when provided. -> none | int
  id: none,
  /// Node placement. -> none | dictionary
  pos: none,
  /// Drawing shift stored as a statement. -> none | string | array | dictionary
  shift: none,
  /// Flat dictionary of additional DOT statements. -> dictionary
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

/// Creates the source half of an edge.
///
/// The node reference accepts a Typst label or numeric index. The optional
/// `name` and `id` identify the half-edge itself. Extra named arguments
/// become source data.
///
/// List route points from the source node toward the central edge point.
///
/// ```illustration
/// #let g = build({
///   node(<a>, pos: pos(x: -3, y: 0)); node(<b>, pos: pos(x: 3, y: 0))
///   edge(
///     source(<a>, compass: "e", route-points: ((-2, 1), (-1, 1))),
///     sink(<b>), pos: pos(x: 0, y: 0))
/// })
/// #draw(g, unit: 1.6, subgraph: subgraph.compass(g, "e"))
/// ```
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
  /// A flat DOT statement for matching dangling half-edges in @join. -> none | string
  statement: none,
  /// DOT compass point such as `"n"`, `"s"`, `"e"`, or `"w"`. -> none | string
  compass: none,
  /// Interior points from this node toward the edge position.
  /// Use pairs such as `(1, 2)` or dictionaries such as `(x: 1, y: 2)`.
  /// These bend the route without adding vertices. -> array
  route-points: (),
) = {
  _impl.source(
    node,
    (name: name, id: id, statement: statement, compass: compass, route-points: route-points),
    ..args,
  )
}

/// Creates the sink half of an edge.
///
/// The node reference accepts a Typst label or numeric index. The optional
/// `name` and `id` identify the half-edge itself. Extra named arguments
/// become sink data.
///
/// List route points from the sink node toward the central edge point.
///
/// ```illustration
/// #let g = build({
///   node(<a>, pos: pos(x: -3, y: 0)); node(<b>, pos: pos(x: 3, y: 0))
///   edge(source(<a>),
///     sink(<b>, compass: "w", route-points: ((2, 1), (1, 1))),
///     pos: pos(x: 0, y: 0))
/// })
/// #draw(g, unit: 1.6, subgraph: subgraph.compass(g, "w"))
/// ```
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
  /// A flat DOT statement for matching dangling half-edges in @join. -> none | string
  statement: none,
  /// DOT compass point such as `"n"`, `"s"`, `"e"`, or `"w"`. -> none | string
  compass: none,
  /// Interior points from this node toward the edge position.
  /// Use pairs such as `(1, 2)` or dictionaries such as `(x: 1, y: 2)`.
  /// These bend the route without adding vertices. -> array
  route-points: (),
) = {
  _impl.sink(
    node,
    (name: name, id: id, statement: statement, compass: compass, route-points: route-points),
    ..args,
  )
}

/// Creates a paired edge or an external leg for @build.
///
/// A @source and a @sink form a paired edge. A single endpoint creates an
/// external leg. A Typst label names the edge and the numeric `id` sets
/// its position in the edge order.
///
/// Extra named arguments become edge data. For example,
/// `edge(source(<a>), sink(<b>), weight: 3)` stores `(weight: 3)`.
/// The default drawing style uses `data.label` as the visible label when present.
///
/// ```illustration
/// #let g = build({
///   node(<a>, pos: pos(x: -2, y: 0)); node(<b>, pos: pos(x: 2, y: 0))
///   edge(source(<a>), sink(<b>),
///     pos: pos(x: 0, y: 1), style: (stroke: teal + 1pt))
/// })
/// #draw(g, unit: 1.6)
/// ```
/// -> array
#let edge(
  /// Source and sink half-edges and an optional edge name.
  /// Extra named arguments become data fields. -> any
  ..args,
  /// Typst edge name. -> none | label
  name: none,
  /// Numeric edge order/index override. -> none | int
  id: none,
  /// How to orient the edge. Choose `"default"`, `"reversed"`, or `"undirected"`.
  ///
  /// ```illustration
  /// #let panel(direction) = {
  ///   let g = build({
  ///     node(<a>, pos: pos(x: -2, y: 0)); node(<b>, pos: pos(x: 2, y: 0))
  ///     edge(source(<a>), sink(<b>), orientation: direction)
  ///   })
  ///   draw(g, unit: 1.5, edge-style: (stroke: navy, mark: (end: ">"),
  ///     mark-orientation: "edge"))
  /// }
  /// <<<#panel("reversed")
  /// >>>#samples.compare(("default", "reversed", "undirected"), panel)
  /// ```
  /// -> string
  orientation: "default",
  /// Edge placement. -> none | dictionary
  pos: none,
  /// Drawing shift stored as a statement. -> none | string | array | dictionary
  shift: none,
  /// Edge label position stored as a statement. -> none | string | array | dictionary
  label-pos: none,
  /// Edge label angle stored as a statement. -> none | int | float | string
  label-angle: none,
  /// Edge bend stored as a statement.
  ///
  /// ```illustration
  /// #let g = build({
  ///   node(<a>, pos: pos(x: 0, y: 0))
  ///   edge(source(<a>), pos: pos(x: 3, y: 1),
  ///     bend: "0.7rad", label: [$k$],
  ///     label-pos: (1.6, 1.2), label-angle: "0.3rad")
  /// })
  /// #draw(g, unit: 2, edge-label: e => e.label,
  ///   edge-label-style: (anchor: "south", padding: 0.2))
  /// ```
  /// -> none | int | float | string
  bend: none,
  /// Positive, finite, dimensionless scale for incidence spring rest lengths
  /// in force and annealing layouts. A factor of `2` also doubles the longer
  /// rest length used for dangling edges. The factor preserves the global
  /// `spring.length` and imposes no fixed length on the rendered edge.
  ///
  /// With `none`, the local statement takes precedence over the default
  /// statement. The fallback factor is `1`.
  ///
  /// ```illustration
  /// #let panel(k) = {
  ///   let g = build({
  ///     node(<a>); node(<b>)
  ///     edge(source(<a>), sink(<b>), spring-length: k)
  ///   })
  ///   draw(layout(g, steps: 25, epochs: 8))
  /// }
  /// <<<#panel(2)
  /// >>>#samples.compare((1, 2), panel)
  /// ```
  /// -> none | int | float
  spring-length: none,
  /// Drawing style for the complete edge.
  ///
  /// - `auto` uses the configured or default style from `draw`.
  /// - A dictionary, array of layers, or callback customizes that style.
  /// - `none` hides the paint and keeps the edge in the graph. -> auto | dictionary | array | function | none
  style: auto,
  /// Flat dictionary of additional DOT statements. -> dictionary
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

/// Constrains positions to share one coordinate during layout.
///
/// Nodes and edge points with the same group name and side remain aligned.
/// Groups require the default pin mode of @pos.
///
/// - `side: "+"` keeps the shared coordinate non-negative.
/// - `side: "-"` keeps it non-positive.
/// - `start` specifies a movable initial coordinate. If several members
///   specify values, their mean initializes the group.
///
/// ```example
/// #group("right", side: "+", start: 4)
/// ```
///
/// Opposite sides define separate groups even with the same group name.
///
/// ```illustration
/// #let column(side) = group("rail", side: side)
/// #let g = build({
///   for (i, side) in ("-", "+").enumerate() {
///     node(pos: pos(x: column(side), y: 1), label: side)
///     node(pos: pos(x: column(side), y: -1), label: side)
///     edge(source(2*i), sink(2*i+1))
///   }
///   edge(source(0), sink(2)); edge(source(1), sink(3))
/// })
/// #draw(layout(g, steps: 25, epochs: 8), unit: 1.4)
/// ```
/// -> dictionary
#let group(
  /// Group identifier shared by positions constrained to the same coordinate. -> string | int | bool
  name,
  /// The allowed side of zero. Use `"+"` or `"positive"`, `"-"` or `"negative"`. -> none | string
  side: none,
  /// A starting coordinate that remains free to move. -> none | int | float
  start: none,
) = _impl.group(name, side, start)

/// Pins one coordinate during layout.
///
/// ```illustration
/// #let g = build({
///   node(<a>, pos: pos(x: pin(0), y: 2, mode: "start"))
///   node(<b>, pos: pos(x: 2, y: 0))
///   edge(source(<a>), sink(<b>))
/// })
/// <<<#draw(layout(g), unit: 1.4)
/// >>>#samples.compare((g, layout(g)), v => draw(v, unit: 1.4), captions: ("seed", "settled"))
/// ```
/// -> dictionary
#let pin(
  /// Coordinate value to constrain. -> int | float | dictionary
  value,
) = _impl.pin(value)

/// Sets an initial coordinate that can change during layout.
///
/// ```illustration
/// #let g = build({
///   node(<a>, pos: pos(x: start(-1), y: 0, mode: "pin"))
///   node(<b>, pos: pos(x: 2, y: 0))
///   edge(source(<a>), sink(<b>))
/// })
/// <<<#draw(layout(g), unit: 1.4)
/// >>>#samples.compare((g, layout(g)), v => draw(v, unit: 1.4), captions: ("seed", "settled"))
/// ```
/// -> dictionary
#let start(
  /// Coordinate value to use as the layout seed. -> int | float
  value,
) = _impl.start(value)

/// Places a node or an edge control point.
///
/// Fixed and movable coordinates can coexist in one position.
///
/// ```example
/// #pos(x: group("right", side: "+"), y: start(10), z: pin(2))
/// ```
///
/// The default `mode: "pin"` fixes numeric coordinates. A position with
/// both x and y pinned is available for drawing before layout. Use @start
/// for a movable initial value or @pin to fix one axis in `mode: "start"`.
/// A group always constrains its axis.
///
/// *Auxiliary depth*
///
/// Both @build and @map accept `z` on nodes and edge points. Use finite
/// numbers in the same layout units as x and y. Typst lengths, depth groups,
/// relative depth references, and `dz` are unsupported.
///
/// - `pos(z: pin(2))` fixes the raw depth at `2`.
/// - `pos(z: start(2))` lets the solver move it from `2`.
/// - `pos(z: 2)` follows `mode`, which defaults to `"pin"`.
///
/// Force layout scales raw depth down to zero effective depth, even for a
/// fixed raw value. Other backends ignore depth. Positions in `pos` and the
/// drawing stay two-dimensional. The statements `"pos-z"` (finite numeric
/// text) and `"pos-z-mode"` (`"pin"` or `"start"`) retain the original pin
/// or initial depth, even if the solver changes a free depth.
///
/// Setting only `z` keeps x and y placements and constraints, including
/// automatic edge midpoint seeds. Leaving out `z` preserves existing depth
/// metadata. The options `ref`, `dx`, and `dy` affect only x and y.
///
/// ```illustration
/// #let g = build({
///   node(<a>, pos: pos(x: 0, y: 0, mode: "pin"))
///   node(<b>, pos: pos(ref: <a>, dx: 3, dy: 1))
///   node(<c>, pos: pos(x: 0, y: 2, z: 1, mode: "start"))
///   edge(source(<a>), sink(<b>)); edge(source(<b>), sink(<c>))
/// })
/// <<<#draw(layout(g), unit: 1.4)
/// >>>#samples.compare((g, layout(g)), v => draw(v, unit: 1.4), captions: ("seed", "settled"))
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
  /// Use `"pin"` for fixed coordinates or `"start"` for initial values. -> string
  mode: "pin",
) = {
  _impl.pos((x: x, y: y, z: z, ref: ref, dx: dx, dy: dy, mode: mode))
}

/// Updates data and structural fields while preserving graph topology.
///
/// A callback can replace native data by returning a `data` field.
///
/// ```example
/// #let g = build({ node(<a>) })
/// #let g = map(g, node: node => (data: (label: [A])))
/// #nodes(g).first().data.label
/// ```
///
/// For selective updates, `node` and `edge` accept dictionaries keyed by
/// record name. Patches and callbacks can appear in the same dictionary.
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
///
/// *Choosing records*
///
/// - A callback runs on every record of the corresponding kind.
/// - For `node` and `edge`, a dictionary matches exact string names. Use
///   `a` for `<a>` and `"D1.0"` for the fragment `<D1.0>` created by @cut.
///   Each value can be a constant patch dictionary, a callback, or `none`.
///   Unnamed and unlisted records stay unchanged.
/// - `graph`, `source`, and `sink` accept only a callback or `none`.
///
/// Every supplied name must exist, even with `none`. Unknown names and invalid
/// mappers, entries, or callback results raise errors. Numeric ID keys, arrays
/// of selectors, wildcards, and default selectors are unsupported.
///
/// Both callback forms receive the full decoded record. Its `fields`
/// dictionary merges native data, statements, and direct record fields
/// in that order. Later values take precedence.
///
/// *Applying a patch*
///
/// Constant patches and callback results have the same semantics.
/// A `none` mapper, entry, or callback result leaves the corresponding
/// records unchanged, as does an empty name map or patch.
///
/// - On nodes, use `pos`, `shift`, and `statements` for structural changes.
/// - Edge patches also accept `label-pos`, `label-angle`, `bend`, and
///   `spring-length`. Linnest validates the spring multiplier as positive
///   and finite before storing it as a layout statement.
/// - On sources and sinks, patch `statement`, `port-label`, `compass`, or
///   `route-points` before selecting a subgraph or running layout. An empty
///   array clears the interior route.
///
/// A `pos` patch preserves values, modes, and groups on omitted axes.
/// When a callback returns a full record, Linnest skips unchanged fields.
/// Updates to depth or data therefore preserve partial x and y positions.
///
/// *Keeping or replacing data*
///
/// - Without `data`, other keys merge into a native dictionary one level
///   deep. For any other data type, the patch replaces the current value.
/// - With `(data: value)`, the value replaces the native data. Other
///   non-structural keys are ignored. Use `data: none` to keep the data.
///
/// Structural patches apply separately. Native Typst content and stored
/// functions stay in Typst without serialization or evaluation.
///
/// ```illustration
/// #let g = samples.diamond
/// #let all = map(g, node: n => (label: str(n.node)))
/// #let one = map(g, node: (a: (label: [A])))
/// <<<#draw(one, unit: 1.5)
/// >>>#samples.compare((all, one), v => draw(v, unit: 1.5), captions: ("callback", "by name"))
/// ```
/// -> dictionary
#let map(
  /// Graph object to transform. -> dictionary
  graph_,
  /// Callback for graph metadata records. -> none | function
  graph: none,
  /// A callback for all nodes or a dictionary of patches, callbacks,
  /// or `none` keyed by node name. -> none | function | dictionary
  node: none,
  /// A callback for all edges or a dictionary of patches, callbacks,
  /// or `none` keyed by edge name. -> none | function | dictionary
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

/// Measures nodes and edge labels and stores styles for rendering.
///
/// Call this function in `context` before layout to reserve space for labels.
/// The statements `layout-width` and `layout-height` record node sizes,
/// while `label-width` and `label-height` record edge label sizes. By default
/// `draw` reuses the stored node, edge, endpoint, and label styles.
///
/// ```illustration
/// #let g = samples.bubble
/// #context {
///   let g = style(g, unit: 1.3, node-style: (fill: aqua.lighten(80%),),
///     node-label: n => str(n.name), node-label-style: (padding: 0.05,),
///     edge-style: (stroke: navy + 0.9pt,), edge-label: e => [$p_(#e.eid)$],
///     edge-label-style: (padding: 0.1,))
///   draw(layout(g, algorithm: "impred", impred-steps: 120))
/// }
/// ```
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

/// Evaluates selected fields into native Typst data.
///
/// Each expression can refer to the record's merged `fields`. Linnest reads
/// the selected value there and writes the result to `data.<field>`.
///
/// ```example
/// #let g = build({
///   node(<a>, label: [a]); node(<b>, label: [b]); node(<c>, label: [c])
///   edge(source(<a>), sink(<b>), statements: (mom: "p"))
///   edge(source(<b>), sink(<c>), statements: (mom: "q"))
///   edge(source(<c>), sink(<a>), statements: (mom: "r"))
/// }, default-edge-statements: (display-label: "$#mom$"))
/// #let g = eval-fields(g, eval-edge-fields: ("display-label",))
/// #draw(layout(g), unit: 1.4, edge-label: e => e.display-label)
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

/// Returns the graph's metadata.
///
/// The result has `name`, `global-statements`, `default-edge-statements`, and
/// `default-node-statements`.
///
/// ```example
/// #let g = build(name: "Vertex", {
///   node(<a>, label: [a]); node(<b>, label: [b]); node(<c>, label: [c])
///   edge(sink(<a>)); edge(source(<a>), sink(<b>))
///   edge(source(<a>), sink(<c>))
/// })
/// #draw(layout(g, algorithm: "impred"), unit: 1.4, title: info(g).name)
/// ```
/// -> dictionary
#let info(
  /// Graph object returned by @build, @parse, #api-link("layout-", "layout"), or another graph API. -> dictionary
  graph,
) = _impl.info(graph)

/// Writes the graph as a DOT string.
///
/// ```example
/// #let g = build(name: "Triangle", {
///   node(<a>, label: [a]); node(<b>, label: [b]); node(<c>, label: [c])
///   edge(source(<a>), sink(<b>)); edge(source(<b>), sink(<c>))
///   edge(source(<c>), sink(<a>))
/// })
/// #let saved = dot(g)
/// #draw(layout(parse(saved).first()), unit: 1.4,
///   node-label: n => str(n.name), title: auto)
/// ```
/// -> string
#let dot(
  /// Graph object to serialize. -> dictionary
  graph,
) = _impl.dot(graph)

/// Returns the graph's node records, optionally filtered by a subgraph.
///
/// Node `name` values are Typst labels when present.
///
/// ```example
/// #let g = samples.diamond
/// #let s = subgraph.select(g, edges: (<ab>, <bd>))
/// #let names = nodes(g, subgraph: s).map(n => str(n.name))
/// #draw(g, unit: 1.7, subgraph: s, title: names.join(", "))
/// ```
/// -> array
#let nodes(
  /// Graph object to inspect. -> dictionary
  graph,
  /// Include just the nodes incident to selected half-edges. -> none | dictionary
  subgraph: none,
) = _impl.nodes(graph, subgraph)

/// Returns the graph's edge records, optionally filtered by a subgraph.
///
/// Edge `name` values are Typst labels when present.
///
/// ```example
/// #let g = samples.diamond
/// #let s = subgraph.compass(g, "e")
/// #let names = edges(g, subgraph: s).map(e => str(e.name))
/// #draw(g, unit: 1.7, subgraph: s, title: names.join(", "))
/// ```
/// -> array
#let edges(
  /// Graph object to inspect. -> dictionary
  graph,
  /// Select either half to include an edge with both available endpoint records. -> none | dictionary
  subgraph: none,
) = _impl.edges(graph, subgraph)

/// Returns the native data of a named node.
///
/// `name` is a Typst label such as `<a>` or the corresponding string name.
///
/// ```example
/// #let g = samples.link-graph()
/// #let label = node-data(g, <a>).label
/// #draw(g, unit: 2, title: [Start at #label])
/// ```
/// -> any
#let node-data(
  /// Graph object to inspect. -> dictionary
  graph_,
  /// Node name as a Typst label or its string form. -> label | string
  name,
) = _impl.node-data(graph_, name)

/// Returns the native data of a named edge.
///
/// `name` is a Typst label such as `<e>` or the corresponding string name.
///
/// ```example
/// #let g = build(node(<a>), node(<b>),
///   edge(source(<a>), <e>, sink(<b>), label: [$p$]))
/// #draw(layout(g), edge-label: edge-data(g, <e>).label)
/// ```
/// -> any
#let edge-data(
  /// Graph object to inspect. -> dictionary
  graph_,
  /// Edge name as a Typst label or its string form. -> label | string
  name,
) = _impl.edge-data(graph_, name)

/// Updates the native data of a named node.
///
/// Pass the new value directly or compute it from the current data and
/// the node record with `(data, node) => new-data`.
///
/// ```example
/// #let g = samples.link-graph()
/// #let renamed = update-node-data(g, <a>, (label: [A]))
/// <<<#draw(renamed, unit: 1.7)
/// >>>#samples.compare((g, renamed), v => draw(v, unit: 1.7), captions: ("before", "after"))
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

/// Updates the native data of a named edge.
///
/// Pass the new value directly or compute it from the current data and
/// the edge record with `(data, edge) => new-data`.
///
/// ```example
/// #let g = samples.link-graph()
/// #let labeled = update-edge-data(g, <e>, (label: [$p$]))
/// #draw(labeled, unit: 1.8, edge-label: e => e.label,
///   edge-label-style: (anchor: "south", padding: 0.15))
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

/// Opens paired edges along a weighted directed cut and returns a new graph.
///
/// The winding number counts passages through the seam in one direction.
///
/// ```example
/// #let g = build({
///   node(<a>, pos: pos(x: -1, y: 0)); node(<b>, pos: pos(x: 1, y: 0))
///   edge(<e>, source(<b>), sink(<a>))
/// })
/// #let left = subgraph.select(g, sink: (<e>,))
/// #let right = subgraph.select(g, source: (<e>,))
/// #let open(n) = cut(g, right: right,
///   left: subgraph.with-data(g, left, hedge: (winding: n)),
///   boundary: b => (pos: pos(x: if b.boundary.side == "left" { -3 } else { 3 },
///     y: b.boundary.crossing * 1.6)))
/// <<<#draw(layout(open(2), steps: 0, epochs: 0), unit: 1.8)
/// >>>#let view(n) = map(open(n), node: (a: (pos: pos(x: -1, y: (n - 1) * 1.6)),))
/// >>>#samples.compare((1, 2), n => draw(layout(view(n), steps: 0, epochs: 0), unit: 1.8,
/// >>>  edge-style: (stroke: navy, mark: (end: ">"), mark-position: "center-if-dangling", mark-orientation: "edge")),
/// >>>  captions: ("one crossing", "two crossings"))
/// ```
///
/// Two crossings divide one edge into three segments in the cut view.
/// The original graph remains unchanged.
///
/// *Choosing the sides*
///
/// Select opposite halves of every cut edge in the disjoint subgraphs
/// `left` and `right`. These names identify boundary sides. The underlying
/// source and sink and the orientation of drawn arrows are separate choices.
///
/// The annotation `(winding: n)` on either half specifies `n` passages in
/// the same direction. The positive integer `n` defaults to one. If both
/// halves specify a winding, the values must agree.
///
/// *Finding the fragments*
///
/// - Each opened edge produces a source stub, a sink stub, and `n - 1`
///   intermediate segments attached to invisible auxiliary boundary nodes.
/// - Names run from `<original.0>` through `<original.n>` in source-to-sink
///   order. Unnamed edges use `__linnest_cut_edge_ID` as their prefix.
///   A name collision raises an error.
/// - Fragments keep physical data and orientation but start with fresh
///   geometry for layout. Typst data, including content and callbacks,
///   transfers without serialization. Each middle endpoint inherits the
///   opposite original half-edge's data to continue the joined side.
///
/// *Tracing an endpoint*
///
/// Node, edge, and half-edge records carry an `origin` relative to the
/// immediate input. An edge origin contains `(edge, name, segment, winding)`.
/// Uncut edges have `segment: none` and `winding: 0`. Generated nodes have
/// `origin: none`.
///
/// Boundary nodes and dangling cut edges also carry `boundary`.
///
/// - `edge` and `node` locate the current anchor.
/// - `hedge` and `origin` refer to the input of the cut that created the
///   boundary, even after later cuts.
/// - `side` names the boundary. `crossing` counts from zero along the flow.
/// - `data` holds the selected half-edge's annotation and `cut-data` the
///   corresponding subgraph's shared data.
///
/// The optional callback patches only newly created endpoints, as in @map.
/// Earlier placements and annotations stay intact.
/// -> dictionary
#let cut(
  /// Graph to open, without modifying it. -> dictionary
  graph_,
  /// Selected left half-edges, optionally annotated with winding. -> dictionary
  left: none,
  /// Involution partners defining the right side. -> dictionary
  right: none,
  /// A patch or callback for each new boundary node or dangling edge. -> none | dictionary | function
  boundary: none,
) = _impl.cut(graph_, left, right, boundary)

/// Opens a periodic cut from a list or dictionary of edges.
///
/// The function builds mirrored `left` and `right` selections with
/// @subgraph.select, adds `winding`, `group`, and `y` metadata, and pins
/// boundary positions via @cut. By default, sinks lie on the left and
/// sources on the right. Set `reverse: true` globally or on an individual
/// entry to exchange sides.
///
/// ```example
/// #let g = build({
///   node(<a>, pos: pos(x: 0, y: 1)); node(<b>, pos: pos(x: 0, y: -1))
///   edge(<p1>, source(<b>), sink(<a>))
/// })
/// #let open(flip) = cut-edges(g, (p1: (group: "p1", y: 0)),
///   x: (left: -2, right: 2), reverse: flip)
/// <<<#draw(layout(open(false), steps: 0, epochs: 0), unit: 1.6)
/// >>>#samples.compare((false, true), flip => draw(layout(open(flip), steps: 0, epochs: 0),
/// >>>  unit: 1.6, source-style: (stroke: teal + 1.5pt), sink-style: (stroke: navy + 1.5pt)),
/// >>>  captions: ("default", "reversed"))
/// ```
/// -> dictionary
#let cut-edges(
  /// Graph to open, without modifying it. -> dictionary
  graph_,
  /// Edges to open, in either of two forms.
  ///
  /// - An array of edge names or IDs.
  /// - A dictionary keyed by edge name strings. Each entry gives a crossing
  ///   `(group:, y:, winding:, reverse:)` or an array of per-crossing
  ///   specifications for an edge with several windings. -> array | dictionary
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

/// Returns all generated cut endpoints at their current positions.
///
/// Each result adds `pos` to the boundary record described by @cut.
///
/// - A dangling endpoint has `node: none` and uses its edge position.
/// - A middle segment uses the position of its auxiliary node.
///
/// The same annotation callback can use `pos` for both endpoint types.
///
/// ```illustration
/// #let g = samples.strip
/// #draw(g, unit: 1.8, draw-after: (g, _) => {
///   for b in boundaries(g) {
///     cetz.draw.circle((b.pos.x, b.pos.y), radius: 0.17, fill: orange)
///   }
/// })
/// ```
/// -> array
#let boundaries(
  /// Graph returned by @cut, optionally styled, patched, or laid out. -> dictionary
  graph_,
) = _impl.boundaries(graph_)

/// Joins graphs by matching dangling half-edges of opposite flow.
///
/// Choose `"statement"`, `"compass"`, `"port-label"`, or `"id"` as the match
/// key. Unmatched half-edges stay open. Each identity must be unique within
/// a flow, and node and edge names must be distinct across the inputs.
///
/// The join preserves native Typst data. When both sides supply dictionaries,
/// the result includes all keys, with left values taking precedence.
///
/// ```example
/// #let l = build(node(<a>), edge(source(<a>, statement: "j")))
/// #let r = build(node(<b>), edge(sink(<b>, statement: "j")))
/// #let both = join(l, r, key: "statement")
/// <<<#draw(layout(both))
/// >>>#samples.joining(l, r, both)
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

/// Joins graphs by matching a statement on each dangling edge.
///
/// Use @join for half-edge metadata. Both functions support partial joins
/// and apply identical name-collision and data-merging rules.
///
/// ```illustration
/// #let l = build(node(<a>), edge(source(<a>), statements: (wire: "j")))
/// #let r = build(node(<b>), edge(sink(<b>), statements: (wire: "j")))
/// #let both = join-edges(l, r, key: "wire")
/// <<<#draw(layout(both))
/// >>>#samples.joining(l, r, both)
/// ```
/// -> dictionary
#let join-edges(
  /// Left graph object. -> dictionary
  left,
  /// Right graph object. -> dictionary
  right,
  /// Nonempty edge statement key used for matching. -> string
  key: "statement",
) = _impl.join-edges(left, right, key)

/// Returns a subgraph for each cycle in a cycle basis.
///
/// ```example
/// #let g = samples.diamond
/// #let loops = cycles(g)
/// #let panel(loop) = draw(g, subgraph: loop, unit: 1.6)
/// <<<#panel(loops.first())
/// >>>#samples.compare(loops, panel, captions: ("cycle 1", "cycle 2"))
/// ```
/// -> array
#let cycles(
  /// Graph object to analyze. -> dictionary
  graph,
) = _impl.cycles(graph)

/// Returns a subgraph for each spanning forest.
///
/// ```example
/// #let g = samples.diamond
/// #let tree = forests(g).first()
/// #draw(g, subgraph: tree, unit: 1.6)
/// ```
/// -> array
#let forests(
  /// Graph object to analyze. -> dictionary
  graph,
) = _impl.forests(graph)
