#import "graph.typ" as graph-module
#import "subgraph.typ" as subgraph-module

#let _plugin = plugin("../linnest.wasm")

#let _option-rules = (
  spring: (strength: "number", length: "number", "rest-length-scale": "number"),
  repulsion: (
    strength: "number",
    centering: "number",
    "edge-node": "number",
    "edge-edge": "number",
    "edge-clearance": "positive-finite",
    dangling: "number",
    "dangling-centroid": "number",
    softening: "number",
  ),
  constraints: (
    "side-strength": "number",
    "external-length": "positive-finite",
    "external-pull": "number",
    "external-pull-balance": "non-negative-finite",
    "external-pull-attachment": "non-negative-finite",
    "node-movement": ("fixed", "layout"),
    direction: ("down", "right", "left-to-right", "left-right", "lr"),
    "rank-alignment": (
      "center",
      "start",
      "end",
      "top",
      "north",
      "left",
      "west",
      "bottom",
      "south",
      "right",
      "east",
    ),
    roots: "indices",
    "same-rank": "rank-groups",
  ),
  labels: (
    room: "boolean",
    "internal-distance": "number",
    "external-distance": "number",
    spring: "number",
    repulsion: "number",
    steps: "integer",
    model: ("normal", "dangling-tangent", "fixed-length", "fixed-gap"),
    step: "number",
    tolerance: "number",
    "max-movement": "number",
  ),
  routing: (
    "parallel-balance": "non-negative-finite",
    "external-max-points": "integer",
    "split-length-ratio": "positive-finite",
    "contract-chord-ratio": "positive-finite",
    "edge-clearance": "positive-finite",
    "edge-repulsion": "non-negative-finite",
    level: "boolean",
    "step-scale": "integer",
  ),
  solver: (
    "initial-repulsion": "number",
    "repulsion-growth": "number",
    algorithm: (
      "force",
      "anneal",
      "basin-hopping",
      "stochastic-fire",
      "tree",
      "dot",
      "stable-layered",
      "railroad",
      "impred",
    ),
    steps: "integer",
    epochs: "integer",
    seed: "integer",
    step: "number",
    cooling: "number",
    tolerance: "number",
    temperature: "number",
    "max-movement": "number",
    "subgraph-mode": ("fixed-boundary", "isolated"),
    "crossing-penalty": "number",
    "depth-scale": "non-negative-finite",
    "flattening-end": "unit-interval",
  ),
)

#let _option-error(group, field, expected, value) = panic(
  "layout "
    + group
    + "."
    + field
    + " must be "
    + expected
    + ", got "
    + repr(value),
)

#let _check-option-value(group, field, value, rule) = {
  if (
    rule in ("number", "non-negative-finite", "positive-finite", "unit-interval")
      and type(value) not in (int, float)
  ) {
    _option-error(group, field, "a number", value)
  } else if (
    rule in ("non-negative-finite", "positive-finite", "unit-interval")
      and (
        value != value
          or (if rule == "positive-finite" { value <= 0 } else { value < 0 })
          or value >= calc.inf
          or (rule == "unit-interval" and value > 1)
      )
  ) {
    _option-error(
      group,
      field,
      if rule == "unit-interval" { "a finite fraction between 0 and 1" } else if (
        rule == "positive-finite"
      ) { "a positive finite number" } else {
        "a non-negative finite number"
      },
      value,
    )
  } else if rule == "integer" and (type(value) != int or value < 0) {
    _option-error(group, field, "a non-negative integer", value)
  } else if rule == "boolean" and type(value) != bool {
    _option-error(group, field, "a boolean", value)
  } else if (
    rule == "indices"
      and (
        type(value) != array
          or not value.all(index => type(index) == int and index >= 0)
      )
  ) {
    _option-error(group, field, "an array of non-negative node indices", value)
  } else if (
    rule == "rank-groups"
      and (
        type(value) != array
          or not value.all(group => (
            type(group) == function
              or (
                type(group) == dictionary
                  and group.at("linnest-kind", default: none)
                    == "linnest-subgraph"
              )
              or (
                type(group) == array
                  and group.all(index => type(index) == int and index >= 0)
              )
          ))
      )
  ) {
    _option-error(
      group,
      field,
      "an array of subgraphs, node-index arrays, or module functions",
      value,
    )
  } else if type(rule) == array and (type(value) != str or value not in rule) {
    _option-error(group, field, "one of " + rule.map(repr).join(", "), value)
  }
}

#let _checked-group(name, value) = {
  if name not in _option-rules {
    panic("layout options do not have a " + repr(name) + " group")
  }
  if value == none {
    return (:)
  }
  if type(value) != dictionary {
    panic("layout " + name + " options must be a dictionary")
  }
  let rules = _option-rules.at(name)
  for key in value.keys() {
    if key not in rules {
      panic(
        "layout "
          + name
          + " options do not have a "
          + repr(key)
          + " field; expected one of "
          + rules.keys().map(repr).join(", "),
      )
    }
    let _ = _check-option-value(name, key, value.at(key), rules.at(key))
  }
  value
}

// Typst's `str` writes a negative number with the minus sign U+2212; the
// plugin parses numeric settings as Rust does, with the ASCII hyphen-minus.
#let _str-num(value) = str(value).replace("\u{2212}", "-")

#let _rank-subgraph(graph, value) = {
  let value = if type(value) == function { value(graph) } else { value }
  if type(value) == dictionary {
    return subgraph-module._impl.validate(graph, value)
  }
  if type(value) != array or not value.all(item => type(item) == int) {
    panic(
      "layout rank-same entries must be subgraph objects, node-index arrays, or module functions",
    )
  }
  subgraph-module.select(graph, nodes: value)
}

/// Builds a reusable set of layout options or updates an existing one.
///
/// Each group is a dictionary. Pass an existing configuration as `base` to
/// override individual settings while retaining the other fields in each group.
///
/// ```example
/// #let g = samples.fork
/// #let common = options(spring: (strength: 8, length: 0.22),
///   solver: (algorithm: "force", steps: 25, epochs: 8))
/// #let spacious = options(base: common, spring: (length: 0.4))
/// <<<#draw(layout(g, ..spacious))
/// >>>#samples.compare((common, spacious), opts => draw(layout(g, ..opts)), captions: ("common", "spacious"))
/// ```
///
/// Overriding `spring.length` preserves `spring.strength`. Spread the result
/// into @layout with `layout(g, ..spacious)`.
/// -> dictionary
#let options(
  /// Groups and fields to override. -> arguments
  ..patches,
  /// Existing option dictionary to update. -> dictionary
  base: (:),
) = {
  if type(base) != dictionary {
    panic("layout options base must be a dictionary")
  }
  let result = base
  if patches.pos().len() > 0 {
    panic("layout options only accepts named group patches")
  }
  for (name, patch) in patches.named() {
    let patch = _checked-group(name, patch)
    let previous = result.at(name, default: (:))
    if type(previous) != dictionary {
      panic("layout options base " + name + " field must be a dictionary")
    }
    result.insert(name, previous + patch)
  }
  result
}

/// Lays out the nodes, edges, and labels of a graph.
///
/// Returns a positioned graph for `draw`. The same input graph can be
/// reused across algorithms and parameter settings.
///
/// ```example
/// #let g = parse("digraph {
///   a; b; c; d; e;
///   a -> b; a -> c; b -> e; c -> d;
///   tip [style=invis]; c -> tip
/// }").first()
/// #let solve(method) = layout(g, layout-algo: method,
///   steps: 25, epochs: 8, impred-steps: 120)
/// <<<#draw(solve("impred"))
/// >>>#let panel(method) = draw(solve(method),
/// >>>  unit: if method in ("tree", "dot", "stable-layered") { 1.65 } else { 1.05 },
/// >>>  node-label: n => str(n.name), edge-stroke: rgb("#2e4f7e") + 0.9pt)
/// >>>#samples.compare(("impred", "force"), panel)
/// >>>#v(8pt)
/// >>>#samples.compare(("anneal", "stochastic-fire"), panel)
/// >>>#v(8pt)
/// >>>#samples.compare(("tree", "dot", "stable-layered"), panel)
/// ```
///
/// In the bottom rank, `"stable-layered"` preserves the input order of
/// `d` and `e`. The `"dot"` algorithm exchanges them to avoid a crossing.
///
/// *Algorithms*
/// - `"force"` (default) integrates deterministic spring and repulsion forces.
/// - `"impred"` planarizes the graph, then preserves the resulting crossings
///   during relaxation. It requires the complete graph and rejects `subgraph`.
/// - `"anneal"` (alias `"basin-hopping"`) samples locally relaxed layouts.
/// - `"stochastic-fire"` augments force integration with thermal fluctuations
///   and moves to remove crossings. Both decrease during cooling.
/// - `"tree"` places a traversal tree, level by level.
/// - `"dot"` places ranked layers in the style of Graphviz.
/// - `"stable-layered"` (alias `"railroad"`) places ranked layers that preserve
///   the input order.
///
/// The *force solvers* `"force"`, `"anneal"`, and `"stochastic-fire"` share
/// a spring energy and layout parameters. The two stochastic solvers also
/// include `crossing-penalty` in their Metropolis tests.
///
/// A subsequent pass can restrict routing to a subgraph, such as the
/// half-edges with a south-facing source.
///
/// ```example
/// #let g = graph.parse(
///   "digraph { a -> b; a -> b; a:s -> b:s; b:s -> c:s; c:s -> d:s; d:s -> a:s }",
/// ).first()
/// #let relaxed = layout(g, steps: 25, epochs: 8)
/// #let south = layout(
///   relaxed,
///   layout-algo: "tree",
///   layout-nodes: "fixed",
///   subgraph: subgraph.compass(g, "s"),
/// )
/// <<<#draw(south, node-label: n => str(n.name))
/// >>>#samples.compare((relaxed, south), v => draw(v,
/// >>>  node-label: n => str(n.name), subgraph: subgraph.compass(g, "s")),
/// >>>  captions: ("force", "rerouted"))
/// ```
///
/// With `layout-nodes: "fixed"`, the second pass retains the node positions
/// computed by `"force"`. The `"tree"` algorithm also accepts a spanning
/// forest as its `subgraph`.
///
/// ```example
/// #let g = graph.parse(
///   "digraph { a -> b; a -> c; b -> c; b -> d; c -> e; d -> e }",
/// ).first()
/// #let tree = graph.forests(g).first()
/// #draw(layout(g, layout-algo: "tree", subgraph: tree),
///   unit: 2, node-label: n => str(n.name))
/// ```
///
/// *Counting iterations*
///
/// - `"force"` and `"stochastic-fire"` run up to `steps` iterations in each
///   of `epochs` epochs on one cooling schedule.
/// - `"anneal"` distributes `epochs` of cooling over `steps` planar hops
///   in total.
///
/// *Starting in three dimensions*
///
/// In `"force"` and `"stochastic-fire"`, effective depth is the product of
/// raw depth and a global scale. The scale decreases smoothly from
/// `depth-scale` to zero over the first `flattening-end` fraction of the
/// iteration budget. Free raw depths remain bounded and pins remain fixed.
///
/// Planar iterations continue on the same cooling schedule without resetting
/// `step`. Early termination with `early-tol` requires zero effective depth
/// and full repulsion. Output positions are two-dimensional, and depth has
/// no effect on drawing order. Label placement follows the graph pass.
/// -> dictionary
#let layout(
  /// Graph object returned by `graph.build` or `graph.parse`.
  /// -> dictionary
  graph,
  /// Spring stiffness and rest lengths in force layouts.
  ///
  /// - `strength` sets the stiffness (`k-spring`).
  /// - `length` sets the natural length and thus the scale of the drawing
  ///   (`length-scale`).
  /// - `rest-length-scale` scales rest lengths independently of repulsion (`spring-length-scale`).
  ///
  /// ```example
  /// #let g = samples.fork
  /// #let solve(x) = layout(g, spring: (length: x))
  /// <<<#draw(solve(0.5))
  /// >>>#samples.compare((0.25, 0.5), x => draw(solve(x)))
  /// ```
  ///
  /// Parentheses indicate the corresponding flat options. Grouped fields
  /// override flat options except for explicit `impred-*` settings, which
  /// take precedence for `"impred"`.
  /// -> none | dictionary
  spring: none,
  /// Repulsive forces and attraction toward the center.
  ///
  /// - `strength` sets vertex repulsion and scales the other terms (`beta`).
  /// - `centering` pulls points toward the center (`g-center`).
  /// - `edge-node` and `edge-edge` push edges away from nodes and other edges
  ///   (`gamma-ev` and `gamma-ee`).
  /// - `edge-clearance` sets node-to-edge clearance for `"impred"`
  ///   (`impred-edge-clearance`).
  /// - `dangling` pushes dangling endpoints apart and `dangling-centroid`
  ///   pushes them away from the node centroid (`gamma-dangling` and
  ///   `gamma-dangling-centroid`).
  /// - `softening` regularizes the inverse-square terms (`eps`).
  /// -> none | dictionary
  repulsion: none,
  /// Constraints on external legs, nodes, and ranks.
  ///
  /// *External legs*
  ///
  /// - `external-length` multiplies the preferred length.
  /// - `external-pull` sets the outward pull.
  /// - `external-pull-balance` and `external-pull-attachment` adapt the pull
  ///   to the topology and to shared coordinates.
  ///
  /// These four fields have flat parameters of the same names.
  ///
  /// *Nodes and ranks*
  ///
  /// - `side-strength` favors pin and port directions (`directional-force`).
  /// - `node-movement` chooses `"layout"` or `"fixed"` (`layout-nodes`).
  /// - `direction` chooses `"down"` or `"right"` (`layout-direction`).
  /// - `rank-alignment` aligns nodes inside a rank (`rank-align`).
  /// - `roots` lists preferred root indices (`layout-roots`).
  /// - `same-rank` groups nodes that should share a rank (`rank-same`).
  ///
  /// ```example
  /// #let g = graph.parse("digraph { a -> b; a -> c; b -> d; c -> d }").first()
  /// #draw(layout(
  ///   g,
  ///   algorithm: "dot",
  ///   constraints: (direction: "right", same-rank: ((1, 2),)),
  /// ))
  /// ```
  /// -> none | dictionary
  constraints: none,
  /// Space for measured labels and parameters for label relaxation.
  ///
  /// - `room` reserves space for measured labels (`label-room`).
  /// - `model` chooses how to relax them (`label-layout`).
  /// - `internal-distance` and `external-distance` set independent targets for
  ///   paired and dangling edges (`internal-label-length-scale` and
  ///   `external-label-length-scale`).
  /// - `spring` pulls labels toward their target and `repulsion` pushes them
  ///   away from graph points (`label-spring` and `label-charge`).
  /// - `steps`, `step`, `tolerance`, and `max-movement` control the budget
  ///   and limits (`label-steps`, `label-step`, `label-early-tol`, and
  ///   `label-max-delta-scale`).
  /// -> none | dictionary
  labels: none,
  /// Algorithm, integration parameters, and stopping criteria.
  ///
  /// - `algorithm` selects the layout (`layout-algo`).
  /// - `steps`, `epochs`, and `seed` set the budget and random seed.
  /// - `step`, `cooling`, `max-movement`, and `tolerance` set the movement
  ///   scale, its decay, its cap, and the early stopping threshold
  ///   (`step`, `cool`, `delta`, and `early-tol`).
  /// - `temperature` and `crossing-penalty` set the initial temperature and
  ///   the energy cost of a crossing (`temp` and `crossing-penalty`).
  /// - `initial-repulsion` and `repulsion-growth` set the repulsion schedule.
  /// - `depth-scale` and `flattening-end` control temporary depth.
  /// - `subgraph-mode` chooses `"fixed-boundary"` or `"isolated"` as described
  ///   under `subgraph`. It has no flat equivalent.
  ///
  /// Unless otherwise indicated, the flat parameters have the same names.
  /// -> none | dictionary
  solver: none,
  /// Route refinement options for `"impred"`. Each field has a corresponding
  /// flat option with the prefix `impred-`.
  ///
  /// - `parallel-balance` adjusts attraction for parallel edges.
  /// - `edge-clearance` sets the clearance from nodes and `edge-repulsion`
  ///   sets the repulsion between edge points.
  /// - `external-max-points` limits intermediate points on each external route.
  /// - `split-length-ratio` and `contract-chord-ratio` determine when to add
  ///   or remove a route point.
  /// - `level` rotates the drawing to level its external legs.
  /// - `step-scale` sets the largest stride in virtual iterations.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, algorithm: "impred", iterations: 120,
  ///   routing: (parallel-balance: x, step-scale: 2))
  /// <<<#draw(solve(2), unit: 1.6)
  /// >>>#samples.compare((0, 2), x => draw(solve(x), unit: 1.6))
  /// ```
  /// -> none | dictionary
  routing: none,
  /// Alias for `layout-algo`. The selector `solver.algorithm` takes
  /// precedence over `algorithm`, which takes precedence over `layout-algo`.
  ///
  /// ```illustration
  /// #let g = samples.fork
  /// #let solve(method) = layout(g, algorithm: method)
  /// <<<#draw(solve("dot"), unit: 1.55)
  /// >>>#samples.compare(("force", "dot"), method => draw(solve(method), unit: 1.55, node-label: n => str(n.name)))
  /// ```
  /// -> auto | string
  algorithm: auto,
  /// Dimensionless scale for the solver's characteristic spacing.
  /// A value of `1.0` retains the baseline and `1.3` increases it by 30%.
  /// Applies to `"impred"`, `"force"`, `"anneal"`, `"stochastic-fire"`,
  /// `"tree"`, `"dot"`, and `"stable-layered"`.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///   spacing: x)
  /// <<<#draw(solve(1.3), unit: 1.05)
  /// >>>#samples.compare((0.7, 1.3), x => draw(solve(x), unit: 1.05))
  /// ```
  /// -> auto | float
  spacing: auto,
  /// Preferred external leg length relative to the default. A factor of
  /// `2.0` doubles this length independently of the internal edge lengths.
  /// Applies to `"impred"` and the three force solvers.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///   external-length: x)
  /// <<<#draw(solve(1.8), unit: 1.05)
  /// >>>#samples.compare((0.6, 1.8), x => draw(solve(x), unit: 1.05))
  /// ```
  /// -> auto | float
  external-length: auto,
  /// Dimensionless multiplier for edge attraction in `"impred"` or spring
  /// stiffness in the force solvers.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///   attraction: x)
  /// <<<#draw(solve(3), unit: 1.05)
  /// >>>#samples.compare((0.4, 3), x => draw(solve(x), unit: 1.05))
  /// ```
  /// -> auto | float
  attraction: auto,
  /// Dimensionless multiplier for node repulsion in `"impred"` and the force
  /// solvers.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///   spread: x)
  /// <<<#draw(solve(3), unit: 1.05)
  /// >>>#samples.compare((0.3, 3), x => draw(solve(x), unit: 1.05))
  /// ```
  /// -> auto | float
  spread: auto,
  /// Dimensionless multiplier for the outward force on external legs in
  /// `"impred"` and the force solvers.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///   pull: x)
  /// <<<#draw(solve(3), unit: 1.05)
  /// >>>#samples.compare((0, 3), x => draw(solve(x), unit: 1.05))
  /// ```
  /// -> auto | float
  pull: auto,
  /// Dimensionless multiplier for node-to-edge clearance in `"impred"` and
  /// the force solvers.
  ///
  /// ```illustration
  /// #let g = samples.dense
  /// #let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///   edge-clearance: x)
  /// <<<#draw(solve(6), unit: 1.05)
  /// >>>#samples.compare((0.2, 6), x => draw(solve(x), unit: 1.05))
  /// ```
  /// -> auto | float
  edge-clearance: auto,
  /// Dimensionless multiplier for edge–edge repulsion. Larger values widen
  /// parallel edge bundles and increase angular separation at nodes. A value
  /// of `1.0` retains the baseline and `0` disables this repulsion.
  ///
  /// The multiplier scales `impred-edge-repulsion` for `"impred"` and
  /// `gamma-ee` for `"force"`, `"anneal"`, and `"stochastic-fire"`. It is
  /// independent of `spread` between vertices and `edge-clearance` between
  /// vertices and edges.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///   edge-repulsion: x)
  /// <<<#draw(solve(4), unit: 1.05)
  /// >>>#samples.compare((0.15, 4), x => draw(solve(x), unit: 1.05))
  /// ```
  /// -> auto | float
  edge-repulsion: auto,
  /// Whether to reserve space for measured labels. This controls
  /// `impred-labels` for `"impred"` and label relaxation after a force layout.
  ///
  /// ```illustration
  /// #let g = samples.fork
  /// #context {
  ///   let g = style(g, unit: 1.3, edge-label: e => [$k_1 - k_2$])
  ///   let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///     label-room: x)
  /// <<<  draw(solve(true))
  /// >>>  samples.compare((false, true), x => draw(solve(x)))
  /// }
  /// ```
  /// -> auto | bool
  label-room: auto,
  /// The iteration budget for the chosen algorithm.
  ///
  /// - `"impred"` uses it for `impred-steps`.
  /// - `"force"` and `"stochastic-fire"` use it for `steps` per epoch.
  /// - `"anneal"` uses it for the total number of hops (`steps`).
  ///
  /// ```illustration
  /// #let g = samples.fork
  /// #let solve(x) = layout(g, algorithm: "impred",
  ///   iterations: x)
  /// <<<#draw(solve(120), unit: 1.05)
  /// >>>#samples.compare((2, 120), x => draw(solve(x), unit: 1.05))
  /// ```
  /// -> auto | int
  iterations: auto,
  /// Selection to lay out. Its topology must match the graph. The `"impred"`
  /// algorithm requires the complete graph and rejects a selection.
  ///
  /// - `"tree"` places the selected edges and derives the remaining
  ///   edge positions from the resulting node positions.
  /// - `"dot"` and `"stable-layered"` take rank constraints from the selection.
  ///   All paired edges between included nodes still receive dummy routing
  ///   vertices and edge positions.
  /// - The force solvers use `solver.subgraph-mode`. With `"fixed-boundary"`
  ///   (the default), outside points stay fixed but still interact.
  ///   With `"isolated"`, both the solver and label layout ignore them.
  ///   An isolated selection must include all or none of each coordinate group.
  ///
  /// ```illustration
  /// #let g = layout(samples.fork, algorithm: "dot", spacing: 1.6)
  /// #let part = subgraph.select(g, edges: (0, 1))
  /// #let solve(mode) = layout(g, subgraph: part, steps: 25, epochs: 8,
  ///   solver: (subgraph-mode: mode))
  /// <<<#draw(solve("isolated"), unit: 1.1, subgraph: part)
  /// >>>#samples.compare(("fixed-boundary", "isolated"), mode => draw(solve(mode), unit: 1.1, subgraph: part))
  /// ```
  /// -> none | dictionary
  subgraph: none,
  /// Width of the layout viewport used to derive the natural spring length.
  /// Applies to the force solvers.
  ///
  /// ```illustration
  /// #let g = samples.fork
  /// #let solve(x) = layout(g, viewport-h: 10,
  ///   viewport-w: x)
  /// <<<#draw(solve(14), unit: 1.15)
  /// >>>#samples.compare((6, 14), x => draw(solve(x), unit: 1.15))
  /// ```
  /// -> float
  viewport-w: 10.0,
  /// Height of the layout viewport used to derive the natural spring length.
  /// Applies to the force solvers. -> float
  viewport-h: 10.0,
  /// Horizontal spacing multiplier for traversal-tree and layered placement.
  /// For the force solvers, this scales the initial placement.
  ///
  /// ```illustration
  /// #let g = samples.branch-tree
  /// #let solve(x) = layout(g, algorithm: "tree", tree-dy: 1.5,
  ///   tree-dx: x)
  /// <<<#draw(solve(1.6), unit: 1.45)
  /// >>>#samples.compare((0.7, 1.6), x => draw(solve(x), unit: 1.45, node-label: n => str(n.name)))
  /// ```
  /// -> float
  tree-dx: 0.9,
  /// Vertical spacing multiplier for traversal-tree and layered placement.
  /// For the force solvers, this scales the initial placement.
  ///
  /// ```illustration
  /// #let g = samples.branch-tree
  /// #let solve(x) = layout(g, algorithm: "tree", tree-dx: 1.4,
  ///   tree-dy: x)
  /// <<<#draw(solve(1.8), unit: 1.45)
  /// >>>#samples.compare((0.8, 1.8), x => draw(solve(x), unit: 1.45, node-label: n => str(n.name)))
  /// ```
  /// -> float
  tree-dy: 1.2,
  /// Iteration count for the selected solver.
  ///
  /// - `"force"` and `"stochastic-fire"` count integration steps per epoch
  ///   across one depth-flattening schedule.
  /// - `"anneal"` counts hops in total. Each hop relaxes a perturbed layout
  ///   before a Metropolis test.
  ///
  /// ```illustration
  /// #let g = samples.fork
  /// #let solve(x) = layout(g, epochs: 8, seed: 2,
  ///   steps: x)
  /// <<<#draw(solve(25), unit: 1.25)
  /// >>>#samples.compare((1, 25), x => draw(solve(x), unit: 1.25))
  /// ```
  /// -> int
  steps: 100,
  /// Random seed for initialization, force-mode jitter, thermal fluctuations,
  /// and Metropolis tests in the force solvers.
  ///
  /// ```illustration
  /// #let g = samples.fork
  /// #let solve(x) = layout(g, algorithm: "stochastic-fire",
  ///   steps: 20, epochs: 6, temp: 0.45,
  ///   seed: x)
  /// <<<#draw(solve(1), unit: 1.1)
  /// >>>#samples.compare((1, 7), x => draw(solve(x), unit: 1.1, node-label: n => str(n.name)))
  /// ```
  /// -> int
  seed: 2,
  /// The initial movement scale. `"force"` and `"stochastic-fire"` multiply
  /// forces by this value and keep the schedule when depth reaches zero.
  /// For `"anneal"` it sets the initial perturbation in natural spring lengths.
  ///
  /// ```illustration
  /// #let g = samples.fork
  /// #let solve(x) = layout(g, steps: 4, epochs: 2, delta: 0.4, early-tol: 0,
  ///   step: x)
  /// <<<#draw(solve(0.8), unit: 1.1)
  /// >>>#samples.compare((0.05, 0.8), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> float
  step: 0.81,
  /// Cooling factor per epoch.
  ///
  /// - `"force"` reduces `step`.
  /// - `"stochastic-fire"` reduces both `step` and `temp`.
  /// - `"anneal"` multiplies `temp` by `cool^(epochs / steps)` after each hop.
  ///
  /// ```illustration
  /// #let g = samples.fork
  /// #let solve(x) = layout(g, algorithm: "stochastic-fire",
  ///   steps: 20, epochs: 5, temp: 0.5,
  ///   cool: x)
  /// <<<#draw(solve(0.95), unit: 1.1)
  /// >>>#samples.compare((0.3, 0.95), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> float
  cool: 0.85,
  /// Stop when the largest movement in a step falls below this fraction of
  /// the natural spring length. For `"force"` and `"stochastic-fire"` this
  /// requires zero effective depth and final repulsion strength. `"anneal"`
  /// uses its own energy test to stop early. -> float
  early-tol: 1e-6,
  /// Initial temperature of `"anneal"` and `"stochastic-fire"`, in units of
  /// the natural spring length squared, the scale of `crossing-penalty`.
  /// Controls Metropolis acceptance and thermal fluctuations. -> float
  temp: 0.3,
  /// Maximum displacement per point and force step, as a multiple of the
  /// natural spring length. -> float
  delta: 0.4,
  /// Base repulsion strength for vertex-vertex interactions. Also scales
  /// `gamma-ev`, `gamma-ee`, `gamma-dangling`,
  /// `gamma-dangling-centroid`, and `g-center`. Applies to the force solvers through
  /// the shared spring energy.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, steps: 25, epochs: 8, external-pull: 0.3,
  ///   length-scale: 0.21, beta: x)
  /// <<<#draw(solve(95), unit: 1.1)
  /// >>>#samples.compare((12, 95), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> float
  beta: 50.0,
  /// Spring stiffness for node-to-edge incidence lengths. Applies to the
  /// force solvers.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, steps: 25, epochs: 8, external-pull: 0.3,
  ///   length-scale: 0.21, k-spring: x)
  /// <<<#draw(solve(25), unit: 1.1)
  /// >>>#samples.compare((3, 25), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> float
  k-spring: 11.0,
  /// A positive, finite multiplier for spring rest lengths, independent of
  /// drawing scale and repulsion. It multiplies each edge's `spring-length`.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, steps: 25, epochs: 8, external-pull: 0.3,
  ///   length-scale: 0.21, spring-length-scale: x)
  /// <<<#draw(solve(2), unit: 1.1)
  /// >>>#samples.compare((0.6, 2), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> float
  spring-length-scale: 1.0,
  /// Initial fraction of full repulsion in `"force"`. Repulsion increases
  /// monotonically without resetting positions. A value of `1` starts the
  /// solver at full strength.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, steps: 4, epochs: 1, repulsion-growth: 1,
  ///   external-pull: 0.3, length-scale: 0.3, initial-repulsion: x)
  /// <<<#draw(solve(1), unit: 1.05)
  /// >>>#let sep(v) = {
  /// >>>  let (a, b) = nodes(v).map(n => n.pos)
  /// >>>  calc.round(calc.sqrt(calc.pow(b.x - a.x, 2) + calc.pow(b.y - a.y, 2)), digits: 1)
  /// >>>}
  /// >>>#let views = (0.01, 1).map(solve)
  /// >>>#samples.compare(views, v => draw(v, unit: 1.05),
  /// >>>  captions: ((0.01, views.at(0)), (1, views.at(1))).map(((x, v)) => [#x (span #sep(v))]))
  /// ```
  /// -> float
  initial-repulsion: 1.0,
  /// Fraction of the iteration budget over which repulsion increases.
  /// All subsequent iterations use full strength.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, steps: 6, epochs: 1, initial-repulsion: 0.01,
  ///   external-pull: 0.3, length-scale: 0.3, repulsion-growth: x)
  /// <<<#draw(solve(1), unit: 1.05)
  /// >>>#let sep(v) = {
  /// >>>  let (a, b) = nodes(v).map(n => n.pos)
  /// >>>  calc.round(calc.sqrt(calc.pow(b.x - a.x, 2) + calc.pow(b.y - a.y, 2)), digits: 1)
  /// >>>}
  /// >>>#let views = (0.05, 1).map(solve)
  /// >>>#samples.compare(views, v => draw(v, unit: 1.05),
  /// >>>  captions: ((0.05, views.at(0)), (1, views.at(1))).map(((x, v)) => [#x (span #sep(v))]))
  /// ```
  /// -> float
  repulsion-growth: 0.7,
  /// Centering strength relative to `beta`. Applies to the force solvers.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, steps: 25, epochs: 8, external-pull: 0.3,
  ///   length-scale: 0.21, g-center: x)
  /// <<<#draw(solve(0.12), unit: 1.1)
  /// >>>#samples.compare((0, 0.12), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> float
  g-center: 0.002,
  /// Number of cooling epochs. For `"force"` and `"stochastic-fire"`, each
  /// epoch has up to `steps` iterations. Flattening and planar relaxation
  /// share this budget. `"anneal"` distributes cooling over `steps` hops. -> int
  epochs: 30,
  /// Energy cost per detected crossing, in natural spring lengths squared.
  /// `"anneal"` and `"stochastic-fire"` use it in their Metropolis tests.
  /// All force solvers use it to choose swaps along constrained lines during
  /// planar relaxation. Crossings exert no continuous force.
  ///
  /// ```illustration
  /// #let g = parse("digraph {
  ///   a -> b; b -> c; c -> d; d -> a; a -> c; b -> d
  /// }").first()
  /// #let solve(x) = layout(g, algorithm: "anneal", steps: 18, seed: 4,
  ///   crossing-penalty: x)
  /// <<<#draw(solve(50), unit: 1.5)
  /// >>>#samples.compare((0, 50), x => draw(solve(x), unit: 1.5, node-label: n => str(n.name)))
  /// ```
  /// -> float
  crossing-penalty: 30.0,
  /// Repulsion between dangling half-edges in the force solvers, relative to
  /// `beta`. Larger values increase the separation of adjacent external legs.
  ///
  /// ```illustration
  /// #let g = parse("digraph {
  ///   i [style=invis]; i -> a; i -> a; a -> b; b -> i
  /// }").first()
  /// #let solve(x) = layout(g, steps: 25, epochs: 8, external-pull: 0.3,
  ///   length-scale: 0.21, gamma-dangling: x)
  /// <<<#draw(solve(10), unit: 1.1)
  /// >>>#samples.compare((0.2, 10), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> float
  gamma-dangling: 5.0,
  /// Repulsion of every dangling endpoint from the current node centroid,
  /// relative to `beta`. The equal-and-opposite reaction is shared over the
  /// nodes, avoiding translational drift. Applies to the force solvers.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, steps: 25, epochs: 8, external-pull: 0.3,
  ///   length-scale: 0.21, gamma-dangling-centroid: x)
  /// <<<#draw(solve(12), unit: 1.1)
  /// >>>#samples.compare((0, 12), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> float
  gamma-dangling-centroid: 0.0,
  /// Outward force on external legs, scaled by `k-spring` and the natural
  /// spring length in the force solvers. A value of zero disables the force.
  ///
  /// - With one momentum direction, legs spread radially at the base force.
  /// - With both directions, the force points left for incoming legs and
  ///   right for outgoing legs. Normalization uses the largest unit-flow
  ///   load on any spring, including dangling springs. A series chain with
  ///   a leg at each end retains its pull regardless of length. Parallel
  ///   routes share the load.
  /// - If several endpoints share an x coordinate but attach at different
  ///   nodes, extra pull helps their line clear the outermost attachment.
  ///   The result can exceed the base force.
  ///
  /// Force and energy use the same fixed topology weights. The nodes share the
  /// reaction to avoid drift, and pins stay fixed.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, length-scale: 0.2, steps: 25, epochs: 8,
  ///   external-pull: x)
  /// <<<#draw(solve(2), unit: 1.1)
  /// >>>#samples.compare((0, 2), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> float
  external-pull: 0.0,
  /// Non-negative exponent for topology-dependent pull. A value of `0`
  /// applies equal force to all endpoints, `1` uses the default balance,
  /// and larger values amplify the correction. The exponent has no effect
  /// on radial pull.
  ///
  /// ```illustration
  /// #let g = samples.branches
  /// #let solve(x) = layout(g, length-scale: 0.2, steps: 25, epochs: 8, external-pull: 2.5,
  ///   external-pull-balance: x)
  /// <<<#draw(solve(2.5), unit: 1.0)
  /// >>>#let span(v) = {
  /// >>>  let xs = nodes(v).map(n => n.pos.x) + edges(v).map(e => e.pos.x)
  /// >>>  calc.round(calc.max(..xs) - calc.min(..xs), digits: 1)
  /// >>>}
  /// >>>#let views = (0, 2.5).map(solve)
  /// >>>#samples.compare(views, v => draw(v, unit: 1.0),
  /// >>>  captions: ((0, views.at(0)), (2.5, views.at(1))).map(((x, v)) => [#x (width #span(v))]))
  /// ```
  /// -> float
  external-pull-balance: 1.0,
  /// Non-negative scale for the extra pull on a shared external x coordinate
  /// with distributed attachments. At `0`, only bottleneck load sharing
  /// applies. The default `1` applies the full correction. Larger values
  /// increase it without affecting terminal groups or radial pull.
  ///
  /// ```illustration
  /// #let g = samples.branches
  /// #let solve(x) = layout(g, length-scale: 0.2, steps: 25, epochs: 8, external-pull: 2.5,
  ///   external-pull-attachment: x)
  /// <<<#draw(solve(6), unit: 1.0)
  /// >>>#let span(v) = {
  /// >>>  let xs = nodes(v).map(n => n.pos.x) + edges(v).map(e => e.pos.x)
  /// >>>  calc.round(calc.max(..xs) - calc.min(..xs), digits: 1)
  /// >>>}
  /// >>>#let views = (0, 6).map(solve)
  /// >>>#samples.compare(views, v => draw(v, unit: 1.0),
  /// >>>  captions: ((0, views.at(0)), (6, views.at(1))).map(((x, v)) => [#x (width #span(v))]))
  /// ```
  /// -> float
  external-pull-attachment: 1.0,
  /// Local edge-edge repulsion, relative to `beta`. Applies to the force
  /// solvers.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, steps: 25, epochs: 8, external-pull: 0.3,
  ///   length-scale: 0.21, gamma-ee: x)
  /// <<<#draw(solve(2), unit: 1.1)
  /// >>>#samples.compare((0.02, 2), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> float
  gamma-ee: 0.1,
  /// Bias that pushes points in directions implied by pin/port constraints.
  /// The force solvers treat this as a force and scale it by natural spring
  /// length.
  ///
  /// ```illustration
  /// #let east = group("east", side: "+")
  /// #let g = build({
  ///   node(<a>, pos: pos(x: 0, y: 0))
  ///   edge(source(<a>), pos: pos(x: east, y: 1))
  ///   edge(source(<a>), pos: pos(x: east, y: -1))
  /// })
  /// #let view = layout(g, directional-force: 8, steps: 25, epochs: 8)
  /// <<<#draw(view, unit: 1.5)
  /// >>>#draw(view, unit: 1.5, edge-stroke: navy + 1pt, draw-after: (_, b) => {
  /// >>>  cetz.draw.line((0, b.bottom), (0, b.top), stroke: (paint: gray, dash: "dotted"))
  /// >>>})
  /// ```
  /// -> float
  directional-force: 5.0,
  /// Paired-edge label target offset as a multiple of the graph spring length.
  /// Label layout runs after the force solvers.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #context {
  ///   let g = style(g, unit: 1.3, edge-label: e => [$p_(#e.eid)$])
  ///   let solve(x) = layout(g, external-pull: 0.3,
  ///     length-scale: 0.21, internal-label-length-scale: x)
  /// <<<  draw(solve(1.7))
  /// >>>  samples.compare((0.4, 1.7), x => draw(solve(x)))
  /// }
  /// ```
  /// -> float
  internal-label-length-scale: 0.6,
  /// Dangling-edge label target offset as a multiple of the graph spring length.
  /// Independent of internal label spacing.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #context {
  ///   let g = style(g, unit: 1.3, edge-label: e => [$p_(#e.eid)$])
  ///   let solve(x) = layout(g, external-pull: 0.3, label-layout: "dangling-tangent",
  ///     length-scale: 0.21, external-label-length-scale: x)
  /// <<<  draw(solve(0.75))
  /// >>>  samples.compare((0.75, 1.7), x => draw(solve(x)))
  /// }
  /// ```
  /// -> float
  external-label-length-scale: 0.6,
  /// Spring strength pulling each label toward its target offset in the
  /// spring-based label layouts.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #context {
  ///   let g = style(g, unit: 1.3, edge-label: e => [$p_(#e.eid)$])
  ///   let solve(x) = layout(g, external-pull: 0.3, label-charge: 3,
  ///     length-scale: 0.21, label-spring: x)
  /// <<<  draw(solve(40))
  /// >>>  samples.compare((3, 40), x => draw(solve(x)))
  /// }
  /// ```
  /// -> float
  label-spring: 23.0,
  /// Repulsion strength between labels and graph points, scaled by spring
  /// length squared. Label layout runs after the force solvers.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #context {
  ///   let g = style(g, unit: 1.3, edge-label: e => [$p_(#e.eid)$])
  ///   let solve(x) = layout(g, external-pull: 0.3, label-spring: 8, label-steps: 40,
  ///     length-scale: 0.21, label-charge: x)
  /// <<<  draw(solve(25))
  /// >>>  samples.compare((0, 25), x => draw(solve(x)))
  /// }
  /// ```
  /// -> float
  label-charge: 3.0,
  /// Maximum number of post-layout label relaxation steps. Set to `0` to
  /// skip label placement—leaving labels at their initial edge midpoints
  /// (so $p_1$ and $p_2$ sit directly on their edges in the unrelaxed panel
  /// below). Applies after the force solvers.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #context {
  ///   let g = style(g, unit: 1.3, edge-label: e => [$p_(#e.eid)$])
  ///   let solve(x) = layout(g, external-pull: 0.3, label-step: 0.15, label-early-tol: 0.001,
  ///     label-max-delta-scale: 0.5,
  ///     length-scale: 0.21, label-steps: x)
  /// <<<  draw(solve(40))
  /// >>>  samples.compare((0, 40), x => draw(solve(x)),
  /// >>>    captions: ("0 steps (unrelaxed)", "40 steps (relaxed)"))
  /// }
  /// ```
  /// -> int
  label-steps: 20,
  /// Target geometry for edge labels.
  /// - `"normal"` offsets labels perpendicular to their edge.
  /// - `"dangling-tangent"` places the labels of dangling half-edges along the
  ///   edge direction, and offsets the others perpendicularly.
  /// - `"fixed-length"` keeps each label at a fixed distance from its edge point
  ///   and only rotates that segment.
  /// - `"fixed-gap"` keeps the measured text box of internal labels at a uniform
  ///   clearance, sliding along the rendered curve to avoid overlaps. Dangling
  ///   labels relax along the outward tangent.
  ///
  /// By default `"impred"` defers internal labels to the annotation search
  /// during drawing. This search clears coil and wave bands in every model.
  /// Enable `impred-labels` to include measured labels in relaxation.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #context {
  ///   let g = style(g, unit: 1.3, edge-label: e => [$p_(#e.eid)$])
  ///   let solve(model) = layout(g, external-pull: 0.3, length-scale: 0.2,
  ///     label-layout: model)
  /// <<<  draw(solve("fixed-gap"))
  /// >>>  samples.compare(("normal", "dangling-tangent", "fixed-length", "fixed-gap"), model => draw(solve(model)), columns: 2)
  /// }
  /// ```
  /// -> string
  label-layout: "normal",
  /// Label relaxation step size. Applies after the force solvers. -> float
  label-step: 0.15,
  /// Label relaxation early stop threshold. Applies after the force solvers. -> float
  label-early-tol: 1e-3,
  /// Label movement clamp as a multiple of spring length. Applies after the
  /// force solvers. -> float
  label-max-delta-scale: 0.5,
  /// Edge-vertex repulsion, relative to `beta`. Applies to the force solvers.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, steps: 25, epochs: 8, external-pull: 0.3,
  ///   length-scale: 0.21, gamma-ev: x)
  /// <<<#draw(solve(1), unit: 1.1)
  /// >>>#samples.compare((0, 1), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> float
  gamma-ev: 0.01,
  /// Softening epsilon used in inverse-square force/energy terms. Applies to the
  /// force solvers.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, steps: 25, epochs: 8, external-pull: 0.3,
  ///   length-scale: 0.21, eps: x)
  /// <<<#draw(solve(0.8), unit: 1.1)
  /// >>>#samples.compare((0.001, 0.8), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> float
  eps: 1e-4,
  /// Available algorithms include `"force"`, `"impred"`, `"anneal"` (alias
  /// `"basin-hopping"`), `"stochastic-fire"`, `"tree"`, `"dot"`, and
  /// `"stable-layered"` (alias `"railroad"`). -> string
  layout-algo: "force",
  /// Movable points for the current layout pass.
  ///
  /// - `"layout"` allows the algorithm to move nodes.
  /// - `"fixed"` leaves all nodes in place and moves only edge control points.
  ///   With `subgraph` only the selected edges can move. Other control points
  ///   keep their current positions.
  ///
  /// ```illustration
  /// #let g = layout(samples.fork, algorithm: "dot", spacing: 1.5)
  /// #let solve(mode) = layout(g, algorithm: "force", steps: 25, epochs: 8,
  ///   layout-nodes: mode)
  /// <<<#draw(solve("fixed"), unit: 1.4)
  /// >>>#samples.compare(("layout", "fixed"), mode => draw(solve(mode), unit: 1.4, node-label: n => str(n.name)))
  /// ```
  /// -> string
  layout-nodes: "layout",
  /// Direction of increasing tree levels and layered ranks.
  ///
  /// - `"down"` places successive ranks below one another.
  /// - `"right"` swaps the axes to run left to right. Measured node and
  ///   label widths then reserve space along the rank axis.
  ///
  /// ```illustration
  /// #let g = samples.fork
  /// #let solve(dir) = layout(g, algorithm: "dot",
  ///   layout-direction: dir)
  /// <<<#draw(solve("right"), unit: 1.7)
  /// >>>#samples.compare(("down", "right"), dir => draw(solve(dir), unit: 1.7, node-label: n => str(n.name)))
  /// ```
  /// -> string
  layout-direction: "down",
  /// Alignment of measured node boxes within a rank along the rank axis.
  ///
  /// - `"center"` aligns their centers.
  /// - `"start"` or `"left"` aligns their leading sides.
  /// - `"end"` or `"right"` aligns their trailing sides.
  ///
  /// ```illustration
  /// #let g = build({
  ///   node(<a>, label: [a]); node(<b>, label: [b])
  ///   node(<c>, label: [wide])
  ///   edge(source(<a>), sink(<b>)); edge(source(<a>), sink(<c>))
  /// })
  /// #context {
  ///   let measured = style(g, unit: 1.6)
  ///   let solve(side) = layout(measured, algorithm: "dot",
  ///     layout-direction: "right", rank-align: side)
  /// <<<  draw(solve("center"))
  /// >>>  samples.compare(("start", "center", "end"), side => draw(solve(side)))
  /// }
  /// ```
  /// -> string
  rank-align: "center",
  /// Ordered node indices used as preferred roots for `"tree"`, `"dot"`, and
  /// `"stable-layered"`. Roots outside the selected node set are ignored.
  /// Remaining components are laid out afterward in graph order.
  ///
  /// ```illustration
  /// #let g = samples.branch-tree
  /// #let solve(i) = layout(g, algorithm: "tree",
  ///   layout-roots: (i,))
  /// <<<#draw(solve(0), unit: 1.65)
  /// >>>#samples.compare((0, 2), i => draw(solve(i), unit: 1.65, node-label: n => str(n.name)))
  /// ```
  /// -> array
  layout-roots: (),
  /// Groups of nodes assigned to the same rank in `"dot"` or `"stable-layered"`.
  /// Each group can be a subgraph of incident nodes, an array of node indices,
  /// or a callback receiving the graph. These Typst constraints preserve the
  /// parsed graph structure.
  ///
  /// For an exact rank, give the node a non-negative integer `layout-rank`
  /// statement. Equal ranks share a layer and larger ranks lie farther
  /// along `layout-direction`.
  ///
  /// ```illustration
  /// #let g = samples.fork
  /// #let solve(groups) = layout(g, algorithm: "stable-layered",
  ///   rank-same: groups)
  /// <<<#draw(solve(((1, 4),)), unit: 1.65)
  /// >>>#samples.compare(((), ((1, 4),)), groups => draw(solve(groups), unit: 1.65, node-label: n => str(n.name)), captions: ("automatic", "b and e together"))
  /// ```
  /// -> array
  rank-same: (),
  /// Relative layout weight for paired edges outside the dot/stable-layered
  /// rank subgraph. Lower values make these edges guide routing without
  /// dominating the rank tree.
  ///
  /// A spanning forest can set the ranks while the other edges still influence routing.
  ///
  /// ```illustration
  /// #let g = parse("digraph {
  ///   a -> b; a -> c; b -> c; c -> d; a -> d; b -> e; e -> d
  /// }").first()
  /// #let tree = forests(g).first()
  /// #let solve(w) = layout(g, algorithm: "dot", subgraph: tree,
  ///   route-edge-weight: w, route-exit-weight: 4,
  ///   route-label-width-scale: 1, route-label-width-cap: 2)
  /// <<<#draw(solve(10), unit: 2, subgraph: tree)
  /// >>>#samples.compare((0.01, 10), w => draw(solve(w), unit: 2, subgraph: tree, node-label: n => str(n.name)))
  /// ```
  /// -> float
  route-edge-weight: 0.15,
  /// Extra horizontal straightening weight for the first or last segment of an
  /// edge with `source-route-exit` or `sink-route-exit` set to a vertical side.
  /// -> float
  route-exit-weight: 4.0,
  /// Multiplier for measured edge-label width when sizing non-rank dummy
  /// routing vertices in dot/stable-layered layout. -> float
  route-label-width-scale: 1.0,
  /// Maximum non-rank dummy label width as a multiple of `tree-dx`. Set to
  /// `0` or a negative value to disable the cap. -> float
  route-label-width-cap: 2.0,
  /// Initial scale of auxiliary depth in `"force"` and `"stochastic-fire"`.
  /// The value must be finite and non-negative. Zero selects a planar start.
  ///
  /// Effective depth is raw depth multiplied by a smoothly decreasing scale.
  /// At zero scale, even points with distinct fixed raw depths interact in
  /// the plane. No depth spring is required.
  ///
  /// ```illustration
  /// #let g = samples.fork
  /// #let solve(x) = layout(g, steps: 10, epochs: 3, seed: 7,
  ///   depth-scale: x)
  /// <<<#draw(solve(2), unit: 1.1)
  /// >>>#samples.compare((0, 2), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> float
  depth-scale: 1.0,
  /// The fraction of the `steps` × `epochs` budget over which `"force"` and
  /// `"stochastic-fire"` reduce the depth scale to zero by smoothstep. Use
  /// a finite value in `0..=1`.
  ///
  /// A value of `0` selects a planar start. At `1`, the final iteration still
  /// runs in the plane. Both use the original cooling schedule.
  ///
  /// ```illustration
  /// #let g = samples.fork
  /// #let solve(x) = layout(g, steps: 10, epochs: 3, seed: 7, depth-scale: 2,
  ///   flattening-end: x)
  /// <<<#draw(solve(1), unit: 1.1)
  /// >>>#samples.compare((0.1, 1), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> float
  flattening-end: 0.5,
  /// Multiplier for the natural spring length in force layouts. It scales
  /// preferred edge lengths and dimensional force and energy terms together,
  /// approximately preserving the ratios between forces.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, steps: 25, epochs: 8, external-pull: 0.3,
  ///   length-scale: x)
  /// <<<#draw(solve(0.32), unit: 1.1)
  /// >>>#samples.compare((0.15, 0.32), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> float
  length-scale: 0.35,
  /// The nominal cooling budget for ImPrEd. Longer strides can reduce
  /// the actual number of solves.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, algorithm: "impred",
  ///   impred-steps: x)
  /// <<<#draw(solve(120), unit: 1.1)
  /// >>>#samples.compare((8, 120), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> auto | int
  impred-steps: auto,
  /// Maximum stride in nominal iterations after the first 20% of fine steps.
  /// The stride must be positive. A value of `1` gives the reference schedule.
  ///
  /// ```illustration
  /// #let g = samples.fork
  /// #let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///   impred-step-scale: x)
  /// <<<#draw(solve(5), unit: 1.1)
  /// >>>#samples.compare((1, 5), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> auto | int
  impred-step-scale: auto,
  /// Rotate the drawing to its external-pull optimum at every refinement
  /// checkpoint, levelling mixed incoming/outgoing legs. Pinned or aligned
  /// coordinates keep their frame.
  ///
  /// ```illustration
  /// #let g = parse("digraph {
  ///   i [style=invis]; i -> a; a -> b; a -> c; b -> c; c -> i
  /// }").first()
  /// #let solve(x) = layout(g, algorithm: "impred", impred-steps: 50,
  ///   impred-level: x)
  /// <<<#draw(solve(true), unit: 1.1)
  /// >>>#samples.compare((false, true), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> auto | bool
  impred-level: auto,
  /// ImPrEd target route spacing.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///   impred-spacing: x)
  /// <<<#draw(solve(3.2), unit: 1.1)
  /// >>>#samples.compare((1.6, 3.2), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> auto | float
  impred-spacing: auto,
  /// ImPrEd point repulsion multiplier.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///   impred-repulsion: x)
  /// <<<#draw(solve(5), unit: 1.1)
  /// >>>#samples.compare((0.5, 5), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> auto | float
  impred-repulsion: auto,
  /// ImPrEd route attraction multiplier.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///   impred-attraction: x)
  /// <<<#draw(solve(6), unit: 1.1)
  /// >>>#samples.compare((0.8, 6), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> auto | float
  impred-attraction: auto,
  /// Correction for multiple parallel edges.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///   impred-parallel-balance: x)
  /// <<<#draw(solve(2), unit: 1.1)
  /// >>>#samples.compare((0, 2), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> auto | float
  impred-parallel-balance: auto,
  /// Topology-normalized external pull.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///   impred-pull: x)
  /// <<<#draw(solve(2), unit: 1.1)
  /// >>>#samples.compare((0, 2), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> auto | float
  impred-pull: auto,
  /// External pull normalization exponent.
  ///
  /// ```illustration
  /// #let g = samples.branches
  /// #let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///   impred-pull-balance: x)
  /// <<<#draw(solve(2), unit: 1.1)
  /// >>>#samples.compare((0, 2), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> auto | float
  impred-pull-balance: auto,
  /// Additional pull on external legs with a shared x coordinate and
  /// distinct attachment nodes. Increasing the correction moves the
  /// shared line farther from the internal nodes.
  ///
  /// ```illustration
  /// #let g = samples.branches
  /// #let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///   impred-pull: 1.5, impred-pull-attachment: x)
  /// <<<#draw(solve(6), unit: 1.1)
  /// >>>#samples.compare((0, 6), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> auto | float
  impred-pull-attachment: auto,
  /// Relative preferred length multiplier for external routes in ImPrEd.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///   impred-external-length: x)
  /// <<<#draw(solve(1.8), unit: 1.1)
  /// >>>#samples.compare((0.6, 1.8), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> auto | float
  impred-external-length: auto,
  /// Maximum intermediate points on each external route, from zero to three.
  ///
  /// ```illustration
  /// #let g = samples.triangle
  /// #let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///   impred-external-length: 2,
  ///   impred-external-max-points: x)
  /// <<<#draw(solve(3), unit: 1.1)
  /// >>>#samples.compare((0, 3), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> auto | int
  impred-external-max-points: auto,
  /// Segment length threshold for subdivision, relative to spacing.
  ///
  /// ```illustration
  /// #let g = samples.triangle
  /// #let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///   impred-external-length: 0.5, impred-pull: 2,
  ///   impred-contract-chord-ratio: 0.4,
  ///   impred-split-length-ratio: x)
  /// <<<#draw(solve(6), unit: 1.1)
  /// >>>#samples.compare((0.75, 6), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> auto | float
  impred-split-length-ratio: auto,
  /// Chord length threshold for route contraction, relative to spacing.
  /// The threshold must be lower than the subdivision threshold.
  ///
  /// ```illustration
  /// #let g = samples.triangle
  /// #let view = layout(g, algorithm: "impred", impred-steps: 120,
  ///   impred-external-length: 0.5, impred-pull: 2,
  ///   impred-split-length-ratio: 0.9, impred-contract-chord-ratio: 0.4)
  /// <<<#draw(view, unit: 1.4)
  /// >>>#draw(view, unit: 1.4)
  /// ```
  /// -> auto | float
  impred-contract-chord-ratio: auto,
  /// ImPrEd node/edge clearance.
  ///
  /// ```illustration
  /// #let g = samples.dense
  /// #let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///   impred-edge-clearance: x)
  /// <<<#draw(solve(3), unit: 1.1)
  /// >>>#samples.compare((0.15, 3), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> auto | float
  impred-edge-clearance: auto,
  /// ImPrEd point-to-segment repulsion multiplier.
  ///
  /// ```illustration
  /// #let g = samples.dense
  /// #let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///   impred-node-edge-strength: x)
  /// <<<#draw(solve(30), unit: 1.1)
  /// >>>#samples.compare((0.1, 30), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> auto | float
  impred-node-edge-strength: auto,
  /// ImPrEd repulsion multiplier between edge points (route samples and
  /// external anchors), relative to vertex repulsion. Larger values widen
  /// bubbles and spread incident edges apart.
  ///
  /// ```illustration
  /// #let g = samples.bubble
  /// #let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///   impred-edge-repulsion: x)
  /// <<<#draw(solve(4), unit: 1.1)
  /// >>>#samples.compare((0.1, 4), x => draw(solve(x), unit: 1.1))
  /// ```
  /// -> auto | float
  impred-edge-repulsion: auto,
  /// Whether to make room for measured internal labels during ImPrEd layout.
  /// If enabled, each label acts as a point tethered beside its carrier, and
  /// the annotation search favors that side. Disabled by default.
  ///
  /// ```illustration
  /// #let g = samples.fork
  /// #context {
  ///   let g = style(g, unit: 1.3, edge-label: e => [$k_1 - k_2$])
  ///   let solve(x) = layout(g, algorithm: "impred", impred-steps: 120,
  ///     impred-labels: x)
  /// <<<  draw(solve(true))
  /// >>>  samples.compare((false, true), x => draw(solve(x)))
  /// }
  /// ```
  /// -> auto | bool
  impred-labels: auto,
  // Normalize the same options without moving geometry.
  _snapshot: false,
) = {
  spring = _checked-group("spring", spring)
  repulsion = _checked-group("repulsion", repulsion)
  constraints = _checked-group("constraints", constraints)
  labels = _checked-group("labels", labels)
  routing = _checked-group("routing", routing)
  solver = _checked-group(
    "solver",
    (
      depth-scale: depth-scale,
      flattening-end: flattening-end,
    )
      + _checked-group("solver", solver),
  )
  if algorithm != auto {
    _check-option-value("solver", "algorithm", algorithm, _option-rules.solver.algorithm)
  }
  if spacing != auto {
    _check-option-value("layout", "spacing", spacing, "positive-finite")
  }
  if external-length != auto {
    _check-option-value("layout", "external-length", external-length, "positive-finite")
  }
  if attraction != auto {
    _check-option-value("layout", "attraction", attraction, "non-negative-finite")
  }
  if spread != auto {
    _check-option-value("layout", "spread", spread, "non-negative-finite")
  }
  if pull != auto {
    _check-option-value("layout", "pull", pull, "non-negative-finite")
  }
  if edge-clearance != auto {
    _check-option-value("layout", "edge-clearance", edge-clearance, "positive-finite")
  }
  if edge-repulsion != auto {
    _check-option-value("layout", "edge-repulsion", edge-repulsion, "non-negative-finite")
  }
  if impred-edge-repulsion != auto {
    _check-option-value(
      "layout",
      "impred-edge-repulsion",
      impred-edge-repulsion,
      "non-negative-finite",
    )
  }
  if label-room != auto {
    _check-option-value("layout", "label-room", label-room, "boolean")
  }
  if iterations != auto {
    _check-option-value("layout", "iterations", iterations, "integer")
  }
  let spacing-scale = if spacing == auto { 1.0 } else { float(spacing) }
  let attraction-scale = if attraction == auto { 1.0 } else { float(attraction) }
  let spread-scale = if spread == auto { 1.0 } else { float(spread) }
  let clearance-scale = if edge-clearance == auto { 1.0 } else { float(edge-clearance) }
  let edge-repulsion-scale = if edge-repulsion == auto { 1.0 } else { float(edge-repulsion) }
  let resolved-external-length = if external-length != auto {
    float(external-length)
  } else {
    float(constraints.at("external-length", default: 1.0))
  }
  let resolved-algo = solver.at(
    "algorithm",
    default: if algorithm != auto { algorithm } else { layout-algo },
  )
  let base-external-pull = constraints.at("external-pull", default: external-pull)
  let resolved-external-pull = if pull == auto {
    base-external-pull
  } else if base-external-pull != 0 {
    base-external-pull * float(pull)
  } else {
    float(pull)
  }
  let base-label-steps = labels.at("steps", default: label-steps)
  let resolved-label-room = if label-room != auto {
    label-room
  } else {
    labels.at("room", default: auto)
  }
  let resolved-label-steps = if resolved-label-room == true {
    if base-label-steps > 0 { base-label-steps } else { 100 }
  } else if resolved-label-room == false {
    0
  } else {
    base-label-steps
  }
  let resolved-steps = if "steps" in solver {
    solver.at("steps")
  } else if iterations != auto {
    iterations
  } else {
    steps
  }
  let pull-balance = constraints.at(
    "external-pull-balance",
    default: external-pull-balance,
  )
  _check-option-value(
    "constraints",
    "external-pull-balance",
    pull-balance,
    "non-negative-finite",
  )
  let pull-attachment = constraints.at(
    "external-pull-attachment",
    default: external-pull-attachment,
  )
  _check-option-value(
    "constraints",
    "external-pull-attachment",
    pull-attachment,
    "non-negative-finite",
  )
  let rank-groups = constraints.at("same-rank", default: rank-same)
  if type(rank-groups) != array {
    panic("layout rank-same/constraints.same-rank must be an array")
  }
  let settings = (
    viewport-w: _str-num(viewport-w),
    viewport-h: _str-num(viewport-h),
    tree-dx: _str-num(tree-dx * spacing-scale),
    tree-dy: _str-num(tree-dy * spacing-scale),
    steps: _str-num(resolved-steps),
    seed: _str-num(solver.at("seed", default: seed)),
    step: _str-num(solver.at("step", default: step)),
    cool: _str-num(solver.at("cooling", default: cool)),
    early-tol: _str-num(solver.at("tolerance", default: early-tol)),
    temp: _str-num(solver.at("temperature", default: temp)),
    delta: _str-num(solver.at("max-movement", default: delta)),
    beta: _str-num(repulsion.at("strength", default: beta) * spread-scale),
    k-spring: _str-num(spring.at("strength", default: k-spring) * attraction-scale),
    spring-length-scale: _str-num(spring.at(
      "rest-length-scale",
      default: spring-length-scale,
    )),
    external-length-scale: _str-num(resolved-external-length),
    initial-repulsion: _str-num(solver.at(
      "initial-repulsion",
      default: initial-repulsion,
    )),
    repulsion-growth: _str-num(solver.at(
      "repulsion-growth",
      default: repulsion-growth,
    )),
    g-center: _str-num(repulsion.at("centering", default: g-center)),
    epochs: _str-num(solver.at("epochs", default: epochs)),
    crossing-penalty: _str-num(solver.at(
      "crossing-penalty",
      default: crossing-penalty,
    )),
    gamma-dangling: _str-num(repulsion.at("dangling", default: gamma-dangling)),
    gamma-dangling-centroid: _str-num(
      repulsion.at("dangling-centroid", default: gamma-dangling-centroid),
    ),
    external-pull: _str-num(resolved-external-pull),
    external-pull-balance: _str-num(pull-balance),
    external-pull-attachment: _str-num(pull-attachment),
    gamma-ee: _str-num(repulsion.at("edge-edge", default: gamma-ee) * edge-repulsion-scale),
    directional-force: _str-num(constraints.at(
      "side-strength",
      default: directional-force,
    )),
    internal-label-length-scale: _str-num(labels.at(
      "internal-distance",
      default: internal-label-length-scale,
    )),
    external-label-length-scale: _str-num(labels.at(
      "external-distance",
      default: external-label-length-scale,
    )),
    label-spring: _str-num(labels.at("spring", default: label-spring)),
    label-charge: _str-num(labels.at("repulsion", default: label-charge)),
    label-steps: _str-num(resolved-label-steps),
    label-layout: labels.at("model", default: label-layout),
    label-step: _str-num(labels.at("step", default: label-step)),
    label-early-tol: _str-num(labels.at("tolerance", default: label-early-tol)),
    label-max-delta-scale: _str-num(
      labels.at("max-movement", default: label-max-delta-scale),
    ),
    gamma-ev: _str-num(repulsion.at("edge-node", default: gamma-ev) * clearance-scale),
    eps: _str-num(repulsion.at("softening", default: eps)),
    subgraph-mode: solver.at("subgraph-mode", default: "fixed-boundary"),
    layout-algo: resolved-algo,
    layout-nodes: constraints.at("node-movement", default: layout-nodes),
    layout-direction: constraints.at("direction", default: layout-direction),
    rank-align: constraints.at("rank-alignment", default: rank-align),
    layout-roots: constraints.at("roots", default: layout-roots),
    rank-same: rank-groups.map(group => subgraph-module.to-label(_rank-subgraph(
      graph,
      group,
    ))),
    route-edge-weight: _str-num(route-edge-weight),
    route-exit-weight: _str-num(route-exit-weight),
    route-label-width-scale: _str-num(route-label-width-scale),
    route-label-width-cap: _str-num(route-label-width-cap),
    depth-scale: _str-num(solver.depth-scale),
    flattening-end: _str-num(solver.flattening-end),
    length-scale: _str-num(spring.at("length", default: length-scale) * spacing-scale),
  )
  if subgraph != none {
    settings.insert("subgraph", subgraph-module.to-label(
      subgraph-module._impl.validate(graph, subgraph),
    ))
  }
  if _snapshot {
    return cbor(_plugin.graph_layout_snapshot(
      graph-module.graph-bytes(graph),
      cbor.encode(settings),
    ))
  }
  if settings.at("layout-algo") == "impred" {
    if subgraph != none {
      panic("ImPrEd currently requires a complete layout graph")
    }
    let eff-impred-steps = if impred-steps != auto {
      impred-steps
    } else if "steps" in solver {
      solver.at("steps")
    } else if iterations != auto {
      iterations
    } else { 500 }
    let eff-impred-step-scale = if impred-step-scale != auto {
      impred-step-scale
    } else { routing.at("step-scale", default: 2) }
    let eff-impred-level = if impred-level != auto {
      impred-level
    } else { routing.at("level", default: true) }
    let eff-impred-spacing = (
      if impred-spacing != auto {
        impred-spacing
      } else if "length" in spring {
        spring.at("length")
      } else { 2.4 }
    ) * spacing-scale
    let eff-impred-repulsion = (
      if impred-repulsion != auto {
        impred-repulsion
      } else if "strength" in repulsion {
        repulsion.at("strength")
      } else { 2.5 }
    ) * spread-scale
    let eff-impred-attraction = (
      if impred-attraction != auto {
        impred-attraction
      } else if "strength" in spring {
        spring.at("strength")
      } else { 2.5 }
    ) * attraction-scale
    let eff-impred-parallel-balance = if impred-parallel-balance != auto {
      impred-parallel-balance
    } else { routing.at("parallel-balance", default: 1.0) }
    let eff-impred-pull = (
      if impred-pull != auto {
        impred-pull
      } else if "external-pull" in constraints {
        constraints.at("external-pull")
      } else { 0.45 }
    ) * (if pull == auto { 1.0 } else { float(pull) })
    let eff-impred-pull-balance = if impred-pull-balance != auto {
      impred-pull-balance
    } else if "external-pull-balance" in constraints {
      constraints.at("external-pull-balance")
    } else { 1.0 }
    let eff-impred-pull-attachment = if impred-pull-attachment != auto {
      impred-pull-attachment
    } else if "external-pull-attachment" in constraints {
      constraints.at("external-pull-attachment")
    } else { 4.0 }
    let eff-impred-external-length = if impred-external-length != auto {
      impred-external-length
    } else { resolved-external-length }
    let eff-impred-external-max-points = if impred-external-max-points != auto {
      impred-external-max-points
    } else { routing.at("external-max-points", default: 2) }
    let eff-impred-split-length-ratio = if impred-split-length-ratio != auto {
      impred-split-length-ratio
    } else { routing.at("split-length-ratio", default: 1.5) }
    let eff-impred-contract-chord-ratio = if impred-contract-chord-ratio != auto {
      impred-contract-chord-ratio
    } else { routing.at("contract-chord-ratio", default: 1.25) }
    let eff-impred-edge-clearance = (
      if impred-edge-clearance != auto {
        impred-edge-clearance
      } else if "edge-clearance" in routing {
        routing.at("edge-clearance")
      } else if "edge-clearance" in repulsion {
        repulsion.at("edge-clearance")
      } else { 0.4 }
    ) * clearance-scale
    let eff-impred-node-edge-strength = (
      if impred-node-edge-strength != auto {
        impred-node-edge-strength
      } else if "edge-node" in repulsion {
        repulsion.at("edge-node")
      } else { 4.0 }
    ) * clearance-scale
    let eff-impred-edge-repulsion = (
      if impred-edge-repulsion != auto {
        impred-edge-repulsion
      } else if "edge-repulsion" in routing {
        routing.at("edge-repulsion")
      } else { 1.0 }
    ) * edge-repulsion-scale
    let eff-impred-labels = if impred-labels != auto {
      impred-labels
    } else if resolved-label-room != auto {
      resolved-label-room
    } else { false }
    let snapshot = _plugin.graph_layout_snapshot(
      graph-module.graph-bytes(graph),
      cbor.encode(settings),
    )
    let seed = _plugin.graph_impred_seed(bytes(json.encode((
      diagram: json(_plugin.graph_impred_diagram(snapshot)),
      scale: eff-impred-spacing,
      external_sides: true,
    ))))
    let options = (
      impred-steps: eff-impred-steps,
      impred-step-scale: eff-impred-step-scale,
      impred-level: eff-impred-level,
      impred-spacing: eff-impred-spacing,
      impred-repulsion: eff-impred-repulsion,
      impred-attraction: eff-impred-attraction,
      impred-parallel-balance: eff-impred-parallel-balance,
      impred-pull: eff-impred-pull,
      impred-pull-balance: eff-impred-pull-balance,
      impred-pull-attachment: eff-impred-pull-attachment,
      impred-external-length: eff-impred-external-length,
      impred-external-max-points: eff-impred-external-max-points,
      impred-split-length-ratio: eff-impred-split-length-ratio,
      impred-contract-chord-ratio: eff-impred-contract-chord-ratio,
      impred-edge-clearance: eff-impred-edge-clearance,
      impred-node-edge-strength: eff-impred-node-edge-strength,
      impred-edge-repulsion: eff-impred-edge-repulsion,
      impred-labels: eff-impred-labels,
    )
    let result = cbor(_plugin.graph_impred_layout(
      snapshot,
      seed,
      cbor.encode(options),
    ))
    let graph = graph-module.with-bytes(graph, bytes(result.graph))
    if result.carriers.len() != graph-module.edges(graph).len() {
      panic("ImPrEd carriers do not match the layout graph")
    }
    // Preserve the physical knots: the half-edge storage anchor is not an
    // interpolation point in the Hobby curve designed for this carrier.
    return graph-module.map(graph, edge: edge => (
      layout-carrier: result.carriers.at(edge.edge),
    ))
  }
  let graph = graph-module.map(graph, edge: _ => (layout-carrier: none))
  let graph-bytes = _plugin.layout_parsed_graph(
    graph-module.graph-bytes(graph),
    cbor.encode(settings),
  )
  graph-module.with-bytes(graph, graph-bytes)
}

/// Applies a sequence of layout passes to the same graph.
///
/// Each pass takes a dictionary of named arguments to `layout` and receives
/// the graph returned by the previous pass. A ranked layout can thus
/// initialize a subsequent force relaxation.
///
/// ```illustration
/// #let g = samples.fork
/// #let ranks = (algorithm: "dot", spacing: 1.6)
/// #let relax = (algorithm: "force", steps: 25, epochs: 8)
/// #let result = layout-sequence(g, (ranks, relax))
/// <<<#draw(result, unit: 1.4)
/// >>>#samples.compare((layout(g, ..ranks), result), v => draw(v, unit: 1.4, node-label: n => str(n.name)), captions: ("ranks", "after relaxation"))
/// ```
/// -> dictionary
#let sequence(
  /// Graph object returned by `graph.build` or `graph.parse`. -> dictionary
  graph,
  /// Array of layout option dictionaries. -> array
  passes,
) = {
  let result = graph
  for pass in passes {
    result = layout(result, ..pass)
  }
  result
}
