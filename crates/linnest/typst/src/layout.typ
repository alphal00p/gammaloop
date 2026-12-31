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

/// Construct reusable semantic layout options or sparsely update existing ones.
///
/// Each option group is a plain dictionary. Supplying `base` preserves every
/// field not mentioned by a patch, including fields inside a patched group.
/// Pass the result to @layout with argument spreading.
///
/// ```example
/// #let g = build({
///   node(<a>)
///   node(<b>)
///   node(<c>)
///   edge(source(<a>), sink(<b>))
///   edge(source(<b>), sink(<c>))
///   edge(source(<c>), sink(<a>))
///   edge(source(<a>))
/// })
/// #let common = options(
///   spring: (strength: 8, length: 0.5),
///   repulsion: (edge-node: 0.05, dangling: 2),
///   solver: (algorithm: "force", steps: 50),
/// )
/// #let spacious = options(
///   base: common,
///   spring: (length: 0.7),
///   repulsion: (dangling-centroid: 3),
/// )
/// #let g = layout(g, ..spacious)
/// #spacious.spring
/// #draw(g)
/// ```
/// -> dictionary
#let options(
  /// Semantic option-group patches. -> arguments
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

/// Place the nodes, edges, and labels of a graph object.
///
/// Layout is its own step: build or parse a graph, call `layout`, then pass the
/// result to `draw`. `layout-algo` selects how the graph is placed:
///
/// ```example
/// #let g = graph.parse(
///   "digraph { a -> b; a -> c; a -> d; b -> e; b -> f; c -> f; d -> g }",
/// ).first()
/// #grid(
///   columns: 3,
///   column-gutter: 1cm,
///   row-gutter: 0.6em,
///   align: center + horizon,
///   ..("force", "impred", "dot").map(raw),
///   draw(layout(g, layout-algo: "force")),
///   draw(layout(g, layout-algo: "impred")),
///   draw(layout(g, layout-algo: "dot"), unit: 2),
/// )
/// ```
///
/// *Algorithms*
/// - `"force"` (default) integrates deterministic spring and repulsion forces.
/// - `"impred"` planarizes the graph, then relaxes it without changing the
///   crossings it found. It needs the complete graph, so it takes no `subgraph`.
/// - `"anneal"` (alias `"basin-hopping"`) hops between relaxed force layouts.
/// - `"stochastic-fire"` integrates the forces with thermal kicks and
///   crossing-escape moves that cool away.
/// - `"tree"` places a traversal tree, level by level.
/// - `"dot"` places ranked layers in the style of Graphviz.
/// - `"stable-layered"` (alias `"railroad"`) places ranked layers that preserve
///   the input order.
///
/// `"force"`, `"anneal"`, and `"stochastic-fire"` are the *force solvers* of the
/// parameter descriptions. They share one spring energy and the same arguments.
/// The latter two also price every crossing at `crossing-penalty`, so they
/// untangle drawings that `"force"` leaves crossed.
///
/// Passes combine. Here `"tree"` places the edges that leave their source to the
/// south, while `layout-nodes: "fixed"` keeps the nodes where `"force"` put them:
///
/// ```example
/// #let g = graph.parse(
///   "digraph { a -> b; a -> b; a:s -> b:s; b:s -> c:s; c:s -> d:s; d:s -> a:s }",
/// ).first()
/// #let relaxed = layout(g)
/// #let south = layout(
///   relaxed,
///   layout-algo: "tree",
///   layout-nodes: "fixed",
///   subgraph: subgraph.compass(g, "s"),
/// )
/// #grid(columns: 2, column-gutter: 2cm, draw(relaxed), draw(south))
/// ```
///
/// A `subgraph` can also be a spanning forest, which `"tree"` then follows:
///
/// ```example
/// #let g = graph.parse(
///   "digraph { a -> b; a -> c; b -> c; b -> d; c -> e; d -> e }",
/// ).first()
/// #let tree = graph.forests(g).first()
/// #draw(layout(g, layout-algo: "tree", subgraph: tree), unit: 2)
/// ```
///
/// *Iteration budget.* `"force"` and `"stochastic-fire"` run `steps` iterations
/// in each of `epochs` epochs, on one cooling schedule. `"anneal"` instead makes
/// `steps` planar hops and spreads the cooling of `epochs` over them.
///
/// *Auxiliary depth.* `"force"` and `"stochastic-fire"` may use a third
/// coordinate to move points past each other before the drawing settles flat:
/// - The effective depth is a scale times the raw depth. The scale falls smoothly
///   from `depth-scale` to zero over the first `flattening-end` fraction of the
///   budget.
/// - The remaining iterations are planar. They continue the same `step` and
///   cooling, and only there can `early-tol` stop the run.
/// - Free raw depths stay bounded, and pinned raw depths keep their value.
/// - Output positions stay 2D, and depth does not change the draw order. Labels
///   are placed once, after the graph pass.
/// -> dictionary
#let layout(
  /// Graph object returned by `graph.build` or `graph.parse`.
  /// -> dictionary
  graph,
  /// Spring options, as one group:
  /// - `strength`: stiffness (`k-spring`).
  /// - `length`: natural length, which sets the size of the drawing
  ///   (`length-scale`).
  /// - `rest-length-scale`: rest-length multiplier (`spring-length-scale`).
  ///
  /// ```example
  /// #let g = graph.parse("digraph { a -> b; b -> c; c -> a; c -> d }").first()
  /// #grid(
  ///   columns: 2,
  ///   column-gutter: 1.5cm,
  ///   align: horizon,
  ///   draw(layout(g, spring: (length: 0.25))),
  ///   draw(layout(g, spring: (length: 0.5))),
  /// )
  /// ```
  ///
  /// The name in parentheses is the flat parameter with the same meaning. In
  /// every group, a field overrides its flat parameter. For `"impred"`, an
  /// explicit `impred-*` parameter overrides the group.
  /// -> none | dictionary
  spring: none,
  /// Repulsion options, as one group:
  /// - `strength`: vertex-vertex repulsion, which scales all others (`beta`).
  /// - `centering`: pull toward the center (`g-center`).
  /// - `edge-node`, `edge-edge`: repulsion of edges from nodes and from other
  ///   edges (`gamma-ev`, `gamma-ee`).
  /// - `edge-clearance`: node-to-edge clearance of `"impred"`
  ///   (`impred-edge-clearance`).
  /// - `dangling`, `dangling-centroid`: repulsion of dangling endpoints, and of
  ///   those endpoints from the node centroid (`gamma-dangling`,
  ///   `gamma-dangling-centroid`).
  /// - `softening`: softening of the inverse-square terms (`eps`).
  /// -> none | dictionary
  repulsion: none,
  /// Constraint options, as one group.
  ///
  /// External legs:
  /// - `external-length`: preferred length multiplier (`external-length`).
  /// - `external-pull`: outward pull (`external-pull`).
  /// - `external-pull-balance`, `external-pull-attachment`: how that pull adapts
  ///   to the topology and to shared coordinates (flat parameters of the same
  ///   names).
  ///
  /// Nodes and ranks:
  /// - `side-strength`: bias toward pin and port directions
  ///   (`directional-force`).
  /// - `node-movement`: `"layout"` or `"fixed"` (`layout-nodes`).
  /// - `direction`: `"down"` or `"right"` (`layout-direction`).
  /// - `rank-alignment`: node alignment inside a rank (`rank-align`).
  /// - `roots`: preferred root node indices (`layout-roots`).
  /// - `same-rank`: groups of nodes that share a rank (`rank-same`).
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
  /// Label-layout options, as one group:
  /// - `room`: reserve room for measured labels (`label-room`).
  /// - `model`: relaxation model (`label-layout`).
  /// - `internal-distance`, `external-distance`: target offsets of paired and
  ///   dangling labels (`internal-label-length-scale`,
  ///   `external-label-length-scale`).
  /// - `spring`, `repulsion`: pull to the target and push from graph points
  ///   (`label-spring`, `label-charge`).
  /// - `steps`, `step`, `tolerance`, `max-movement`: relaxation budget and limits
  ///   (`label-steps`, `label-step`, `label-early-tol`,
  ///   `label-max-delta-scale`).
  /// -> none | dictionary
  labels: none,
  /// Solver options, as one group:
  /// - `algorithm`: layout algorithm (`layout-algo`).
  /// - `steps`, `epochs`, `seed`: iteration budget and random seed (flat
  ///   parameters of the same names).
  /// - `step`, `cooling`, `max-movement`, `tolerance`: movement size, its decay,
  ///   its clamp, and the early stop (`step`, `cool`, `delta`, `early-tol`).
  /// - `temperature`, `crossing-penalty`: thermal kicks and the price of a
  ///   crossing (`temp`, `crossing-penalty`).
  /// - `initial-repulsion`, `repulsion-growth`: repulsion continuation (flat
  ///   parameters of the same names).
  /// - `depth-scale`, `flattening-end`: auxiliary depth (flat parameters of the
  ///   same names).
  /// - `subgraph-mode`: `"fixed-boundary"` or `"isolated"`, explained under
  ///   `subgraph`. It has no flat parameter.
  /// -> none | dictionary
  solver: none,
  /// Route-refinement options of `"impred"`, as one group. Each field sets the
  /// flat parameter named `impred-` plus the field name.
  /// - `parallel-balance`: correction for parallel edges.
  /// - `edge-clearance`, `edge-repulsion`: clearance from nodes, and repulsion
  ///   between edge points.
  /// - `external-max-points`: intermediate points on each external route.
  /// - `split-length-ratio`, `contract-chord-ratio`: when a route gains or loses
  ///   a point.
  /// - `level`: rotate the drawing to level its external legs.
  /// - `step-scale`: largest virtual-iteration stride.
  /// -> none | dictionary
  routing: none,
  /// Short name for `layout-algo`, with the same values. `solver.algorithm`
  /// overrides it, and it overrides `layout-algo`. -> auto | string
  algorithm: auto,
  /// Unified dimensionless edge-spacing multiplier relative to the active
  /// solver's default (`1.0` keeps baseline spacing; `1.3` adds 30% room).
  /// Applies across `"impred"`, `"force"`, `"anneal"`, `"stochastic-fire"`,
  /// `"tree"`, `"dot"`, and `"stable-layered"`. -> auto | float
  spacing: auto,
  /// Unified preferred-length multiplier for external (dangling) half-edges
  /// (`1.0` keeps baseline length; `2.0` doubles external stub length without
  /// increasing core tension). Applies across `"impred"`, `"force"`,
  /// `"anneal"`, and `"stochastic-fire"`. -> auto | float
  external-length: auto,
  /// Unified dimensionless edge-attraction / spring-stiffness multiplier
  /// relative to the active solver's baseline. Applies across `"impred"`,
  /// `"force"`, `"anneal"`, and `"stochastic-fire"`. -> auto | float
  attraction: auto,
  /// Unified dimensionless repulsion / node-spread multiplier relative to the
  /// active solver's baseline. Applies across `"impred"`, `"force"`,
  /// `"anneal"`, and `"stochastic-fire"`. -> auto | float
  spread: auto,
  /// Unified dimensionless outward pull multiplier on external legs relative
  /// to the active solver's baseline. Applies across `"impred"`, `"force"`,
  /// `"anneal"`, and `"stochastic-fire"`. -> auto | float
  pull: auto,
  /// Unified dimensionless node-to-edge clearance / avoidance multiplier
  /// relative to the active solver's baseline. Applies across `"impred"`,
  /// `"force"`, `"anneal"`, and `"stochastic-fire"`. -> auto | float
  edge-clearance: auto,
  /// Unified dimensionless edge-edge repulsion multiplier relative to the
  /// active solver's baseline (`1.0` keeps it). It sets how strongly edges
  /// push one another apart: the bulge of parallel edges (bubbles) and the
  /// angular spread of edges and legs around a vertex, independently of
  /// `spread` (vertex-vertex) and `edge-clearance` (vertex-edge). `0`
  /// disables edge-edge repulsion. Scales `impred-edge-repulsion` on
  /// `"impred"` and `gamma-ee` on `"force"`, `"anneal"`, and
  /// `"stochastic-fire"`. -> auto | float
  edge-repulsion: auto,
  /// Unified toggle to reserve layout room for measured labels (`impred-labels`
  /// on `"impred"`, post-layout label relaxation on the force solvers).
  /// -> auto | bool
  label-room: auto,
  /// Unified iteration budget (`impred-steps` on `"impred"`, `steps` on the
  /// force solvers: steps per epoch of `"force"` and `"stochastic-fire"`, and
  /// the hops of `"anneal"`). -> auto | int
  iterations: auto,
  /// Optional subgraph object to lay out. Its effect depends on the algorithm:
  /// - `"tree"` places the selected edges and draws the others from the resulting
  ///   node positions.
  /// - `"dot"` and `"stable-layered"` take rank constraints from the subgraph. All
  ///   paired edges between included nodes still get dummy routing vertices and
  ///   edge positions.
  /// - The force solvers follow `solver.subgraph-mode`. `"fixed-boundary"` (the
  ///   default) keeps outside points fixed but interacting. `"isolated"` excludes
  ///   them from the solver and from label layout.
  ///
  /// The selection must have compatible topology, and isolated selections cannot
  /// cross grouped coordinates. -> none | dictionary
  subgraph: none,
  /// Width of the layout viewport used to derive the natural spring length.
  /// Applies to the force solvers. -> float
  viewport-w: 10.0,
  /// Height of the layout viewport used to derive the natural spring length.
  /// Applies to the force solvers. -> float
  viewport-h: 10.0,
  /// Horizontal spacing multiplier for traversal-tree and layered placement.
  /// For the force solvers, this scales the initial placement. -> float
  tree-dx: 0.9,
  /// Vertical spacing multiplier for traversal-tree and layered placement.
  /// For the force solvers, this scales the initial placement. -> float
  tree-dy: 1.2,
  /// Iterations per epoch. In `"force"` and `"stochastic-fire"` modes this is
  /// the number of force integration steps per epoch of the single
  /// depth-flattening schedule; in `"anneal"` mode it is the total number of
  /// hops, each relaxing a perturbed layout before a Metropolis test. -> int
  steps: 100,
  /// Seed for deterministic initialization, force-mode jitter, thermal kicks,
  /// and Metropolis tests. Applies to the force solvers. -> int
  seed: 2,
  /// Initial movement scale. `"force"` and `"stochastic-fire"` multiply
  /// computed forces by this value, with no restart when depth reaches zero;
  /// `"anneal"` uses it as the starting size of its thermal kicks in natural
  /// spring-length units. -> float
  step: 0.81,
  /// Cooling factor applied once per epoch. `"force"` shrinks `step`;
  /// `"stochastic-fire"` shrinks `step` and `temp`; `"anneal"` cools `temp`
  /// by `cool^(epochs / steps)` after every hop. -> float
  cool: 0.85,
  /// Early stop threshold of `"force"` and `"stochastic-fire"` for the maximum
  /// movement in one step, as a multiple of the natural spring length, eligible
  /// only after effective depth scale reaches zero and repulsion reaches its
  /// final strength. `"anneal"` stops early by its own energy test. -> float
  early-tol: 1e-6,
  /// Initial temperature of `"anneal"` and `"stochastic-fire"`, in units of
  /// the natural spring length squared, the scale of `crossing-penalty`. It
  /// sets the Metropolis tests and the thermal kicks. -> float
  temp: 0.3,
  /// Maximum movement clamp per point and per force step of the force solvers,
  /// as a multiple of the natural spring length. -> float
  delta: 0.4,
  /// Base repulsion strength for vertex-vertex interactions. Also scales
  /// `gamma-ev`, `gamma-ee`, `gamma-dangling`,
  /// `gamma-dangling-centroid`, and `g-center`. Applies to the force solvers through
  /// the shared spring energy.
  /// -> float
  beta: 50.0,
  /// Spring stiffness for node-to-edge incidence lengths. Applies to the
  /// force solvers. -> float
  k-spring: 11.0,
  /// Rest-length multiplier, independent of drawing scale and repulsive strengths.
  /// Multiplies each edge's `spring-length` value. -> float
  spring-length-scale: 1.0,
  /// Initial fraction of final repulsion for force layout. It grows monotonically
  /// without resetting positions; 1 disables continuation. -> float
  initial-repulsion: 1.0,
  /// Fraction of the iteration budget spent growing repulsion to its final value.
  /// Remaining iterations settle at full repulsion. -> float
  repulsion-growth: 0.7,
  /// Centering strength relative to `beta`. Applies to the force solvers.
  /// -> float
  g-center: 0.002,
  /// Number of epochs. `"force"` and `"stochastic-fire"` run up to `steps`
  /// iterations inside each epoch and share this budget and its cooling
  /// schedule across depth flattening and the remaining planar relaxation;
  /// `"anneal"` spreads the epochs' cooling over its `steps` hops. -> int
  epochs: 30,
  /// Fixed energy penalty per detected edge crossing, in units of the natural
  /// spring length squared. `"anneal"` and `"stochastic-fire"` weigh crossings
  /// by it in their Metropolis tests; every force solver also uses it when
  /// choosing swaps along constrained lines during planar relaxation. It does
  /// not add a continuous crossing force. -> float
  crossing-penalty: 30.0,
  /// Repulsion for dangling half edges, relative to `beta`. Applies to the
  /// force solvers through the shared spring energy. -> float
  gamma-dangling: 5.0,
  /// Repulsion of every dangling endpoint from the current node centroid,
  /// relative to `beta`. The equal-and-opposite reaction is shared over the
  /// nodes, avoiding translational drift. Applies to the force solvers. -> float
  gamma-dangling-centroid: 0.0,
  /// Constant outward pull on external legs, scaled by `k-spring` and the natural
  /// spring length. Zero disables it. Applies to the force solvers.
  /// - Legs with one momentum direction spread radially, at the base force.
  /// - Mixed directions pull left and right. The total pull balances across the
  ///   two sides and is normalized by the largest unit-flow spring load,
  ///   including dangling springs. A series chain with one leg at each end keeps
  ///   its pull regardless of length, and parallel routes share the load.
  /// - Distributed owners sharing an external X coordinate receive extra pull to
  ///   clear their outermost owner, which can exceed the base force.
  ///
  /// These topology weights are fixed and apply identically to force and energy.
  /// The nodes share the reaction, which preserves translation and respects pins.
  /// -> float
  external-pull: 0.0,
  /// Non-negative exponent on topology weights: 0 gives uniform per-endpoint
  /// pull, 1 keeps the default balancing, and values above 1 strengthen it.
  /// One-direction radial pull is unaffected. -> float
  external-pull-balance: 1.0,
  /// Non-negative multiplier on the extra demand from distributed owners
  /// sharing an external X coordinate. Zero uses only bottleneck load sharing;
  /// 1 keeps the default correction, and larger values increase that demand.
  /// Terminal groups and one-direction radial pull are unaffected. -> float
  external-pull-attachment: 1.0,
  /// Local edge-edge repulsion, relative to `beta`. Applies to the force
  /// solvers. -> float
  gamma-ee: 0.1,
  /// Bias that pushes points in directions implied by pin/port constraints.
  /// The force solvers treat this as a force and scale it by natural spring
  /// length. -> float
  directional-force: 5.0,
  /// Paired-edge label target offset as a multiple of the graph spring length.
  /// Label layout runs after the force solvers. -> float
  internal-label-length-scale: 0.6,
  /// Dangling-edge label target offset as a multiple of the graph spring length.
  /// Independent of internal label spacing. -> float
  external-label-length-scale: 0.6,
  /// Spring strength pulling each label toward its target offset in the
  /// spring-based label layouts. -> float
  label-spring: 23.0,
  /// Repulsion strength between labels and graph points, scaled by spring
  /// length squared. Label layout runs after the force solvers. -> float
  label-charge: 3.0,
  /// Maximum number of post-layout label relaxation steps. Set to `0` to
  /// skip label placement. Applies after the force solvers. -> int
  label-steps: 20,
  /// Edge-label relaxation model:
  /// - `"normal"` offsets labels perpendicular to their edge.
  /// - `"dangling-tangent"` places the labels of dangling half-edges along the
  ///   edge direction, and offsets the others perpendicularly.
  /// - `"fixed-length"` keeps each label at a fixed distance from its edge point
  ///   and only rotates that segment.
  /// - `"fixed-gap"` keeps the measured text box of internal labels at a uniform
  ///   clearance, sliding along the rendered curve to avoid overlaps. Dangling
  ///   labels relax along the outward tangent.
  ///
  /// `"impred"` relaxes no labels: in every model, the drawing's annotation
  /// search places its internal labels clear of coil and wave bands. -> string
  label-layout: "normal",
  /// Label relaxation step size. Applies after the force solvers. -> float
  label-step: 0.15,
  /// Label relaxation early stop threshold. Applies after the force solvers. -> float
  label-early-tol: 1e-3,
  /// Label movement clamp as a multiple of spring length. Applies after the
  /// force solvers. -> float
  label-max-delta-scale: 0.5,
  /// Edge-vertex repulsion, relative to `beta`. Applies to the force solvers.
  /// -> float
  gamma-ev: 0.01,
  /// Softening epsilon used in inverse-square force/energy terms. Applies to the
  /// force solvers. -> float
  eps: 1e-4,
  /// Layout algorithm: `"force"`, `"impred"`, `"anneal"` (or `"basin-hopping"`),
  /// `"stochastic-fire"`, `"tree"`, `"dot"`, or `"stable-layered"` (or
  /// `"railroad"`). The list above compares them. -> string
  layout-algo: "force",
  /// Node movement policy. `"layout"` lets the layout algorithm move nodes.
  /// `"fixed"` keeps every node at its current position for this layout pass
  /// and only moves edge control points. With `subgraph`, only edges in the
  /// subgraph are moved; other edge control points stay at their current
  /// positions. -> string
  layout-nodes: "layout",
  /// Direction for traversal-tree and layered rank placement. `"down"` places
  /// increasing ranks downward; `"right"` swaps the layout axes so increasing
  /// ranks go left-to-right and measured node/label widths reserve rank-axis
  /// space. -> string
  layout-direction: "down",
  /// Alignment of real nodes inside a rank along the rank axis. `"center"` keeps
  /// node centers aligned, while `"start"` / `"left"` and `"end"` / `"right"`
  /// align the corresponding measured node-box side. -> string
  rank-align: "center",
  /// Ordered node indices used as preferred roots for `"tree"`, `"dot"`, and
  /// `"stable-layered"`. Roots outside the selected node set are ignored.
  /// Remaining components are laid out afterward in graph order. -> array
  layout-roots: (),
  /// Subgraph objects whose incident nodes should share a dot/stable-layered
  /// rank; node-index arrays and callbacks receiving the graph are also accepted.
  /// These are layout hints supplied by Typst rather than parsed graph
  /// structure.
  ///
  /// These algorithms also honor a node statement `layout-rank` as an exact
  /// non-negative integer rank. Nodes with the same `layout-rank` share a
  /// layer, and larger ranks are placed further along `layout-direction`.
  /// -> array
  rank-same: (),
  /// Relative layout weight for paired edges outside the dot/stable-layered
  /// rank subgraph. Lower values make these edges guide routing without
  /// dominating the rank tree. -> float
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
  /// Initial multiplier of raw auxiliary depth in `"force"` and
  /// `"stochastic-fire"`, finite and >= 0.
  /// Effective z is this smoothly decreasing scale times raw z, not a spring
  /// pulling raw coordinates toward the plane. A value of 0 starts in 2D;
  /// flattening preserves hard raw-depth pins while removing their invisible
  /// separation from the visible 2D force calculation. -> float
  depth-scale: 1.0,
  /// Fraction of the total `steps` × `epochs` iteration budget of `"force"`
  /// and `"stochastic-fire"` over which the depth scale reaches zero by
  /// smoothstep, finite and in 0..=1. Zero starts in 2D; 1 still evaluates the
  /// final iteration on the exact plane. Neither value adds a phase or restarts
  /// the cooling schedule. -> float
  flattening-end: 0.5,
  /// Natural spring-length multiplier. This scales the graph's preferred edge
  /// length and dimensional force/energy terms so changing only this value
  /// mostly zooms the result instead of retuning the force ratios. Applies to the
  /// force solvers. -> float
  length-scale: 0.35,
  /// ImPrEd nominal cooling budget; accelerated integration can use fewer solves. -> auto | int
  impred-steps: auto,
  /// Maximum virtual-iteration stride after the first 20% of fine steps.
  /// Must be positive; 1 retains the reference integration schedule. -> auto | int
  impred-step-scale: auto,
  /// Rotate the drawing to its external-pull optimum at every refinement
  /// checkpoint, levelling mixed incoming/outgoing legs. Pinned or aligned
  /// coordinates keep their frame. -> auto | bool
  impred-level: auto,
  /// ImPrEd target route spacing. -> auto | float
  impred-spacing: auto,
  /// ImPrEd point repulsion multiplier. -> auto | float
  impred-repulsion: auto,
  /// ImPrEd route attraction multiplier. -> auto | float
  impred-attraction: auto,
  /// Correction for multiple parallel edges. -> auto | float
  impred-parallel-balance: auto,
  /// Topology-normalized external pull. -> auto | float
  impred-pull: auto,
  /// External pull normalization exponent. -> auto | float
  impred-pull-balance: auto,
  /// Pull transmitted to constrained external attachments. -> auto | float
  impred-pull-attachment: auto,
  /// Relative preferred length multiplier for external routes in ImPrEd. -> auto | float
  impred-external-length: auto,
  /// Maximum intermediate points on each external route, from zero to three. -> auto | int
  impred-external-max-points: auto,
  /// Segment length threshold for subdivision, relative to spacing. -> auto | float
  impred-split-length-ratio: auto,
  /// Chord length threshold for route contraction, relative to spacing. -> auto | float
  impred-contract-chord-ratio: auto,
  /// ImPrEd node/edge clearance. -> auto | float
  impred-edge-clearance: auto,
  /// ImPrEd point-to-segment repulsion multiplier. -> auto | float
  impred-node-edge-strength: auto,
  /// ImPrEd repulsion multiplier between edge points (route samples and
  /// external anchors), relative to vertex repulsion. Larger values widen
  /// bubbles and spread incident edges apart. -> auto | float
  impred-edge-repulsion: auto,
  /// Opt-in label-aware layout: lay out each measured internal label as a
  /// point tethered beside its carrier, so the drawing makes room for it; the
  /// annotation search then prefers that side. Off by default. -> auto | bool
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

/// Apply multiple layout passes in order.
///
/// Each pass is a dictionary of named arguments accepted by `layout`, excluding
/// the graph itself.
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
