//! Docstrings of Python members whose stub signatures are written by hand.
//!
//! PyO3 sees these members as `**kwargs` callables, so their typed stub signatures come
//! from `gen_methods_from_python!` declarations that carry no docstring. Each macro expands
//! to the member's NumPy docstring. The runtime member uses it through `#[doc = ...]`, each
//! constructor's class appends it to its own docstring because PyO3 does not expose
//! `__new__` documentation to `help()`, and `document_manual_stubs` copies the same text
//! into the stub inventory, so `help()` and the generated stubs cannot drift.

#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::StubInfo;
#[cfg(feature = "python-stubs")]
use std::any::TypeId;

/// Copy `doc` into every module's hand-written stub of `method` on the class `class`.
///
/// # Panics
///
/// Panics if no module declares the class, the class lacks the method, or a declaration
/// already carries a docstring: each documented member has a hand-written stub that leaves
/// its docstring to the shared macro.
#[cfg(feature = "python-stubs")]
pub(crate) fn document_method(info: &mut StubInfo, class: TypeId, method: &str, doc: &'static str) {
    let mut documented = false;
    for module in info.modules.values_mut() {
        let Some(definition) = module.class.get_mut(&class) else {
            continue;
        };
        let name = definition.name;
        let overloads = definition
            .methods
            .get_mut(method)
            .unwrap_or_else(|| panic!("{name} must declare a hand-written `{method}` stub"));
        for overload in overloads {
            assert!(
                overload.doc.is_empty(),
                "the hand-written `{name}.{method}` stub must leave its docstring to the shared macro"
            );
            overload.doc = doc;
        }
        documented = true;
    }
    assert!(
        documented,
        "no stub module declares the class of `{method}`"
    );
}

macro_rules! node_drawing_new_doc {
    () => {
        r#"Create detached node drawing metadata; omitted fields stay unset (`INHERIT`).

The native SVG renderer used by `render()` reads only `label`, `placement`, `style`
and `label_style`; rendering raises `ValueError` when another field is set.

Parameters
----------
label : str, TextLabel, MathSymbol, Typst content, None or INHERIT, optional
    Visible label content for this node: text, a `TextLabel`, a `MathSymbol` or
    Typst module content. It takes precedence over the configured `node_label`;
    `None` draws the node without a label.
placement : Placement, dict, Typst value, None or INHERIT, optional
    Layout placement of the node. `Placement.Start` seeds the layout from the node's
    current position. A dictionary may set `x` and `y` (numbers, grouped-coordinate
    dictionaries or module values), `ref` (a node index) with `dx` and `dy` offsets,
    and the modes `mode`, `x-mode` and `y-mode`: `Placement.Pin` makes coordinates
    layout constraints and `Placement.Start` only seeds them. A bare `Placement.Pin`
    is rejected because it constrains no coordinate; module values pass through
    unchanged.
shift : tuple[float, float], list, dict, Typst value, None or INHERIT, optional
    Offset added to the node's laid-out position, in graph-layout units, as an
    `(x, y)` pair, a dictionary with `x` and `y` keys or a module value.
rank : int, Typst value, None or INHERIT, optional
    Exact non-negative layer for the `LayoutAlgorithm.Dot` and
    `LayoutAlgorithm.StableLayered` layouts. Nodes with equal ranks share a layer,
    and larger ranks are placed further along the layout direction.
minimum_size : float, Typst value, None or INHERIT, optional
    Non-negative lower bound, in graph-layout units, on the measured width and
    height that layered layouts reserve for this node.
maximum_size : float, Typst value, None or INHERIT, optional
    Non-negative upper bound, in graph-layout units, on the measured width and
    height that layered layouts reserve for this node. It must not be smaller than
    `minimum_size`.
style : dict, Typst value or function, None or INHERIT, optional
    Node style dictionary, module value or module function, layered over the
    configured `node_style`.
label_style : dict, Typst value or function, None or INHERIT, optional
    Node-label style dictionary, module value or module function, merged over the
    configured `node_label_style` and forwarded to `cetz.draw.content`.
extensions : dict[str, native Typst value], optional
    Template-specific drawing values copied into the node's Typst data beside the
    built-in fields. Keys must not name a built-in field (in its Python or Typst
    spelling), `statements` or `extensions`.

Raises
------
ValueError
    If a keyword is not a drawing field or an extension key is invalid or reserved.
TypeError
    If a value is not accepted by its field."#
    };
}

macro_rules! edge_drawing_new_doc {
    () => {
        r#"Create detached edge drawing metadata; omitted fields stay unset (`INHERIT`).

The native SVG renderer used by `render()` reads only `label`, `placement`, `style`
and `label_style`; rendering raises `ValueError` when another field is set.

Parameters
----------
label : str, TextLabel, MathSymbol, Typst content, None or INHERIT, optional
    Visible label content for this edge: text, a `TextLabel`, a `MathSymbol` or
    Typst module content. It takes precedence over the configured `edge_label`.
placement : Placement, dict, Typst value, None or INHERIT, optional
    Layout placement of the edge's control point. `Placement.Start` seeds the layout
    from the current point. A dictionary may set `x` and `y` (numbers,
    grouped-coordinate dictionaries or module values), `ref` (a node index) with
    `dx` and `dy` offsets, and the modes `mode`, `x-mode` and `y-mode`:
    `Placement.Pin` makes coordinates layout constraints and `Placement.Start` only
    seeds them. A bare `Placement.Pin` is rejected because it constrains no
    coordinate; module values pass through unchanged.
label_position : tuple[float, float], list, dict, Typst value, None or INHERIT, optional
    Explicit edge-label position in graph-layout coordinates, as an `(x, y)` pair, a
    dictionary with `x` and `y` keys or a module value.
label_offset : float, Typst value, None or INHERIT, optional
    Signed distance, in graph-layout units, by which the placed label moves away
    from the edge layout point along their joining direction, or along the edge's
    left normal when they coincide.
label_angle : Angle, float, Typst value, None or INHERIT, optional
    Edge-label angle, an `Angle` or a number of radians, stored as the edge's
    `label-angle` statement.
bend : Angle, float, Typst value, None or INHERIT, optional
    Bend of the edge path at its layout point, an `Angle` or a number of radians. An
    explicit bend replaces the layout-derived one; it shapes dangling edges, while
    paired edges follow their endpoint nodes and layout point.
routing : Routing, None or INHERIT, optional
    Route construction written to the edge style's `route` key:
    `Routing.EdgePosition`, `Routing.Direct` (anchored cubic halves without the
    edge-position Hobby route), `Routing.HobbyThrough` (one Hobby spline through
    both anchors, their guides and the edge point) or `Routing.StraightThrough`
    (straight segments through the edge point).
minimum_length : int, Typst value, None or INHERIT, optional
    Minimum rank span of the edge, a non-negative integer, for the
    `LayoutAlgorithm.Dot` and `LayoutAlgorithm.StableLayered` layouts.
same_rank : bool, Typst value, None or INHERIT, optional
    Whether the `LayoutAlgorithm.Dot` and `LayoutAlgorithm.StableLayered` layouts
    place the source and sink nodes of this paired edge on the same rank.
style : dict, list[dict], Typst value or function, None or INHERIT, optional
    Logical-edge style: a style dictionary, a list of style-layer dictionaries or a
    module function, patching the configured style of both halves. `None` hides the
    painted edge without changing the topology.
label_style : dict, Typst value or function, None or INHERIT, optional
    Edge-label style dictionary, module value or module function, merged over the
    configured `edge_label_style` and forwarded to `cetz.draw.content`.
decoration : Pattern, dict, list[dict], Typst function, None or INHERIT, optional
    Decoration of the base style layer: a `Pattern` sets its `pattern`, a style
    dictionary patches it, and a list creates one patched layer per entry; `None`
    removes the pattern.
extensions : dict[str, native Typst value], optional
    Template-specific drawing values copied into the edge's Typst data beside the
    built-in fields. Keys must not name a built-in field (in its Python or Typst
    spelling), `shift`, `statements` or `extensions`.

Raises
------
ValueError
    If a keyword is not a drawing field or an extension key is invalid or reserved.
TypeError
    If a value is not accepted by its field."#
    };
}

macro_rules! half_edge_drawing_new_doc {
    () => {
        r#"Create detached half-edge drawing metadata; unset fields stay `INHERIT`.

The native SVG renderer used by `render()` draws no half-edge metadata; rendering
raises `ValueError` when a field or extension is set.

Parameters
----------
label : str, TextLabel, MathSymbol, Typst content, None or INHERIT, optional
    Label content drawn beside this endpoint near its node: text, a `TextLabel`, a
    `MathSymbol` or Typst module content.
statement : str, Typst value, None or INHERIT, optional
    Flat DOT endpoint statement, used for example to match dangling half-edges when
    graphs are joined; a string or module value.
port_label : str, Typst value, None or INHERIT, optional
    DOT port name of this endpoint (the non-numeric port in `node:port`), a string
    or module value.
compass : Compass, None or INHERIT, optional
    DOT compass point at which this endpoint attaches to its node, a `Compass`
    value.
route_points : sequence of points, Typst value, None or INHERIT, optional
    Interior route points ordered from the node toward the edge layout point, as a
    sequence of `(x, y)` pairs or dictionaries with `x` and `y` keys, or a module
    value. The drawn route follows them with a Hobby spline; they are not graph
    vertices.
anchor : Anchor, AUTO, None or INHERIT, optional
    Named node-box anchor from which this endpoint is routed, an `Anchor`; `AUTO`
    keeps the automatic attachment.
routing : Routing, None or INHERIT, optional
    Route construction written to the `route` key of this endpoint's half style:
    `Routing.EdgePosition`, `Routing.Direct`, `Routing.HobbyThrough` or
    `Routing.StraightThrough`.
style : dict, list[dict], Typst value or function, None or INHERIT, optional
    Style of this endpoint's half of the edge: a style dictionary, a list of
    style-layer dictionaries or a module function, applied over the edge-wide and
    configured endpoint styles.
extensions : dict[str, native Typst value], optional
    Template-specific drawing values copied into the half-edge's Typst data beside
    the built-in fields. Keys must not name a built-in field (in its Python or Typst
    spelling) or `extensions`; unlike node and edge drawings, `statements` is
    allowed.

Raises
------
ValueError
    If a keyword is not a drawing field or an extension key is invalid or reserved.
TypeError
    If a value is not accepted by its field."#
    };
}

macro_rules! stroke_new_doc {
    () => {
        r#"Create a typed Typst stroke from the given fields; omitted fields stay unset.

The native SVG renderer reads only `paint` (a `Color`), `thickness` (a number or an
absolute length, taken in points) and a `dash` of `DashPattern.Solid`,
`DashPattern.Dotted` or `DashPattern.Dashed`; rendering raises `ValueError` for a
stroke that sets anything else.

Parameters
----------
paint : Color, Typst value, None or INHERIT, optional
    Color of the line; `None` writes Typst `none`. `INHERIT` (the default) leaves it
    unset.
thickness : float, Length, Ratio, RelativeLength, None or INHERIT, optional
    Line width, or a Typst module value. A number or absolute length must not be
    negative. `INHERIT` (the default) leaves it unset.
cap : StrokeCap, Typst value, None or INHERIT, optional
    Shape drawn at the ends of open lines. `INHERIT` (the default) leaves it unset.
join : StrokeJoin, Typst value, None or INHERIT, optional
    Shape drawn where line segments meet. `INHERIT` (the default) leaves it unset.
dash : Dash, Typst value, None or INHERIT, optional
    Dash pattern of the line. `INHERIT` (the default) leaves it unset.
miter_limit : float, Typst value or INHERIT, optional
    Non-negative limit, written to Typst's `miter-limit`, above which a sharp
    `miter` join is drawn beveled instead; larger values keep sharper corners
    mitered. `INHERIT` (the default) leaves it unset.

Raises
------
TypeError
    If a keyword is not a stroke field or a value has the wrong type, including a
    negative `miter_limit`.
ValueError
    If `thickness` is negative."#
    };
}

macro_rules! insets_new_doc {
    () => {
        r#"Create typed CeTZ/Typst insets, such as a `DrawOptions` `padding` value.

Parameters
----------
all : float, Length, Ratio, RelativeLength, Typst value or INHERIT, optional
    Inset applied to every side. It cannot be combined with any other field.
    `INHERIT` (the default) leaves it unset.
x : float, Length, Ratio, RelativeLength, Typst value or INHERIT, optional
    Inset applied to the left and right sides. `INHERIT` (the default) leaves it
    unset.
y : float, Length, Ratio, RelativeLength, Typst value or INHERIT, optional
    Inset applied to the top and bottom sides. `INHERIT` (the default) leaves it
    unset.
left : float, Length, Ratio, RelativeLength, Typst value or INHERIT, optional
    Inset of the left side. `INHERIT` (the default) leaves it unset.
right : float, Length, Ratio, RelativeLength, Typst value or INHERIT, optional
    Inset of the right side. `INHERIT` (the default) leaves it unset.
top : float, Length, Ratio, RelativeLength, Typst value or INHERIT, optional
    Inset of the top side. `INHERIT` (the default) leaves it unset.
bottom : float, Length, Ratio, RelativeLength, Typst value or INHERIT, optional
    Inset of the bottom side. `INHERIT` (the default) leaves it unset.

Raises
------
ValueError
    If no field is given, or `all` is combined with another field.
TypeError
    If a keyword is not an inset field or a value has the wrong type."#
    };
}

macro_rules! mark_new_doc {
    () => {
        r#"Create a typed CeTZ mark configuration from the given options.

Parameters
----------
start : MarkSymbol, native Typst value, None or INHERIT, optional
    Mark drawn at the start of the path; `None` writes Typst `none`. `INHERIT` (the
    default) leaves it unset.
end : MarkSymbol, native Typst value, None or INHERIT, optional
    Mark drawn at the end of the path; `None` writes Typst `none`. `INHERIT` (the
    default) leaves it unset.
fill : Color, Typst value, None or INHERIT, optional
    Fill color of the mark; `None` writes Typst `none`. `INHERIT` (the default)
    leaves it unset.
stroke : Stroke, Color, float, Length, Typst value, None or INHERIT, optional
    Outline stroke of the mark; `None` writes Typst `none`. `INHERIT` (the default)
    leaves it unset.
scale : float, Typst value or INHERIT, optional
    Non-negative size factor of the mark. `INHERIT` (the default) leaves it unset.
anchor : Anchor, Typst value or INHERIT, optional
    Point of the mark placed at its position on the path. `INHERIT` (the default)
    leaves it unset.
shorten_to : float, Length, Ratio, RelativeLength, None, AUTO or INHERIT, optional
    Index, or a Typst module value, of the last mark that shortens the path, written
    to `shorten-to`. It applies to marks drawn at the path ends (`MarkPosition.End`,
    the default `mark-position`): Linnest shortens the path for those whose index is
    at most this value, `AUTO` lets every end mark shorten it and `None` disables
    shortening. Centered marks (`MarkPosition.Center`, or
    `MarkPosition.CenterIfDangling` on a dangling edge) and numeric mark positions
    never shorten the path. `INHERIT` (the default) leaves it unset.

Raises
------
ValueError
    If no option is given.
TypeError
    If a keyword is not a mark option or a value has the wrong type, including a
    negative `scale`."#
    };
}

macro_rules! text_label_new_doc {
    () => {
        r#"Create literal text content with optional Typst text styling.

Parameters
----------
text : str
    Literal text to show; it is not parsed as Typst markup.
fill : Color, Typst value or INHERIT, optional
    Text color. `INHERIT` (the default) leaves it unset.
size : float, Length, Ratio, RelativeLength, Typst value or INHERIT, optional
    Font size. `INHERIT` (the default) leaves it unset.
weight : native Typst value or INHERIT, optional
    Font weight, such as an integer from 100 to 900 or a Typst weight name like
    `"bold"`; it is passed to Typst unchanged. `INHERIT` (the default) leaves it
    unset.
style : TextStyle, Typst value or INHERIT, optional
    Font slant: normal, italic or oblique. `INHERIT` (the default) leaves it unset.

Raises
------
TypeError
    If a keyword is not a text option or a value has the wrong type."#
    };
}

macro_rules! graph_style_options_new_doc {
    () => {
        r#"Create graph style options for `linnest.graph.style`.

Linnest applies these options before layout measurement.

The native SVG renderer reads `node_label`, `node_label_style`, `node_style`,
`edge_label` and `edge_label_style`; rendering raises `ValueError` when `scope` or
`unit` is set or a value refers to a Typst module.

Parameters
----------
scope : dict, Typst value or INHERIT, optional
    Extra values visible to Typst label and style callbacks. `INHERIT` (the default)
    leaves it unset.
unit : float, Length, Ratio, RelativeLength, Typst value or INHERIT, optional
    Length of one graph-layout unit; numbers are interpreted as `em`. `INHERIT` (the
    default) leaves it unset.
node_label : str, TextLabel, MathSymbol, Typst ref, None, AUTO or INHERIT, optional
    Node label content or a module function computing it; `None` draws no node
    labels. In Typst output `AUTO` uses the `label` entry of a node's dictionary
    data, falling back to the node name (an unnamed node gets no label). For a
    generic graph the native SVG renderer used by `render()` ignores names and data
    and labels each node `n_i` with its index `i` for `AUTO`. `INHERIT` (the
    default) leaves it unset.
node_label_style : dict, Typst value, Typst function or INHERIT, optional
    CeTZ content style of node labels; its padding contributes to the measured node
    size. `INHERIT` (the default) leaves it unset.
node_style : dict, Typst value, Typst function, None or INHERIT, optional
    CeTZ node shape style; explicit numeric radii contribute to the measured node
    size. `INHERIT` (the default) leaves it unset.
edge_label : str, TextLabel, MathSymbol, Typst ref, None or INHERIT, optional
    Edge label content or a module function computing it; `None` leaves edge labels
    unstyled and unmeasured. `INHERIT` (the default) leaves it unset.
edge_label_style : dict, Typst value, Typst function or INHERIT, optional
    CeTZ content style of edge labels; its padding contributes to the measured
    edge-label size. `INHERIT` (the default) leaves it unset.

Raises
------
TypeError
    If a keyword is not a style option or a value has the wrong type."#
    };
}

macro_rules! drawing_selectors_new_doc {
    () => {
        r#"Create per-render callbacks that patch element drawing metadata.

A returned patch fills only the fields that are unset (`INHERIT`) on the element;
fields already set on the element win. A selector that returns another type raises
`TypeError`, and one that changes the graph topology raises `ReferenceError` during
rendering.

Parameters
----------
node : Callable[[Node], NodeDrawing | None], None or INHERIT, optional
    Callable receiving a live `Node` view and returning a `NodeDrawing` patch or
    `None`, called once per node during each render. `None` disables it; `INHERIT`
    (the default) leaves it unset.
edge : Callable[[Edge], EdgeDrawing | None], None or INHERIT, optional
    Callable receiving a live `Edge` view and returning an `EdgeDrawing` patch or
    `None`, called once per edge during each render. `None` disables it; `INHERIT`
    (the default) leaves it unset.
source : Callable[[HalfEdge], HalfEdgeDrawing | None], None or INHERIT, optional
    Callable receiving a live `HalfEdge` view and returning a `HalfEdgeDrawing`
    patch or `None`, called once per source half-edge during each render. `None`
    disables it; `INHERIT` (the default) leaves it unset.
sink : Callable[[HalfEdge], HalfEdgeDrawing | None], None or INHERIT, optional
    Callable receiving a live `HalfEdge` view and returning a `HalfEdgeDrawing`
    patch or `None`, called once per sink half-edge during each render. `None`
    disables it; `INHERIT` (the default) leaves it unset.

Raises
------
TypeError
    If a keyword is not a selector name or a value is not callable, `None` or
    `INHERIT`."#
    };
}

macro_rules! layout_settings_new_doc {
    () => {
        r#"Create one Linnest layout pass; omitted options use the renderer defaults.

A later pass continues from the previous pass's geometry, but its options start from
the renderer defaults again. Options beginning with `impred_` apply to the
`LayoutAlgorithm.Impred` algorithm, which the native SVG renderer uses when
`algorithm` is unset.

Parameters
----------
impred_spacing : float, Typst value or INHERIT, optional
    ImPrEd target route spacing; finite and positive (default 2.4). `INHERIT` (the
    default) leaves it unset.
impred_repulsion : float, Typst value or INHERIT, optional
    ImPrEd point repulsion multiplier; finite and non-negative (default 2.5).
    `INHERIT` (the default) leaves it unset.
impred_attraction : float, Typst value or INHERIT, optional
    ImPrEd route attraction multiplier; finite and non-negative (default 2.5).
    `INHERIT` (the default) leaves it unset.
impred_parallel_balance : float, Typst value or INHERIT, optional
    ImPrEd correction for multiple parallel edges; finite and non-negative (default
    1). `INHERIT` (the default) leaves it unset.
impred_pull : float, Typst value or INHERIT, optional
    ImPrEd topology-normalized external pull; finite and non-negative (default
    0.45). `INHERIT` (the default) leaves it unset.
impred_pull_balance : float, Typst value or INHERIT, optional
    ImPrEd external-pull normalization exponent; finite and non-negative (default
    1). `INHERIT` (the default) leaves it unset.
impred_pull_attachment : float, Typst value or INHERIT, optional
    ImPrEd pull transmitted to constrained external attachments; finite and
    non-negative (default 4). `INHERIT` (the default) leaves it unset.
impred_external_length : float, Typst value or INHERIT, optional
    ImPrEd preferred-length multiplier for external routes; finite and positive
    (default 1). `INHERIT` (the default) leaves it unset.
impred_external_max_points : int, Typst value or INHERIT, optional
    Maximum number of intermediate points on each ImPrEd external route, from 0 to 3
    (default 2). `INHERIT` (the default) leaves it unset.
impred_split_length_ratio : float, Typst value or INHERIT, optional
    ImPrEd segment length, relative to spacing, above which a route segment is
    subdivided (default 1.5). `INHERIT` (the default) leaves it unset.
impred_contract_chord_ratio : float, Typst value or INHERIT, optional
    ImPrEd chord length, relative to spacing, below which route points are
    contracted; it must be positive and below `impred_split_length_ratio` (default
    1.25). `INHERIT` (the default) leaves it unset.
impred_edge_clearance : float, Typst value or INHERIT, optional
    ImPrEd node-to-edge clearance; finite and positive (default 0.4). `INHERIT` (the
    default) leaves it unset.
impred_node_edge_strength : float, Typst value or INHERIT, optional
    ImPrEd point-to-segment repulsion multiplier; finite and non-negative (default
    4). `INHERIT` (the default) leaves it unset.
impred_edge_repulsion : float, Typst value or INHERIT, optional
    ImPrEd repulsion between edge points (route samples and external anchors),
    relative to vertex repulsion; larger values widen bubbles and spread incident
    edges (default 1). `INHERIT` (the default) leaves it unset.
impred_steps : int, Typst value or INHERIT, optional
    ImPrEd nominal cooling budget (default 500); accelerated integration can use
    fewer solves. `INHERIT` (the default) leaves it unset.
impred_step_scale : int, Typst value or INHERIT, optional
    Positive maximum ImPrEd integration stride after the first 20% of fine steps
    (default 2); 1 keeps the reference schedule. `INHERIT` (the default) leaves it
    unset.
impred_level : bool, Typst value or INHERIT, optional
    Whether ImPrEd rotates the drawing to its external-pull optimum at every
    refinement checkpoint, levelling mixed incoming and outgoing legs (default
    `True`). `INHERIT` (the default) leaves it unset.
impred_labels : bool, Typst value or INHERIT, optional
    Whether ImPrEd reserves room for measured internal labels by laying each out as
    a point tethered beside its carrier (default `False`). `INHERIT` (the default)
    leaves it unset.
subgraph : list of bool, Typst value, Typst function, None or INHERIT, optional
    Half-edge selection restricting the pass, one boolean per half-edge, or `None`.
    The native SVG renderer rejects this option with `ValueError`. `INHERIT` (the
    default) leaves it unset.
viewport_width : float, Typst value or INHERIT, optional
    Non-negative width of the layout viewport, used by the force solvers to derive
    the natural spring length. `INHERIT` (the default) leaves it unset.
viewport_height : float, Typst value or INHERIT, optional
    Non-negative height of the layout viewport, used by the force solvers to derive
    the natural spring length. `INHERIT` (the default) leaves it unset.
tree_dx : float, Typst value or INHERIT, optional
    Positive horizontal spacing multiplier for tree and layered placement; the force
    solvers scale their initial placement by it. `INHERIT` (the default) leaves it
    unset.
tree_dy : float, Typst value or INHERIT, optional
    Positive vertical spacing multiplier for tree and layered placement; the force
    solvers scale their initial placement by it. `INHERIT` (the default) leaves it
    unset.
steps : int, Typst value or INHERIT, optional
    Force integration steps per epoch for `Force` and `StochasticFire`, or the total
    number of hops for `Anneal`. With the `Impred` algorithm, the native renderer
    treats it as `impred_steps`. `INHERIT` (the default) leaves it unset.
seed : int, Typst value or INHERIT, optional
    Non-negative seed for initialization, jitter, thermal kicks and Metropolis tests
    of the force solvers. `INHERIT` (the default) leaves it unset.
step : float, Typst value or INHERIT, optional
    Initial movement scale: a force multiplier for `Force` and `StochasticFire`, and
    the starting thermal-kick size of `Anneal`. `INHERIT` (the default) leaves it
    unset.
cool : float, Typst value or INHERIT, optional
    Cooling factor applied once per epoch to `step` (and to `temperature` for
    `StochasticFire` and `Anneal`). `INHERIT` (the default) leaves it unset.
early_tolerance : float, Typst value or INHERIT, optional
    Non-negative early-stop threshold of `Force` and `StochasticFire` for the
    largest movement in one step, as a multiple of the natural spring length.
    `INHERIT` (the default) leaves it unset.
temperature : float, Typst value or INHERIT, optional
    Non-negative initial temperature of `Anneal` and `StochasticFire`, in units of
    the natural spring length squared. `INHERIT` (the default) leaves it unset.
delta : float, Typst value or INHERIT, optional
    Non-negative per-step movement clamp of the force solvers, as a multiple of the
    natural spring length. `INHERIT` (the default) leaves it unset.
beta : float, Typst value or INHERIT, optional
    Base vertex-vertex repulsion strength of the force solvers; the other repulsion
    and centering strengths are relative to it. `INHERIT` (the default) leaves it
    unset.
spring_strength : float, Typst value or INHERIT, optional
    Spring stiffness of node-to-edge incidence lengths in the force solvers.
    `INHERIT` (the default) leaves it unset.
spring_length_scale : float, Typst value or INHERIT, optional
    Non-negative multiplier of each edge's rest length, independent of drawing scale
    and repulsion. `INHERIT` (the default) leaves it unset.
initial_repulsion : float, Typst value or INHERIT, optional
    Non-negative initial fraction of the final repulsion in force layout; 1 disables
    the gradual increase. `INHERIT` (the default) leaves it unset.
repulsion_growth : float, Typst value or INHERIT, optional
    Non-negative fraction of the iteration budget spent growing repulsion to its
    final value. `INHERIT` (the default) leaves it unset.
centering_strength : float, Typst value or INHERIT, optional
    Centering strength of the force solvers, relative to `beta`. `INHERIT` (the
    default) leaves it unset.
epochs : int, Typst value or INHERIT, optional
    Number of cooling epochs of the force solvers. `INHERIT` (the default) leaves it
    unset.
crossing_penalty : float, Typst value or INHERIT, optional
    Energy penalty per edge crossing, in units of the natural spring length squared,
    used by the Metropolis tests of `Anneal` and `StochasticFire` and by planar
    relaxation. `INHERIT` (the default) leaves it unset.
dangling_repulsion : float, Typst value or INHERIT, optional
    Repulsion of dangling half-edges in the force solvers, relative to `beta`.
    `INHERIT` (the default) leaves it unset.
dangling_centroid_repulsion : float, Typst value or INHERIT, optional
    Repulsion of every dangling endpoint from the node centroid in the force
    solvers, relative to `beta`. `INHERIT` (the default) leaves it unset.
external_pull : float, Typst value or INHERIT, optional
    Constant outward pull on external legs in the force solvers, scaled by
    `spring_strength` and the natural spring length; 0 disables it. `INHERIT` (the
    default) leaves it unset.
external_pull_balance : float, Typst value or INHERIT, optional
    Finite non-negative exponent on the topology weights of `external_pull`: 0 gives
    uniform pull, 1 the default balancing, and larger values strengthen it.
    `INHERIT` (the default) leaves it unset.
external_pull_attachment : float, Typst value or INHERIT, optional
    Finite non-negative multiplier of the extra pull demand from distributed owners
    sharing an external X coordinate; 1 keeps the default correction. `INHERIT` (the
    default) leaves it unset.
edge_edge_repulsion : float, Typst value or INHERIT, optional
    Local edge-edge repulsion of the force solvers, relative to `beta`. `INHERIT`
    (the default) leaves it unset.
directional_force : float, Typst value or INHERIT, optional
    Bias pushing points in directions implied by pin and port constraints, scaled by
    the natural spring length. `INHERIT` (the default) leaves it unset.
internal_label_length_scale : float, Typst value or INHERIT, optional
    Target offset of paired-edge labels, as a multiple of the spring length.
    `INHERIT` (the default) leaves it unset.
external_label_length_scale : float, Typst value or INHERIT, optional
    Target offset of dangling-edge labels, as a multiple of the spring length.
    `INHERIT` (the default) leaves it unset.
label_spring : float, Typst value or INHERIT, optional
    Spring strength pulling each label toward its target offset. `INHERIT` (the
    default) leaves it unset.
label_charge : float, Typst value or INHERIT, optional
    Repulsion between labels and graph points, scaled by the spring length squared.
    `INHERIT` (the default) leaves it unset.
label_steps : int, Typst value or INHERIT, optional
    Maximum number of label relaxation steps after the force solvers; 0 skips label
    placement. `INHERIT` (the default) leaves it unset.
label_layout : LabelLayout, Typst value or INHERIT, optional
    Edge-label relaxation model. `INHERIT` (the default) leaves it unset.
label_step : float, Typst value or INHERIT, optional
    Step size of label relaxation. `INHERIT` (the default) leaves it unset.
label_early_tolerance : float, Typst value or INHERIT, optional
    Non-negative early-stop threshold of label relaxation. `INHERIT` (the default)
    leaves it unset.
label_max_delta_scale : float, Typst value or INHERIT, optional
    Non-negative per-step label movement clamp, as a multiple of the spring length.
    `INHERIT` (the default) leaves it unset.
edge_vertex_repulsion : float, Typst value or INHERIT, optional
    Edge-vertex repulsion of the force solvers, relative to `beta`. `INHERIT` (the
    default) leaves it unset.
epsilon : float, Typst value or INHERIT, optional
    Non-negative softening term in the inverse-square force and energy terms.
    `INHERIT` (the default) leaves it unset.
algorithm : LayoutAlgorithm, Typst value or INHERIT, optional
    Layout algorithm of this pass. `INHERIT` (the default) leaves it unset.
nodes : LayoutNodes, Typst value or INHERIT, optional
    Whether the pass moves nodes (`LayoutNodes.Layout`) or keeps them in place and
    moves only edge control points (`LayoutNodes.Fixed`). `INHERIT` (the default)
    leaves it unset.
direction : LayoutDirection, Typst value or INHERIT, optional
    Direction of increasing rank for tree and layered placement. `INHERIT` (the
    default) leaves it unset.
rank_align : RankAlignment, Typst value or INHERIT, optional
    Alignment of nodes within a rank: centers, or the start or end side of their
    measured boxes. `INHERIT` (the default) leaves it unset.
roots : list of int, Typst value or INHERIT, optional
    Ordered non-negative node indices preferred as roots by the `Tree`, `Dot` and
    `StableLayered` algorithms. `INHERIT` (the default) leaves it unset.
rank_same : list of (list of int or Typst ref), Typst value or INHERIT, optional
    Groups of nodes that share a rank in `Dot` and `StableLayered` layouts, each a
    list of non-negative node indices or a module value or function. `INHERIT` (the
    default) leaves it unset.
route_edge_weight : float, Typst value or INHERIT, optional
    Relative weight of paired edges outside the layered rank subgraph; lower values
    let them guide routing without dominating the rank tree. `INHERIT` (the default)
    leaves it unset.
route_exit_weight : float, Typst value or INHERIT, optional
    Extra straightening weight for the first or last segment of an edge whose route
    exit is set to a vertical side. `INHERIT` (the default) leaves it unset.
route_label_width_scale : float, Typst value or INHERIT, optional
    Multiplier of measured edge-label width when sizing layered routing dummies.
    `INHERIT` (the default) leaves it unset.
route_label_width_cap : float, Typst value or INHERIT, optional
    Maximum layered routing-dummy label width, as a multiple of `tree_dx`; 0 or less
    disables the cap. `INHERIT` (the default) leaves it unset.
z_spring : float, Typst value or INHERIT, optional
    Value written to the `z-spring` pass option, which the bundled Linnest layout
    does not read. The native SVG renderer rejects this option with `ValueError`.
    `INHERIT` (the default) leaves it unset.
z_spring_growth : float, Typst value or INHERIT, optional
    Value written to the `z-spring-growth` pass option, which the bundled Linnest
    layout does not read. The native SVG renderer rejects this option with
    `ValueError`. `INHERIT` (the default) leaves it unset.
length_scale : float, Typst value or INHERIT, optional
    Natural spring-length multiplier of the force solvers; changing only this mostly
    zooms the result. `INHERIT` (the default) leaves it unset.

Raises
------
TypeError
    If a keyword is not a layout option or a value has the wrong type, including a
    negative value for an option documented as non-negative.
ValueError
    If `tree_dx` or `tree_dy` is not positive, or a concrete ImPrEd value is out of
    range."#
    };
}

macro_rules! layout_settings_then_doc {
    () => {
        r#"Return these passes followed by one new pass built from the given options.

The new pass continues from the previous pass's geometry, but its options start from
the renderer defaults instead. Options beginning with
`impred_` apply to the `LayoutAlgorithm.Impred` algorithm, which the native SVG
renderer uses when `algorithm` is unset.

Parameters
----------
impred_spacing : float, Typst value or INHERIT, optional
    ImPrEd target route spacing; finite and positive (default 2.4). `INHERIT` (the
    default) leaves it unset.
impred_repulsion : float, Typst value or INHERIT, optional
    ImPrEd point repulsion multiplier; finite and non-negative (default 2.5).
    `INHERIT` (the default) leaves it unset.
impred_attraction : float, Typst value or INHERIT, optional
    ImPrEd route attraction multiplier; finite and non-negative (default 2.5).
    `INHERIT` (the default) leaves it unset.
impred_parallel_balance : float, Typst value or INHERIT, optional
    ImPrEd correction for multiple parallel edges; finite and non-negative (default
    1). `INHERIT` (the default) leaves it unset.
impred_pull : float, Typst value or INHERIT, optional
    ImPrEd topology-normalized external pull; finite and non-negative (default
    0.45). `INHERIT` (the default) leaves it unset.
impred_pull_balance : float, Typst value or INHERIT, optional
    ImPrEd external-pull normalization exponent; finite and non-negative (default
    1). `INHERIT` (the default) leaves it unset.
impred_pull_attachment : float, Typst value or INHERIT, optional
    ImPrEd pull transmitted to constrained external attachments; finite and
    non-negative (default 4). `INHERIT` (the default) leaves it unset.
impred_external_length : float, Typst value or INHERIT, optional
    ImPrEd preferred-length multiplier for external routes; finite and positive
    (default 1). `INHERIT` (the default) leaves it unset.
impred_external_max_points : int, Typst value or INHERIT, optional
    Maximum number of intermediate points on each ImPrEd external route, from 0 to 3
    (default 2). `INHERIT` (the default) leaves it unset.
impred_split_length_ratio : float, Typst value or INHERIT, optional
    ImPrEd segment length, relative to spacing, above which a route segment is
    subdivided (default 1.5). `INHERIT` (the default) leaves it unset.
impred_contract_chord_ratio : float, Typst value or INHERIT, optional
    ImPrEd chord length, relative to spacing, below which route points are
    contracted; it must be positive and below `impred_split_length_ratio` (default
    1.25). `INHERIT` (the default) leaves it unset.
impred_edge_clearance : float, Typst value or INHERIT, optional
    ImPrEd node-to-edge clearance; finite and positive (default 0.4). `INHERIT` (the
    default) leaves it unset.
impred_node_edge_strength : float, Typst value or INHERIT, optional
    ImPrEd point-to-segment repulsion multiplier; finite and non-negative (default
    4). `INHERIT` (the default) leaves it unset.
impred_edge_repulsion : float, Typst value or INHERIT, optional
    ImPrEd repulsion between edge points (route samples and external anchors),
    relative to vertex repulsion; larger values widen bubbles and spread incident
    edges (default 1). `INHERIT` (the default) leaves it unset.
impred_steps : int, Typst value or INHERIT, optional
    ImPrEd nominal cooling budget (default 500); accelerated integration can use
    fewer solves. `INHERIT` (the default) leaves it unset.
impred_step_scale : int, Typst value or INHERIT, optional
    Positive maximum ImPrEd integration stride after the first 20% of fine steps
    (default 2); 1 keeps the reference schedule. `INHERIT` (the default) leaves it
    unset.
impred_level : bool, Typst value or INHERIT, optional
    Whether ImPrEd rotates the drawing to its external-pull optimum at every
    refinement checkpoint, levelling mixed incoming and outgoing legs (default
    `True`). `INHERIT` (the default) leaves it unset.
impred_labels : bool, Typst value or INHERIT, optional
    Whether ImPrEd reserves room for measured internal labels by laying each out as
    a point tethered beside its carrier (default `False`). `INHERIT` (the default)
    leaves it unset.
subgraph : list of bool, Typst value, Typst function, None or INHERIT, optional
    Half-edge selection restricting the pass, one boolean per half-edge, or `None`.
    The native SVG renderer rejects this option with `ValueError`. `INHERIT` (the
    default) leaves it unset.
viewport_width : float, Typst value or INHERIT, optional
    Non-negative width of the layout viewport, used by the force solvers to derive
    the natural spring length. `INHERIT` (the default) leaves it unset.
viewport_height : float, Typst value or INHERIT, optional
    Non-negative height of the layout viewport, used by the force solvers to derive
    the natural spring length. `INHERIT` (the default) leaves it unset.
tree_dx : float, Typst value or INHERIT, optional
    Positive horizontal spacing multiplier for tree and layered placement; the force
    solvers scale their initial placement by it. `INHERIT` (the default) leaves it
    unset.
tree_dy : float, Typst value or INHERIT, optional
    Positive vertical spacing multiplier for tree and layered placement; the force
    solvers scale their initial placement by it. `INHERIT` (the default) leaves it
    unset.
steps : int, Typst value or INHERIT, optional
    Force integration steps per epoch for `Force` and `StochasticFire`, or the total
    number of hops for `Anneal`. With the `Impred` algorithm, the native renderer
    treats it as `impred_steps`. `INHERIT` (the default) leaves it unset.
seed : int, Typst value or INHERIT, optional
    Non-negative seed for initialization, jitter, thermal kicks and Metropolis tests
    of the force solvers. `INHERIT` (the default) leaves it unset.
step : float, Typst value or INHERIT, optional
    Initial movement scale: a force multiplier for `Force` and `StochasticFire`, and
    the starting thermal-kick size of `Anneal`. `INHERIT` (the default) leaves it
    unset.
cool : float, Typst value or INHERIT, optional
    Cooling factor applied once per epoch to `step` (and to `temperature` for
    `StochasticFire` and `Anneal`). `INHERIT` (the default) leaves it unset.
early_tolerance : float, Typst value or INHERIT, optional
    Non-negative early-stop threshold of `Force` and `StochasticFire` for the
    largest movement in one step, as a multiple of the natural spring length.
    `INHERIT` (the default) leaves it unset.
temperature : float, Typst value or INHERIT, optional
    Non-negative initial temperature of `Anneal` and `StochasticFire`, in units of
    the natural spring length squared. `INHERIT` (the default) leaves it unset.
delta : float, Typst value or INHERIT, optional
    Non-negative per-step movement clamp of the force solvers, as a multiple of the
    natural spring length. `INHERIT` (the default) leaves it unset.
beta : float, Typst value or INHERIT, optional
    Base vertex-vertex repulsion strength of the force solvers; the other repulsion
    and centering strengths are relative to it. `INHERIT` (the default) leaves it
    unset.
spring_strength : float, Typst value or INHERIT, optional
    Spring stiffness of node-to-edge incidence lengths in the force solvers.
    `INHERIT` (the default) leaves it unset.
spring_length_scale : float, Typst value or INHERIT, optional
    Non-negative multiplier of each edge's rest length, independent of drawing scale
    and repulsion. `INHERIT` (the default) leaves it unset.
initial_repulsion : float, Typst value or INHERIT, optional
    Non-negative initial fraction of the final repulsion in force layout; 1 disables
    the gradual increase. `INHERIT` (the default) leaves it unset.
repulsion_growth : float, Typst value or INHERIT, optional
    Non-negative fraction of the iteration budget spent growing repulsion to its
    final value. `INHERIT` (the default) leaves it unset.
centering_strength : float, Typst value or INHERIT, optional
    Centering strength of the force solvers, relative to `beta`. `INHERIT` (the
    default) leaves it unset.
epochs : int, Typst value or INHERIT, optional
    Number of cooling epochs of the force solvers. `INHERIT` (the default) leaves it
    unset.
crossing_penalty : float, Typst value or INHERIT, optional
    Energy penalty per edge crossing, in units of the natural spring length squared,
    used by the Metropolis tests of `Anneal` and `StochasticFire` and by planar
    relaxation. `INHERIT` (the default) leaves it unset.
dangling_repulsion : float, Typst value or INHERIT, optional
    Repulsion of dangling half-edges in the force solvers, relative to `beta`.
    `INHERIT` (the default) leaves it unset.
dangling_centroid_repulsion : float, Typst value or INHERIT, optional
    Repulsion of every dangling endpoint from the node centroid in the force
    solvers, relative to `beta`. `INHERIT` (the default) leaves it unset.
external_pull : float, Typst value or INHERIT, optional
    Constant outward pull on external legs in the force solvers, scaled by
    `spring_strength` and the natural spring length; 0 disables it. `INHERIT` (the
    default) leaves it unset.
external_pull_balance : float, Typst value or INHERIT, optional
    Finite non-negative exponent on the topology weights of `external_pull`: 0 gives
    uniform pull, 1 the default balancing, and larger values strengthen it.
    `INHERIT` (the default) leaves it unset.
external_pull_attachment : float, Typst value or INHERIT, optional
    Finite non-negative multiplier of the extra pull demand from distributed owners
    sharing an external X coordinate; 1 keeps the default correction. `INHERIT` (the
    default) leaves it unset.
edge_edge_repulsion : float, Typst value or INHERIT, optional
    Local edge-edge repulsion of the force solvers, relative to `beta`. `INHERIT`
    (the default) leaves it unset.
directional_force : float, Typst value or INHERIT, optional
    Bias pushing points in directions implied by pin and port constraints, scaled by
    the natural spring length. `INHERIT` (the default) leaves it unset.
internal_label_length_scale : float, Typst value or INHERIT, optional
    Target offset of paired-edge labels, as a multiple of the spring length.
    `INHERIT` (the default) leaves it unset.
external_label_length_scale : float, Typst value or INHERIT, optional
    Target offset of dangling-edge labels, as a multiple of the spring length.
    `INHERIT` (the default) leaves it unset.
label_spring : float, Typst value or INHERIT, optional
    Spring strength pulling each label toward its target offset. `INHERIT` (the
    default) leaves it unset.
label_charge : float, Typst value or INHERIT, optional
    Repulsion between labels and graph points, scaled by the spring length squared.
    `INHERIT` (the default) leaves it unset.
label_steps : int, Typst value or INHERIT, optional
    Maximum number of label relaxation steps after the force solvers; 0 skips label
    placement. `INHERIT` (the default) leaves it unset.
label_layout : LabelLayout, Typst value or INHERIT, optional
    Edge-label relaxation model. `INHERIT` (the default) leaves it unset.
label_step : float, Typst value or INHERIT, optional
    Step size of label relaxation. `INHERIT` (the default) leaves it unset.
label_early_tolerance : float, Typst value or INHERIT, optional
    Non-negative early-stop threshold of label relaxation. `INHERIT` (the default)
    leaves it unset.
label_max_delta_scale : float, Typst value or INHERIT, optional
    Non-negative per-step label movement clamp, as a multiple of the spring length.
    `INHERIT` (the default) leaves it unset.
edge_vertex_repulsion : float, Typst value or INHERIT, optional
    Edge-vertex repulsion of the force solvers, relative to `beta`. `INHERIT` (the
    default) leaves it unset.
epsilon : float, Typst value or INHERIT, optional
    Non-negative softening term in the inverse-square force and energy terms.
    `INHERIT` (the default) leaves it unset.
algorithm : LayoutAlgorithm, Typst value or INHERIT, optional
    Layout algorithm of this pass. `INHERIT` (the default) leaves it unset.
nodes : LayoutNodes, Typst value or INHERIT, optional
    Whether the pass moves nodes (`LayoutNodes.Layout`) or keeps them in place and
    moves only edge control points (`LayoutNodes.Fixed`). `INHERIT` (the default)
    leaves it unset.
direction : LayoutDirection, Typst value or INHERIT, optional
    Direction of increasing rank for tree and layered placement. `INHERIT` (the
    default) leaves it unset.
rank_align : RankAlignment, Typst value or INHERIT, optional
    Alignment of nodes within a rank: centers, or the start or end side of their
    measured boxes. `INHERIT` (the default) leaves it unset.
roots : list of int, Typst value or INHERIT, optional
    Ordered non-negative node indices preferred as roots by the `Tree`, `Dot` and
    `StableLayered` algorithms. `INHERIT` (the default) leaves it unset.
rank_same : list of (list of int or Typst ref), Typst value or INHERIT, optional
    Groups of nodes that share a rank in `Dot` and `StableLayered` layouts, each a
    list of non-negative node indices or a module value or function. `INHERIT` (the
    default) leaves it unset.
route_edge_weight : float, Typst value or INHERIT, optional
    Relative weight of paired edges outside the layered rank subgraph; lower values
    let them guide routing without dominating the rank tree. `INHERIT` (the default)
    leaves it unset.
route_exit_weight : float, Typst value or INHERIT, optional
    Extra straightening weight for the first or last segment of an edge whose route
    exit is set to a vertical side. `INHERIT` (the default) leaves it unset.
route_label_width_scale : float, Typst value or INHERIT, optional
    Multiplier of measured edge-label width when sizing layered routing dummies.
    `INHERIT` (the default) leaves it unset.
route_label_width_cap : float, Typst value or INHERIT, optional
    Maximum layered routing-dummy label width, as a multiple of `tree_dx`; 0 or less
    disables the cap. `INHERIT` (the default) leaves it unset.
z_spring : float, Typst value or INHERIT, optional
    Value written to the `z-spring` pass option, which the bundled Linnest layout
    does not read. The native SVG renderer rejects this option with `ValueError`.
    `INHERIT` (the default) leaves it unset.
z_spring_growth : float, Typst value or INHERIT, optional
    Value written to the `z-spring-growth` pass option, which the bundled Linnest
    layout does not read. The native SVG renderer rejects this option with
    `ValueError`. `INHERIT` (the default) leaves it unset.
length_scale : float, Typst value or INHERIT, optional
    Natural spring-length multiplier of the force solvers; changing only this mostly
    zooms the result. `INHERIT` (the default) leaves it unset.

Returns
-------
LayoutSettings
    A new value; `self` is not modified.

Raises
------
TypeError
    If a keyword is not a layout option or a value has the wrong type, including a
    negative value for an option documented as non-negative.
ValueError
    If `tree_dx` or `tree_dy` is not positive, or a concrete ImPrEd value is out of
    range."#
    };
}

macro_rules! draw_options_new_doc {
    () => {
        r#"Create options for `linnest.draw`; omitted options keep the renderer defaults.

The native SVG renderer reads only `title`, `unit` (`AUTO` only), `node_label`,
`edge_label`, `node_label_style`, `edge_label_style`, `node_style`, `node_radius` (a
number or `AUTO`), `node_min_radius`, `node_label_padding`, `node_fill`,
`node_stroke` and `edge_stroke`; rendering raises `ValueError` when any other option
is set or a value refers to a Typst module.

Parameters
----------
scope : dict, Typst value or INHERIT, optional
    Additional values merged into node and edge callback dictionaries. `INHERIT`
    (the default) leaves it unset.
unit : float, Length, Ratio, RelativeLength, Typst value, AUTO or INHERIT, optional
    Length of one graph-layout unit; numbers are interpreted as `em`. `AUTO` uses
    the unit stored by `GraphStyleOptions`, falling back to `1em`. `INHERIT` (the
    default) leaves it unset.
title : str, TextLabel, MathSymbol, Typst content, None, AUTO or INHERIT, optional
    Title displayed above the diagram; `AUTO` uses the graph name in Linnest, while
    the native SVG renderer draws no title for `AUTO` or `None`. `INHERIT` (the
    default) leaves it unset.
subgraph : list of bool, list of selections, Typst ref, None or INHERIT, optional
    Half-edge selection, one boolean per half-edge, whose half-edges are shaded; or
    a list of selections, each a boolean list, module value or function, or a
    dictionary with a `subgraph` selection and an optional `edge-style`. `INHERIT`
    (the default) leaves it unset.
debug : DebugLevel, Typst value or INHERIT, optional
    `DebugLevel.Canvas` enables CeTZ canvas debugging; `DebugLevel.EdgePositions`
    also marks edge positions. `INHERIT` (the default) leaves it unset.
debug_label_collisions : bool, Typst value or INHERIT, optional
    Whether to show the padded boxes used by label placement. `INHERIT` (the
    default) leaves it unset.
label_collision_padding : float, Typst value or INHERIT, optional
    Non-negative extra padding on every side of label collision boxes, in canvas
    units. `INHERIT` (the default) leaves it unset.
show_half_edge_ids : bool, Typst value or INHERIT, optional
    Whether to show `h_i` beside every half-edge without an explicit endpoint label.
    `INHERIT` (the default) leaves it unset.
node_radius : float, list of float, Typst value, AUTO or INHERIT, optional
    Default node radius; `AUTO` fits the node label. Numbers must not be negative.
    `INHERIT` (the default) leaves it unset.
node_min_radius : float, Typst value or INHERIT, optional
    Non-negative minimum radius used when `node_radius` is `AUTO`. `INHERIT` (the
    default) leaves it unset.
node_label_padding : float, Typst value or INHERIT, optional
    Non-negative canvas-unit padding around labels when `node_radius` is `AUTO`.
    `INHERIT` (the default) leaves it unset.
node_fill : Color, Typst value or INHERIT, optional
    Default node fill. `INHERIT` (the default) leaves it unset.
node_stroke : Stroke, Color, float, Length, Typst value or INHERIT, optional
    Default node stroke. A number or absolute length must not be negative. `INHERIT`
    (the default) leaves it unset.
node_outset : float, Typst value, AUTO or INHERIT, optional
    Edge clearance from node centers; `AUTO` uses each node's circle radius.
    `INHERIT` (the default) leaves it unset.
node_label_style : dict, Typst value, Typst function or INHERIT, optional
    Default node-label style forwarded to `cetz.draw.content`. `INHERIT` (the
    default) leaves it unset.
node_style : dict, Typst value, Typst function, None or INHERIT, optional
    Node style dictionary, or a module function receiving node data. `INHERIT` (the
    default) leaves it unset.
node_label : str, TextLabel, MathSymbol, Typst ref, None, AUTO or INHERIT, optional
    Node label content or a module function computing it. In Typst output `AUTO`
    uses the `label` entry of a node's dictionary data, falling back to the node name
    (an unnamed node gets no label). For a generic graph the native SVG renderer used
    by `render()` ignores names and data and labels each node `n_i` with its index
    `i` for `AUTO`. `INHERIT` (the default) leaves it unset.
draw_node : Typst function, AUTO or INHERIT, optional
    CeTZ node drawing function receiving `(node, box)`; `AUTO` draws the default
    circular node and label. `INHERIT` (the default) leaves it unset.
edge_stroke : Stroke, Color, float, Length, Typst value or INHERIT, optional
    Default edge stroke. A number or absolute length must not be negative. `INHERIT`
    (the default) leaves it unset.
edge_offset : float, Typst value or INHERIT, optional
    Default normal offset of edge paths, applied before patterns. `INHERIT` (the
    default) leaves it unset.
edge_length : float, Typst value, None or INHERIT, optional
    Maximum visible arc length of centered parallel edge paths; `None` keeps the
    full path. `INHERIT` (the default) leaves it unset.
edge_ratio : float, Typst value, None or INHERIT, optional
    Maximum visible fraction of the full offset path length of centered edge paths,
    combined with `edge_length` by `edge_resolve_length`. `INHERIT` (the default)
    leaves it unset.
edge_resolve_length : EdgeLengthResolution, Typst ref or INHERIT, optional
    How `edge_length` and `edge_ratio` combine, or a module function receiving
    `(offset-path-length, length, ratio)`. `INHERIT` (the default) leaves it unset.
edge_accuracy : float, Typst value or INHERIT, optional
    Non-negative arc-length accuracy of fitted parallel edge paths. `INHERIT` (the
    default) leaves it unset.
edge_optimize : bool, Typst value or INHERIT, optional
    Whether Kurbo optimizes fitted parallel paths. `INHERIT` (the default) leaves it
    unset.
edge_split_gap : float, Typst value or INHERIT, optional
    Non-negative total arc-length gap centered on the source/sink split at the edge
    layout point. `INHERIT` (the default) leaves it unset.
edge_dangling_tangent : DanglingTangent, Typst value, AUTO or INHERIT, optional
    Tangent constraint at dangling edge positions, preserving `bend`. `INHERIT` (the
    default) leaves it unset.
source_style : dict, list of dict, Typst ref, None or INHERIT, optional
    Source half-edge style dictionary, list of layer dictionaries, or module
    function. `INHERIT` (the default) leaves it unset.
sink_style : dict, list of dict, Typst ref, None or INHERIT, optional
    Sink half-edge style dictionary, list of layer dictionaries, or module function.
    `INHERIT` (the default) leaves it unset.
edge_label : str, TextLabel, MathSymbol, Typst ref, None or INHERIT, optional
    Edge label content or a module function receiving edge data. `INHERIT` (the
    default) leaves it unset.
edge_label_style : dict, Typst value, Typst function, None or INHERIT, optional
    Edge-label style forwarded to `cetz.draw.content`; its `anchor` chooses which
    point of the label sits at the layout label position. `INHERIT` (the default)
    leaves it unset.
external_label_gap : float, Typst value or INHERIT, optional
    Non-negative clearance, in canvas units, from a dangling endpoint to its
    automatic label's text box along the outward tangent. `INHERIT` (the default)
    leaves it unset.
edge_omega : float, Typst value or INHERIT, optional
    Hobby curl at the endpoints of paired edge curves. `INHERIT` (the default)
    leaves it unset.
edge_trim_accuracy : float, Typst value or INHERIT, optional
    Non-negative arc-length accuracy for trimming edge curves at node outsets.
    `INHERIT` (the default) leaves it unset.
padding : float, list, dict, Insets, Typst value, None or INHERIT, optional
    CeTZ canvas padding. `INHERIT` (the default) leaves it unset.
debug_edge_radius : float, Typst value or INHERIT, optional
    Non-negative radius of the edge-position markers shown by
    `DebugLevel.EdgePositions`. `INHERIT` (the default) leaves it unset.
debug_edge_fill : Color, Typst value or INHERIT, optional
    Fill of the edge-position markers shown by `DebugLevel.EdgePositions`. `INHERIT`
    (the default) leaves it unset.
debug_edge_stroke : Stroke, Color, float, Length, Typst value or INHERIT, optional
    Stroke of the edge-position markers shown by `DebugLevel.EdgePositions`.
    `INHERIT` (the default) leaves it unset.
debug_edge_label_fill : Color, Typst value or INHERIT, optional
    Label fill of the edge-position markers shown by `DebugLevel.EdgePositions`.
    `INHERIT` (the default) leaves it unset.
subgraph_edge_style : dict, Typst value, Typst function or INHERIT, optional
    Default CeTZ style shading the half-edges included in `subgraph`. `INHERIT` (the
    default) leaves it unset.
subgraph_edge_underlay : bool, Typst value or INHERIT, optional
    Whether subgraph shading is drawn below the normal half-edge style. `INHERIT`
    (the default) leaves it unset.

Raises
------
TypeError
    If a keyword is not a drawing option or a value has the wrong type, including a
    negative value for an option documented as non-negative.
ValueError
    If `node_radius` is negative."#
    };
}

macro_rules! render_settings_new_doc {
    () => {
        r#"Create rendering settings; omitted settings stay unset (`INHERIT`).

Unset settings fall back to the base settings they are overlaid on; see `overlay`.

Parameters
----------
title : str, TextLabel, MathSymbol, Typst content, None, AUTO or INHERIT, optional
    Title drawn above the diagram; `None` draws none. The native SVG renderer also
    draws no title for `AUTO`. `INHERIT` (the default) leaves it unset.
style : GraphStyleOptions, dict, None or INHERIT, optional
    Graph style options; a dictionary is passed to `GraphStyleOptions`. `INHERIT`
    (the default) leaves it unset.
layouts : LayoutSettings, dict, None or INHERIT, optional
    Layout passes; a dictionary is passed to `LayoutSettings` as one pass. In Typst
    output `None` runs no layout pass, so nodes keep their stored positions. The
    native SVG renderer used by `render()` cannot skip layout: for `None` it runs its
    default ImPrEd pass, as when `layouts` is unset. `INHERIT` (the default) leaves
    it unset.
drawing : DrawOptions, dict, None or INHERIT, optional
    Drawing options; a dictionary is passed to `DrawOptions`. `INHERIT` (the
    default) leaves it unset.
selectors : DrawingSelectors, None or INHERIT, optional
    Per-render drawing callbacks; `None` disables all four selectors. `INHERIT` (the
    default) leaves it unset.

Raises
------
TypeError
    If a keyword is not a setting, a value has the wrong type, or a dictionary
    contains an invalid option.
ValueError
    If a dictionary option value is outside its range."#
    };
}
