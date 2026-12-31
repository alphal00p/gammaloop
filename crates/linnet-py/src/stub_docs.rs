//! Docstrings of Python functions whose stub signatures are written by hand.
//!
//! These functions take `**drawing` keywords, so their typed stub signatures come from
//! `gen_stub_pyfunction(python = ...)` declarations that carry no docstring. Each macro
//! expands to the function's NumPy docstring. The runtime function uses it through
//! `#[doc = ...]` and `document_manual_stubs` copies the same text into the stub inventory,
//! so `help()` and the generated stubs cannot drift.

#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::StubInfo;

macro_rules! node_function_doc {
    () => {
        r#"Describe a node while preserving its arbitrary Python data by identity.

The returned spec is reusable: `build()` and `Graph.add_node()` copy its drawing
metadata and store its data by identity. Drawing keywords are validated immediately;
omitted keywords are not stored, so the render configuration decides them.

Parameters
----------
name : str or None, optional
    Unique node name. Endpoint targets given as strings and `Graph.node()` resolve
    nodes by this name. Defaults to None, an unnamed node.
data : typing.Any, optional
    Arbitrary payload stored on the node by identity. Defaults to None.
label : str, TextLabel, MathSymbol, Typst content, or None, optional
    Content drawn as the node label.
placement : Placement, dict, Typst expression, or None, optional
    Explicit layout position, sent to Typst as `pos`. A dictionary may set `x`, `y`,
    `ref`, `dx`, `dy`, `mode`, `x-mode` and `y-mode`, where the modes select whether
    the coordinates pin the node (`Placement.Pin`) or only seed the layout
    (`Placement.Start`). `Placement.Start` alone is shorthand for
    `{"mode": Placement.Start}`; a bare `Placement.Pin` is rejected because a pin
    must constrain a coordinate.
shift : list, tuple, dict, Typst expression, or None, optional
    Offset `[x, y]`, `(x, y)` or `{"x": x, "y": y}` added to the laid-out node
    position when drawing.
rank : int, Typst expression, or None, optional
    Non-negative layer index requested from layered layouts.
minimum_size : int, float, Typst expression, or None, optional
    Non-negative lower bound applied to the node's measured layout width and height.
maximum_size : int, float, Typst expression, or None, optional
    Non-negative upper bound applied to the node's measured layout width and height;
    the renderer rejects a bound smaller than `minimum_size`.
style : dict, Typst expression, Typst function, or None, optional
    Per-node style merged into the template's `node-style`.
label_style : dict, Typst expression, Typst function, or None, optional
    Per-node label style merged into the template's `node-label-style`.
extensions : dict[str, value], optional
    Template-specific fields passed to Typst unchanged. Keys must be strings and must
    not reuse a built-in field, its Typst name (such as `pos` or `node-style`),
    `statements` or `extensions`.

Returns
-------
NodeSpec
    A declarative node description for `build()` or `Graph.add_node()`.

Raises
------
ValueError
    If a drawing keyword is unknown, an extension name is reserved, or a drawing
    value is invalid.
TypeError
    If a drawing value has an unsupported type."#
    };
}

macro_rules! source_function_doc {
    () => {
        r#"Attach a source endpoint, the half-edge an edge leaves from.

Build resolves specs, names, indices, and live-node keys; incremental insertion
resolves current graph references. Drawing keywords are validated immediately;
omitted keywords are not stored, so the render configuration decides them.

Parameters
----------
node : NodeSpec, Node, int, or str
    Node the half-edge attaches to. `build()` accepts a `NodeSpec` passed to the
    same call, a live `Node` (matched by name, or by index when unnamed), a node index
    or a node name. `Graph.add_edge()` accepts a live `Node` of that graph, a named
    `NodeSpec` (matched by name), a node index or a node name.
data : typing.Any, optional
    Arbitrary payload stored on the half-edge by identity. Defaults to None.
label : str, TextLabel, MathSymbol, Typst content, or None, optional
    Content drawn at this end of the edge.
statement : str, Typst expression, or None, optional
    Endpoint statement passed to Typst, where Linnest can match dangling half-edges
    by it when joining graphs.
port_label : str, Typst expression, or None, optional
    Non-numeric DOT port name at the node, sent to Typst as `port-label`.
compass : Compass or None, optional
    DOT compass point at which the edge attaches to the node.
anchor : Anchor, AUTO, or None, optional
    Node anchor at which the edge attaches; `AUTO` lets the renderer choose.
routing : Routing or None, optional
    Route construction used for this end of an anchored edge.
style : dict, list[dict], Typst expression, Typst function, or None, optional
    Style layers applied to this end of the edge.
extensions : dict[str, value], optional
    Template-specific fields passed to Typst unchanged. Keys must be strings and must
    not reuse a built-in field, its Typst name (such as `port-label`) or `extensions`.

Returns
-------
HalfEdgeSpec
    A source endpoint for `edge()`.

Raises
------
TypeError
    If `node` is not a `NodeSpec`, live `Node`, integer or string, or a drawing value
    has an unsupported type.
ValueError
    If a drawing keyword is unknown, an extension name is reserved, or a drawing
    value is invalid."#
    };
}

macro_rules! sink_function_doc {
    () => {
        r#"Attach a sink endpoint, the half-edge an edge arrives at.

Build resolves specs, names, indices, and live-node keys; incremental insertion
resolves current graph references. Drawing keywords are validated immediately;
omitted keywords are not stored, so the render configuration decides them.

Parameters
----------
node : NodeSpec, Node, int, or str
    Node the half-edge attaches to. `build()` accepts a `NodeSpec` passed to the
    same call, a live `Node` (matched by name, or by index when unnamed), a node index
    or a node name. `Graph.add_edge()` accepts a live `Node` of that graph, a named
    `NodeSpec` (matched by name), a node index or a node name.
data : typing.Any, optional
    Arbitrary payload stored on the half-edge by identity. Defaults to None.
label : str, TextLabel, MathSymbol, Typst content, or None, optional
    Content drawn at this end of the edge.
statement : str, Typst expression, or None, optional
    Endpoint statement passed to Typst, where Linnest can match dangling half-edges
    by it when joining graphs.
port_label : str, Typst expression, or None, optional
    Non-numeric DOT port name at the node, sent to Typst as `port-label`.
compass : Compass or None, optional
    DOT compass point at which the edge attaches to the node.
anchor : Anchor, AUTO, or None, optional
    Node anchor at which the edge attaches; `AUTO` lets the renderer choose.
routing : Routing or None, optional
    Route construction used for this end of an anchored edge.
style : dict, list[dict], Typst expression, Typst function, or None, optional
    Style layers applied to this end of the edge.
extensions : dict[str, value], optional
    Template-specific fields passed to Typst unchanged. Keys must be strings and must
    not reuse a built-in field, its Typst name (such as `port-label`) or `extensions`.

Returns
-------
HalfEdgeSpec
    A sink endpoint for `edge()`.

Raises
------
TypeError
    If `node` is not a `NodeSpec`, live `Node`, integer or string, or a drawing value
    has an unsupported type.
ValueError
    If a drawing keyword is unknown, an extension name is reserved, or a drawing
    value is invalid."#
    };
}

macro_rules! edge_function_doc {
    () => {
        r#"Describe an edge from one or two endpoint specs.

Two endpoints with opposite flows describe an internal edge; a single endpoint
describes a dangling (external) edge at that node. Drawing keywords are validated
immediately; omitted keywords are not stored, so the render configuration decides
them.

Parameters
----------
first : HalfEdgeSpec
    One endpoint, made by `source()` or `sink()`.
name : str or None, optional
    Unique edge name, used by `Graph.edge()` and other edge lookups. Defaults to None.
second : HalfEdgeSpec or None, optional
    The opposite endpoint, whose flow must differ from `first`'s. Defaults to None,
    which makes a dangling edge.
data : typing.Any, optional
    Arbitrary payload stored on the edge by identity. Defaults to None.
orientation : Orientation, optional
    Logical direction relative to the endpoints: `Orientation.Default` points from
    source to sink, `Orientation.Reversed` from sink to source and
    `Orientation.Undirected` has none. Defaults to `Orientation.Default`.
label : str, TextLabel, MathSymbol, Typst content, or None, optional
    Content drawn as the edge label.
placement : Placement, dict, Typst expression, or None, optional
    Explicit position of the edge's layout point, sent to Typst as `pos`, with the
    same forms as `node(placement=...)`.
label_position : list, tuple, dict, Typst expression, or None, optional
    Explicit label position `[x, y]`, `(x, y)` or `{"x": x, "y": y}`, sent to Typst
    as `label-pos`.
label_offset : int, float, Typst expression, or None, optional
    Distance by which the label moves farther from the edge along its radial
    direction after label placement.
label_angle : int, float, Angle, Typst expression, or None, optional
    Rotation of the edge label.
bend : int, float, Angle, Typst expression, or None, optional
    Bend angle of the drawn edge curve.
routing : Routing or None, optional
    Route construction used for an anchored edge.
minimum_length : int, Typst expression, or None, optional
    Non-negative minimum number of layers the edge spans in layered layouts.
same_rank : bool, Typst expression, or None, optional
    When true, layered layouts place both endpoint nodes on the same layer.
style : dict, list[dict], Typst expression, Typst function, or None, optional
    Style layers merged into the template's `edge-style`.
label_style : dict, Typst expression, Typst function, or None, optional
    Label style merged into the template's `edge-label-style`.
decoration : Pattern, dict, list[dict], Typst expression, or None, optional
    Path decoration, either a `Pattern` such as `Pattern.Wave` or style layers.
extensions : dict[str, value], optional
    Template-specific fields passed to Typst unchanged. Keys must be strings and must
    not reuse a built-in field, its Typst name (such as `label-pos` or `edge-style`),
    `shift`, `statements` or `extensions`.

Returns
-------
EdgeSpec
    A declarative edge description for `build()` or `Graph.add_edge()`.

Raises
------
ValueError
    If both endpoints have the same flow, a drawing keyword is unknown, an extension
    name is reserved, or a drawing value is invalid.
TypeError
    If a drawing value has an unsupported type."#
    };
}

macro_rules! build_function_doc {
    () => {
        r#"Build a graph from declarative node and edge specs.

Nodes are numbered in the order their specs appear. Data is stored by identity and
drawing metadata is copied, so the specs stay reusable.

Parameters
----------
*items : NodeSpec or EdgeSpec
    Values returned by `node()` and `edge()`, in any order. Every `NodeSpec` used as
    an edge endpoint must be among them.
name : str or None, optional
    Graph name, exported with DOT metadata. Defaults to None.
global_data : GlobalData or None, optional
    Graph-level DOT data. Defaults to an empty `GlobalData`.
codec : DotCodec or None, optional
    Codec stored with the graph and used by `Graph.to_dot()` when no codec is
    passed. Defaults to None.
render_config : RenderSettings or None, optional
    Default rendering settings stored with the graph. Defaults to an empty
    `RenderSettings`.

Returns
-------
Graph
    A new graph containing the described nodes and edges.

Raises
------
TypeError
    If an item is not a `NodeSpec` or `EdgeSpec`, an endpoint target has an
    unsupported type, or `render_config` is not `RenderSettings`.
ValueError
    If node or edge names repeat, a `NodeSpec` is passed twice, an endpoint refers to
    a `NodeSpec` or named live node not passed to this call, or both endpoints of an
    edge have the same flow.
KeyError
    If a string endpoint names no node.
IndexError
    If an integer endpoint is out of range.
ReferenceError
    If a live `Node` endpoint view is stale after a topology transformation of its
    graph."#
    };
}

/// Give the hand-written graph construction function stubs their shared docstrings.
///
/// # Panics
///
/// Panics if a function has no hand-written stub or its stub already carries a docstring:
/// each listed function leaves its docstring to the shared macro.
#[cfg(feature = "python-stubs")]
pub(crate) fn document_manual_stubs(info: &mut StubInfo) {
    let documented = [
        ("node", node_function_doc!()),
        ("source", source_function_doc!()),
        ("sink", sink_function_doc!()),
        ("edge", edge_function_doc!()),
        ("build", build_function_doc!()),
    ];
    for (name, doc) in documented {
        let mut found = false;
        for module in info.modules.values_mut() {
            let Some(overloads) = module.function.get_mut(name) else {
                continue;
            };
            for overload in overloads {
                assert!(
                    overload.doc.is_empty(),
                    "the hand-written `{name}` stub must leave its docstring to the shared macro"
                );
                overload.doc = doc;
            }
            found = true;
        }
        assert!(found, "no stub module declares the `{name}` function");
    }
}
