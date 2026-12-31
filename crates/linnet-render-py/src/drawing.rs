#[cfg(feature = "python-stubs")]
use std::any::TypeId;
use std::collections::BTreeSet;

use pyo3::class::gc::{PyTraverseError, PyVisit};
use pyo3::exceptions::{PyReferenceError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyAny, PyDict, PyDictMethods};
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::StubInfo;

#[cfg(feature = "python-stubs")]
use crate::stub_docs;

pub const NODE_FIELDS: &[&str] = &[
    "label",
    "placement",
    "shift",
    "rank",
    "minimum_size",
    "maximum_size",
    "style",
    "label_style",
];

pub const EDGE_FIELDS: &[&str] = &[
    "label",
    "placement",
    "label_position",
    "label_offset",
    "label_angle",
    "bend",
    "routing",
    "minimum_length",
    "same_rank",
    "style",
    "label_style",
    "decoration",
];

pub const HEDGE_FIELDS: &[&str] = &[
    "label",
    "statement",
    "port_label",
    "compass",
    "route_points",
    "anchor",
    "routing",
    "style",
];

#[derive(Clone, Copy)]
pub enum DrawingKind {
    Node,
    Edge,
    HalfEdge,
}

impl DrawingKind {
    pub fn name(self) -> &'static str {
        match self {
            Self::Node => "node",
            Self::Edge => "edge",
            Self::HalfEdge => "half-edge",
        }
    }

    pub fn transport_key(self, key: &str) -> &str {
        match (self, key) {
            (Self::Node | Self::Edge, "placement") => "pos",
            (Self::Node, "minimum_size") => "minimum-size",
            (Self::Node, "maximum_size") => "maximum-size",
            (Self::Node, "style") => "node-style",
            (Self::Node, "label_style") => "node-label-style",
            (Self::Edge, "label_position") => "label-pos",
            (Self::Edge, "label_offset") => "label-offset",
            (Self::Edge, "label_angle") => "label-angle",
            (Self::Edge, "minimum_length") => "minimum-length",
            (Self::Edge, "same_rank") => "same-rank",
            (Self::Edge, "style") => "edge-style",
            (Self::Edge, "label_style") => "edge-label-style",
            (Self::HalfEdge, "port_label") => "port-label",
            (Self::HalfEdge, "route_points") => "route-points",
            _ => key,
        }
    }
}

fn drawing_kind(fields: &[&str]) -> DrawingKind {
    if fields == NODE_FIELDS {
        DrawingKind::Node
    } else if fields == EDGE_FIELDS {
        DrawingKind::Edge
    } else {
        DrawingKind::HalfEdge
    }
}

/// Validates a live drawing view against its owning graph without owning graph bindings.
pub trait DrawingGuard {
    fn check(&self, py: Python<'_>) -> PyResult<()>;
    fn traverse(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError>;
}

fn validate_extensions(extensions: &Bound<'_, PyDict>, fields: &[&str]) -> PyResult<()> {
    let kind = drawing_kind(fields);
    let mut reserved = fields.iter().copied().collect::<BTreeSet<_>>();
    reserved.extend(fields.iter().map(|field| kind.transport_key(field)));
    match kind {
        DrawingKind::Node => {
            reserved.insert("statements");
        }
        DrawingKind::Edge => {
            reserved.extend(["shift", "statements"]);
        }
        DrawingKind::HalfEdge => {}
    }
    for (key, value) in extensions.iter() {
        let key = key
            .extract::<String>()
            .map_err(|_| PyValueError::new_err("drawing extension keys must be strings"))?;
        if reserved.contains(key.as_str()) || key == "extensions" {
            return Err(PyValueError::new_err(format!(
                "drawing extension name {key:?} is reserved"
            )));
        }
        crate::typst::validate_native(&value)?;
    }
    Ok(())
}

fn copy_extensions(py: Python<'_>, extensions: &Bound<'_, PyDict>) -> PyResult<Py<PyDict>> {
    let copied = PyDict::new(py);
    for (key, value) in extensions.iter() {
        copied.set_item(key, crate::typst::copy_native(py, &value.unbind())?)?;
    }
    Ok(copied.unbind())
}

pub fn drawing_dict(
    py: Python<'_>,
    fields: &[&str],
    values: Option<&Bound<'_, PyDict>>,
) -> PyResult<Py<PyDict>> {
    let output = PyDict::new(py);
    let Some(values) = values else {
        return Ok(output.unbind());
    };
    let allowed = fields.iter().copied().collect::<BTreeSet<_>>();
    for (key, value) in values.iter() {
        let key = key
            .extract::<String>()
            .map_err(|_| PyValueError::new_err("drawing field names must be strings"))?;
        if key == "extensions" {
            let extensions = value.cast::<PyDict>().map_err(|_| {
                PyValueError::new_err("extensions must be a string-keyed dictionary")
            })?;
            validate_extensions(extensions, fields)?;
            output.set_item("extensions", copy_extensions(py, extensions)?)?;
        } else if allowed.contains(key.as_str()) {
            crate::typst::validate_drawing_field(drawing_kind(fields).name(), &key, &value)?;
            output.set_item(key, crate::typst::copy_native(py, &value.unbind())?)?;
        } else {
            return Err(PyValueError::new_err(format!(
                "unknown drawing field {key:?}; template-specific fields belong in extensions"
            )));
        }
    }
    Ok(output.unbind())
}

pub fn copy_drawing(py: Python<'_>, values: &Py<PyDict>) -> PyResult<Py<PyDict>> {
    let copied = PyDict::new(py);
    for (key, value) in values.bind(py).iter() {
        copied.set_item(key, crate::typst::copy_native(py, &value.unbind())?)?;
    }
    Ok(copied.unbind())
}

macro_rules! drawing_class {
    (
        $doc:literal,
        $rust:ident,
        $python:literal,
        $fields:ident,
        $text_signature:literal,
        $new_doc:expr,
        $reserved_extensions_doc:literal,
        [$(
            $getter:ident, $setter:ident, $property:ident, $name:literal, $stub_type:literal,
            $field_doc:literal
        );+ $(;)?]
    ) => {
        #[doc = $doc]
        #[doc = concat!("\n", $new_doc)]
        #[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pyclass)]
        #[pyclass(module = "symbolica.community.graph", unsendable, name = $python)]
        pub struct $rust {
            values: Option<Py<PyDict>>,
            guard: Option<Box<dyn DrawingGuard>>,
        }

        impl $rust {
            pub fn live(
                py: Python<'_>,
                values: &Py<PyDict>,
                guard: Box<dyn DrawingGuard>,
            ) -> Self {
                Self {
                    values: Some(values.clone_ref(py)),
                    guard: Some(guard),
                }
            }

            pub fn detached(py: Python<'_>, values: &Py<PyDict>) -> Self {
                Self {
                    values: Some(values.clone_ref(py)),
                    guard: None,
                }
            }

            pub fn values<'py>(&self, py: Python<'py>) -> PyResult<&Bound<'py, PyDict>> {
                self.check(py)?;
                self.values
                    .as_ref()
                    .map(|values| values.bind(py))
                    .ok_or_else(|| PyReferenceError::new_err("drawing view has been cleared"))
            }

            fn check(&self, py: Python<'_>) -> PyResult<()> {
                if let Some(guard) = &self.guard {
                    guard.check(py)?;
                }
                if self.values.is_none() {
                    return Err(PyReferenceError::new_err("drawing view has been cleared"));
                }
                Ok(())
            }

            fn value(&self, py: Python<'_>, name: &str) -> PyResult<Py<PyAny>> {
                self.values(py)?
                    .get_item(name)?
                    .map(|value| crate::typst::copy_native(py, &value.unbind()))
                    .transpose()
                    .map(|value| value.unwrap_or_else(|| crate::typst::inherit(py)))
            }

            fn set_value(
                &self,
                py: Python<'_>,
                name: &str,
                value: &Bound<'_, PyAny>,
            ) -> PyResult<()> {
                crate::typst::validate_drawing_field(drawing_kind($fields).name(), name, value)?;
                self.values(py)?
                    .set_item(name, crate::typst::copy_native(py, &value.clone().unbind())?)
            }

            pub fn clone_values(&self, py: Python<'_>) -> PyResult<Py<PyDict>> {
                copy_drawing(py, self.values(py)?.as_unbound())
            }
        }

        #[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pymethods)]
        #[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[pymethods]
        impl $rust {
            #[doc = $new_doc]
            #[new]
            #[pyo3(signature = (**values), text_signature = $text_signature)]
            #[gen_stub(skip)]
            fn new(py: Python<'_>, values: Option<&Bound<'_, PyDict>>) -> PyResult<Self> {
                Ok(Self {
                    values: Some(drawing_dict(py, $fields, values)?),
                    guard: None,
                })
            }

            // One field description documents the getter, the setter and, in the
            // `__new__` stub below, the matching keyword argument.
            $(
                #[doc = $field_doc]
                #[doc = ""]
                #[doc = "Reads `INHERIT` while the field is unset."]
                #[getter($property)]
                #[gen_stub(override_return_type(type_repr=$stub_type))]
                fn $getter(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
                    self.value(py, $name)
                }

                #[doc = $field_doc]
                #[doc = ""]
                #[doc = "Assigning validates and copies the value; `INHERIT` unsets the field."]
                #[doc = "Raises `TypeError` or `ValueError` for a rejected value and"]
                #[doc = "`ReferenceError` when a live element view is stale after a topology"]
                #[doc = "transformation."]
                #[setter($property)]
                fn $setter(
                    slf: &Bound<'_, Self>,
                    #[gen_stub(override_type(type_repr=$stub_type))]
                    value: &Bound<'_, PyAny>,
                ) -> PyResult<()> {
                    slf.borrow().set_value(slf.py(), $name, value)
                }
            )+

            /// Template-specific drawing values keyed by name, returned as a detached copy.
            ///
            /// Extensions are copied into the element's Typst data beside the built-in fields,
            /// for templates that read additional keys. An unset field reads as an empty
            /// dictionary.
            #[getter]
            #[gen_stub(override_return_type(type_repr="builtins.dict[builtins.str, _NativeValue]", imports=("builtins")))]
            fn extensions(&self, py: Python<'_>) -> PyResult<Py<PyDict>> {
                let output = self
                    .values(py)?
                    .get_item("extensions")?
                    .map(|value| value.cast_into::<PyDict>())
                    .transpose()?
                    .map(|value| copy_extensions(py, &value))
                    .transpose()?
                    .unwrap_or_else(|| PyDict::new(py).unbind());
                Ok(output)
            }

            /// Replace all template-specific drawing values with a copy of a dictionary.
            ///
            #[doc = $reserved_extensions_doc]
            /// Raises `ValueError` for an invalid or reserved key, `TypeError` for an
            /// unsupported value and `ReferenceError` when a live element view is stale.
            #[setter]
            fn set_extensions(
                slf: &Bound<'_, Self>,
                #[gen_stub(override_type(type_repr="builtins.dict[builtins.str, _NativeValue]", imports=("builtins")))]
                extensions: &Bound<'_, PyDict>,
            ) -> PyResult<()> {
                validate_extensions(extensions, $fields)?;
                slf.borrow()
                    .values(slf.py())?
                    .set_item("extensions", copy_extensions(slf.py(), extensions)?)
            }

            fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
                Ok(format!("{}({})", $python, self.values(py)?.repr()?))
            }

            #[gen_stub(skip)]
            fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
                visit.call(&self.values)?;
                if let Some(guard) = &self.guard {
                    guard.traverse(visit)?;
                }
                Ok(())
            }

            #[gen_stub(skip)]
            fn __clear__(&mut self) {
                self.values = None;
                self.guard = None;
            }
        }
    };
}

drawing_class!(
    "Mutable typed drawing metadata for a node.\n\n\
     Views read from live graph elements write through to their graph; constructed views are\n\
     detached. Unset fields read `INHERIT` and leave the decision to `RenderSettings` and the\n\
     renderer; `None` stores an explicit Typst `none`. Template-specific values belong in\n\
     `extensions`.\n\n\
     The native SVG renderer used by `render()` reads only `label`, `placement`, `style` and\n\
     `label_style`; rendering raises `ValueError` when another field is set. Extension values\n\
     are attached to the drawn element as JSON inspection details.",
    PyNodeDrawing,
    "NodeDrawing",
    NODE_FIELDS,
    "(*, label=..., placement=..., shift=..., rank=..., minimum_size=..., maximum_size=..., style=..., label_style=..., extensions=...)",
    node_drawing_new_doc!(),
    "Keys must be strings that name neither a built-in field (in its Python or Typst\n\
     spelling), `statements` nor `extensions`; values must be native Typst values.",
    [
        label, set_label, label, "label", "_OptionalStaticContent",
        "Visible label content for this node: text, a `TextLabel`, a `MathSymbol` or Typst\n\
         module content. It takes precedence over the configured `node_label`; `None` draws the\n\
         node without a label.";
        placement, set_placement, placement, "placement", "_PlacementValue",
        "Layout placement of the node. `Placement.Start` seeds the layout from the node's\n\
         current position. A dictionary may set `x` and `y` (numbers, grouped-coordinate\n\
         dictionaries or module values), `ref` (a node index) with `dx` and `dy` offsets, and\n\
         the modes `mode`, `x-mode` and `y-mode`: `Placement.Pin` makes coordinates layout\n\
         constraints and `Placement.Start` only seeds them. A bare `Placement.Pin` is rejected\n\
         because it constrains no coordinate; module values pass through unchanged.";
        shift, set_shift, shift, "shift", "_DrawingPoint",
        "Offset added to the node's laid-out position, in graph-layout units, as an `(x, y)`\n\
         pair, a dictionary with `x` and `y` keys or a module value.";
        rank, set_rank, rank, "rank", "_OptionalInteger",
        "Exact non-negative layer for the `LayoutAlgorithm.Dot` and\n\
         `LayoutAlgorithm.StableLayered` layouts. Nodes with equal ranks share a layer, and\n\
         larger ranks are placed further along the layout direction.";
        minimum_size, set_minimum_size, minimum_size, "minimum_size", "_OptionalNumber",
        "Non-negative lower bound, in graph-layout units, on the measured width and height that\n\
         layered layouts reserve for this node.";
        maximum_size, set_maximum_size, maximum_size, "maximum_size", "_OptionalNumber",
        "Non-negative upper bound, in graph-layout units, on the measured width and height that\n\
         layered layouts reserve for this node. It must not be smaller than `minimum_size`.";
        style, set_style, style, "style", "_OptionalStyle",
        "Node style dictionary, module value or module function, layered over the configured\n\
         `node_style`.";
        label_style, set_label_style, label_style, "label_style", "_OptionalStyle",
        "Node-label style dictionary, module value or module function, merged over the\n\
         configured `node_label_style` and forwarded to `cetz.draw.content`.";
    ]
);

drawing_class!(
    "Mutable typed drawing metadata for an edge.\n\n\
     Views read from live graph elements write through to their graph; constructed views are\n\
     detached. Unset fields read `INHERIT` and leave the decision to `RenderSettings` and the\n\
     renderer; `None` stores an explicit Typst `none`. Template-specific values belong in\n\
     `extensions`.\n\n\
     The native SVG renderer used by `render()` reads only `label`, `placement`, `style` and\n\
     `label_style`; rendering raises `ValueError` when another field is set. Extension values\n\
     are attached to the drawn element as JSON inspection details.",
    PyEdgeDrawing,
    "EdgeDrawing",
    EDGE_FIELDS,
    "(*, label=..., placement=..., label_position=..., label_offset=..., label_angle=..., bend=..., routing=..., minimum_length=..., same_rank=..., style=..., label_style=..., decoration=..., extensions=...)",
    edge_drawing_new_doc!(),
    "Keys must be strings that name neither a built-in field (in its Python or Typst\n\
     spelling), `shift`, `statements` nor `extensions`; values must be native Typst values.",
    [
        label, set_label, label, "label", "_OptionalStaticContent",
        "Visible label content for this edge: text, a `TextLabel`, a `MathSymbol` or Typst\n\
         module content. It takes precedence over the configured `edge_label`.";
        placement, set_placement, placement, "placement", "_PlacementValue",
        "Layout placement of the edge's control point. `Placement.Start` seeds the layout from\n\
         the current point. A dictionary may set `x` and `y` (numbers, grouped-coordinate\n\
         dictionaries or module values), `ref` (a node index) with `dx` and `dy` offsets, and\n\
         the modes `mode`, `x-mode` and `y-mode`: `Placement.Pin` makes coordinates layout\n\
         constraints and `Placement.Start` only seeds them. A bare `Placement.Pin` is rejected\n\
         because it constrains no coordinate; module values pass through unchanged.";
        label_position, set_label_position, label_position, "label_position", "_DrawingPoint",
        "Explicit edge-label position in graph-layout coordinates, as an `(x, y)` pair, a\n\
         dictionary with `x` and `y` keys or a module value.";
        label_offset, set_label_offset, label_offset, "label_offset", "_OptionalNumber",
        "Signed distance, in graph-layout units, by which the placed label moves away from the\n\
         edge layout point along their joining direction, or along the edge's left normal when\n\
         they coincide.";
        label_angle, set_label_angle, label_angle, "label_angle", "_DrawingAngle",
        "Edge-label angle, an `Angle` or a number of radians, stored as the edge's\n\
         `label-angle` statement.";
        bend, set_bend, bend, "bend", "_DrawingAngle",
        "Bend of the edge path at its layout point, an `Angle` or a number of radians. An\n\
         explicit bend replaces the layout-derived one; it shapes dangling edges, while paired\n\
         edges follow their endpoint nodes and layout point.";
        routing, set_routing, routing, "routing", "_RoutingValue",
        "Route construction written to the edge style's `route` key: `Routing.EdgePosition`,\n\
         `Routing.Direct` (anchored cubic halves without the edge-position Hobby route),\n\
         `Routing.HobbyThrough` (one Hobby spline through both anchors, their guides and the\n\
         edge point) or `Routing.StraightThrough` (straight segments through the edge point).";
        minimum_length, set_minimum_length, minimum_length, "minimum_length", "_OptionalInteger",
        "Minimum rank span of the edge, a non-negative integer, for the `LayoutAlgorithm.Dot`\n\
         and `LayoutAlgorithm.StableLayered` layouts.";
        same_rank, set_same_rank, same_rank, "same_rank", "_OptionalBoolean",
        "Whether the `LayoutAlgorithm.Dot` and `LayoutAlgorithm.StableLayered` layouts place the\n\
         source and sink nodes of this paired edge on the same rank.";
        style, set_style, style, "style", "_OptionalStyleLayers",
        "Logical-edge style: a style dictionary, a list of style-layer dictionaries or a module\n\
         function, patching the configured style of both halves. `None` hides the painted edge\n\
         without changing the topology.";
        label_style, set_label_style, label_style, "label_style", "_OptionalStyle",
        "Edge-label style dictionary, module value or module function, merged over the\n\
         configured `edge_label_style` and forwarded to `cetz.draw.content`.";
        decoration, set_decoration, decoration, "decoration", "_DrawingDecoration",
        "Decoration of the base style layer: a `Pattern` sets its `pattern`, a style dictionary\n\
         patches it, and a list creates one patched layer per entry; `None` removes the\n\
         pattern.";
    ]
);

drawing_class!(
    "Mutable typed drawing metadata for one endpoint of an edge.\n\n\
     Views read from live graph elements write through to their graph; constructed views are\n\
     detached. Unset fields read `INHERIT` and leave the decision to `RenderSettings` and the\n\
     renderer; `None` stores an explicit Typst `none`. Template-specific values belong in\n\
     `extensions`.\n\n\
     The native SVG renderer used by `render()` draws no half-edge metadata; rendering raises\n\
     `ValueError` when a field or extension is set.",
    PyHalfEdgeDrawing,
    "HalfEdgeDrawing",
    HEDGE_FIELDS,
    "(*, label=..., statement=..., port_label=..., compass=..., route_points=..., anchor=..., routing=..., style=..., extensions=...)",
    half_edge_drawing_new_doc!(),
    "Keys must be strings that name neither a built-in field (in its Python or Typst\n\
     spelling) nor `extensions`; unlike node and edge drawings, `statements` is allowed.\n\
     Values must be native Typst values.",
    [
        label, set_label, label, "label", "_OptionalStaticContent",
        "Label content drawn beside this endpoint near its node: text, a `TextLabel`, a\n\
         `MathSymbol` or Typst module content.";
        statement, set_statement, statement, "statement", "_DrawingString",
        "Flat DOT endpoint statement, used for example to match dangling half-edges when graphs\n\
         are joined; a string or module value.";
        port_label, set_port_label, port_label, "port_label", "_DrawingString",
        "DOT port name of this endpoint (the non-numeric port in `node:port`), a string or\n\
         module value.";
        compass, set_compass, compass, "compass", "_CompassValue",
        "DOT compass point at which this endpoint attaches to its node, a `Compass` value.";
        route_points, set_route_points, route_points, "route_points", "_DrawingPoints",
        "Interior route points ordered from the node toward the edge layout point, as a sequence\n\
         of `(x, y)` pairs or dictionaries with `x` and `y` keys, or a module value. The drawn\n\
         route follows them with a Hobby spline; they are not graph vertices.";
        get_anchor, set_anchor, anchor, "anchor", "_AnchorValue",
        "Named node-box anchor from which this endpoint is routed, an `Anchor`; `AUTO` keeps the\n\
         automatic attachment.";
        routing, set_routing, routing, "routing", "_RoutingValue",
        "Route construction written to the `route` key of this endpoint's half style:\n\
         `Routing.EdgePosition`, `Routing.Direct`, `Routing.HobbyThrough` or\n\
         `Routing.StraightThrough`.";
        style, set_style, style, "style", "_OptionalStyleLayers",
        "Style of this endpoint's half of the edge: a style dictionary, a list of style-layer\n\
         dictionaries or a module function, applied over the edge-wide and configured endpoint\n\
         styles.";
    ]
);

#[cfg(feature = "python-stubs")]
pyo3_stub_gen::inventory::submit! {
    pyo3_stub_gen::derive::gen_methods_from_python! { r#"
        import typing

        class PyNodeDrawing:
            def __new__(cls, *, label: _OptionalStaticContent = ..., placement: _PlacementValue = ..., shift: _DrawingPoint = ..., rank: _OptionalInteger = ..., minimum_size: _OptionalNumber = ..., maximum_size: _OptionalNumber = ..., style: _OptionalStyle = ..., label_style: _OptionalStyle = ..., extensions: _NativeDict = ...) -> NodeDrawing:
                ...
    "# }
}

#[cfg(feature = "python-stubs")]
pyo3_stub_gen::inventory::submit! {
    pyo3_stub_gen::derive::gen_methods_from_python! { r#"
        import typing

        class PyEdgeDrawing:
            def __new__(cls, *, label: _OptionalStaticContent = ..., placement: _PlacementValue = ..., label_position: _DrawingPoint = ..., label_offset: _OptionalNumber = ..., label_angle: _DrawingAngle = ..., bend: _DrawingAngle = ..., routing: _RoutingValue = ..., minimum_length: _OptionalInteger = ..., same_rank: _OptionalBoolean = ..., style: _OptionalStyleLayers = ..., label_style: _OptionalStyle = ..., decoration: _DrawingDecoration = ..., extensions: _NativeDict = ...) -> EdgeDrawing:
                ...
    "# }
}

#[cfg(feature = "python-stubs")]
pyo3_stub_gen::inventory::submit! {
    pyo3_stub_gen::derive::gen_methods_from_python! { r#"
        import typing

        class PyHalfEdgeDrawing:
            def __new__(cls, *, label: _OptionalStaticContent = ..., statement: _DrawingString = ..., port_label: _DrawingString = ..., compass: _CompassValue = ..., route_points: _DrawingPoints = ..., anchor: _AnchorValue = ..., routing: _RoutingValue = ..., style: _OptionalStyleLayers = ..., extensions: _NativeDict = ...) -> HalfEdgeDrawing:
                ...
    "# }
}

/// Give the hand-written drawing constructor stubs their shared docstrings.
#[cfg(feature = "python-stubs")]
pub(crate) fn document_manual_stubs(info: &mut StubInfo) {
    stub_docs::document_method(
        info,
        TypeId::of::<PyNodeDrawing>(),
        "__new__",
        node_drawing_new_doc!(),
    );
    stub_docs::document_method(
        info,
        TypeId::of::<PyEdgeDrawing>(),
        "__new__",
        edge_drawing_new_doc!(),
    );
    stub_docs::document_method(
        info,
        TypeId::of::<PyHalfEdgeDrawing>(),
        "__new__",
        half_edge_drawing_new_doc!(),
    );
}

pub fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PyNodeDrawing>()?;
    module.add_class::<PyEdgeDrawing>()?;
    module.add_class::<PyHalfEdgeDrawing>()?;
    Ok(())
}

pub fn element_drawing<'py>(
    py: Python<'py>,
    source: &Bound<'py, PyDict>,
    kind: DrawingKind,
) -> PyResult<Bound<'py, PyDict>> {
    let output = PyDict::new(py);
    for (key, value) in source.iter() {
        let key = key.extract::<String>()?;
        if key == "extensions" {
            let extensions = value.cast::<PyDict>()?;
            for (extension, value) in extensions.iter() {
                output.set_item(extension, crate::typst::copy_native(py, &value.unbind())?)?;
            }
        } else {
            let value = if key == "placement" {
                crate::typst::normalize_placement(py, &value)?
            } else {
                crate::typst::copy_native(py, &value.unbind())?
            };
            output.set_item(kind.transport_key(&key), value)?;
        }
    }
    Ok(output)
}
