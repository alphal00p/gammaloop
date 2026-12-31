//! Python bindings for Linnet's typed graph, DOT, and Typst drawing APIs.

#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::{Result as StubResult, StubInfo};
#[cfg(feature = "python-stubs")]
use std::env;
#[cfg(feature = "python-stubs")]
use std::path::PathBuf;

use pyo3::prelude::*;

#[macro_use]
mod stub_docs;
mod dot;
mod graph;
mod mutations;
mod native_graph;
mod render;
pub use graph::PyGraph;
#[doc(hidden)]
pub use graph::{CancelCheck, GenerationCallbacks, PyBridges, PyClasses, PyPlanReport};
pub use linnet_render_py::{drawing, typst, PyDiagramRender, PyDiagramView, PyRenderSettings};
pub use topology::PySubgraph;
pub use typst::{PyAuto as Auto, PyRenderSettings as RenderSettings};
mod streaming;
mod topology;

pub fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    graph::register(module)?;
    topology::register(module)?;
    linnet_render_py::register(module)?;
    linnet_render_py::register_scene_selectors(render::scene_selectors);
    dot::register(module)?;
    streaming::register(module)?;
    Ok(())
}

#[cfg(feature = "python-stubs")]
pub fn stub_info() -> StubResult<StubInfo> {
    // A caller can be another crate's test binary; its manifest directory is not ours.
    let project_root = env::var_os("GAMMALOOP_WORKSPACE_ROOT")
        .or_else(|| env::var_os("NEXTEST_WORKSPACE_ROOT"))
        .map(|root| PathBuf::from(root).join("crates/linnet-py"))
        .unwrap_or_else(|| PathBuf::from(env!("CARGO_MANIFEST_DIR")));
    // Dependency classes without an explicit module belong to Symbolica;
    // Linnet declarations explicitly name their own module.
    let mut info = StubInfo::from_project_root("symbolica".to_owned(), project_root)?;
    linnet_render_py::document_manual_stubs(&mut info);
    stub_docs::document_manual_stubs(&mut info);
    Ok(info)
}

// Rust's `PyAny` boundary is intentionally wider than the Python API: values
// are recursively checked before they can cross into Typst.  Keep the aliases
// here so manual signatures and generated signatures share one closed model.
#[cfg(feature = "python-stubs")]
const STUB_TYPE_ALIASES: &str = r#"_Key: typing.TypeAlias = typing.Hashable | Expression
_RealLabel: typing.TypeAlias = Float | int | float | str | decimal.Decimal
_ExpressionLabel: typing.TypeAlias = Expression | ComplexFloat | _RealLabel | complex | tuple[_RealLabel, _RealLabel] | None
_LabelKey: typing.TypeAlias = typing.Callable[[typing.Any], _Key] | None

class _TypstValueRef(typing.Protocol): ...
class _TypstContentRef(typing.Protocol): ...
class _TypstFunctionRef(typing.Protocol):
    def call(self, *args: _NativeValue, **kwargs: _NativeValue) -> TypstCall: ...
    def bind(self, *args: _NativeValue, **kwargs: _NativeValue) -> TypstBind: ...

_FunctionExpression: typing.TypeAlias = _TypstFunctionRef | TypstBind
_TypstExpression: typing.TypeAlias = _TypstValueRef | _TypstContentRef | _FunctionExpression | TypstCall
_NativeArray: typing.TypeAlias = builtins.list["_NativeValue"] | builtins.tuple["_NativeValue", ...]
_NativeDict: typing.TypeAlias = builtins.dict[builtins.str, "_NativeValue"]
_NativeValue: typing.TypeAlias = (
    None
    | builtins.bool
    | builtins.int
    | builtins.float
    | builtins.str
    | Auto
    | Inherit
    | LayoutAlgorithm
    | LayoutDirection
    | LabelLayout
    | RankAlignment
    | LayoutNodes
    | Placement
    | Compass
    | Routing
    | RoutePoints
    | DanglingTangent
    | Anchor
    | Pattern
    | EdgeLengthResolution
    | DebugLevel
    | StrokeCap
    | StrokeJoin
    | TextStyle
    | DashPattern
    | MarkSymbol
    | MarkPosition
    | MarkOrientation
    | MarkDirection
    | Length
    | Ratio
    | RelativeLength
    | Angle
    | Fraction
    | Color
    | Stroke
    | Dash
    | Insets
    | Mark
    | TextLabel
    | MathSymbol
    | _TypstExpression
    | _NativeArray
    | _NativeDict
)
_ValueExpression: typing.TypeAlias = _TypstValueRef | TypstCall
_Number: typing.TypeAlias = builtins.int | builtins.float | _ValueExpression | Inherit
_Integer: typing.TypeAlias = builtins.int | _ValueExpression | Inherit
_Boolean: typing.TypeAlias = builtins.bool | _ValueExpression | Inherit
_LengthValue: typing.TypeAlias = builtins.int | builtins.float | Length | Ratio | RelativeLength | _ValueExpression | Inherit
_LengthArray: typing.TypeAlias = builtins.list[_LengthValue] | builtins.tuple[_LengthValue, ...]
_Paint: typing.TypeAlias = Color | _ValueExpression | Inherit
_StrokeValue: typing.TypeAlias = Stroke | Color | Length | builtins.int | builtins.float | _ValueExpression | Inherit
_DashValue: typing.TypeAlias = Dash | _ValueExpression | Inherit
_StaticContent: typing.TypeAlias = builtins.str | TextLabel | MathSymbol | _TypstContentRef | TypstCall | Inherit
_Content: typing.TypeAlias = _StaticContent | _FunctionExpression
_Dictionary: typing.TypeAlias = _NativeDict | _ValueExpression | Inherit
_StyleValue: typing.TypeAlias = _NativeDict | _ValueExpression | _FunctionExpression
_Style: typing.TypeAlias = _StyleValue | Inherit
_StyleLayers: typing.TypeAlias = _Style | builtins.list[_NativeDict] | builtins.tuple[_NativeDict, ...]
_PlacementValue: typing.TypeAlias = Placement | _NativeDict | _TypstExpression | None | Inherit
_CompassValue: typing.TypeAlias = Compass | None | Inherit
_RoutingValue: typing.TypeAlias = Routing | None | Inherit
_DanglingTangentValue: typing.TypeAlias = DanglingTangent | Auto | Inherit
_AnchorValue: typing.TypeAlias = Anchor | Auto | None | Inherit
_Radius: typing.TypeAlias = builtins.int | builtins.float | builtins.list[builtins.int | builtins.float] | builtins.tuple[builtins.int | builtins.float, ...] | _ValueExpression | Inherit
_Padding: typing.TypeAlias = builtins.int | builtins.float | _NativeArray | _NativeDict | Insets | _ValueExpression | Inherit
_OptionalString: typing.TypeAlias = builtins.str | None
_OptionalHalfEdgeSpec: typing.TypeAlias = HalfEdgeSpec | None
_EndpointTarget: typing.TypeAlias = NodeSpec | Node | builtins.int | builtins.str
_HalfEdgeTarget: typing.TypeAlias = HalfEdge | builtins.int
_GraphItem: typing.TypeAlias = NodeSpec | EdgeSpec
_OptionalGlobalData: typing.TypeAlias = GlobalData | None
_OptionalDotCodec: typing.TypeAlias = DotCodec | None
_OptionalRenderSettings: typing.TypeAlias = RenderSettings | None
_OptionalPaint: typing.TypeAlias = _Paint | None
_OptionalLengthValue: typing.TypeAlias = _LengthValue | None
_OptionalStrokeCap: typing.TypeAlias = StrokeCap | None | Inherit
_OptionalStrokeJoin: typing.TypeAlias = StrokeJoin | None | Inherit
_OptionalDashValue: typing.TypeAlias = _DashValue | None
_OptionalStrokeValue: typing.TypeAlias = _StrokeValue | None
_MarkAnchor: typing.TypeAlias = Anchor | Inherit
_MarkShorten: typing.TypeAlias = _LengthValue | None | Auto
_TextStyleValue: typing.TypeAlias = TextStyle | Inherit
_AutoOptionalStaticContent: typing.TypeAlias = _StaticContent | None | Auto
_OptionalStaticContent: typing.TypeAlias = _StaticContent | None
_AutoOptionalContent: typing.TypeAlias = _Content | None | Auto
_OptionalContent: typing.TypeAlias = _Content | None
_OptionalStyle: typing.TypeAlias = _Style | None
_OptionalStyleLayers: typing.TypeAlias = _StyleLayers | None
_OptionalBoolean: typing.TypeAlias = _Boolean | None
_OptionalInteger: typing.TypeAlias = _Integer | None
_DrawingCoordinate: typing.TypeAlias = builtins.int | builtins.float | _ValueExpression
_DrawingPointDict = typing.TypedDict(
    "_DrawingPointDict",
    {"x": _DrawingCoordinate, "y": _DrawingCoordinate},
)
_DrawingPoint: typing.TypeAlias = builtins.list[_DrawingCoordinate] | builtins.tuple[_DrawingCoordinate, _DrawingCoordinate] | _DrawingPointDict | _ValueExpression | None | Inherit
_DrawingPoints: typing.TypeAlias = typing.Sequence[builtins.list[_DrawingCoordinate] | builtins.tuple[_DrawingCoordinate, _DrawingCoordinate] | _DrawingPointDict | _ValueExpression] | _ValueExpression | None | Inherit
_DrawingString: typing.TypeAlias = builtins.str | _ValueExpression | None | Inherit
_DrawingAngle: typing.TypeAlias = builtins.int | builtins.float | Angle | _ValueExpression | None | Inherit
_DrawingDecoration: typing.TypeAlias = Pattern | _StyleLayers | None | Inherit
_NodeDrawingSelector: typing.TypeAlias = typing.Callable[[Node], NodeDrawing | None] | None | Inherit
_EdgeDrawingSelector: typing.TypeAlias = typing.Callable[[Edge], EdgeDrawing | None] | None | Inherit
_HalfEdgeDrawingSelector: typing.TypeAlias = typing.Callable[[HalfEdge], HalfEdgeDrawing | None] | None | Inherit
_HedgeSelection: typing.TypeAlias = builtins.list[builtins.bool] | builtins.tuple[builtins.bool, ...]
_SubgraphExpression: typing.TypeAlias = _ValueExpression | _FunctionExpression
_SubgraphSelection: typing.TypeAlias = _HedgeSelection | _SubgraphExpression
_OptionalHedgeSelection: typing.TypeAlias = _SubgraphSelection | None | Inherit
_NodeIndexArray: typing.TypeAlias = builtins.list[builtins.int] | builtins.tuple[builtins.int, ...]
_NodeIndices: typing.TypeAlias = _NodeIndexArray | _ValueExpression | Inherit
_NodeGroup: typing.TypeAlias = _NodeIndexArray | _SubgraphExpression
_NodeGroups: typing.TypeAlias = builtins.list[_NodeGroup] | builtins.tuple[_NodeGroup, ...] | _ValueExpression | Inherit
_LabelLayoutValue: typing.TypeAlias = LabelLayout | Inherit
_LayoutAlgorithmValue: typing.TypeAlias = LayoutAlgorithm | Inherit
_LayoutNodesValue: typing.TypeAlias = LayoutNodes | Inherit
_LayoutDirectionValue: typing.TypeAlias = LayoutDirection | Inherit
_RankAlignmentValue: typing.TypeAlias = RankAlignment | Inherit
_DrawSubgraphRecord = typing.TypedDict(
    "_DrawSubgraphRecord",
    {"subgraph": _SubgraphSelection},
)
_StyledDrawSubgraphRecord = typing.TypedDict(
    "_StyledDrawSubgraphRecord",
    {"subgraph": _SubgraphSelection, "edge-style": _StyleValue | None},
)
_DrawSubgraphEntry: typing.TypeAlias = _SubgraphSelection | _DrawSubgraphRecord | _StyledDrawSubgraphRecord
_DrawSubgraphs: typing.TypeAlias = _SubgraphSelection | builtins.list[_DrawSubgraphEntry] | builtins.tuple[_DrawSubgraphEntry, ...] | None | Inherit
_AutoLengthValue: typing.TypeAlias = _LengthValue | Auto
_AutoNumber: typing.TypeAlias = _Number | Auto
_DebugValue: typing.TypeAlias = DebugLevel | Inherit
_AutoRadius: typing.TypeAlias = _Radius | Auto
_AutoFunction: typing.TypeAlias = _FunctionExpression | Auto
_OptionalNumber: typing.TypeAlias = _Number | None
_EdgeLengthResolver: typing.TypeAlias = EdgeLengthResolution | _ValueExpression | _FunctionExpression | Inherit
_OptionalPadding: typing.TypeAlias = _Padding | None
_RenderStyle: typing.TypeAlias = GraphStyleOptions | None | Inherit
_RenderLayouts: typing.TypeAlias = LayoutSettings | None | Inherit
_RenderDrawing: typing.TypeAlias = DrawOptions | None | Inherit
_RenderSelectors: typing.TypeAlias = DrawingSelectors | None | Inherit
"#;

/// Render the installed and documented Python surface from one stub inventory.
#[cfg(feature = "python-stubs")]
pub fn canonical_stub(module: &pyo3_stub_gen::generate::Module) -> pyo3_stub_gen::Result<String> {
    let mut exports = module
        .class
        .values()
        .map(|class| class.name)
        .chain(module.enum_.values().map(|enumeration| enumeration.name))
        .chain(module.function.keys().copied())
        .chain(module.variables.values().map(|variable| variable.name))
        .collect::<Vec<_>>();
    exports.sort_unstable();
    exports.dedup();

    // Rust collection constructors are valid PyO3 defaults but are not Python
    // syntax. Keep the generated stub's conventional unspecified default.
    let generated = module.to_string().replace(" = Vec :: new()", " = ...");
    Python::initialize();
    let import_end_line = Python::attach(|py| -> PyResult<usize> {
        let ast = py.import("ast")?;
        let mut import_end = 0;
        for node in ast
            .call_method1("parse", (&generated,))?
            .getattr("body")?
            .try_iter()?
        {
            let node = node?;
            if matches!(node.get_type().name()?.to_str()?, "Import" | "ImportFrom") {
                import_end = node.getattr("end_lineno")?.extract()?;
            }
        }
        Ok(import_end)
    })?;
    let import_end = generated
        .split_inclusive('\n')
        .take(import_end_line)
        .map(str::len)
        .sum::<usize>();
    let declarations = generated[import_end..].trim_matches('\n');
    let exports = exports
        .into_iter()
        .map(|name| format!("    \"{name}\","))
        .collect::<Vec<_>>()
        .join("\n");
    // The closed aliases need these numeric imports even when no inferred signature does.
    let mut stub = format!(
        "{}\nimport decimal\nfrom symbolica import ComplexFloat, Float\nfrom symbolica.core import Expression\n\n__all__ = [\n{exports}\n]\n\n{STUB_TYPE_ALIASES}\n\n{declarations}\n",
        &generated[..import_end]
    );
    // pyo3-stub-gen retains Rust identifiers for classes declared by macros,
    // so normalize those inventory names to the names registered with Python;
    // module variables such as AUTO and INHERIT are already included.
    for (rust, python) in [
        ("PyAutomorphism", "Automorphism"),
        ("PyIsomorphism", "Isomorphism"),
        ("PyDiagramView", "GenerationDiagramView"),
        ("PyDressingView", "DressingView"),
        ("PySkeletonView", "SkeletonView"),
        ("PyEdgeLengthResolution", "EdgeLengthResolution"),
        ("PyDirectionBasis", "DirectionBasis"),
        ("PyHalfEdgeDrawing", "HalfEdgeDrawing"),
        ("PyHalfEdgeValue", "HalfEdgeValue"),
        ("PyLayoutAlgorithm", "LayoutAlgorithm"),
        ("PyLayoutDirection", "LayoutDirection"),
        ("PyMarkOrientation", "MarkOrientation"),
        ("PyNodeDrawing", "NodeDrawing"),
        ("PyRankAlignment", "RankAlignment"),
        ("PyEdgeDrawing", "EdgeDrawing"),
        ("PyEdgeValue", "EdgeValue"),
        ("PyHalfEdge", "HalfEdge"),
        ("PyOrientedCut", "OrientedCut"),
        ("PyLabelLayout", "LabelLayout"),
        ("PyMarkDirection", "MarkDirection"),
        ("PyMarkPosition", "MarkPosition"),
        ("PyLayoutNodes", "LayoutNodes"),
        ("PyDashPattern", "DashPattern"),
        ("PyMarkSymbol", "MarkSymbol"),
        ("PyDrawingSelectors", "DrawingSelectors"),
        ("PyRoutePoints", "RoutePoints"),
        ("PyDanglingTangent", "DanglingTangent"),
        ("PyStrokeJoin", "StrokeJoin"),
        ("PyTextStyle", "TextStyle"),
        ("PyNodeValue", "NodeValue"),
        ("PySubgraph", "Subgraph"),
        ("PyTraversalTree", "TraversalTree"),
        ("PyCycle", "Cycle"),
        ("PyCutPartition", "CutPartition"),
        ("PyPlacement", "Placement"),
        ("PyStrokeCap", "StrokeCap"),
        ("PyCompass", "Compass"),
        ("PyPattern", "Pattern"),
        ("PyRouting", "Routing"),
        ("PyAnchor", "Anchor"),
        ("PyEdge", "Edge"),
        ("PyNode", "Node"),
    ] {
        stub = stub.replace(rust, python);
    }
    // Stub generation runs without signature inference, so non-builtin Rust
    // values collapse to `...`. These closed enums have one API-wide default.
    for (type_name, default) in [
        ("Orientation", "Orientation.Default"),
        ("DirectionBasis", "DirectionBasis.Underlying"),
    ] {
        stub = stub.replace(
            &format!(": {type_name} = ..."),
            &format!(": {type_name} = {default}"),
        );
    }
    stub = stub.replace(
        "name: builtins.str = ..., *, payload:",
        "name: builtins.str = '', *, payload:",
    );
    // Generated docstrings can retain indentation on blank lines; keep the
    // checked-in canonical stub free of trailing whitespace.
    let mut canonical = stub
        .lines()
        .map(str::trim_end)
        .collect::<Vec<_>>()
        .join("\n");
    canonical.push('\n');
    Ok(canonical)
}

/// Generic graphs and graph presentation share a single Community module.
pub struct GraphModule;
impl symbolica::api::python::SymbolicaCommunityModule for GraphModule {
    fn get_name() -> String {
        "graph".into()
    }
    fn register_module(module: &Bound<'_, PyModule>) -> PyResult<()> {
        register(module)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hand_stubbed_functions_expose_their_shared_docstrings_at_runtime() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let module = PyModule::new(py, "symbolica.community.graph")?;
            register(&module)?;
            for (function, expected) in [
                ("node", node_function_doc!()),
                ("source", source_function_doc!()),
                ("sink", sink_function_doc!()),
                ("edge", edge_function_doc!()),
                ("build", build_function_doc!()),
            ] {
                let doc: String = module.getattr(function)?.getattr("__doc__")?.extract()?;
                assert_eq!(doc, expected, "{function}");
            }
            Ok(())
        })
        .unwrap();
    }
}
