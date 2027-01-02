//! Physics presentation options, independent of generic graph rendering.
use feynkit_graph::SceneOptions;
use idenso::display::TensorDisplaySettings;
#[cfg(feature = "python-stubs")]
use pyo3::IntoPyObjectExt;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::{gen_stub_pyclass, gen_stub_pymethods};
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::{PyStubType, TypeInfo};
use spynso3::display::DisplaySettings;

/// Particle and momentum presentation for Feynman diagrams.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> style = hep.diagram.DiagramStyle(show_momentum=True)
/// >>> style.show_momentum
/// True
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "DiagramStyle",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object,
    get_all
)]
#[derive(Clone, Debug, Default)]
pub struct PyDiagramStyle {
    /// Show particle labels; None preserves the renderer default.
    ///
    /// Examples
    /// --------
    /// >>> hep.diagram.DiagramStyle(show_particle=True).show_particle
    /// True
    show_particle: Option<bool>,
    /// Show momentum labels; None follows the render request.
    ///
    /// Examples
    /// --------
    /// >>> hep.diagram.DiagramStyle(show_momentum=True).show_momentum
    /// True
    show_momentum: Option<bool>,
    /// Show the physical edge indices.
    ///
    /// Examples
    /// --------
    /// >>> hep.diagram.DiagramStyle(show_edge_index=True).show_edge_index
    /// True
    show_edge_index: Option<bool>,
    /// Show the physical vertex indices.
    ///
    /// Examples
    /// --------
    /// >>> hep.diagram.DiagramStyle(show_node_index=True).show_node_index
    /// True
    show_node_index: Option<bool>,
    /// Show diagram half-edge IDs ``h_k`` beside every half-edge.
    ///
    /// Examples
    /// --------
    /// >>> hep.diagram.DiagramStyle(show_half_edge_index=True).show_half_edge_index
    /// True
    show_half_edge_index: Option<bool>,
    /// Show canonical Lorentz, spinor and color indices beside every half-edge.
    ///
    /// Examples
    /// --------
    /// >>> hep.diagram.DiagramStyle(show_tensor_indices=True).show_tensor_indices
    /// True
    show_tensor_indices: Option<bool>,
    /// Tensor display that prints half-edge tensor indices, exactly as it
    /// prints the same indices in a tensor; None follows the render request.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import DisplaySettings
    /// >>> style = hep.diagram.DiagramStyle(tensor_settings=DisplaySettings(index_style="graph"))
    /// >>> style.tensor_settings.index_style
    /// 'graph'
    tensor_settings: Option<DisplaySettings>,
    /// Index style of half-edge tensor indices, ``"alphabet"``, ``"graph"`` or
    /// ``"raw"``; overrides ``tensor_settings``.
    ///
    /// Examples
    /// --------
    /// >>> hep.diagram.DiagramStyle(index_style="raw").index_style
    /// 'raw'
    index_style: Option<String>,
    /// Show the representation and dimension of half-edge tensor indices;
    /// overrides ``tensor_settings``.
    ///
    /// Examples
    /// --------
    /// >>> hep.diagram.DiagramStyle(show_dimensions=True).show_dimensions
    /// True
    show_dimensions: Option<bool>,
    /// Draw momentum arrows beside particle lines.
    ///
    /// Examples
    /// --------
    /// >>> hep.diagram.DiagramStyle(momentum_arrows=True).momentum_arrows
    /// True
    momentum_arrows: Option<bool>,
    /// Separate the incoming states of a cross-section drawing.
    ///
    /// Examples
    /// --------
    /// >>> hep.diagram.DiagramStyle(split_initial_state=True).split_initial_state
    /// True
    split_initial_state: Option<bool>,
    /// Draw vertical cobalt-blue initial-state seam rays on opened cross-sections.
    ///
    /// Examples
    /// --------
    /// >>> hep.diagram.DiagramStyle(show_seam_cuts=True).show_seam_cuts
    /// True
    show_seam_cuts: Option<bool>,
    /// Render periodic cross-section diagrams on the canonical conformal annulus.
    ///
    /// Examples
    /// --------
    /// >>> hep.diagram.DiagramStyle(annulus=True).annulus
    /// True
    annulus: Option<bool>,
    /// Uniform external half-edge length scale (`impred-external-length`).
    ///
    /// Examples
    /// --------
    /// >>> hep.diagram.DiagramStyle(external_length=2.0).external_length
    /// 2.0
    external_length: Option<f64>,
    /// Index of a physical cut in ``diagram.cuts`` to overlay with L/R vertices and cut ray.
    ///
    /// Examples
    /// --------
    /// >>> hep.diagram.DiagramStyle(cut=0).cut
    /// 0
    cut: Option<usize>,
    /// Explicit physical edge IDs to cut with Option A bare split and a declarative cut ray.
    ///
    /// Examples
    /// --------
    /// >>> hep.diagram.DiagramStyle(cut_edges=[1, 2]).cut_edges
    /// [1, 2]
    cut_edges: Option<Vec<usize>>,
    /// Show vertex, edge and half-edge indices unless individually overridden.
    ///
    /// Examples
    /// --------
    /// >>> hep.diagram.DiagramStyle(debug=True).debug
    /// True
    debug: Option<bool>,
}
/// One argument of [`PyDiagramStyle::replace`]: omitted, it keeps its field;
/// an explicit `None` clears the field, and any other value sets it.
#[derive(Clone, Debug, Default, PartialEq)]
enum Replacement<T> {
    #[default]
    Keep,
    Clear,
    Set(T),
}

impl<T> Replacement<T> {
    /// Apply this replacement to `field`, returning whether it was replaced.
    fn apply(self, field: &mut Option<T>) -> bool {
        match self {
            Self::Keep => false,
            Self::Clear => {
                *field = None;
                true
            }
            Self::Set(value) => {
                *field = Some(value);
                true
            }
        }
    }
}

impl<'a, 'py, T: FromPyObjectOwned<'py>> FromPyObject<'a, 'py> for Replacement<T> {
    type Error = PyErr;

    fn extract(value: Borrowed<'a, 'py, PyAny>) -> Result<Self, Self::Error> {
        if value.is_none() {
            Ok(Self::Clear)
        } else {
            value.extract().map(Self::Set).map_err(Into::into)
        }
    }
}

/// Stub defaults render through Python; the stub then marks an omitted
/// argument with `...` (see `stubs::normalize_defaults`).
#[cfg(feature = "python-stubs")]
impl<'py, T: IntoPyObject<'py>> IntoPyObject<'py> for Replacement<T> {
    type Target = PyAny;
    type Output = Bound<'py, PyAny>;
    type Error = PyErr;

    fn into_pyobject(self, py: Python<'py>) -> Result<Self::Output, Self::Error> {
        match self {
            Self::Keep => Ok(py.Ellipsis().into_bound(py)),
            Self::Clear => Ok(py.None().into_bound(py)),
            Self::Set(value) => value.into_bound_py_any(py),
        }
    }
}

#[cfg(feature = "python-stubs")]
impl<T: PyStubType> PyStubType for Replacement<T> {
    fn type_output() -> TypeInfo {
        Option::<T>::type_output()
    }

    fn type_input() -> TypeInfo {
        Option::<T>::type_input()
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[pymethods]
impl PyDiagramStyle {
    /// Select physics presentation without changing graph layout or drawing settings.
    ///
    /// Examples
    /// --------
    /// >>> style = hep.diagram.DiagramStyle(show_particle=False, show_momentum=True)
    ///
    /// Parameters
    /// ----------
    /// show_particle : bool or None, optional
    ///     Show particle labels; None preserves the renderer default.
    /// show_momentum : bool or None, optional
    ///     Show momentum labels; None follows the render request.
    /// show_edge_index : bool or None, optional
    ///     Show the physical edge indices.
    /// show_node_index : bool or None, optional
    ///     Show the physical vertex indices.
    /// show_half_edge_index : bool or None, optional
    ///     Show diagram half-edge IDs ``h_k`` beside every half-edge.
    /// show_tensor_indices : bool or None, optional
    ///     Show canonical Lorentz, spinor and color indices beside every half-edge;
    ///     with ``show_half_edge_index`` they read ``h_k : mu, a``.
    /// tensor_settings : DisplaySettings or None, optional
    ///     Tensor display that prints half-edge tensor indices; None follows the
    ///     render request.
    /// index_style : str or None, optional
    ///     Index style of half-edge tensor indices, ``"alphabet"``, ``"graph"`` or
    ///     ``"raw"``; overrides ``tensor_settings``.
    /// show_dimensions : bool or None, optional
    ///     Show the representation and dimension of half-edge tensor indices;
    ///     overrides ``tensor_settings``.
    /// momentum_arrows : bool or None, optional
    ///     Draw momentum arrows beside particle lines.
    /// split_initial_state : bool or None, optional
    ///     Separate the incoming states of a cross-section drawing.
    /// show_seam_cuts : bool or None, optional
    ///     Draw vertical cobalt-blue initial-state seam rays on opened cross-sections.
    /// annulus : bool or None, optional
    ///     Render periodic cross-section diagrams on the canonical conformal annulus.
    /// external_length : float or None, optional
    ///     Uniform external half-edge length scale (`impred-external-length`).
    /// cut : int or None, optional
    ///     Index of a physical cut in ``diagram.cuts`` to draw with L/R vertices and cut ray.
    /// cut_edges : list[int] or None, optional
    ///     Explicit physical edge IDs to cut with Option A bare split and a declarative cut ray.
    /// debug : bool or None, optional
    ///     Show vertex, edge and half-edge indices unless individually overridden.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If ``index_style`` is not a supported index style or
    ///     ``external_length`` is not a finite positive number.
    #[new]
    #[pyo3(signature=(*,show_particle=None,show_momentum=None,show_edge_index=None,show_node_index=None,show_half_edge_index=None,show_tensor_indices=None,tensor_settings=None,index_style=None,show_dimensions=None,momentum_arrows=None,split_initial_state=None,show_seam_cuts=None,annulus=None,external_length=None,cut=None,cut_edges=None,debug=None))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        show_particle: Option<bool>,
        show_momentum: Option<bool>,
        show_edge_index: Option<bool>,
        show_node_index: Option<bool>,
        show_half_edge_index: Option<bool>,
        show_tensor_indices: Option<bool>,
        tensor_settings: Option<DisplaySettings>,
        index_style: Option<String>,
        show_dimensions: Option<bool>,
        momentum_arrows: Option<bool>,
        split_initial_state: Option<bool>,
        show_seam_cuts: Option<bool>,
        annulus: Option<bool>,
        external_length: Option<f64>,
        cut: Option<usize>,
        cut_edges: Option<Vec<usize>>,
        debug: Option<bool>,
    ) -> PyResult<Self> {
        if let Some(len) = external_length
            && !(len.is_finite() && len > 0.0)
        {
            return Err(PyValueError::new_err(
                "external_length must be a finite positive number",
            ));
        }
        Self::validate_index_style(index_style.as_deref())?;
        Ok(Self {
            show_particle,
            show_momentum,
            show_edge_index,
            show_node_index,
            show_half_edge_index,
            show_tensor_indices,
            tensor_settings,
            index_style,
            show_dimensions,
            momentum_arrows,
            split_initial_state,
            show_seam_cuts,
            annulus,
            external_length,
            cut,
            cut_edges,
            debug,
        })
    }
    /// Return a copy of this style with the provided fields replaced.
    ///
    /// An omitted argument keeps its field, an explicit ``None`` clears it to
    /// the renderer default, and any other value sets it.
    ///
    /// Examples
    /// --------
    /// >>> style = hep.diagram.DiagramStyle(show_momentum=False).replace(show_momentum=True)
    /// >>> style.show_momentum
    /// True
    /// >>> raw = hep.diagram.DiagramStyle(index_style="raw", show_dimensions=True)
    /// >>> cleared = raw.replace(index_style=None)
    /// >>> cleared.index_style is None, cleared.show_dimensions
    /// (True, True)
    ///
    /// Parameters
    /// ----------
    /// show_particle : bool or None, optional
    ///     Override whether particle symbols are drawn on edges.
    /// show_momentum : bool or None, optional
    ///     Override whether routed momentum labels are drawn on edges.
    /// show_edge_index : bool or None, optional
    ///     Override whether internal/external edge indices are shown.
    /// show_node_index : bool or None, optional
    ///     Override whether vertex indices are shown.
    /// show_half_edge_index : bool or None, optional
    ///     Override whether half-edge IDs are shown.
    /// show_tensor_indices : bool or None, optional
    ///     Override whether half-edge tensor indices are shown.
    /// tensor_settings : DisplaySettings or None, optional
    ///     Override the tensor display that prints half-edge tensor indices.
    /// index_style : str or None, optional
    ///     Override the index style of half-edge tensor indices.
    /// show_dimensions : bool or None, optional
    ///     Override whether half-edge tensor indices show their dimensions.
    /// momentum_arrows : bool or None, optional
    ///     Override whether momentum arrows accompany momentum labels.
    /// split_initial_state : bool or None, optional
    ///     Override whether sewn initial-state edges are split at left/right seams.
    /// show_seam_cuts : bool or None, optional
    ///     Override whether blue initial-state seam cut lines are drawn.
    /// annulus : bool or None, optional
    ///     Override whether split cross sections are conformally wrapped onto an annulus.
    /// external_length : float or None, optional
    ///     Override the positive external leg length in layout units.
    /// cut : int or None, optional
    ///     Highlight the physical cut with this index (clears ``cut_edges``).
    /// cut_edges : list[int] or None, optional
    ///     Highlight an explicit list of edge indices as a cut (clears ``cut``).
    /// debug : bool or None, optional
    ///     Override debug overlay display (vertex, edge and half-edge indices).
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If ``index_style`` is not a supported index style or
    ///     ``external_length`` is not a finite positive number.
    #[pyo3(signature = (
        *,
        show_particle=Replacement::Keep,
        show_momentum=Replacement::Keep,
        show_edge_index=Replacement::Keep,
        show_node_index=Replacement::Keep,
        show_half_edge_index=Replacement::Keep,
        show_tensor_indices=Replacement::Keep,
        tensor_settings=Replacement::Keep,
        index_style=Replacement::Keep,
        show_dimensions=Replacement::Keep,
        momentum_arrows=Replacement::Keep,
        split_initial_state=Replacement::Keep,
        show_seam_cuts=Replacement::Keep,
        annulus=Replacement::Keep,
        external_length=Replacement::Keep,
        cut=Replacement::Keep,
        cut_edges=Replacement::Keep,
        debug=Replacement::Keep,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn replace(
        &self,
        show_particle: Replacement<bool>,
        show_momentum: Replacement<bool>,
        show_edge_index: Replacement<bool>,
        show_node_index: Replacement<bool>,
        show_half_edge_index: Replacement<bool>,
        show_tensor_indices: Replacement<bool>,
        tensor_settings: Replacement<DisplaySettings>,
        index_style: Replacement<String>,
        show_dimensions: Replacement<bool>,
        momentum_arrows: Replacement<bool>,
        split_initial_state: Replacement<bool>,
        show_seam_cuts: Replacement<bool>,
        annulus: Replacement<bool>,
        external_length: Replacement<f64>,
        cut: Replacement<usize>,
        cut_edges: Replacement<Vec<usize>>,
        debug: Replacement<bool>,
    ) -> PyResult<Self> {
        if let Replacement::Set(len) = external_length
            && (!len.is_finite() || len <= 0.0)
        {
            return Err(PyValueError::new_err(
                "external_length must be finite and positive",
            ));
        }
        if let Replacement::Set(style) = &index_style {
            Self::validate_index_style(Some(style))?;
        }
        let mut copy = self.clone();
        show_particle.apply(&mut copy.show_particle);
        show_momentum.apply(&mut copy.show_momentum);
        show_edge_index.apply(&mut copy.show_edge_index);
        show_node_index.apply(&mut copy.show_node_index);
        show_half_edge_index.apply(&mut copy.show_half_edge_index);
        show_tensor_indices.apply(&mut copy.show_tensor_indices);
        tensor_settings.apply(&mut copy.tensor_settings);
        index_style.apply(&mut copy.index_style);
        show_dimensions.apply(&mut copy.show_dimensions);
        momentum_arrows.apply(&mut copy.momentum_arrows);
        split_initial_state.apply(&mut copy.split_initial_state);
        show_seam_cuts.apply(&mut copy.show_seam_cuts);
        annulus.apply(&mut copy.annulus);
        external_length.apply(&mut copy.external_length);
        // A new cut replaces the other kind; clearing one keeps the other.
        if cut.apply(&mut copy.cut) && copy.cut.is_some() {
            copy.cut_edges = None;
        }
        if cut_edges.apply(&mut copy.cut_edges) && copy.cut_edges.is_some() {
            copy.cut = None;
        }
        debug.apply(&mut copy.debug);
        Ok(copy)
    }

    /// Preset for canonical conformal annulus rendering.
    ///
    /// Examples
    /// --------
    /// >>> style = hep.diagram.DiagramStyle.preset_annulus()
    /// >>> style.annulus
    /// True
    #[staticmethod]
    fn preset_annulus() -> Self {
        Self {
            annulus: Some(true),
            ..Self::default()
        }
    }

    /// Preset showing vertex and edge indices for debugging.
    ///
    /// Examples
    /// --------
    /// >>> style = hep.diagram.DiagramStyle.preset_debug()
    /// >>> style.debug
    /// True
    #[staticmethod]
    fn preset_debug() -> Self {
        Self {
            debug: Some(true),
            ..Self::default()
        }
    }

    /// Summarize the explicitly selected physics options.
    ///
    /// Examples
    /// --------
    /// >>> repr(hep.diagram.DiagramStyle())
    /// 'DiagramStyle()'
    /// >>> repr(hep.diagram.DiagramStyle(index_style="graph", show_dimensions=True))
    /// "DiagramStyle(show_dimensions=True, index_style='graph')"
    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let mut fields = [
            ("show_particle", self.show_particle),
            ("show_momentum", self.show_momentum),
            ("show_edge_index", self.show_edge_index),
            ("show_node_index", self.show_node_index),
            ("show_half_edge_index", self.show_half_edge_index),
            ("show_tensor_indices", self.show_tensor_indices),
            ("show_dimensions", self.show_dimensions),
            ("momentum_arrows", self.momentum_arrows),
            ("split_initial_state", self.split_initial_state),
            ("show_seam_cuts", self.show_seam_cuts),
            ("annulus", self.annulus),
            ("debug", self.debug),
        ]
        .into_iter()
        .filter_map(|(name, value)| {
            value.map(|value| format!("{name}={}", if value { "True" } else { "False" }))
        })
        .collect::<Vec<_>>();
        if let Some(len) = self.external_length {
            fields.push(format!("external_length={len}"));
        }
        if let Some(cut) = self.cut {
            fields.push(format!("cut={cut}"));
        }
        if let Some(cut_edges) = &self.cut_edges {
            fields.push(format!("cut_edges={cut_edges:?}"));
        }
        if let Some(style) = &self.index_style {
            fields.push(format!("index_style={}", style.into_pyobject(py)?.repr()?));
        }
        if let Some(settings) = &self.tensor_settings {
            let settings = Bound::new(py, settings.clone())?;
            fields.push(format!("tensor_settings={}", settings.repr()?));
        }
        Ok(format!("DiagramStyle({})", fields.join(", ")))
    }
}
impl PyDiagramStyle {
    pub(crate) fn resolve(settings: Option<&Self>, momenta: bool) -> SceneOptions {
        Self::resolve_over(
            settings,
            SceneOptions {
                momentum_arrows: momenta,
                ..SceneOptions::default()
            },
        )
    }

    /// Apply the fields `settings` sets over a view's own defaults `base`.
    pub(crate) fn resolve_over(settings: Option<&Self>, base: SceneOptions) -> SceneOptions {
        let empty = Self::default();
        let s = settings.unwrap_or(&empty);
        // Half-edge indices print with these tensor settings; the index style and
        // dimensions override them.
        let mut tensor_display = s.tensor_settings.as_ref().map_or_else(
            || base.tensor_display.clone(),
            |settings| settings.as_core().clone(),
        );
        if let Some(style) = &s.index_style {
            tensor_display.index_style.clone_from(style);
        }
        if let Some(show_dimensions) = s.show_dimensions {
            tensor_display.show_dimensions = show_dimensions;
        }
        SceneOptions {
            momentum_arrows: s.momentum_arrows.unwrap_or(base.momentum_arrows),
            show_momentum: s.show_momentum.or(base.show_momentum),
            show_particle: s.show_particle.unwrap_or(base.show_particle),
            show_edge_index: s
                .show_edge_index
                .or(s.debug)
                .unwrap_or(base.show_edge_index),
            show_node_index: s
                .show_node_index
                .or(s.debug)
                .unwrap_or(base.show_node_index),
            show_half_edge_index: s
                .show_half_edge_index
                .or(s.debug)
                .unwrap_or(base.show_half_edge_index),
            show_tensor_indices: s.show_tensor_indices.unwrap_or(base.show_tensor_indices),
            tensor_display,
            split_initial_state: s.split_initial_state.unwrap_or(base.split_initial_state),
            show_seam_cuts: s.show_seam_cuts.unwrap_or(base.show_seam_cuts),
            annulus: s.annulus.unwrap_or(base.annulus),
            external_length: s.external_length.or(base.external_length),
            cut_index: s.cut.or(base.cut_index),
            cut_edges: s.cut_edges.clone().or(base.cut_edges),
            ..base
        }
    }

    /// Reject an unsupported index style, as tensor display settings do.
    fn validate_index_style(style: Option<&str>) -> PyResult<()> {
        style.map_or(Ok(()), |style| {
            TensorDisplaySettings::validate_index_style(style)
                .map_err(|error| PyValueError::new_err(error.to_string()))
        })
    }

    /// `style` with the tensor settings `settings` unless it selects its own, so
    /// that diagrams print half-edge indices as the terms beside them.
    pub(crate) fn with_tensor_defaults(
        style: Option<&Self>,
        settings: Option<&DisplaySettings>,
    ) -> Option<Self> {
        let Some(settings) = settings else {
            return style.cloned();
        };
        let mut style = style.cloned().unwrap_or_default();
        style
            .tensor_settings
            .get_or_insert_with(|| settings.clone());
        Some(style)
    }

    pub(crate) fn with_annulus(&self, annulus: bool) -> Self {
        let mut copy = self.clone();
        copy.annulus = Some(annulus);
        copy
    }

    pub(crate) fn with_cut(&self, cut: usize) -> Self {
        let mut copy = self.clone();
        copy.cut = Some(cut);
        copy.cut_edges = None;
        copy
    }

    pub(crate) fn clear_cuts(&self) -> Self {
        let mut copy = self.clone();
        copy.cut = None;
        copy.cut_edges = None;
        copy
    }

    pub(crate) fn apply_view(style: Option<&Self>, view: Option<&str>) -> PyResult<Option<Self>> {
        let Some(view) = view else {
            return Ok(style.cloned());
        };
        let annulus = match view.to_ascii_lowercase().as_str() {
            "strip" | "flat" => false,
            "annulus" => true,
            other => {
                return Err(PyValueError::new_err(format!(
                    "unsupported view {other:?}; expected 'strip' or 'annulus'"
                )));
            }
        };
        Ok(Some(
            style.cloned().unwrap_or_default().with_annulus(annulus),
        ))
    }
}
pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PyDiagramStyle>()
}

#[cfg(test)]
mod tests {
    use feynkit_graph::SceneOptions;
    use idenso::display::TensorDisplaySettings;
    use pyo3::types::{PyAnyMethods, PyDict, PyDictMethods};
    use pyo3::{Bound, Python};
    use spynso3::display::DisplaySettings;

    use super::PyDiagramStyle;

    fn tensor_display(style: Option<&PyDiagramStyle>) -> TensorDisplaySettings {
        PyDiagramStyle::resolve_over(style, SceneOptions::default()).tensor_display
    }

    #[test]
    fn style_fields_refine_the_selected_tensor_settings() {
        assert_eq!(tensor_display(None), TensorDisplaySettings::default());
        let graph = DisplaySettings::from_core(TensorDisplaySettings {
            index_style: "graph".into(),
            show_dimensions: true,
            ..TensorDisplaySettings::default()
        });
        let style = PyDiagramStyle {
            tensor_settings: Some(graph.clone()),
            ..PyDiagramStyle::default()
        };
        assert_eq!(tensor_display(Some(&style)), *graph.as_core());
        let raw = PyDiagramStyle {
            index_style: Some("raw".into()),
            show_dimensions: Some(false),
            ..style
        };
        let resolved = tensor_display(Some(&raw));
        assert_eq!(
            (resolved.index_style.as_str(), resolved.show_dimensions),
            ("raw", false)
        );
    }

    #[test]
    fn term_settings_default_only_unselected_tensor_settings() {
        let graph = DisplaySettings::from_core(TensorDisplaySettings {
            index_style: "graph".into(),
            ..TensorDisplaySettings::default()
        });
        let defaulted = PyDiagramStyle::with_tensor_defaults(None, Some(&graph));
        assert_eq!(tensor_display(defaulted.as_ref()).index_style, "graph");
        let raw = PyDiagramStyle {
            tensor_settings: Some(DisplaySettings::from_core(TensorDisplaySettings {
                index_style: "raw".into(),
                ..TensorDisplaySettings::default()
            })),
            ..PyDiagramStyle::default()
        };
        let kept = PyDiagramStyle::with_tensor_defaults(Some(&raw), Some(&graph));
        assert_eq!(tensor_display(kept.as_ref()).index_style, "raw");
        assert!(PyDiagramStyle::with_tensor_defaults(None, None).is_none());
    }

    /// `replace` keeps an omitted field, clears a field given `None` and sets
    /// one given a value, for the tensor fields as for the older ones.
    #[test]
    fn replace_tells_omitted_arguments_from_none() {
        Python::initialize();
        Python::attach(|py| {
            let style = Bound::new(
                py,
                PyDiagramStyle {
                    show_momentum: Some(false),
                    index_style: Some("raw".into()),
                    show_dimensions: Some(true),
                    cut: Some(1),
                    ..PyDiagramStyle::default()
                },
            )
            .unwrap();
            let replace = |changes: &Bound<'_, PyDict>| {
                style
                    .call_method("replace", (), Some(changes))
                    .map(|replaced| replaced.extract::<PyDiagramStyle>().unwrap())
            };
            let kept = replace(&PyDict::new(py)).unwrap();
            assert_eq!(kept.show_momentum, Some(false));
            assert_eq!(kept.index_style.as_deref(), Some("raw"));
            assert_eq!(kept.show_dimensions, Some(true));
            assert_eq!(kept.cut, Some(1));

            let changes = PyDict::new(py);
            for name in ["show_momentum", "index_style", "cut"] {
                changes.set_item(name, py.None()).unwrap();
            }
            let cleared = replace(&changes).unwrap();
            assert_eq!(cleared.show_momentum, None);
            assert_eq!(cleared.index_style, None);
            assert_eq!(cleared.show_dimensions, Some(true));
            assert_eq!(cleared.cut, None);

            let changes = PyDict::new(py);
            changes.set_item("show_dimensions", false).unwrap();
            changes.set_item("cut_edges", vec![2_usize, 3]).unwrap();
            let set = replace(&changes).unwrap();
            assert_eq!(set.show_dimensions, Some(false));
            assert_eq!(set.index_style.as_deref(), Some("raw"));
            assert_eq!(set.cut_edges, Some(vec![2, 3]));
            assert_eq!(set.cut, None);

            let changes = PyDict::new(py);
            changes.set_item("index_style", "greek").unwrap();
            assert!(replace(&changes).is_err());
        });
    }
}
