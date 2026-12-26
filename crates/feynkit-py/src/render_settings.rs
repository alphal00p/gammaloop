//! Physics presentation options, independent of generic graph rendering.
use feynkit_graph::SceneOptions;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::{gen_stub_pyclass, gen_stub_pymethods};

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
    /// Show both vertex and edge indices unless individually overridden.
    ///
    /// Examples
    /// --------
    /// >>> hep.diagram.DiagramStyle(debug=True).debug
    /// True
    debug: Option<bool>,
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
    ///     Show both vertex and edge indices unless individually overridden.
    #[new]
    #[pyo3(signature=(*,show_particle=None,show_momentum=None,show_edge_index=None,show_node_index=None,momentum_arrows=None,split_initial_state=None,show_seam_cuts=None,annulus=None,external_length=None,cut=None,cut_edges=None,debug=None))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        show_particle: Option<bool>,
        show_momentum: Option<bool>,
        show_edge_index: Option<bool>,
        show_node_index: Option<bool>,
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
        Ok(Self {
            show_particle,
            show_momentum,
            show_edge_index,
            show_node_index,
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
    /// Examples
    /// --------
    /// >>> style = hep.diagram.DiagramStyle(show_momentum=False).replace(show_momentum=True)
    /// >>> style.show_momentum
    /// True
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
    ///     Override debug overlay display (vertex and edge indices).
    #[pyo3(signature = (
        *,
        show_particle=None,
        show_momentum=None,
        show_edge_index=None,
        show_node_index=None,
        momentum_arrows=None,
        split_initial_state=None,
        show_seam_cuts=None,
        annulus=None,
        external_length=None,
        cut=None,
        cut_edges=None,
        debug=None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn replace(
        &self,
        show_particle: Option<bool>,
        show_momentum: Option<bool>,
        show_edge_index: Option<bool>,
        show_node_index: Option<bool>,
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
            && (!len.is_finite() || len <= 0.0)
        {
            return Err(PyValueError::new_err(
                "external_length must be finite and positive",
            ));
        }
        let mut copy = self.clone();
        if show_particle.is_some() {
            copy.show_particle = show_particle;
        }
        if show_momentum.is_some() {
            copy.show_momentum = show_momentum;
        }
        if show_edge_index.is_some() {
            copy.show_edge_index = show_edge_index;
        }
        if show_node_index.is_some() {
            copy.show_node_index = show_node_index;
        }
        if momentum_arrows.is_some() {
            copy.momentum_arrows = momentum_arrows;
        }
        if split_initial_state.is_some() {
            copy.split_initial_state = split_initial_state;
        }
        if show_seam_cuts.is_some() {
            copy.show_seam_cuts = show_seam_cuts;
        }
        if annulus.is_some() {
            copy.annulus = annulus;
        }
        if external_length.is_some() {
            copy.external_length = external_length;
        }
        if cut.is_some() {
            copy.cut = cut;
            copy.cut_edges = None;
        }
        if cut_edges.is_some() {
            copy.cut_edges = cut_edges;
            copy.cut = None;
        }
        if debug.is_some() {
            copy.debug = debug;
        }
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
    fn __repr__(&self) -> String {
        let mut fields = [
            ("show_particle", self.show_particle),
            ("show_momentum", self.show_momentum),
            ("show_edge_index", self.show_edge_index),
            ("show_node_index", self.show_node_index),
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
        format!("DiagramStyle({})", fields.join(", "))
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
            split_initial_state: s.split_initial_state.unwrap_or(base.split_initial_state),
            show_seam_cuts: s.show_seam_cuts.unwrap_or(base.show_seam_cuts),
            annulus: s.annulus.unwrap_or(base.annulus),
            external_length: s.external_length.or(base.external_length),
            cut_index: s.cut.or(base.cut_index),
            cut_edges: s.cut_edges.clone().or(base.cut_edges),
            ..base
        }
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
