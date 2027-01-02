//! Native tensor presentation shared by Python and other Community extensions.
//!
//! Borrow expressions with [`atom_to_html`] or typed tensors with
//! [`structured_to_html`]; these examples avoid Python module lookup and tensor
//! inference. [`format_atom`] supplies the same default plain notation.

use linnet_render_py::PyErrExt;
use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap, HashMap, HashSet};
use std::fmt::Write;
use std::sync::Arc;
use symbolica_notation::Notation;

use linnet_render_py::data_assets::STIX_TWO_MATH_LICENSE;
use linnet_render_py::typst_export;
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::types::{PyAny, PyAnyMethods, PyDictMethods, PyModule, PyModuleMethods, PyTypeMethods};
use pyo3::types::{PyBytes, PyDict};
use pyo3::{
    Bound, IntoPyObject, Py, PyRef, PyResult, Python, pyclass, pyfunction, pymethods,
    wrap_pyfunction,
};
use spenso::algebra::complex::RealOrComplexRef;
use spenso::iterators::IteratableTensor;
use spenso::network::tags;
use spenso::structure::TensorDataLayout;
use spenso::structure::partial::PartialStructureExt;
use spenso::structure::representation::{IndexPalette, IndexRow, RepName};
use spenso::structure::slot::IsAbstractSlot;
use spenso::tensors::complex::RealOrComplexTensor;
use spenso::tensors::data::{DataTensor, GetTensorData};
use spenso::tensors::parametric::{AtomViewOrConcrete, ParamOrConcrete};
use spenso_macros::track_usage;
use symbolica::api::python::{FormattedOutputBackend, PythonExpression, PythonFormattedOutput};
use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::printer::{AnsiHtmlFormatter, ColorMode, PrintRole, RenderExt, RenderOptions};
use symbolica_typst_plugin::payload;
use symbolica_typst_plugin::payload::AttachmentSet;
use tabled::builder::Builder;
use tabled::settings::{Alignment, Style};

use crate::Spensor;
use idenso::display::{IndexAliases, TensorDisplayMode, TensorDisplaySettings, TensorNotation};
use idenso::tensor::{SymbolicTensor, composition};
use spenso::structure::partial::PartialStructure;

#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::{gen_stub_pyclass, gen_stub_pyfunction, gen_stub_pymethods};

const RENDER_TYP: &str = include_str!("../typst/render.typ");
const NOTATION_TYP: &str = include_str!("../typst/notation.typ");
/// Shared math font and layout for notebook expressions and embedded consumers.
///
/// [`atom_to_html`] demonstrates a complete fragment that already includes this style.
pub const NOTEBOOK_STYLE: &str = concat!(
    include_str!("../typst/notebook-font.css"),
    include_str!("../typst/notebook.css")
);

mod explorer;
pub(crate) mod library;
pub(crate) mod metadata;
pub(crate) mod network;
pub(crate) mod paging;

/// Immutable presentation options for tensor notation and component displays.
///
/// Formatting does not change indices, tensor algebra, or component order.
/// The defaults use representation-specific index alphabets and an interactive
/// component explorer. The direct MathML pager supports rich layouts and gaps;
/// static Typst/plain source supports ports layout. HTML uses direct MathML;
/// customizable Typst projects and SVG exports retain the Typst notation backend.
///
/// Examples
/// --------
/// >>> from symbolica.community.tensor import DisplaySettings
/// >>> settings = DisplaySettings(component_style="array", index_style="alphabet")
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    frozen,
    from_py_object,
    name = "DisplaySettings",
    module = "symbolica.community.tensor"
)]
#[derive(Clone, Debug, Default, PartialEq)]
pub struct DisplaySettings {
    // Every display formats through Idenso's settings, aliases and printer;
    // this class only owns their Python interface.
    pub(crate) inner: TensorDisplaySettings,
}

impl DisplaySettings {
    /// The validated settings that Idenso's printers and other Community
    /// extensions, such as FeynKit's diagram labels, format with.
    ///
    /// ```
    /// use spynso3::display::DisplaySettings;
    ///
    /// assert_eq!(DisplaySettings::default().as_core().index_style, "alphabet");
    /// ```
    #[must_use]
    pub fn as_core(&self) -> &TensorDisplaySettings {
        &self.inner
    }

    /// Present settings chosen in Rust to Python. The caller validates them; see
    /// [`TensorDisplaySettings::validate`].
    ///
    /// ```
    /// use idenso::display::TensorDisplaySettings;
    /// use spynso3::display::DisplaySettings;
    ///
    /// let core = TensorDisplaySettings { index_style: "graph".to_owned(), ..Default::default() };
    /// assert_eq!(DisplaySettings::from_core(core.clone()).as_core(), &core);
    /// ```
    #[must_use]
    pub fn from_core(core: TensorDisplaySettings) -> Self {
        Self { inner: core }
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[pymethods]
impl DisplaySettings {
    /// Choose tensor notation, index labels, and component presentation.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import DisplaySettings
    /// >>> settings = DisplaySettings(component_style="array", tensor_view="matrix")
    ///
    /// Parameters
    /// ----------
    /// tensor_layout : str, default "ports"
    ///     Rich layout: "ports" places indices by tensor axes; "schoonschip"
    ///     uses compact contracted-vector notation; "call" uses function-call notation.
    /// show_dimensions : bool, default False
    ///     Include representation dimensions in index notation and scalar invariants.
    ///     Invariants then show their degree and representation, such as C_2(F_3).
    /// parentheses : bool, default True
    ///     Include the optional grouping parentheses used by tensor notation.
    /// commas : bool or None, default None
    ///     Show comma separators. None follows the layout: enabled for "call",
    ///     disabled otherwise.
    /// symbol_scripts : bool, default True
    ///     Render index and component information using symbol scripts where supported.
    /// index_gap : str, default "0.08em"
    ///     Spacing between rendered indices, as a finite length using
    ///     pt, mm, cm, in, em, or %.
    ///     Tensor notation in HTML uses Symbolica's own spacing.
    /// factor_gap : str, default "0.12em"
    ///     Spacing between rendered factors, using the same length units as index_gap.
    ///     Tensor notation in HTML uses Symbolica's own spacing.
    /// index_style : str, default "alphabet"
    ///     "alphabet" assigns representation-specific letters to generated indices;
    ///     "graph" shows graph identities; "raw" retains the original labels.
    /// component_style : str, default "superscript"
    ///     Concrete component labels: "superscript" for A(x,7)^{0,1},
    ///     or "array" for A(x,7)[0,1]. Scalar arguments stay in parentheses.
    /// tensor_view : str, default "interactive"
    ///     Concrete-tensor HTML: "interactive" provides a component explorer with
    ///     a Memory grid / Matrix toggle; "matrix" selects static mathematical output.
    ///
    /// invariant_style : {"compact", "explicit"}, default "compact"
    ///     Compact quadratic color notation uses C_F, C_A and T_R. Explicit
    ///     notation uses C_2(F), C_2(A) and I_2(F). Both use C_k(R), I_k(R)
    ///     and G_k(R, S) for higher invariants. show_dimensions adds the
    ///     dimension to each representation label and disables quadratic aliases.
    ///     Older scalar symbols have no representation dimension to display.
    ///
    /// Returns
    /// -------
    /// DisplaySettings
    ///     Immutable settings to pass to formatting methods.
    ///
    /// Notes
    /// -----
    /// The tensor_view option affects concrete tensor HTML, not symbolic
    /// TensorExpression algebra or TensorNetwork graph rendering. The labels
    /// of a TensorNetwork graph use the other options.
    #[new]
    #[pyo3(signature = (
        tensor_layout = "ports",
        show_dimensions = false,
        parentheses = true,
        commas = None,
        symbol_scripts = true,
        index_gap = "0.08em",
        factor_gap = "0.12em",
        index_style = "alphabet",
        component_style = "superscript",
        tensor_view = "interactive",
        invariant_style = "compact",
    ))]
    #[allow(clippy::too_many_arguments)] // Each Python display setting is independently optional.
    fn new(
        tensor_layout: &str,
        show_dimensions: bool,
        parentheses: bool,
        commas: Option<bool>,
        symbol_scripts: bool,
        index_gap: &str,
        factor_gap: &str,
        index_style: &str,
        component_style: &str,
        tensor_view: &str,
        invariant_style: &str,
    ) -> PyResult<Self> {
        let inner = TensorDisplaySettings {
            tensor_layout: tensor_layout.to_owned(),
            index_style: index_style.to_owned(),
            component_style: component_style.to_owned(),
            tensor_view: tensor_view.to_owned(),
            invariant_style: invariant_style.to_owned(),
            show_dimensions,
            parentheses,
            commas,
            symbol_scripts,
            index_gap: index_gap.to_owned(),
            factor_gap: factor_gap.to_owned(),
        };
        inner
            .validate()
            .map_err(|error| PyValueError::new_err(error.to_string()))?;
        Ok(Self { inner })
    }

    /// Select the ports tensor layout with default options.
    ///
    /// Returns
    /// -------
    /// DisplaySettings
    ///     Default presentation with this layout.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import DisplaySettings
    /// >>> DisplaySettings.ports().tensor_layout
    /// 'ports'
    #[staticmethod]
    fn ports() -> Self {
        Self::default()
    }

    /// Select the schoonschip tensor layout with default options.
    ///
    /// Returns
    /// -------
    /// DisplaySettings
    ///     Default presentation with this layout.
    ///
    /// Notes
    /// -----
    /// Use with rich HTML or SVG rendering. Plain and Typst source methods
    /// require ports layout.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import DisplaySettings
    /// >>> DisplaySettings.schoonschip().tensor_layout
    /// 'schoonschip'
    #[staticmethod]
    fn schoonschip() -> Self {
        Self::from_core(TensorDisplaySettings {
            tensor_layout: "schoonschip".to_owned(),
            ..TensorDisplaySettings::default()
        })
    }

    /// Select the call tensor layout with default options.
    ///
    /// Returns
    /// -------
    /// DisplaySettings
    ///     Default presentation with this layout; comma separators are enabled.
    ///
    /// Notes
    /// -----
    /// Use with rich HTML or SVG rendering. Plain and Typst source methods
    /// require ports layout.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import DisplaySettings
    /// >>> DisplaySettings.call().tensor_layout
    /// 'call'
    #[staticmethod]
    fn call() -> Self {
        Self::from_core(TensorDisplaySettings {
            tensor_layout: "call".to_owned(),
            commas: Some(true),
            ..TensorDisplaySettings::default()
        })
    }

    /// Rich layout: "ports" places indices by tensor axes; "schoonschip"
    ///
    /// Returns
    /// -------
    /// str
    ///     Rich layout: "ports" places indices by tensor axes; "schoonschip"
    ///     uses compact contracted-vector notation; "call" uses function-call notation.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import DisplaySettings
    /// >>> value = DisplaySettings().tensor_layout
    #[getter]
    fn tensor_layout(&self) -> &str {
        &self.inner.tensor_layout
    }

    /// "alphabet" assigns representation-specific letters to generated indices;
    ///
    /// Returns
    /// -------
    /// str
    ///     "alphabet" assigns representation-specific letters to generated indices;
    ///     "graph" shows graph identities; "raw" retains the original labels.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import DisplaySettings
    /// >>> value = DisplaySettings().index_style
    #[getter]
    fn index_style(&self) -> &str {
        &self.inner.index_style
    }

    /// Concrete component labels: "superscript" for A(x,7)^{0,1},
    ///
    /// Returns
    /// -------
    /// str
    ///     Concrete component labels: "superscript" for A(x,7)^{0,1},
    ///     or "array" for A(x,7)[0,1]. Scalar arguments stay in parentheses.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import DisplaySettings
    /// >>> value = DisplaySettings().component_style
    #[getter]
    fn component_style(&self) -> &str {
        &self.inner.component_style
    }

    /// Concrete-tensor HTML: "interactive" provides a component explorer with
    ///
    /// Returns
    /// -------
    /// str
    ///     Concrete-tensor HTML: "interactive" provides a component explorer with
    ///     a Memory grid / Matrix toggle; "matrix" selects static mathematical output.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import DisplaySettings
    /// >>> value = DisplaySettings().tensor_view
    #[getter]
    fn tensor_view(&self) -> &str {
        &self.inner.tensor_view
    }

    /// Choose compact or degree-explicit scalar invariant notation.
    ///
    /// Returns
    /// -------
    /// str
    ///     "compact" uses C_F, C_A and T_R for the quadratic color invariants;
    ///     "explicit" uses C_2(F), C_2(A) and I_2(F). Higher degrees use
    ///     C_k(R), I_k(R) and G_k(R, S) in either style.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import DisplaySettings
    /// >>> DisplaySettings(invariant_style="explicit").invariant_style
    /// 'explicit'
    #[getter]
    fn invariant_style(&self) -> &str {
        &self.inner.invariant_style
    }

    /// Include representation dimensions in index notation.
    ///
    /// Returns
    /// -------
    /// bool
    ///     Include representation dimensions in index notation and scalar invariants.
    ///     Invariants then show their degree and representation, such as C_2(F_3).
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import DisplaySettings
    /// >>> value = DisplaySettings().show_dimensions
    #[getter]
    fn show_dimensions(&self) -> bool {
        self.inner.show_dimensions
    }

    /// Include the optional grouping parentheses used by tensor notation.
    ///
    /// Returns
    /// -------
    /// bool
    ///     Include the optional grouping parentheses used by tensor notation.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import DisplaySettings
    /// >>> value = DisplaySettings().parentheses
    #[getter]
    fn parentheses(&self) -> bool {
        self.inner.parentheses
    }

    /// Show comma separators. None follows the layout: enabled for "call",
    ///
    /// Returns
    /// -------
    /// bool or None
    ///     Show comma separators. None follows the layout: enabled for "call",
    ///     disabled otherwise.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import DisplaySettings
    /// >>> value = DisplaySettings().commas
    #[getter]
    fn commas(&self) -> Option<bool> {
        self.inner.commas
    }

    /// Render index and component information using symbol scripts where supported.
    ///
    /// Returns
    /// -------
    /// bool
    ///     Render index and component information using symbol scripts where supported.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import DisplaySettings
    /// >>> value = DisplaySettings().symbol_scripts
    #[getter]
    fn symbol_scripts(&self) -> bool {
        self.inner.symbol_scripts
    }

    /// Spacing between rendered indices, as a finite length using
    ///
    /// Returns
    /// -------
    /// str
    ///     Spacing between rendered indices, as a finite length using
    ///     pt, mm, cm, in, em, or %.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import DisplaySettings
    /// >>> value = DisplaySettings().index_gap
    #[getter]
    fn index_gap(&self) -> &str {
        &self.inner.index_gap
    }

    /// Spacing between rendered factors, using the same length units as index_gap.
    ///
    /// Returns
    /// -------
    /// str
    ///     Spacing between rendered factors, using the same length units as index_gap.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import DisplaySettings
    /// >>> value = DisplaySettings().factor_gap
    #[getter]
    fn factor_gap(&self) -> &str {
        &self.inner.factor_gap
    }

    /// Return a readable object description for inspection.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import tensor as sp
    /// >>> settings = sp.DisplaySettings()
    /// >>> text = repr(settings)
    fn __repr__(self_: pyo3::PyRef<'_, Self>) -> PyResult<String> {
        let py = self_.py();
        let object = self_.into_pyobject(py)?;
        constructor_repr(
            object.as_any(),
            &[
                ("tensor_layout", "tensor_layout"),
                ("show_dimensions", "show_dimensions"),
                ("parentheses", "parentheses"),
                ("commas", "commas"),
                ("symbol_scripts", "symbol_scripts"),
                ("index_gap", "index_gap"),
                ("factor_gap", "factor_gap"),
                ("index_style", "index_style"),
                ("component_style", "component_style"),
                ("tensor_view", "tensor_view"),
                ("invariant_style", "invariant_style"),
            ],
        )
    }
}

/// Format settings through their public getters, using Python value syntax.
pub(crate) fn constructor_repr(
    value: &Bound<'_, PyAny>,
    fields: &[(&str, &str)],
) -> PyResult<String> {
    let name = value.get_type().name()?;
    let arguments = fields
        .iter()
        .map(|(parameter, attribute)| {
            Ok(format!(
                "{parameter}={}",
                value.getattr(*attribute)?.repr()?
            ))
        })
        .collect::<PyResult<Vec<_>>>()?;
    Ok(format!("{name}({})", arguments.join(", ")))
}

pub(crate) fn resolved_settings(
    show_dimensions: Option<bool>,
    settings: Option<&DisplaySettings>,
) -> DisplaySettings {
    let mut resolved = settings.cloned().unwrap_or_default();
    if let Some(show_dimensions) = show_dimensions {
        resolved.inner.show_dimensions = show_dimensions;
    }
    resolved
}

fn has_renderer_only_settings(settings: &DisplaySettings) -> bool {
    let defaults = TensorDisplaySettings::default();
    let settings = &settings.inner;
    settings.tensor_layout != defaults.tensor_layout
        || settings.index_gap != defaults.index_gap
        || settings.factor_gap != defaults.factor_gap
}

pub(crate) fn reject_renderer_only_settings(
    settings: &DisplaySettings,
    method: &str,
) -> PyResult<()> {
    if has_renderer_only_settings(settings) {
        return Err(PyValueError::new_err(format!(
            "{method} emits ports-style source; Schoonschip, call, and custom spacing layouts require to_html or to_svg"
        )));
    }
    Ok(())
}

pub(crate) fn validate_plain_source_settings(settings: &DisplaySettings) -> PyResult<()> {
    reject_renderer_only_settings(settings, "format_tensor")
}

pub(crate) fn validate_typst_source_settings(settings: &DisplaySettings) -> PyResult<()> {
    reject_renderer_only_settings(settings, "to_typst")
}

const MAX_DISPLAY_ELEMENTS: usize = 100;
const DISPLAY_EDGE: usize = 3;
const DISPLAY_SLICE_EDGE: usize = 1;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum DisplayIndex {
    Index(usize),
    Ellipsis,
}

/// Symbolica's default text without the colors and raised digits of a terminal.
pub(crate) fn colorless_text(atom: &Atom) -> String {
    let options = RenderOptions::new().color_mode(ColorMode::Never);
    atom.render().with(&options).to_string()
}

fn format_atom_with_settings(
    atom: &Atom,
    mode: TensorDisplayMode,
    settings: &DisplaySettings,
) -> String {
    settings.inner.format_atom(atom, mode)
}

fn format_atom_with_mode(atom: &Atom, mode: TensorDisplayMode, show_dimensions: bool) -> String {
    TensorDisplaySettings::format_default(atom, mode, show_dimensions)
}
fn format_atom_with_options(atom: &Atom, options: &RenderOptions, index_style: &str) -> String {
    let aliases = IndexAliases::for_atom(atom, index_style);
    TensorNotation::new(atom.as_view(), &aliases).format(options)
}

fn format_structured_with_options(
    value: &SymbolicTensor<PartialStructure>,
    options: &RenderOptions,
    index_style: &str,
) -> String {
    let aliases = IndexAliases::for_descriptor(value, index_style);
    let ports = value.presentation_port_plan();
    TensorNotation::new(value.expression().as_view(), &aliases)
        .with_ports(&ports)
        .format(options)
}

fn format_structured_with_settings(
    value: &SymbolicTensor<PartialStructure>,
    mode: TensorDisplayMode,
    settings: &DisplaySettings,
) -> String {
    format_structured_with_options(
        value,
        &settings.inner.render_options(mode),
        &settings.inner.index_style,
    )
}

pub(crate) fn structured_to_typst_with_settings(
    value: &SymbolicTensor<PartialStructure>,
    settings: &DisplaySettings,
) -> String {
    format_structured_with_settings(value, TensorDisplayMode::Typst, settings)
}

pub(crate) fn format_structured_settings(
    value: &SymbolicTensor<PartialStructure>,
    settings: &DisplaySettings,
) -> String {
    format_structured_with_settings(value, TensorDisplayMode::Plain, settings)
}

/// Format a borrowed expression as plain tensor notation without inferring a tensor.
///
/// Generated indices use representation-specific alphabets. `show_dimensions`
/// includes representation dimensions; the expression itself stays unchanged.
///
/// ```
/// use spynso3::display;
/// use symbolica::atom::Atom;
///
/// assert_eq!(display::format_atom(&Atom::num(2), false), "2");
/// ```
#[must_use]
pub fn format_atom(atom: &Atom, show_dimensions: bool) -> String {
    format_atom_with_mode(atom, TensorDisplayMode::Plain, show_dimensions)
}

pub(crate) fn format_structured(
    value: &SymbolicTensor<PartialStructure>,
    show_dimensions: bool,
) -> String {
    format_structured_with_options(
        value,
        &TensorDisplaySettings::display_options(TensorDisplayMode::Plain, show_dimensions),
        "alphabet",
    )
}

fn latex_options(settings: &DisplaySettings, max_line_length: Option<usize>) -> RenderOptions {
    settings
        .inner
        .render_options(TensorDisplayMode::Latex)
        .max_line_length(max_line_length)
}

fn latex_document(body: &str) -> String {
    if body.contains("\\\\\n") {
        format!("$$\\begin{{gathered}}\n{body}\n\\end{{gathered}}$$")
    } else {
        format!("$${body}$$")
    }
}

pub(crate) fn atom_to_latex(
    atom: &Atom,
    settings: &DisplaySettings,
    max_line_length: Option<usize>,
) -> String {
    let options = latex_options(settings, max_line_length);
    latex_document(&format_atom_with_options(
        atom,
        &options,
        &settings.inner.index_style,
    ))
}

pub(crate) fn structured_to_latex(
    value: &SymbolicTensor<PartialStructure>,
    settings: &DisplaySettings,
    max_line_length: Option<usize>,
) -> String {
    let options = latex_options(settings, max_line_length);
    latex_document(&format_structured_with_options(
        value,
        &options,
        &settings.inner.index_style,
    ))
}

fn format_atom_backend(
    py: Python<'_>,
    atom: &Atom,
    settings: &DisplaySettings,
    notation_source: Option<&str>,
    backend: FormattedOutputBackend,
) -> PyResult<String> {
    match backend {
        FormattedOutputBackend::Text => Ok(format_atom_with_settings(
            atom,
            TensorDisplayMode::Plain,
            settings,
        )),
        FormattedOutputBackend::Html => atom_to_html(py, atom, settings, notation_source),
        FormattedOutputBackend::Latex => Ok(atom_to_latex(atom, settings, None)),
    }
}

pub(crate) fn format_structured_backend(
    py: Python<'_>,
    value: &SymbolicTensor<PartialStructure>,
    settings: &DisplaySettings,
    notation_source: Option<&str>,
    backend: FormattedOutputBackend,
) -> PyResult<String> {
    match backend {
        FormattedOutputBackend::Text => Ok(format_structured_settings(value, settings)),
        FormattedOutputBackend::Html => structured_to_html(py, value, settings, notation_source),
        FormattedOutputBackend::Latex => Ok(structured_to_latex(value, settings, None)),
    }
}

// Each backend is rendered on demand and cached by Symbolica's shared output
// owner. The original immutable tensor remains shared, without materialization.
pub(crate) fn format_structured_output_rich(
    py: Python<'_>,
    expression: Py<PythonExpression>,
    value: Arc<SymbolicTensor<PartialStructure>>,
    settings: DisplaySettings,
    notation_source: Option<String>,
) -> PythonFormattedOutput {
    let notebook_expression = expression.clone_ref(py);
    let notebook_value = Arc::clone(&value);
    let notebook_settings = settings.clone();
    let notebook_notation = notation_source.clone();
    let custom_notation = notation_source.is_some();
    let large_text = paging::is_large(&value);
    let paged_html = paging::needs_paging(&value);
    let formatted = PythonFormattedOutput::lazy(move |py, backend| match backend {
        FormattedOutputBackend::Html if !custom_notation && paged_html => paging::static_html(
            py,
            expression.clone_ref(py),
            Arc::clone(&value),
            settings.clone(),
            notation_source.clone(),
        )
        .map(Some),
        FormattedOutputBackend::Text if !custom_notation && large_text => Ok(Some(
            "Tensor expression (large; use the paged notebook viewer or explicit export)".into(),
        )),
        FormattedOutputBackend::Latex if !custom_notation && large_text => Ok(None),
        _ => format_structured_backend(py, &value, &settings, notation_source.as_deref(), backend)
            .map(Some),
    });
    // Custom Typst notation is available through source projects and SVG.
    // Preserve the explicit HTML error instead of creating a notebook viewer.
    if custom_notation {
        return formatted;
    }
    // Small notebook expressions share the same zoom and inspection controls.
    // Static representations above retain their existing complete exports.
    formatted.with_notebook(move |py| {
        paging::viewer(
            py,
            notebook_expression.clone_ref(py),
            Arc::clone(&notebook_value),
            notebook_settings.clone(),
            notebook_notation.clone(),
            None,
        )
    })
}

fn portable_attachments(atom: &Atom) -> Result<AttachmentSet, String> {
    spenso::portable_payload::attachments_for_atom(atom).map_err(|error| error.to_string())
}

fn typst_settings_source(settings: &DisplaySettings, atom: &Atom) -> String {
    let commas = match settings.inner.commas {
        Some(value) => value.to_string(),
        None => "none".to_owned(),
    };
    format!(
        concat!(
            "(\n",
            "  tensor-layout: {:?},\n",
            "  component-style: {:?},\n",
            "  invariant-style: {:?},\n",
            "  with-dim: {},\n",
            "  parens: {},\n",
            "  commas: {},\n",
            "  symbol-scripts: {},\n",
            "  index-gap: {},\n",
            "  factor-gap: {},\n",
            "  index-aliases: {},\n",
            ")"
        ),
        settings.inner.tensor_layout,
        settings.inner.component_style,
        settings.inner.invariant_style,
        settings.inner.show_dimensions,
        settings.inner.parentheses,
        commas,
        settings.inner.symbol_scripts,
        settings.inner.index_gap,
        settings.inner.factor_gap,
        IndexAliases::for_atom(atom, &settings.inner.index_style)
            .typst_source(&settings.inner.index_style),
    )
}

fn typst_custom_print_source(settings: &DisplaySettings, atom: &Atom) -> PyResult<String> {
    let options = settings.inner.render_options(TensorDisplayMode::Typst);
    let attachments = portable_attachments(atom).map_err(PyRuntimeError::new_err)?;
    let mut heads = TensorDisplaySettings::typst_heads(atom);
    let mut tensor_labels = BTreeMap::new();
    let mut index_labels = BTreeMap::new();
    let mut callback_symbols = Vec::new();
    for symbol in atom.get_all_symbols(true) {
        if let Some(notation) = Notation::lookup(symbol)
            .map_err(|error| PyRuntimeError::new_err(error.to_string()).with_rust_cause(&error))?
        {
            let name = symbol.get_name().to_owned();
            if let Some(head) = &notation.head {
                tensor_labels.insert(name.clone(), head.to_typst_source());
            }
            if let Some(label) = &notation.index_label {
                index_labels.insert(
                    name.clone(),
                    (label.to_native_string(), label.to_typst_source()),
                );
            }
            if let Some(text) = &notation.text.typst {
                heads.insert(name.clone(), text.to_typst_source());
            }
            if notation.custom_print {
                callback_symbols.push(name);
            }
        }
    }
    let mut calls = BTreeMap::new();
    let mut seen = HashSet::new();
    let mut error = None;
    atom.visitor(&mut |view| {
        let symbol = match view {
            AtomView::Fun(function) => function.get_symbol(),
            AtomView::Var(variable) => variable.get_symbol(),
            _ => return true,
        };
        if !tags::tensor_has_custom_print(symbol) {
            return true;
        }
        callback_symbols.push(symbol.get_name().to_owned());
        let value = view.to_owned();
        if !seen.insert(value.clone()) {
            return true;
        }
        let normal = tags::tensor_custom_print(view, &options, PrintRole::Root);
        if matches!(view, AtomView::Var(_)) {
            if let Some(source) = normal {
                heads.insert(symbol.get_name().to_owned(), source);
            }
            return true;
        }
        let power = tags::tensor_custom_print(view, &options, PrintRole::PowerBase);
        if normal.is_some() || power.is_some() {
            match payload::encode_atom_from_set(&value, &attachments) {
                Ok(payload) => {
                    calls.insert(payload, (normal, power));
                }
                Err(failure) => {
                    error = Some(PyRuntimeError::new_err(failure.to_string()));
                }
            }
        }
        true
    });
    if let Some(error) = error {
        return Err(error);
    }
    let heads = heads
        .into_iter()
        .map(|(name, source)| format!("{name:?}: ${source}$,"))
        .collect::<String>();
    let heads = if heads.is_empty() {
        ":".to_owned()
    } else {
        heads
    };
    let calls = calls
        .into_iter()
        .map(|(payload, (normal, power))| {
            let bytes = payload
                .iter()
                .map(|byte| format!("{byte},"))
                .collect::<String>();
            let normal = normal.map_or_else(|| "none".to_owned(), |source| format!("${source}$"));
            let power = power.map_or_else(|| "none".to_owned(), |source| format!("${source}$"));
            format!("(bytes(({bytes})), {normal}, {power}),")
        })
        .collect::<String>();
    let tensor_labels = tensor_labels
        .into_iter()
        .map(|(name, source)| format!("{name:?}: ${source}$,"))
        .collect::<String>();
    let index_labels = index_labels
        .into_iter()
        .map(|(name, (label, source))| format!("{name:?}: (label: {label:?}, visual: ${source}$),"))
        .collect::<String>();
    callback_symbols.sort();
    callback_symbols.dedup();
    let callback_symbols = callback_symbols
        .into_iter()
        .map(|name| format!("{name:?},"))
        .collect::<String>();
    let tensor_labels = if tensor_labels.is_empty() {
        ":"
    } else {
        &tensor_labels
    };
    let index_labels = if index_labels.is_empty() {
        ":"
    } else {
        &index_labels
    };
    Ok(format!(
        "#let settings = (..settings, print-heads: ({heads}), print-calls: ({calls}), tensor-labels: ({tensor_labels}), index-labels: ({index_labels}), callback-symbols: ({callback_symbols}))\n"
    ))
}

fn typst_main_source(settings: &DisplaySettings, atom: &Atom) -> PyResult<String> {
    Ok(format!(
        concat!(
            "#import \"notation.typ\" as tensor-notation\n",
            "#set page(width: auto, height: auto, margin: 4pt)\n",
            "#let tree = cbor(read(\"tree.cbor\", encoding: none))\n",
            "#let settings = {}\n",
            "{}",
            "#let visual = tensor-notation.render(\n",
            "  tree,\n",
            "  notation: tensor-notation.default-notation(settings: settings),\n",
            ")\n",
            "$ #visual $\n"
        ),
        typst_settings_source(settings, atom),
        typst_custom_print_source(settings, atom)?,
    ))
}

fn render_atom_tree(atom: &Atom) -> PyResult<Vec<u8>> {
    let attachments = portable_attachments(atom).map_err(PyRuntimeError::new_err)?;
    payload::encode_atom_render_tree(atom, &attachments)
        .map_err(|error| PyRuntimeError::new_err(error.to_string()))
}

fn typst_sources(
    main_source: &str,
    notation_source: Option<&str>,
    tree: Option<&[u8]>,
) -> BTreeMap<String, Vec<u8>> {
    let mut sources = BTreeMap::from([
        ("main.typ".to_owned(), main_source.as_bytes().to_vec()),
        ("render.typ".to_owned(), RENDER_TYP.as_bytes().to_vec()),
        (
            "notation.typ".to_owned(),
            notation_source.unwrap_or(NOTATION_TYP).as_bytes().to_vec(),
        ),
    ]);
    if let Some(tree) = tree {
        sources.insert("tree.cbor".to_owned(), tree.to_vec());
    }
    sources
}

fn typst_project<'py>(
    py: Python<'py>,
    main_source: &str,
    notation_source: Option<&str>,
    tree: &[u8],
) -> PyResult<Bound<'py, PyDict>> {
    let sources = PyDict::new(py);
    for (name, data) in typst_sources(main_source, notation_source, Some(tree)) {
        sources.set_item(name, PyBytes::new(py, &data))?;
    }
    Ok(sources)
}

fn atom_to_typst_project<'py>(
    py: Python<'py>,
    atom: &Atom,
    settings: &DisplaySettings,
    notation_source: Option<&str>,
) -> PyResult<Bound<'py, PyDict>> {
    let source = typst_main_source(settings, atom)?;
    let tree = render_atom_tree(atom)?;
    typst_project(py, &source, notation_source, &tree)
}

pub(crate) fn structured_to_typst_project<'py>(
    py: Python<'py>,
    value: &SymbolicTensor<PartialStructure>,
    settings: &DisplaySettings,
    notation_source: Option<&str>,
) -> PyResult<Bound<'py, PyDict>> {
    atom_to_typst_project(py, &value.presentation_atom(), settings, notation_source)
}

#[pyfunction]
#[pyo3(signature = (main_source, format, notation_source=None, tree=None))]
fn compile_typst(
    py: Python<'_>,
    main_source: &str,
    format: &str,
    notation_source: Option<&str>,
    tree: Option<&[u8]>,
) -> PyResult<Vec<u8>> {
    if format != "svg" {
        return Err(PyValueError::new_err(
            "Typst compilation supports SVG export only; use to_html() for direct MathML",
        ));
    }
    let sources = typst_sources(main_source, notation_source, tree);
    let mut pages = typst_export::compile_sources(py, &sources, "svg")?;
    if pages.len() != 1 {
        return Err(PyRuntimeError::new_err(
            "expression display requires exactly one page",
        ));
    }
    Ok(pages.pop().expect("the compiler returned exactly one page"))
}

/// Export a complete MathML fragment from a borrowed expression.
///
/// Uses the same tensor notation and index aliases as the Python `to_html`
/// entry point, without tensor inference or a canonical Python module lookup.
/// The fragment includes notebook styles. No Typst compiler is needed.
///
/// # Errors
///
/// Returns `ValueError` for Typst `notation_source`, invalid settings, source
/// limits, or incomplete labels/output. Complete exports never silently drop
/// terms; use the Python pager for large inputs.
///
/// Registered Python printer exceptions follow Symbolica's native contract:
/// they are logged and decline the override, allowing native fallback. Callback
/// decline alone is not an export error.
///
/// ```no_run
/// use pyo3::{PyResult, Python};
/// use spynso3::display;
/// use spynso3::display::DisplaySettings;
/// use symbolica::atom::Atom;
///
/// # fn main() -> PyResult<()> {
/// Python::initialize();
/// Python::attach(|py| -> PyResult<()> {
///     let html = display::atom_to_html(py, &Atom::num(2), &DisplaySettings::default(), None)?;
///     assert!(html.contains("<mn>2</mn>"));
///     Ok(())
/// })
/// # }
/// ```
pub fn atom_to_html(
    py: Python<'_>,
    atom: &Atom,
    settings: &DisplaySettings,
    notation_source: Option<&str>,
) -> PyResult<String> {
    reject_html_notation(notation_source)?;
    let aliases = IndexAliases::for_atom(atom, &settings.inner.index_style);
    paging::html(py, &TensorNotation::new(atom.as_view(), &aliases), settings)
}

pub(crate) fn reject_html_notation(notation_source: Option<&str>) -> PyResult<()> {
    if notation_source.is_some() {
        return Err(PyValueError::new_err(
            "HTML uses direct MathML and does not accept Typst notation_source; use to_typst_project() or to_svg() for custom Typst notation",
        ));
    }
    Ok(())
}

fn notebook_html_fragment(fragment: &str) -> String {
    // Share fonts and responsive MathML layout for symbolic and concrete tensors.
    format!("<style>{NOTEBOOK_STYLE}</style><div data-spenso-math>{fragment}</div>")
}

/// Embed the bundled math font in an HTML notebook or document.
///
/// Returns
/// -------
/// str
///     A style element with the font data and redistribution license.
///
/// Notes
/// -----
/// Display this HTML once before tensor outputs, or include it in an exported
/// document's head. It avoids the normal font download and applies to the same
/// HTML document; isolated output frames need their own copy. In Marimo, use
/// ``mo.Html(load_math_font())``; in IPython, use ``HTML(load_math_font())``.
///
/// Examples
/// --------
/// >>> from symbolica.community.tensor import load_math_font
/// >>> html = load_math_font()
/// >>> html.startswith("<style>")
/// True
#[cfg_attr(
    feature = "python-stubs",
    gen_stub_pyfunction(module = "symbolica.community.tensor")
)]
#[pyfunction]
fn load_math_font(py: Python<'_>) -> PyResult<String> {
    let bytes = crate::data_assets::STIX_TWO_MATH
        .bytes()
        .map_err(|error| pyo3::exceptions::PyRuntimeError::new_err(error.to_string()))?;
    let font = PyBytes::new(py, &bytes);
    let encoded: String = PyModule::import(py, "base64")?
        .call_method1("b64encode", (font,))?
        .call_method1("decode", ("ascii",))?
        .extract()?;
    let license = STIX_TWO_MATH_LICENSE;
    Ok(format!(
        "<style>/* {license} */\n@font-face{{font-family:\"Spenso Offline Math\";src:url(\"data:font/woff2;base64,{encoded}\") format(\"woff2\");font-display:swap}}</style>"
    ))
}

pub(crate) fn atom_to_svg(
    py: Python<'_>,
    atom: &Atom,
    settings: &DisplaySettings,
    notation_source: Option<&str>,
) -> PyResult<String> {
    let tree = render_atom_tree(atom)?;
    let source = typst_main_source(settings, atom)?;
    let svg = compile_typst(py, &source, "svg", notation_source, Some(&tree))?;
    String::from_utf8(svg)
        .map_err(|error| PyRuntimeError::new_err(format!("Typst returned invalid UTF-8: {error}")))
}

/// Export a borrowed typed tensor as complete MathML, retaining its index metadata.
///
/// This is the direct native counterpart of `TensorExpression.to_html()`: it
/// uses the admitted tensor and its presentation labels without repeating inference.
/// See [`atom_to_html`] for notebook style and error conventions.
///
/// # Errors
///
/// Returns the same export and notation errors as [`atom_to_html`]. Registered
/// Python printer exceptions retain its native callback-decline behavior.
///
/// ```no_run
/// use idenso::tensor::SymbolicTensor;
/// use pyo3::Python;
/// use spenso::structure::partial::PartialStructure;
/// use spynso3::display;
/// use spynso3::display::DisplaySettings;
/// use std::error::Error;
/// use symbolica::atom::Atom;
///
/// # fn main() -> Result<(), Box<dyn Error>> {
/// Python::initialize();
/// let value = SymbolicTensor::<PartialStructure>::infer(Atom::num(2))?;
/// let html = Python::attach(|py| {
///     display::structured_to_html(py, &value, &DisplaySettings::default(), None)
/// })?;
/// assert!(html.contains("<mn>2</mn>"));
/// # Ok(())
/// # }
/// ```
pub fn structured_to_html(
    py: Python<'_>,
    value: &SymbolicTensor<PartialStructure>,
    settings: &DisplaySettings,
    notation_source: Option<&str>,
) -> PyResult<String> {
    reject_html_notation(notation_source)?;
    let aliases = IndexAliases::for_descriptor(value, &settings.inner.index_style);
    let ports = value.presentation_port_plan();
    let notation = TensorNotation::new(value.expression().as_view(), &aliases).with_ports(&ports);
    paging::html(py, &notation, settings)
}

pub(crate) fn structured_to_svg(
    py: Python<'_>,
    value: &SymbolicTensor<PartialStructure>,
    settings: &DisplaySettings,
    notation_source: Option<&str>,
) -> PyResult<String> {
    atom_to_svg(py, &value.presentation_atom(), settings, notation_source)
}

fn format_tensor_value(
    value: AtomViewOrConcrete<'_, RealOrComplexRef<'_, f64>>,
    mode: TensorDisplayMode,
    settings: &DisplaySettings,
) -> String {
    match value {
        AtomViewOrConcrete::Atom(atom) => {
            format_atom_with_settings(&atom.to_owned(), mode, settings)
        }
        AtomViewOrConcrete::Concrete(RealOrComplexRef::Real(value)) => value.to_string(),
        AtomViewOrConcrete::Concrete(RealOrComplexRef::Complex(value)) => value.to_string(),
    }
}

fn format_tensor_value_html(
    py: Python<'_>,
    value: &AtomViewOrConcrete<'_, RealOrComplexRef<'_, f64>>,
    settings: &DisplaySettings,
) -> PyResult<String> {
    let (token, concrete) = match value {
        AtomViewOrConcrete::Atom(atom) => {
            return atom_to_html(py, &(*atom).to_owned(), settings, None);
        }
        AtomViewOrConcrete::Concrete(value) => (
            match value {
                RealOrComplexRef::Real(_) => "mn",
                RealOrComplexRef::Complex(_) => "mtext",
            },
            value,
        ),
    };
    let plain = format_tensor_value(
        AtomViewOrConcrete::Concrete(concrete.clone()),
        TensorDisplayMode::Plain,
        settings,
    );
    Ok(format!(
        "<math data-spenso-math><{token}>{}</{token}></math>",
        escape_html(&plain)
    ))
}

fn format_tensor_interface(
    tensor: &Spensor,
    mode: TensorDisplayMode,
    settings: &DisplaySettings,
) -> String {
    let aliases = IndexAliases::for_descriptor(&tensor.descriptor, &settings.inner.index_style);
    let options = settings.inner.render_options(mode);
    tensor
        .descriptor
        .structure()
        .logical_slots()
        .into_iter()
        .map(composition::port_atom)
        .map(|port| TensorNotation::new(port.as_view(), &aliases).format(&options))
        .collect::<Vec<_>>()
        .join(" ")
}

fn tensor_value_at_storage(
    tensor: &Spensor,
    index: usize,
) -> Option<AtomViewOrConcrete<'_, RealOrComplexRef<'_, f64>>> {
    let index = index.into();
    match &tensor.tensor {
        ParamOrConcrete::Concrete(RealOrComplexTensor::Real(DataTensor::Dense(data))) => data
            .get_ref_linear(index)
            .map(|value| AtomViewOrConcrete::Concrete(RealOrComplexRef::Real(value))),
        ParamOrConcrete::Concrete(RealOrComplexTensor::Real(DataTensor::Sparse(data))) => {
            Some(AtomViewOrConcrete::Concrete(RealOrComplexRef::Real(
                data.get_ref_linear(index).unwrap_or(&data.zero),
            )))
        }
        ParamOrConcrete::Concrete(RealOrComplexTensor::Complex(DataTensor::Dense(data))) => data
            .get_ref_linear(index)
            .map(|value| AtomViewOrConcrete::Concrete(RealOrComplexRef::Complex(value))),
        ParamOrConcrete::Concrete(RealOrComplexTensor::Complex(DataTensor::Sparse(data))) => {
            Some(AtomViewOrConcrete::Concrete(RealOrComplexRef::Complex(
                data.get_ref_linear(index).unwrap_or(&data.zero),
            )))
        }
        ParamOrConcrete::Param(data) => match &data.tensor {
            DataTensor::Dense(data) => data
                .get_ref_linear(index)
                .map(|value| AtomViewOrConcrete::Atom(value.as_view())),
            DataTensor::Sparse(data) => Some(AtomViewOrConcrete::Atom(
                data.get_ref_linear(index).unwrap_or(&data.zero).as_view(),
            )),
        },
    }
}

fn tensor_sparse_default(
    tensor: &Spensor,
) -> Option<AtomViewOrConcrete<'_, RealOrComplexRef<'_, f64>>> {
    match &tensor.tensor {
        ParamOrConcrete::Concrete(RealOrComplexTensor::Real(DataTensor::Sparse(data))) => Some(
            AtomViewOrConcrete::Concrete(RealOrComplexRef::Real(&data.zero)),
        ),
        ParamOrConcrete::Concrete(RealOrComplexTensor::Complex(DataTensor::Sparse(data))) => Some(
            AtomViewOrConcrete::Concrete(RealOrComplexRef::Complex(&data.zero)),
        ),
        ParamOrConcrete::Param(data) => match &data.tensor {
            DataTensor::Sparse(data) => Some(AtomViewOrConcrete::Atom(data.zero.as_view())),
            DataTensor::Dense(_) => None,
        },
        ParamOrConcrete::Concrete(
            RealOrComplexTensor::Real(DataTensor::Dense(_))
            | RealOrComplexTensor::Complex(DataTensor::Dense(_)),
        ) => None,
    }
}

fn tensor_is_sparse(tensor: &Spensor) -> bool {
    tensor_sparse_default(tensor).is_some()
}

struct ConcreteTensorView<'a> {
    tensor: &'a Spensor,
    layout: TensorDataLayout,
    mode: TensorDisplayMode,
    settings: &'a DisplaySettings,
}

impl<'a> ConcreteTensorView<'a> {
    fn new(
        tensor: &'a Spensor,
        mode: TensorDisplayMode,
        settings: &'a DisplaySettings,
    ) -> Option<Self> {
        Some(Self {
            tensor,
            layout: crate::tensor_data_layout(tensor.descriptor.structure()).ok()?,
            mode,
            settings,
        })
    }

    fn value(&self, logical: &[usize]) -> String {
        self.layout
            .logical_expanded_to_storage_flat(logical)
            .ok()
            .and_then(|storage| tensor_value_at_storage(self.tensor, storage))
            .map(|value| format_tensor_value(value, self.mode, self.settings))
            .unwrap_or_else(|| "?".to_string())
    }

    fn html_value(&self, py: Python<'_>, logical: &[usize]) -> PyResult<String> {
        let storage = self
            .layout
            .logical_expanded_to_storage_flat(logical)
            .map_err(|error| PyValueError::new_err(error.to_string()).with_rust_cause(&error))?;
        let value = tensor_value_at_storage(self.tensor, storage)
            .ok_or_else(|| PyValueError::new_err("missing stored tensor component"))?;
        format_tensor_value_html(py, &value, self.settings)
    }

    fn truncated(&self) -> bool {
        self.layout.size() > MAX_DISPLAY_ELEMENTS
    }
}

struct SparseEntry {
    logical: Vec<usize>,
    value: String,
}

struct SparsePreview {
    entries: Vec<SparseEntry>,
    stored: usize,
    truncated: bool,
}

fn sparse_preview(view: &ConcreteTensorView<'_>) -> SparsePreview {
    let edge = MAX_DISPLAY_ELEMENTS / 2;
    let mut first = BinaryHeap::with_capacity(edge + 1);
    let mut last = BinaryHeap::with_capacity(edge + 1);
    let mut stored = 0;

    for (storage, _) in view.tensor.tensor.iter_flat() {
        let storage = usize::from(storage);
        if let Ok(logical) = view.layout.storage_flat_to_logical_flat(storage) {
            let entry = (logical, storage);
            stored += 1;
            first.push(entry);
            if first.len() > edge {
                first.pop();
            }
            last.push(Reverse(entry));
            if last.len() > edge {
                last.pop();
            }
        }
    }

    let mut selected = first
        .into_iter()
        .chain(last.into_iter().map(|Reverse(entry)| entry))
        .collect::<Vec<_>>();
    selected.sort_unstable();
    selected.dedup();
    let entries = selected
        .into_iter()
        .filter_map(|(logical_flat, storage)| {
            Some(SparseEntry {
                logical: expanded_from_flat(logical_flat, view.layout.logical_shape()),
                value: tensor_value_at_storage(view.tensor, storage)
                    .map(|value| format_tensor_value(value, view.mode, view.settings))?,
            })
        })
        .collect::<Vec<_>>();

    SparsePreview {
        entries,
        stored,
        truncated: stored > MAX_DISPLAY_ELEMENTS,
    }
}

fn sparse_displayed_indices(preview: &SparsePreview) -> Vec<DisplayIndex> {
    let mut visible = (0..preview.entries.len())
        .map(DisplayIndex::Index)
        .collect::<Vec<_>>();
    if preview.truncated {
        visible.insert(
            (MAX_DISPLAY_ELEMENTS / 2).min(visible.len()),
            DisplayIndex::Ellipsis,
        );
    }
    visible
}

fn displayed_indices(length: usize, edge: usize, truncate: bool) -> Vec<DisplayIndex> {
    if !truncate || length <= edge.saturating_mul(2) {
        return (0..length).map(DisplayIndex::Index).collect();
    }

    (0..edge)
        .map(DisplayIndex::Index)
        .chain(std::iter::once(DisplayIndex::Ellipsis))
        .chain((length - edge..length).map(DisplayIndex::Index))
        .collect()
}

fn expanded_from_flat(mut flat: usize, shape: &[usize]) -> Vec<usize> {
    let mut expanded = vec![0; shape.len()];
    for (axis, &dimension) in shape.iter().enumerate().rev() {
        if dimension > 0 {
            expanded[axis] = flat % dimension;
            flat /= dimension;
        }
    }
    expanded
}

fn logical_shape_plain(shape: &[usize]) -> String {
    match shape {
        [] => "()".to_string(),
        [dimension] => format!("({dimension},)"),
        _ => format!(
            "({})",
            shape
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(", ")
        ),
    }
}

fn logical_shape_typst(shape: &[usize]) -> String {
    shape
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(" times ")
}

fn logical_shape_latex(shape: &[usize]) -> String {
    shape
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(r"\times")
}

fn slice_label(prefix: &[usize]) -> String {
    let mut positions = prefix.iter().map(usize::to_string).collect::<Vec<_>>();
    positions.extend([":".to_string(), ":".to_string()]);
    format!("[{}]", positions.join(", "))
}

fn plain_vector(view: &ConcreteTensorView<'_>) -> String {
    let [dimension] = view.layout.logical_shape() else {
        return "[?]".to_string();
    };
    let values = displayed_indices(*dimension, DISPLAY_EDGE, view.truncated())
        .into_iter()
        .map(|index| match index {
            DisplayIndex::Index(index) => view.value(&[index]),
            DisplayIndex::Ellipsis => "…".to_string(),
        })
        .collect::<Vec<_>>();
    format!("[{}]", values.join(", "))
}

fn matrix_indices(view: &ConcreteTensorView<'_>) -> (Vec<DisplayIndex>, Vec<DisplayIndex>) {
    let shape = view.layout.logical_shape();
    let rows = shape[shape.len() - 2];
    let columns = shape[shape.len() - 1];
    (
        displayed_indices(rows, DISPLAY_EDGE, view.truncated()),
        displayed_indices(columns, DISPLAY_EDGE, view.truncated()),
    )
}

fn plain_matrix(view: &ConcreteTensorView<'_>, prefix: &[usize]) -> String {
    let (rows, columns) = matrix_indices(view);
    if columns.is_empty() {
        return rows
            .into_iter()
            .map(|row| match row {
                DisplayIndex::Index(_) => "[]",
                DisplayIndex::Ellipsis => "⋮",
            })
            .collect::<Vec<_>>()
            .join("\n");
    }

    let mut table = Builder::new();
    for row in rows {
        let values = match row {
            DisplayIndex::Ellipsis => vec!["⋮".to_string(); columns.len()],
            DisplayIndex::Index(row) => columns
                .iter()
                .map(|column| match column {
                    DisplayIndex::Index(column) => {
                        let mut logical = prefix.to_vec();
                        logical.extend([row, *column]);
                        view.value(&logical)
                    }
                    DisplayIndex::Ellipsis => "…".to_string(),
                })
                .collect(),
        };
        table.push_record(values);
    }

    let mut table = table.build();
    table.with(Style::blank()).with(Alignment::right());
    table
        .to_string()
        .lines()
        .map(|row| format!("[{row}]"))
        .collect::<Vec<_>>()
        .join("\n")
}

fn typst_vector(view: &ConcreteTensorView<'_>) -> String {
    let [dimension] = view.layout.logical_shape() else {
        return "vec(?)".to_string();
    };
    let values = displayed_indices(*dimension, DISPLAY_EDGE, view.truncated())
        .into_iter()
        .map(|index| match index {
            DisplayIndex::Index(index) => view.value(&[index]),
            DisplayIndex::Ellipsis => "dots.v".to_string(),
        })
        .collect::<Vec<_>>();
    format!("vec({})", values.join(","))
}

fn typst_matrix(view: &ConcreteTensorView<'_>, prefix: &[usize]) -> String {
    let (rows, columns) = matrix_indices(view);
    if rows.is_empty() || columns.is_empty() {
        return "mat()".to_string();
    }
    let rows = rows
        .into_iter()
        .map(|row| match row {
            DisplayIndex::Ellipsis => columns
                .iter()
                .map(|_| "dots.v")
                .collect::<Vec<_>>()
                .join(","),
            DisplayIndex::Index(row) => columns
                .iter()
                .map(|column| match column {
                    DisplayIndex::Index(column) => {
                        let mut logical = prefix.to_vec();
                        logical.extend([row, *column]);
                        view.value(&logical)
                    }
                    DisplayIndex::Ellipsis => "dots.h".to_string(),
                })
                .collect::<Vec<_>>()
                .join(","),
        })
        .collect::<Vec<_>>();
    format!("mat({})", rows.join(";"))
}

fn latex_vector(view: &ConcreteTensorView<'_>) -> String {
    let [dimension] = view.layout.logical_shape() else {
        return "?".to_string();
    };
    let values = displayed_indices(*dimension, DISPLAY_EDGE, view.truncated())
        .into_iter()
        .map(|index| match index {
            DisplayIndex::Index(index) => view.value(&[index]),
            DisplayIndex::Ellipsis => r"\vdots".to_string(),
        })
        .collect::<Vec<_>>();
    format!(r"\begin{{pmatrix}}{}\end{{pmatrix}}", values.join(r" \\ "))
}

fn latex_matrix(view: &ConcreteTensorView<'_>, prefix: &[usize]) -> String {
    let (rows, columns) = matrix_indices(view);
    if rows.is_empty() || columns.is_empty() {
        return r"\begin{pmatrix}\end{pmatrix}".to_string();
    }
    let rows = rows
        .into_iter()
        .map(|row| match row {
            DisplayIndex::Ellipsis => columns
                .iter()
                .map(|_| r"\vdots")
                .collect::<Vec<_>>()
                .join(" & "),
            DisplayIndex::Index(row) => columns
                .iter()
                .map(|column| match column {
                    DisplayIndex::Index(column) => {
                        let mut logical = prefix.to_vec();
                        logical.extend([row, *column]);
                        view.value(&logical)
                    }
                    DisplayIndex::Ellipsis => r"\cdots".to_string(),
                })
                .collect::<Vec<_>>()
                .join(" & "),
        })
        .collect::<Vec<_>>();
    format!(r"\begin{{pmatrix}}{}\end{{pmatrix}}", rows.join(r" \\ "))
}

fn high_rank_body(view: &ConcreteTensorView<'_>) -> String {
    let shape = view.layout.logical_shape();
    let prefix_shape = &shape[..shape.len() - 2];
    let slice_count = prefix_shape.iter().product();
    let slices = displayed_indices(slice_count, DISPLAY_SLICE_EDGE, view.truncated());

    match view.mode {
        TensorDisplayMode::Plain => slices
            .into_iter()
            .map(|slice| match slice {
                DisplayIndex::Ellipsis => "…".to_string(),
                DisplayIndex::Index(slice) => {
                    let prefix = expanded_from_flat(slice, prefix_shape);
                    format!("{}\n{}", slice_label(&prefix), plain_matrix(view, &prefix))
                }
            })
            .collect::<Vec<_>>()
            .join("\n\n"),
        TensorDisplayMode::Typst => {
            let slices = slices
                .into_iter()
                .map(|slice| match slice {
                    DisplayIndex::Ellipsis => "dots.v".to_string(),
                    DisplayIndex::Index(slice) => {
                        let prefix = expanded_from_flat(slice, prefix_shape);
                        format!(
                            r#"attach({},t:op("{}"))"#,
                            typst_matrix(view, &prefix),
                            slice_label(&prefix)
                        )
                    }
                })
                .collect::<Vec<_>>();
            format!(
                r#"op("Tensor")_({})({})"#,
                logical_shape_typst(shape),
                slices.join(",")
            )
        }
        TensorDisplayMode::Latex => {
            let slices = slices
                .into_iter()
                .map(|slice| match slice {
                    DisplayIndex::Ellipsis => r"\vdots".to_string(),
                    DisplayIndex::Index(slice) => {
                        let prefix = expanded_from_flat(slice, prefix_shape);
                        format!(
                            r"\text{{slice }}{} \\ {}",
                            slice_label(&prefix),
                            latex_matrix(view, &prefix)
                        )
                    }
                })
                .collect::<Vec<_>>();
            format!(
                r"\operatorname{{Tensor}}_{{{}}}\left(\begin{{array}}{{c}}{}\end{{array}}\right)",
                logical_shape_latex(shape),
                slices.join(r" \\[0.6em] ")
            )
        }
    }
}

fn sparse_body(view: &ConcreteTensorView<'_>) -> String {
    let preview = sparse_preview(view);
    let entries = &preview.entries;
    let default = tensor_sparse_default(view.tensor)
        .map(|value| format_tensor_value(value, view.mode, view.settings))
        .unwrap_or_else(|| "0".to_string());
    let visible = sparse_displayed_indices(&preview);
    let shape = view.layout.logical_shape();

    match view.mode {
        TensorDisplayMode::Plain => {
            let stored = preview.stored;
            let formatted = visible
                .into_iter()
                .map(|entry| match entry {
                    DisplayIndex::Ellipsis => "  …".to_string(),
                    DisplayIndex::Index(entry) => format!(
                        "  [{}]: {}",
                        entries[entry]
                            .logical
                            .iter()
                            .map(usize::to_string)
                            .collect::<Vec<_>>()
                            .join(", "),
                        entries[entry].value
                    ),
                })
                .collect::<Vec<_>>();
            format!(
                "Sparse(shape={}, stored={}, default={default}) {{\n{}\n}}",
                logical_shape_plain(shape),
                stored,
                formatted.join("\n")
            )
        }
        TensorDisplayMode::Typst => {
            let mut formatted = vec![format!(r#"op("default")={default}"#)];
            formatted.extend(visible.into_iter().map(|entry| match entry {
                DisplayIndex::Ellipsis => "dots.v".to_string(),
                DisplayIndex::Index(entry) => format!(
                    r#"op("[{}]")={}"#,
                    entries[entry]
                        .logical
                        .iter()
                        .map(usize::to_string)
                        .collect::<Vec<_>>()
                        .join(","),
                    entries[entry].value
                ),
            }));
            format!(
                r#"op("SparseTensor")_({})({})"#,
                logical_shape_typst(shape),
                formatted.join(",")
            )
        }
        TensorDisplayMode::Latex => {
            let formatted = visible
                .into_iter()
                .map(|entry| match entry {
                    DisplayIndex::Ellipsis => r"\vdots".to_string(),
                    DisplayIndex::Index(entry) => format!(
                        r"[{}]&\mapsto&{}",
                        entries[entry]
                            .logical
                            .iter()
                            .map(usize::to_string)
                            .collect::<Vec<_>>()
                            .join(","),
                        entries[entry].value
                    ),
                })
                .collect::<Vec<_>>();
            format!(
                r"\operatorname{{SparseTensor}}_{{{}}}\left\{{\begin{{array}}{{rcl}}{}\end{{array}};\ {default}\ \text{{otherwise}}\right.",
                logical_shape_latex(shape),
                formatted.join(r" \\ ")
            )
        }
    }
}

fn format_tensor_interface_rows(
    tensor: &Spensor,
    settings: &DisplaySettings,
) -> (Vec<String>, Vec<String>) {
    let mut top = Vec::new();
    let mut bottom = Vec::new();
    let aliases = IndexAliases::for_descriptor(&tensor.descriptor, &settings.inner.index_style);
    let options = settings.inner.render_options(TensorDisplayMode::Typst);
    for slot in tensor.descriptor.structure().logical_slots() {
        let row = IndexAliases::port_row(slot);
        let port = composition::port_atom(slot);
        let source = TensorNotation::new(port.as_view(), &aliases).format(&options);
        match row {
            IndexRow::Top => top.push(source),
            IndexRow::Bottom => bottom.push(source),
        }
    }
    (top, bottom)
}

fn concrete_tensor_body(
    tensor: &Spensor,
    mode: TensorDisplayMode,
    settings: &DisplaySettings,
) -> String {
    let Some(view) = ConcreteTensorView::new(tensor, mode, settings) else {
        return "Tensor(<invalid logical layout>)".to_string();
    };

    if tensor_is_sparse(tensor) && view.truncated() {
        return sparse_body(&view);
    }

    match (mode, view.layout.logical_shape()) {
        (_, []) => view.value(&[]),
        (TensorDisplayMode::Plain, [_]) => plain_vector(&view),
        (TensorDisplayMode::Plain, [_, _]) => plain_matrix(&view, &[]),
        (TensorDisplayMode::Typst, [_]) => typst_vector(&view),
        (TensorDisplayMode::Typst, [_, _]) => typst_matrix(&view, &[]),
        (TensorDisplayMode::Latex, [_]) => latex_vector(&view),
        (TensorDisplayMode::Latex, [_, _]) => latex_matrix(&view, &[]),
        (_, _) => high_rank_body(&view),
    }
}

fn escape_html(value: &str) -> String {
    AnsiHtmlFormatter::escape_html(value)
}

fn html_table(
    py: Python<'_>,
    view: &ConcreteTensorView<'_>,
    prefix: &[usize],
    caption: Option<&str>,
) -> PyResult<String> {
    let (rows, columns) = matrix_indices(view);
    let mut html = String::from(
        r#"<table style="border-collapse:collapse;font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;font-size:.92em">"#,
    );
    if let Some(caption) = caption {
        let _ = write!(
            html,
            r#"<caption style="caption-side:top;text-align:left;padding:0 0 .25em;color:inherit"><code>{}</code></caption>"#,
            escape_html(caption)
        );
    }
    html.push_str("<tbody>");
    if rows.is_empty() || columns.is_empty() {
        html.push_str(
            r#"<tr><td style="padding:.25em .55em;border:1px solid rgba(127,127,127,.35)"><code>∅</code></td></tr>"#,
        );
    } else {
        for row in rows {
            match row {
                DisplayIndex::Ellipsis => {
                    let _ = write!(
                        html,
                        r#"<tr><td colspan="{}" style="padding:.1em .55em;text-align:center;border:1px solid rgba(127,127,127,.35)"><code>⋮</code></td></tr>"#,
                        columns.len()
                    );
                }
                DisplayIndex::Index(row) => {
                    html.push_str("<tr>");
                    for column in &columns {
                        let value = match column {
                            DisplayIndex::Index(column) => {
                                let mut logical = prefix.to_vec();
                                logical.extend([row, *column]);
                                view.html_value(py, &logical)?
                            }
                            DisplayIndex::Ellipsis => "&hellip;".to_string(),
                        };
                        let _ = write!(
                            html,
                            r#"<td style="padding:.25em .55em;text-align:right;border:1px solid rgba(127,127,127,.35)">{value}</td>"#
                        );
                    }
                    html.push_str("</tr>");
                }
            }
        }
    }
    html.push_str("</tbody></table>");
    Ok(html)
}

fn html_vector(py: Python<'_>, view: &ConcreteTensorView<'_>) -> PyResult<String> {
    let [dimension] = view.layout.logical_shape() else {
        return Ok("<code>?</code>".to_string());
    };
    let mut html = String::from(
        r#"<table style="border-collapse:collapse;font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;font-size:.92em"><tbody><tr>"#,
    );
    for index in displayed_indices(*dimension, DISPLAY_EDGE, view.truncated()) {
        let value = match index {
            DisplayIndex::Index(index) => view.html_value(py, &[index])?,
            DisplayIndex::Ellipsis => "&hellip;".to_string(),
        };
        let _ = write!(
            html,
            r#"<td style="padding:.25em .55em;text-align:right;border:1px solid rgba(127,127,127,.35)">{value}</td>"#
        );
    }
    html.push_str("</tr></tbody></table>");
    Ok(html)
}

fn html_high_rank(py: Python<'_>, view: &ConcreteTensorView<'_>) -> PyResult<String> {
    let shape = view.layout.logical_shape();
    let prefix_shape = &shape[..shape.len() - 2];
    let slice_count = prefix_shape.iter().product();
    let mut html = String::from(
        r#"<div style="display:flex;flex-wrap:wrap;align-items:flex-start;gap:.8em 1.2em">"#,
    );
    for slice in displayed_indices(slice_count, DISPLAY_SLICE_EDGE, view.truncated()) {
        match slice {
            DisplayIndex::Ellipsis => html.push_str(
                r#"<div style="align-self:center;padding:.5em"><code>&hellip;</code></div>"#,
            ),
            DisplayIndex::Index(slice) => {
                let prefix = expanded_from_flat(slice, prefix_shape);
                html.push_str(&html_table(py, view, &prefix, Some(&slice_label(&prefix)))?);
            }
        }
    }
    html.push_str("</div>");
    Ok(html)
}

fn html_sparse(py: Python<'_>, view: &ConcreteTensorView<'_>) -> PyResult<String> {
    let preview = sparse_preview(view);
    let entries = &preview.entries;
    let default = tensor_sparse_default(view.tensor)
        .map(|value| format_tensor_value_html(py, &value, view.settings))
        .transpose()?
        .unwrap_or_else(|| "0".to_string());
    let visible = sparse_displayed_indices(&preview);
    let mut html = format!(
        r#"<div style="margin-bottom:.35em;opacity:.75">stored={} &middot; default={default}</div><table style="border-collapse:collapse;font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;font-size:.92em"><thead><tr><th scope="col" style="padding:.2em .55em;text-align:left;border-bottom:1px solid rgba(127,127,127,.5)">logical index</th><th scope="col" style="padding:.2em .55em;text-align:right;border-bottom:1px solid rgba(127,127,127,.5)">value</th></tr></thead><tbody>"#,
        preview.stored
    );
    for entry in visible {
        match entry {
            DisplayIndex::Ellipsis => html.push_str(
                r#"<tr><td colspan="2" style="padding:.1em .55em;text-align:center"><code>&hellip;</code></td></tr>"#,
            ),
            DisplayIndex::Index(entry) => {
                let coordinate = format!(
                    "[{}]",
                    entries[entry]
                        .logical
                        .iter()
                        .map(usize::to_string)
                        .collect::<Vec<_>>()
                        .join(", ")
                );
                let _ = write!(
                    html,
                    r#"<tr><td style="padding:.2em .55em;text-align:left;border-bottom:1px solid rgba(127,127,127,.2)"><code>{}</code></td><td style="padding:.2em .55em;text-align:right;border-bottom:1px solid rgba(127,127,127,.2)">{}</td></tr>"#,
                    escape_html(&coordinate),
                    view.html_value(py, &entries[entry].logical)?
                );
            }
        }
    }
    html.push_str("</tbody></table>");
    Ok(html)
}

fn concrete_tensor_to_table_html(
    py: Python<'_>,
    tensor: &Spensor,
    settings: &DisplaySettings,
) -> PyResult<String> {
    let Some(view) = ConcreteTensorView::new(tensor, TensorDisplayMode::Plain, settings) else {
        return Err(PyValueError::new_err("invalid tensor logical layout"));
    };
    let descriptor = structured_to_html(py, &tensor.descriptor, settings, None)?;
    let shape = escape_html(&logical_shape_plain(view.layout.logical_shape()));
    let mut html = String::from(
        r#"<div data-spenso-tensor style="display:inline-block;max-width:100%;color:inherit">"#,
    );
    html.push_str(r#"<div style="margin-bottom:.45em"><strong>Tensor</strong>"#);
    html.push_str(&descriptor);
    // The expression can be zero or omit the external slots syntactically.
    // Its admitted logical interface remains independent presentation data.
    let slots = tensor.descriptor.structure().logical_slots();
    if !slots.is_empty() {
        let aliases = IndexAliases::for_descriptor(&tensor.descriptor, &settings.inner.index_style);
        let _ = write!(
            html,
            r#" <span data-spenso-interface data-rank="{}" aria-label="Logical ports" style="display:inline-grid;grid-template-rows:auto auto;vertical-align:middle;column-gap:{}">"#,
            slots.len(),
            escape_html(&settings.inner.index_gap),
        );
        for (axis, slot) in slots.into_iter().enumerate() {
            let row = IndexAliases::port_row(slot);
            let grid_row = match row {
                IndexRow::Top => 1,
                IndexRow::Bottom => 2,
            };
            let label = metadata::port_html(py, &aliases, slot, settings)?;
            let _ = write!(
                html,
                r#"<span data-spenso-axis="{axis}" data-index-row="{}" style="grid-column:{};grid-row:{grid_row}">{label}"#,
                row.as_str(),
                axis + 1,
            );
            if settings.inner.show_dimensions {
                let representation = slot.rep().to_symbolic([]);
                let dimension = atom_to_html(py, &representation, settings, None)?;
                let _ = write!(
                    html,
                    r#"<span data-spenso-port-dimension>{dimension}</span>"#
                );
            }
            html.push_str("</span>");
        }
        html.push_str("</span>");
    }
    let _ = write!(
        html,
        r#" <span style="opacity:.65">shape={shape}</span></div>"#
    );

    if tensor_is_sparse(tensor) && view.truncated() {
        html.push_str(&html_sparse(py, &view)?);
    } else {
        match view.layout.logical_shape() {
            [] => {
                let _ = write!(html, "<div>{}</div>", view.html_value(py, &[])?);
            }
            [_] => html.push_str(&html_vector(py, &view)?),
            [_, _] => html.push_str(&html_table(py, &view, &[], None)?),
            _ => html.push_str(&html_high_rank(py, &view)?),
        }
    }
    html.push_str("</div>");
    Ok(notebook_html_fragment(&html))
}

fn concrete_render_project(
    tensor: &Spensor,
    settings: &DisplaySettings,
) -> PyResult<(String, Vec<u8>)> {
    let descriptor = tensor.descriptor.presentation_atom();
    let tree = render_atom_tree(&descriptor)?;
    let body = concrete_tensor_body(tensor, TensorDisplayMode::Typst, settings);
    let source = format!(
        concat!(
            "#import \"notation.typ\" as tensor-notation\n",
            "#set page(width: auto, height: auto, margin: 4pt)\n",
            "#let tree = cbor(read(\"tree.cbor\", encoding: none))\n",
            "#let settings = {}\n",
            "{}",
            "#let descriptor = tensor-notation.render(\n",
            "  tree,\n",
            "  notation: tensor-notation.default-notation(settings: settings),\n",
            ")\n",
            "$ #descriptor = {} $\n"
        ),
        typst_settings_source(settings, &descriptor),
        typst_custom_print_source(settings, &descriptor)?,
        body,
    );
    Ok((source, tree))
}

fn format_concrete_with_settings(
    tensor: &Spensor,
    mode: TensorDisplayMode,
    settings: &DisplaySettings,
) -> String {
    let body = concrete_tensor_body(tensor, mode, settings);
    if matches!(mode, TensorDisplayMode::Typst) {
        let (top, bottom) = format_tensor_interface_rows(tensor, settings);
        let mut rows = Vec::with_capacity(2);
        if !top.is_empty() {
            rows.push(format!("t:({})", top.join(" ")));
        }
        if !bottom.is_empty() {
            rows.push(format!("b:({})", bottom.join(" ")));
        }
        return if rows.is_empty() {
            body
        } else {
            format!("attach({body},{})", rows.join(","))
        };
    }

    let interface = format_tensor_interface(tensor, mode, settings);
    if interface.is_empty() {
        return match mode {
            TensorDisplayMode::Latex => format!("$${body}$$"),
            TensorDisplayMode::Plain | TensorDisplayMode::Typst => body,
        };
    }

    match mode {
        TensorDisplayMode::Plain => format!("Tensor_({interface})\n{body}"),
        TensorDisplayMode::Typst => unreachable!("Typst rendering returned above"),
        TensorDisplayMode::Latex => format!("$${body}_{{{interface}}}$$"),
    }
}

pub(crate) fn format_concrete_tensor(tensor: &Spensor, show_dimensions: bool) -> String {
    let settings = resolved_settings(Some(show_dimensions), None);
    format_concrete_with_settings(tensor, TensorDisplayMode::Plain, &settings)
}

pub(crate) fn format_concrete_tensor_with_settings(
    tensor: &Spensor,
    settings: &DisplaySettings,
) -> String {
    format_concrete_with_settings(tensor, TensorDisplayMode::Plain, settings)
}

pub(crate) fn concrete_tensor_to_typst(tensor: &Spensor, settings: &DisplaySettings) -> String {
    format_concrete_with_settings(tensor, TensorDisplayMode::Typst, settings)
}

pub(crate) fn concrete_tensor_to_typst_project<'py>(
    py: Python<'py>,
    tensor: &Spensor,
    settings: &DisplaySettings,
    notation_source: Option<&str>,
) -> PyResult<Bound<'py, PyDict>> {
    let (source, tree) = concrete_render_project(tensor, settings)?;
    typst_project(py, &source, notation_source, &tree)
}

pub(crate) fn concrete_tensor_to_html(
    py: Python<'_>,
    tensor: &Spensor,
    settings: &DisplaySettings,
    notation_source: Option<&str>,
) -> PyResult<String> {
    reject_html_notation(notation_source)?;
    if settings.inner.tensor_view == "interactive"
        && !tensor.descriptor.structure().logical_slots().is_empty()
    {
        return explorer::to_html(py, tensor, settings);
    }
    concrete_tensor_to_table_html(py, tensor, settings)
}

pub(crate) fn concrete_tensor_to_svg(
    py: Python<'_>,
    tensor: &Spensor,
    settings: &DisplaySettings,
    notation_source: Option<&str>,
) -> PyResult<String> {
    let (source, tree) = concrete_render_project(tensor, settings)?;
    let svg = compile_typst(py, &source, "svg", notation_source, Some(&tree))?;
    String::from_utf8(svg)
        .map_err(|error| PyRuntimeError::new_err(format!("Typst returned invalid UTF-8: {error}")))
}

pub(crate) fn concrete_tensor_to_latex(tensor: &Spensor, show_dimensions: bool) -> String {
    let settings = resolved_settings(Some(show_dimensions), None);
    format_concrete_with_settings(tensor, TensorDisplayMode::Latex, &settings)
}

pub(crate) fn format_concrete_tensor_output_rich(
    tensor: &Spensor,
    settings: &DisplaySettings,
    notation_source: Option<&str>,
) -> PyResult<PythonFormattedOutput> {
    reject_html_notation(notation_source)?;
    // Each backend must observe the same snapshot even if the Python Tensor
    // is mutated after formatted() returns. This independent value is owned
    // by the lazy output, rather than borrowing the mutable Python object.
    let tensor = tensor.clone();
    let settings = settings.clone();
    Ok(PythonFormattedOutput::lazy(move |py, backend| {
        match backend {
            FormattedOutputBackend::Html => concrete_tensor_to_html(py, &tensor, &settings, None),
            FormattedOutputBackend::Text => Ok(format_concrete_with_settings(
                &tensor,
                TensorDisplayMode::Plain,
                &settings,
            )),
            FormattedOutputBackend::Latex => Ok(format_concrete_with_settings(
                &tensor,
                TensorDisplayMode::Latex,
                &settings,
            )),
        }
        .map(Some)
    }))
}

/// Produce compact plain-text tensor notation.
///
/// Examples
/// --------
/// >>> from symbolica import S
/// >>> expression = S("x") + 1
/// >>> from symbolica.community.tensor import format_tensor
/// >>> output = format_tensor(expression)
///
/// Parameters
/// ----------
/// expression : Expression
///     Symbolica tensor syntax or scalar algebra to display. For a
///     TensorExpression or component Tensor, prefer its formatting methods.
/// show_dimensions : bool, optional
///     Override settings.show_dimensions for this call. None retains the
///     selected settings, whose default omits dimensions.
/// settings : DisplaySettings, optional
///     Tensor notation and display choices. Defaults to DisplaySettings().
///
/// Returns
/// -------
/// str
///     Readable tensor text, suitable for logs or terminal output.
///
/// Notes
/// -----
/// Only ports layout and default spacing are supported in this source
/// format. Use to_html() or to_svg() for other layouts and custom gaps.
#[cfg_attr(
    feature = "python-stubs",
    gen_stub_pyfunction(module = "symbolica.community.tensor")
)]
#[track_usage(crate::record_usage, on_success)]
#[pyfunction]
#[pyo3(signature = (expression, show_dimensions = None, *, settings = None))]
fn format_tensor(
    expression: &PythonExpression,
    show_dimensions: Option<bool>,
    settings: Option<PyRef<'_, DisplaySettings>>,
) -> PyResult<String> {
    let settings = resolved_settings(show_dimensions, settings.as_deref());
    validate_plain_source_settings(&settings)?;
    Ok(format_atom_with_settings(
        &expression.expr,
        TensorDisplayMode::Plain,
        &settings,
    ))
}

/// Produce static Typst math source.
///
/// Examples
/// --------
/// >>> from symbolica import S
/// >>> expression = S("x") + 1
/// >>> from symbolica.community.tensor import to_typst
/// >>> output = to_typst(expression)
///
/// Parameters
/// ----------
/// expression : Expression
///     Symbolica tensor syntax or scalar algebra to display. For a
///     TensorExpression or component Tensor, prefer its formatting methods.
/// show_dimensions : bool, optional
///     Override settings.show_dimensions for this call. None retains the
///     selected settings, whose default omits dimensions.
/// settings : DisplaySettings, optional
///     Tensor notation and display choices. Defaults to DisplaySettings().
///
/// Returns
/// -------
/// str
///     Typst source without an enclosing document; no compilation is performed.
///
/// Notes
/// -----
/// Only ports layout and default spacing are supported in this source
/// format. Use to_html() or to_svg() for other layouts and custom gaps.
///
/// Static Typst output remains available independently of the HTML explorer.
#[cfg_attr(
    feature = "python-stubs",
    gen_stub_pyfunction(module = "symbolica.community.tensor")
)]
#[track_usage(crate::record_usage, on_success)]
#[pyfunction]
#[pyo3(signature = (expression, show_dimensions = None, *, settings = None))]
fn to_typst(
    expression: &PythonExpression,
    show_dimensions: Option<bool>,
    settings: Option<PyRef<'_, DisplaySettings>>,
) -> PyResult<String> {
    let settings = resolved_settings(show_dimensions, settings.as_deref());
    validate_typst_source_settings(&settings)?;
    Ok(format_atom_with_settings(
        &expression.expr,
        TensorDisplayMode::Typst,
        &settings,
    ))
}

/// Export a customizable Typst project without running a compiler.
///
/// Examples
/// --------
/// >>> from symbolica import S
/// >>> from symbolica.community.tensor import to_typst_project
/// >>> project = to_typst_project(S("x") + 1)
///
/// Parameters
/// ----------
/// expression : Expression
///     Symbolica tensor syntax or scalar algebra to display.
/// show_dimensions : bool, optional
///     Override settings.show_dimensions for this call.
/// settings : DisplaySettings, optional
///     Tensor notation, layout, and spacing choices.
/// notation_source : str, optional
///     Replacement notation.typ source. Omit it for the bundled notation.
///
/// Returns
/// -------
/// dict[str, bytes]
///     main.typ, render.typ, notation.typ, and the portable tree.cbor payload.
///     Write each file's bytes beneath one project directory. Compile main.typ
///     with that directory as the compiler root, for example using
///     typst.compile(project_dir / "main.typ", root=project_dir).
///
/// Notes
/// -----
/// Unlike to_typst(), the project supports all rich layouts and custom notation.
/// The optional Python package typst is needed only to compile the result.
///
/// # Errors
///
/// Returns a Python exception if payload export fails. Registered Python printer
/// exceptions are logged and decline the override, allowing native fallback.
#[cfg_attr(
    feature = "python-stubs",
    gen_stub_pyfunction(module = "symbolica.community.tensor")
)]
#[track_usage(crate::record_usage, on_success)]
#[pyfunction]
#[pyo3(signature = (expression, show_dimensions = None, *, settings = None, notation_source = None))]
fn to_typst_project<'py>(
    py: Python<'py>,
    expression: &PythonExpression,
    show_dimensions: Option<bool>,
    settings: Option<PyRef<'_, DisplaySettings>>,
    notation_source: Option<String>,
) -> PyResult<Bound<'py, PyDict>> {
    let settings = resolved_settings(show_dimensions, settings.as_deref());
    atom_to_typst_project(py, &expression.expr, &settings, notation_source.as_deref())
}

/// Render the tensor as an HTML fragment.
///
/// Examples
/// --------
/// >>> from symbolica import S
/// >>> expression = S("x") + 1
/// >>> from symbolica.community.tensor import to_html
/// >>> output = to_html(expression)
///
/// Parameters
/// ----------
/// expression : Expression
///     Symbolica tensor syntax or scalar algebra to display. For a
///     TensorExpression or component Tensor, prefer its formatting methods.
/// show_dimensions : bool, optional
///     Override settings.show_dimensions for this call. None retains the
///     selected settings, whose default omits dimensions.
/// settings : DisplaySettings, optional
///     Tensor notation and display choices. Defaults to DisplaySettings().
/// notation_source : str, optional
///     Unsupported for HTML and notebook output; raises ValueError.
///     Use to_typst_project() or to_svg() for custom Typst notation.
///
/// Returns
/// -------
/// str
///     Self-contained output fragment for an HTML-capable notebook or page.
///
/// Notes
/// -----
/// Mathematical rendering uses direct MathML and requires no Typst compiler.
/// The complete expression is exported; oversized output raises an error.
/// Pass the returned string to the notebook's HTML display facility.
///
/// # Errors
///
/// Returns ValueError for Typst notation or incomplete MathML. Registered Python
/// printer exceptions are logged and decline the override, allowing native fallback.
#[cfg_attr(
    feature = "python-stubs",
    gen_stub_pyfunction(module = "symbolica.community.tensor")
)]
#[track_usage(crate::record_usage, on_success)]
#[pyfunction]
#[pyo3(signature = (expression, show_dimensions = None, *, settings = None, notation_source = None))]
fn to_html(
    py: Python<'_>,
    expression: &PythonExpression,
    show_dimensions: Option<bool>,
    settings: Option<PyRef<'_, DisplaySettings>>,
    notation_source: Option<String>,
) -> PyResult<String> {
    let settings = resolved_settings(show_dimensions, settings.as_deref());
    atom_to_html(py, &expression.expr, &settings, notation_source.as_deref())
}

/// Render static mathematical tensor notation to SVG.
///
/// Examples
/// --------
/// >>> from symbolica import S
/// >>> expression = S("x") + 1
/// >>> from symbolica.community.tensor import to_svg
/// >>> output = to_svg(expression)
///
/// Parameters
/// ----------
/// expression : Expression
///     Symbolica tensor syntax or scalar algebra to display. For a
///     TensorExpression or component Tensor, prefer its formatting methods.
/// show_dimensions : bool, optional
///     Override settings.show_dimensions for this call. None retains the
///     selected settings, whose default omits dimensions.
/// settings : DisplaySettings, optional
///     Tensor notation and display choices. Defaults to DisplaySettings().
/// notation_source : str, optional
///     Custom Typst notation source used by the rich renderer. This is
///     Typst code, not a filename; omit it for the supplied tensor notation.
///
/// Returns
/// -------
/// str
///     SVG markup suitable for embedding or saving to a file.
///
/// Notes
/// -----
/// SVG export uses the optional Python package typst (typst-py).
/// Pass the returned markup to the notebook's SVG display facility.
///
/// # Errors
///
/// Returns ImportError if optional typst-py is unavailable, or RuntimeError if
/// compilation fails. Registered Python printer exceptions are logged and decline
/// the override, allowing native fallback.
#[cfg_attr(
    feature = "python-stubs",
    gen_stub_pyfunction(module = "symbolica.community.tensor")
)]
#[track_usage(crate::record_usage, on_success)]
#[pyfunction]
#[pyo3(signature = (expression, show_dimensions = None, *, settings = None, notation_source = None))]
fn to_svg(
    py: Python<'_>,
    expression: &PythonExpression,
    show_dimensions: Option<bool>,
    settings: Option<PyRef<'_, DisplaySettings>>,
    notation_source: Option<String>,
) -> PyResult<String> {
    let settings = resolved_settings(show_dimensions, settings.as_deref());
    atom_to_svg(py, &expression.expr, &settings, notation_source.as_deref())
}

/// Create a lazy rich display value for a notebook.
///
/// Examples
/// --------
/// >>> from symbolica import S
/// >>> expression = S("x") + 1
/// >>> from symbolica.community.tensor import formatted
/// >>> output = formatted(expression)
///
/// Parameters
/// ----------
/// expression : Expression
///     Symbolica tensor syntax or scalar algebra to display. For a
///     TensorExpression or component Tensor, prefer its formatting methods.
/// show_dimensions : bool, optional
///     Override settings.show_dimensions for this call. None retains the
///     selected settings, whose default omits dimensions.
/// settings : DisplaySettings, optional
///     Tensor notation and display choices. Defaults to DisplaySettings().
/// notation_source : str, optional
///     Unsupported for HTML and notebook output; raises ValueError.
///     Use to_typst_project() or to_svg() for custom Typst notation.
///
/// Returns
/// -------
/// FormattedOutput
///     Each requested backend renders the complete expression once and caches it.
///
/// Notes
/// -----
/// Settings are captured here; custom printers run on the first request
/// for each backend. Create a new formatted value after changing printers.
///
/// # Errors
///
/// Returns ValueError for Typst notation or incomplete MathML. Registered Python
/// printer exceptions are logged and decline the override, allowing native fallback.
#[cfg_attr(
    feature = "python-stubs",
    gen_stub_pyfunction(module = "symbolica.community.tensor")
)]
#[track_usage(crate::record_usage, on_success)]
#[pyfunction]
#[pyo3(signature = (expression, show_dimensions = None, *, settings = None, notation_source = None))]
fn formatted(
    expression: Py<PythonExpression>,
    show_dimensions: Option<bool>,
    settings: Option<PyRef<'_, DisplaySettings>>,
    notation_source: Option<String>,
) -> PyResult<PythonFormattedOutput> {
    reject_html_notation(notation_source.as_deref())?;
    let settings = resolved_settings(show_dimensions, settings.as_deref());
    Ok(PythonFormattedOutput::lazy(move |py, backend| {
        let expression = expression.borrow(py);
        let atom = &expression.expr;
        format_atom_backend(py, atom, &settings, None, backend).map(Some)
    }))
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("_compile_typst", wrap_pyfunction!(compile_typst, m)?)?;
    m.add_class::<DisplaySettings>()?;
    m.add_function(wrap_pyfunction!(load_math_font, m)?)?;
    m.add_function(wrap_pyfunction!(format_tensor, m)?)?;
    m.add_function(wrap_pyfunction!(to_typst, m)?)?;
    m.add_function(wrap_pyfunction!(to_typst_project, m)?)?;
    m.add_function(wrap_pyfunction!(to_html, m)?)?;
    m.add_function(wrap_pyfunction!(to_svg, m)?)?;
    m.add_function(wrap_pyfunction!(formatted, m)?)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use idenso::CookSettings;
    use idenso::representations::ColorAdjoint;
    use spenso::algebra::complex::RealOrComplex;
    use spenso::network::parsing::ShadowedStructure;
    use spenso::network::tags::SPENSO_TAG;
    use spenso::portable_payload;
    use spenso::structure::OrderedStructure;
    use spenso::structure::abstract_index::AbstractIndex;
    use spenso::structure::abstract_index::DUMMY_INDEX_TAG;
    use spenso::structure::concrete_index::FlatIndex;
    use spenso::structure::dimension::Dimension;
    use spenso::structure::partial::{PartialIndex, PartialStructure, PartialStructureExt};
    use spenso::structure::representation::{
        ExtendibleReps, LibraryRep, Minkowski, RepName, Representation,
    };
    use spenso::structure::slot::IsAbstractSlot;
    use spenso::tensors::data::{DenseTensor, SparseTensor};
    use spenso::tensors::parametric::ConcreteOrParam;
    use spenso::vector_symbol;
    use std::slice;
    use symbolica::atom::Symbol;
    use symbolica::atom::{FunctionBuilder, NamespacedSymbol, SymbolBuilder};
    use symbolica::printer::RenderExt;
    use symbolica::{function, symbol};
    use symbolica_notation::IndexDisplay;

    static DISPLAY_TEST_VECTOR: std::sync::LazyLock<Symbol> =
        std::sync::LazyLock::new(|| vector_symbol!("display_test_vector"));

    fn vector() -> Atom {
        let representation = Representation {
            rep: LibraryRep::SelfDual(1),
            dim: Dimension::Concrete(4),
        };
        function!(
            *std::sync::LazyLock::force(&DISPLAY_TEST_VECTOR),
            Atom::num(1),
            representation
                .slot::<AbstractIndex, _>(AbstractIndex::from(symbol!("mu")))
                .to_atom()
        )
    }

    fn graph_index(name: &str, arguments: &[usize]) -> Atom {
        let name = NamespacedSymbol::parse(name);
        let head = Symbol::get_symbol(name.clone()).unwrap_or_else(|| {
            SymbolBuilder::new(name)
                .with_tags([SPENSO_TAG.index.clone()])
                .build()
                .unwrap()
        });
        let mut index = FunctionBuilder::new(head);
        for argument in arguments {
            index = index.add_arg(Atom::num(*argument as i64));
        }
        index.finish()
    }

    fn indexed_test_tensor(indices: impl IntoIterator<Item = Atom>) -> Atom {
        let mut tensor = FunctionBuilder::new(spenso::tensor_symbol!("display_index_tests::T"));
        let mink = LibraryRep::from(spenso::structure::representation::Minkowski {});
        for index in indices {
            tensor = tensor.add_arg(mink.to_symbolic([Atom::num(4), index]));
        }
        tensor.finish()
    }

    #[test]
    fn index_styles_are_validated_and_reported_in_settings() {
        for style in ["alphabet", "graph", "raw"] {
            let settings = DisplaySettings::new(
                "ports",
                false,
                true,
                None,
                true,
                "0.08em",
                "0.12em",
                style,
                "superscript",
                "interactive",
                "compact",
            )
            .unwrap();
            assert_eq!(settings.inner.index_style, style);
            Python::initialize();
            let rendered = Python::attach(|py| {
                Py::new(py, settings.clone())
                    .unwrap()
                    .bind(py)
                    .repr()
                    .unwrap()
                    .to_string()
            });
            assert!(rendered.contains(style));
        }
        assert!(
            DisplaySettings::new(
                "ports",
                false,
                true,
                None,
                true,
                "0.08em",
                "0.12em",
                "invalid",
                "superscript",
                "interactive",
                "compact",
            )
            .is_err()
        );
        assert_eq!(DisplaySettings::default().inner.index_style, "alphabet");
    }

    #[test]
    fn component_styles_are_validated_and_reported_in_settings() {
        for style in ["superscript", "array"] {
            let settings = DisplaySettings::new(
                "ports",
                false,
                true,
                None,
                true,
                "0.08em",
                "0.12em",
                "alphabet",
                style,
                "interactive",
                "compact",
            )
            .unwrap();
            assert_eq!(settings.inner.component_style, style);
            Python::initialize();
            let rendered = Python::attach(|py| {
                Py::new(py, settings.clone())
                    .unwrap()
                    .bind(py)
                    .repr()
                    .unwrap()
                    .to_string()
            });
            assert!(rendered.contains(style));
            assert!(
                typst_settings_source(&settings, &Atom::Zero)
                    .contains(&format!("component-style: {style:?}"))
            );
        }
        assert!(
            DisplaySettings::new(
                "ports",
                false,
                true,
                None,
                true,
                "0.08em",
                "0.12em",
                "alphabet",
                "invalid",
                "interactive",
                "compact",
            )
            .is_err()
        );
        assert_eq!(
            DisplaySettings::default().inner.component_style,
            "superscript"
        );
    }

    #[test]
    fn compound_index_aliases_share_contractions_without_changing_exact_atoms() {
        let first = graph_index("gammalooprs::hedge", &[0, 1]);
        let second = graph_index("gammalooprs::hedge", &[1, 1]);
        let tensor = indexed_test_tensor([first.clone(), second.clone()]);
        let atom = tensor.clone()
            * indexed_test_tensor([first.clone()])
            * indexed_test_tensor([second.clone()]);
        let original = atom.to_canonical_string();
        let exact_tree = render_atom_tree(&atom).unwrap();
        let aliases = IndexAliases::for_atom(&atom, "alphabet");
        assert_eq!(aliases.entries.len(), 2);
        let numbered = indexed_test_tensor([Atom::num(1), Atom::num(2)])
            * indexed_test_tensor([Atom::num(1)])
            * indexed_test_tensor([Atom::num(2)]);
        for mode in [
            TensorDisplayMode::Plain,
            TensorDisplayMode::Latex,
            TensorDisplayMode::Typst,
        ] {
            assert_eq!(
                format_atom_with_mode(&atom, mode, false),
                format_atom_with_mode(&numbered, mode, false)
            );
        }
        let source = typst_main_source(&DisplaySettings::default(), &atom).unwrap();
        assert!(source.contains("index-aliases:"));
        assert!(source.contains("gammalooprs::hedge"));
        assert_eq!(atom.to_canonical_string(), original);
        assert_eq!(render_atom_tree(&atom).unwrap(), exact_tree);
        assert_ne!(render_atom_tree(&numbered).unwrap(), exact_tree);
    }

    #[test]
    fn generated_dummy_aliases_preserve_scopes_and_user_symbols() {
        let dummy = Atom::from(AbstractIndex::Dummy(918_273));
        let scoped =
            Atom::from(AbstractIndex::Dummy(918_273).scoped(symbol!("display_index_tests::bra")));
        let manual = Atom::var(symbol!("display_index_tests::d_918273"));
        let reserved = Atom::var(symbol!("display_index_tests::mu"));
        let tensor = indexed_test_tensor([dummy.clone(), scoped.clone(), manual.clone(), reserved]);
        let original = tensor.clone();
        let exact_tree = render_atom_tree(&tensor).unwrap();
        let aliases = IndexAliases::for_atom(&tensor, "alphabet");
        let rep = ExtendibleReps::MINKOWSKI.symbol();
        assert_eq!(aliases.entries.len(), 2);
        let base = &aliases.entries[&(rep, dummy.clone())].1;
        assert_ne!(
            IndexAliases::label_key(base),
            IndexAliases::label_key(&IndexDisplay::symbol("mu").unwrap())
        );
        assert_eq!(
            aliases.entries[&(rep, scoped)].1,
            base.clone().with_top(IndexDisplay::text("′").unwrap())
        );
        assert!(!aliases.entries.contains_key(&(rep, manual.clone())));
        // Only the user's index keeps the name that the generated dummy also has.
        let displayed = format_atom_with_mode(&tensor, TensorDisplayMode::Plain, false);
        assert_eq!(displayed.matches("d_918273").count(), 1, "{displayed}");
        assert!(
            aliases
                .typst_source("alphabet")
                .contains("\"spenso::d_918273\",none,")
        );
        assert_eq!(tensor, original);
        assert_eq!(render_atom_tree(&tensor).unwrap(), exact_tree);
        for style in ["raw", "graph"] {
            assert!(
                !IndexAliases::for_atom(&tensor, style)
                    .entries
                    .contains_key(&(rep, dummy.clone()))
            );
        }
    }

    #[test]
    fn scoped_index_aliases_preserve_base_letters_and_manual_labels() {
        let index = graph_index("display_index_tests::hedge", &[0, 1]);
        let scope = symbol!("display_index_tests::bra");
        let scoped = Atom::from(
            AbstractIndex::try_from(index.as_view())
                .unwrap()
                .scoped(scope),
        );
        let atom = indexed_test_tensor([index.clone(), scoped.clone()]);
        let original = atom.clone();
        let aliases = IndexAliases::for_atom(&atom, "alphabet");
        let rep = ExtendibleReps::MINKOWSKI.symbol();
        let base = &aliases.entries[&(rep, index.clone())].1;
        let prime = IndexDisplay::text("′").unwrap();
        assert_eq!(
            aliases.entries[&(rep, scoped.clone())].1,
            base.clone().with_top(prime.clone())
        );
        let manual = portable_payload::register_math_display_symbol(
            &base.clone().with_top(prime),
            "display_index_tests",
        )
        .unwrap();
        let occupied = indexed_test_tensor([index, scoped.clone(), Atom::var(manual)]);
        let aliases = IndexAliases::for_atom(&occupied, "alphabet");
        assert_eq!(
            aliases.entries[&(rep, scoped)].1,
            base.clone().with_top(IndexDisplay::text("′′").unwrap())
        );
        assert_eq!(atom, original);
    }

    #[test]
    fn scoped_index_aliases_remain_distinct_beyond_the_text_limit() {
        let base = AbstractIndex::from(0);
        let indices = (0..1025)
            .map(|i| {
                Atom::from(base.scoped(symbol!(format!("display_index_tests::many_scopes_{i:04}"))))
            })
            .collect::<Vec<_>>();
        let tensor = indexed_test_tensor(indices.clone());
        let original = tensor.clone();
        let aliases = IndexAliases::for_atom(&tensor, "alphabet");
        let rep = ExtendibleReps::MINKOWSKI.symbol();
        assert_eq!(aliases.entries.len(), indices.len());
        let labels = indices
            .iter()
            .map(|index| IndexAliases::label_key(&aliases.entries[&(rep, index.clone())].1))
            .collect::<HashSet<_>>();
        assert_eq!(labels.len(), indices.len());
        assert_eq!(tensor, original);

        // A manually chosen compact label still reserves its spelling.
        let manual = portable_payload::register_math_display_symbol(
            &aliases.entries[&(rep, indices[1024].clone())].1,
            "display_index_tests",
        )
        .unwrap();
        let occupied = indexed_test_tensor(indices.iter().cloned().chain([Atom::var(manual)]));
        let occupied_aliases = IndexAliases::for_atom(&occupied, "alphabet");
        assert_ne!(
            occupied_aliases.entries[&(rep, indices[1024].clone())].1,
            aliases.entries[&(rep, indices[1024].clone())].1
        );
    }

    #[test]
    fn compound_index_alphabet_reserves_numeric_manual_and_wrapped_labels() {
        let manual = portable_payload::register_math_display_symbol(
            &IndexDisplay::symbol("rho").unwrap(),
            "display_index_tests",
        )
        .unwrap();
        let mut indices = vec![
            Atom::num(1),
            Atom::var(symbol!("nu")),
            Atom::var(manual),
            Atom::num(9),
        ];
        indices.extend([0, 8, 9, 10, 11].map(|i| graph_index("gammalooprs::hedge", &[i, 1])));
        let atom = indexed_test_tensor(indices);
        let aliases = IndexAliases::for_atom(&atom, "alphabet");
        let mut positions = aliases
            .entries
            .values()
            .filter_map(|(position, _)| *position)
            .collect::<Vec<_>>();
        positions.sort();
        // Only hedge(0, 1) and hedge(8, 1) are displaced: the first past the taken
        // ν and ρ to σ, the second past the numeral 9 to the next position.
        assert_eq!(positions, [4, 10, 14, 19, 24]);
        let raw = DisplaySettings::from_core(TensorDisplaySettings {
            index_style: "raw".to_owned(),
            ..TensorDisplaySettings::default()
        });
        assert!(format_atom_with_settings(&atom, TensorDisplayMode::Typst, &raw).contains("hedge"));
    }

    fn alphabet_label(index: &Atom) -> String {
        let tensor = indexed_test_tensor([index.clone()]);
        format_atom_with_mode(&tensor, TensorDisplayMode::Plain, false)
    }

    #[test]
    fn alphabet_labels_never_overlap_across_separate_displays() {
        let mut indices = vec![];
        for head in ["hedge", "edge", "vertex"] {
            let head = format!("gammalooprs::{head}");
            for owner in 0..8 {
                indices.push(graph_index(&head, &[owner]));
                indices.extend((0..4).map(|local| graph_index(&head, &[owner, local])));
            }
        }
        indices.push(graph_index("display_index_tests::s", &[2, 1]));
        indices.push(graph_index("display_index_tests::t", &[2, 1]));
        let labels = indices.iter().map(alphabet_label).collect::<HashSet<_>>();
        assert_eq!(labels.len(), indices.len(), "{labels:?}");

        // hedge(0, 1) to hedge(7, 1) take the subscriptless cycle of the eight
        // Minkowski letters. The lanes start with the next cycle, at position 9,
        // where the half-edge lane continues.
        let hedge = |owner| graph_index("gammalooprs::hedge", &[owner, 1]);
        for (index, position) in [
            (hedge(0), 1),
            (hedge(1), 2),
            (hedge(4), 5),
            (hedge(7), 8),
            (hedge(8), 9),
            (hedge(9), 14),
            (graph_index("gammalooprs::edge", &[0, 1]), 10),
            (graph_index("gammalooprs::edge", &[2, 1]), 20),
            (graph_index("gammalooprs::vertex", &[0, 1]), 11),
            (graph_index("gammalooprs::vertex", &[1, 1]), 16),
        ] {
            assert_eq!(alphabet_label(&index), alphabet_label(&Atom::num(position)));
        }
    }

    #[test]
    fn primary_half_edges_take_the_subscriptless_cycle_in_every_display() {
        let hedge = |owner| graph_index("gammalooprs::hedge", &[owner, 1]);
        let greek = ["𝜇", "𝜈", "𝜌", "𝜎", "𝜆", "𝜏", "𝜅", "𝜔"];
        for (rep, dimension, letters) in [
            (
                LibraryRep::from(ColorAdjoint {}),
                Atom::num(8),
                ["a", "b", "c", "d", "e", "f"]
                    .map(|letter| format!("<mi>{letter}</mi>"))
                    .to_vec(),
            ),
            (
                LibraryRep::from(Minkowski {}),
                Atom::var(symbol!("display_index_tests::D")),
                greek
                    .map(|letter| format!("<mi mathvariant=\"normal\">{letter}</mi>"))
                    .to_vec(),
            ),
        ] {
            // hedge(0, 1) to hedge(letters - 1, 1) take the letters without a
            // subscript. hedge(letters, 1), edge(0, 1) and vertex(0, 1) start the
            // next cycle.
            let mut graph_indices = (0..=letters.len()).map(hedge).collect::<Vec<_>>();
            graph_indices.push(graph_index("gammalooprs::edge", &[0, 1]));
            graph_indices.push(graph_index("gammalooprs::vertex", &[0, 1]));
            let tensor = |indices: &[Atom]| {
                indices
                    .iter()
                    .fold(
                        FunctionBuilder::new(spenso::tensor_symbol!("display_index_tests::T")),
                        |tensor, index| {
                            tensor.add_arg(rep.to_symbolic([dimension.clone(), index.clone()]))
                        },
                    )
                    .finish()
            };
            let graph = tensor(&graph_indices);
            let numbered = tensor(&(1..=graph_indices.len()).map(Atom::num).collect::<Vec<_>>());
            let value = SymbolicTensor::<PartialStructure>::infer(graph.clone()).unwrap();
            let expected = format_atom(&numbered, false);
            assert_eq!(format_atom(&graph, false), expected);
            assert_eq!(format_structured(&value, false), expected);
            for mode in [TensorDisplayMode::Latex, TensorDisplayMode::Typst] {
                assert_eq!(
                    format_atom_with_mode(&graph, mode, false),
                    format_atom_with_mode(&numbered, mode, false)
                );
            }

            Python::initialize();
            let settings = DisplaySettings::default();
            let (atom_html, structure_html) = Python::attach(|py| {
                (
                    atom_to_html(py, &graph, &settings, None).unwrap(),
                    structured_to_html(py, &value, &settings, None).unwrap(),
                )
            });
            for html in [atom_html, structure_html] {
                for (offset, letter) in letters.iter().enumerate() {
                    let subscripted = format!("<msub>{letter}<mi>1</mi></msub>");
                    // Every letter appears once without a subscript, and the first
                    // three again with subscript 1.
                    assert_eq!(
                        html.matches(letter.as_str()).count()
                            - html.matches(&format!("<msub>{letter}")).count(),
                        1,
                        "{letter}: {html}"
                    );
                    assert_eq!(html.contains(&subscripted), offset < 3, "{letter}: {html}");
                }
                assert!(!html.contains(">32<"), "{html}");
            }
        }
    }

    #[test]
    fn alphabet_labels_do_not_depend_on_the_other_indices() {
        let rep = ExtendibleReps::MINKOWSKI.symbol();
        let hedge = |owner| graph_index("gammalooprs::hedge", &[owner, 1]);
        let position = |indices: &[Atom], index: &Atom| {
            let tensor = indexed_test_tensor(indices.iter().cloned());
            IndexAliases::for_atom(&tensor, "alphabet").entries[&(rep, index.clone())].0
        };
        let (second, fourth) = (hedge(1), hedge(3));
        assert_eq!(position(slice::from_ref(&second), &second), Some(2));
        assert_eq!(position(&[fourth, second.clone()], &second), Some(2));

        // The explicit index has the letter of hedge(8, 1), the first past the
        // subscriptless cycle, which passes edge(0, 1) at position 10 and takes the
        // next free one.
        let (ninth, edge) = (hedge(8), graph_index("gammalooprs::edge", &[0, 1]));
        let indices = [Atom::num(9), ninth.clone(), edge.clone()];
        assert_eq!(position(&indices[..2], &ninth), Some(10));
        assert_eq!(position(&indices, &ninth), Some(11));
        assert_eq!(position(&indices, &edge), Some(10));
    }

    #[test]
    fn contraction_dummies_fill_the_labels_that_other_indices_leave_free() {
        let rep = ExtendibleReps::MINKOWSKI.symbol();
        let dummy = |number| Atom::from(AbstractIndex::Dummy(number));
        let generated = Atom::var(symbol!(
            "display_index_tests::generated_1",
            tags = [DUMMY_INDEX_TAG]
        ));
        for single in [dummy(7), dummy(918_273), generated] {
            assert_eq!(alphabet_label(&single), alphabet_label(&Atom::num(1)));
        }

        // Number 1 displaces hedge(0, 1) past hedge(1, 1) to position 3. The dummies
        // follow in numeric order and skip hedge(5, 1) and hedge(6, 1) at 6 and 7.
        let hedge = |owner| graph_index("gammalooprs::hedge", &[owner, 1]);
        let indices = [
            (dummy(10), 5),
            (dummy(9), 4),
            (dummy(100), 8),
            (Atom::num(1), 0),
            (hedge(0), 3),
            (hedge(1), 2),
            (hedge(5), 6),
            (hedge(6), 7),
            (graph_index("gammalooprs::edge", &[0, 1]), 10),
            (graph_index("gammalooprs::vertex", &[0, 1]), 11),
        ];
        let tensor = indexed_test_tensor(indices.iter().map(|(index, _)| index.clone()));
        let aliases = IndexAliases::for_atom(&tensor, "alphabet");
        for (index, position) in &indices {
            let entry = aliases.entries.get(&(rep, index.clone()));
            let expected = (*position != 0).then_some(*position);
            assert_eq!(entry.and_then(|(position, _)| *position), expected);
        }
    }

    #[test]
    fn collision_spellings_of_dummies_keep_their_numeric_order() {
        let rep = ExtendibleReps::MINKOWSKI.symbol();
        let dummy = |number| Atom::from(AbstractIndex::Dummy(number));
        // A written symbol without the tag moves the generated dummy to d_7999_1.
        let written = symbol!("spenso::d_7999");
        assert!(!written.has_tag(DUMMY_INDEX_TAG));
        let collided = dummy(7999);
        assert_eq!(
            collided.get_symbol().unwrap().get_stripped_name(),
            "d_7999_1"
        );
        let ordered = [
            dummy(9),
            Atom::var(symbol!("spenso::d_9_1", tags = [DUMMY_INDEX_TAG])),
            dummy(10),
            collided,
            dummy(8000),
        ];
        let tensor = indexed_test_tensor(ordered.iter().rev().cloned());
        let aliases = IndexAliases::for_atom(&tensor, "alphabet");
        let positions = ordered.map(|index| aliases.entries[&(rep, index)].0);
        assert_eq!(positions, [1, 2, 3, 4, 5].map(Some));
    }

    #[test]
    fn registered_latex_labels_keep_the_gathered_latex_environment() {
        let first = symbol!("latex_labels::gathered_first");
        let atom = Atom::var(first) + Atom::var(symbol!("latex_labels::gathered_second"));
        TensorDisplaySettings::register_names(first, r"\alpha_s", "alpha_s");
        let latex = atom_to_latex(&atom, &Default::default(), Some(1));
        TensorDisplaySettings::register_names(first, "", "");
        assert!(latex.starts_with(r"$$\begin{gathered}"), "{latex}");
        assert!(latex.contains(r"\alpha_s"), "{latex}");
    }

    #[test]
    fn alphabet_labels_accept_extreme_identifiers_and_palettes() {
        let huge = Atom::num(usize::MAX);
        let mut indices = vec![];
        for head in ["hedge", "edge", "vertex", "custom"] {
            let head = graph_index(&format!("gammalooprs::{head}"), &[1])
                .as_fun_view()
                .unwrap()
                .get_symbol();
            indices.push(function!(head, huge.clone()));
            indices.push(function!(head, huge.clone(), 1));
            indices.push(function!(head, 1, huge.clone()));
            indices.push(function!(head, huge.clone(), huge.clone()));
        }
        let labels = indices.iter().map(alphabet_label).collect::<HashSet<_>>();
        assert_eq!(labels.len(), indices.len(), "{labels:?}");
        indices.push(Atom::from(AbstractIndex::Dummy(usize::MAX)));

        // The last three positions of this palette serve three of the indices.
        let rep = LibraryRep::new_dual_with_index_palette(
            "display_index_tests::exhausted",
            IndexPalette::cyclic(
                i64::MAX as usize - 2,
                ["zeta", "eta"].map(|name| IndexDisplay::symbol(name).unwrap()),
            )
            .unwrap(),
        )
        .unwrap();
        let tensor = indices.iter().fold(
            FunctionBuilder::new(spenso::tensor_symbol!("display_index_tests::Exhausted")),
            |tensor, index| tensor.add_arg(rep.to_symbolic([Atom::num(4), index.clone()])),
        );
        let aliases = IndexAliases::for_atom(&tensor.finish(), "alphabet");
        assert_eq!(aliases.entries.len(), 3);
    }

    #[test]
    fn compound_index_aliases_preserve_heads_arity_and_whole_sum_identity() {
        let indices = [
            graph_index("display_index_tests::edge", &[0, 1]),
            graph_index("display_index_tests::hedge", &[0, 1]),
            graph_index("display_index_tests::vertex", &[0, 1]),
            graph_index("display_index_tests::hedge", &[0]),
            graph_index("display_index_tests::hedge", &[0, 0]),
        ];
        let atom = indices
            .into_iter()
            .map(|index| indexed_test_tensor([index]))
            .fold(Atom::Zero, |left, right| left + right);
        let aliases = IndexAliases::for_atom(&atom, "alphabet");
        assert_eq!(aliases.entries.len(), 5);
        let labels = aliases
            .entries
            .values()
            .map(|(_, display)| IndexAliases::label_key(display))
            .collect::<HashSet<_>>();
        assert_eq!(labels.len(), 5);
        let displayed = format_atom_with_mode(&atom, TensorDisplayMode::Plain, false);
        assert_eq!(displayed.matches('T').count(), 5, "{displayed}");
    }

    #[test]
    fn compound_index_graph_labels_are_unambiguous_and_use_each_representations_palette() {
        let atom = indexed_test_tensor([
            graph_index("gammalooprs::hedge", &[4, 1]),
            graph_index("gammalooprs::edge", &[4, 1]),
            graph_index("gammalooprs::vertex", &[4, 1]),
            graph_index("gammalooprs::hedge", &[4]),
            graph_index("gammalooprs::hedge", &[4, 0]),
            graph_index("gammalooprs::hedge", &[4, 2]),
        ]);
        let settings = DisplaySettings::from_core(TensorDisplaySettings {
            index_style: "graph".to_owned(),
            ..TensorDisplaySettings::default()
        });
        let aliases = IndexAliases::for_atom(&atom, "graph");
        let labels = aliases
            .entries
            .values()
            .map(|(_, display)| display.to_native_string())
            .collect::<HashSet<_>>();
        assert_eq!(labels.len(), 6);
        // Half-edges need no prefix, so hedge(4, 1) reads as the number subscript 4;
        // the one-argument hedge(4) keeps its head to stay distinct from it.
        for expected in [
            "mu_(4)",
            "mu_(e4)",
            "mu_(v4)",
            "mu_(h(4))",
            "mu_(4.0)",
            "mu_(4.2)",
        ] {
            assert!(labels.contains(expected), "missing {expected}: {labels:?}");
        }
        for (mode, primary, second) in [
            (TensorDisplayMode::Plain, "𝜇_(4)", "𝜇_(4.2)"),
            (
                TensorDisplayMode::Latex,
                r"\mathit{\mu}_{4}",
                r"\mathit{\mu}_{\mathrm{4.2}}",
            ),
            (
                TensorDisplayMode::Typst,
                "italic(μ)_(4)",
                r#"italic(μ)_(upright("4.2"))"#,
            ),
        ] {
            let rendered = format_atom_with_settings(&atom, mode, &settings);
            assert!(
                !rendered.contains("spenso_index_"),
                "display symbol escaped into output: {rendered}"
            );
            assert!(
                rendered.contains(primary) && rendered.contains(second),
                "graph identity absent: {rendered}"
            );
            assert!(
                !rendered.contains("4.1"),
                "implicit local label shown: {rendered}"
            );
        }
        assert!(typst_settings_source(&settings, &atom).contains("$attach(mu,b:4)$"));
        assert!(
            typst_settings_source(&settings, &atom).contains("$attach(mu,b:upright(\"4.2\"))$")
        );
    }

    #[test]
    fn native_index_payloads_keep_source_labels_without_changing_tensor_state() {
        let edge = {
            let symbol = symbol!(
                "display_native_indices::edge",
                print = tags::tensor_print,
                tags = [SPENSO_TAG.index.clone()]
            );
            Notation {
                index_label: Some(IndexDisplay::symbol("e").unwrap()),
                ..Notation::default()
            }
            .register(symbol)
            .unwrap();
            symbol
        };
        let vertex = {
            let symbol = symbol!(
                "display_native_indices::vertex",
                print = tags::tensor_print,
                tags = [SPENSO_TAG.index.clone()]
            );
            Notation {
                index_label: Some(IndexDisplay::symbol("v").unwrap()),
                ..Notation::default()
            }
            .register(symbol)
            .unwrap();
            symbol
        };
        let raw = indexed_test_tensor([function!(edge, 7, 0), function!(vertex, 7, 0)]);
        // Exercise decoding explicitly: index-only cooking preserves these
        // already valid native labels.
        let cooking = CookSettings::reversible().with_input_tags([SPENSO_TAG.index.clone()]);
        let encoded = cooking.try_cook(raw.as_view()).unwrap();
        assert_ne!(encoded, raw);
        let value = SymbolicTensor::infer(encoded.clone()).unwrap();
        let before = value.clone();

        for style in ["raw", "alphabet", "graph"] {
            let settings = DisplaySettings::from_core(TensorDisplaySettings {
                index_style: style.to_owned(),
                ..TensorDisplaySettings::default()
            });
            for mode in [
                TensorDisplayMode::Plain,
                TensorDisplayMode::Latex,
                TensorDisplayMode::Typst,
            ] {
                assert_eq!(
                    format_structured_with_settings(&value, mode, &settings),
                    format_atom_with_settings(&raw, mode, &settings),
                    "{style} index style must not expose native encodings",
                );
            }
            let raw_aliases = IndexAliases::for_atom(&raw, style);
            let native_aliases = IndexAliases::for_atom(&encoded, style);
            assert_eq!(native_aliases.source_indices.len(), 2);
            for ((representation, index), source) in &native_aliases.source_indices {
                assert!(index.get_symbol().is_some());
                if style != "raw" {
                    assert_eq!(
                        native_aliases.entries[&(*representation, index.clone())],
                        raw_aliases.entries[&(*representation, source.clone())],
                    );
                }
            }
            let records = native_aliases.typst_source(style);
            for (_, index) in native_aliases.source_indices.keys() {
                assert!(records.contains(index.get_symbol().unwrap().get_name()));
            }
            assert!(value.same_value(&before));
        }

        let settings = DisplaySettings::from_core(TensorDisplaySettings {
            index_style: "raw".to_owned(),
            ..TensorDisplaySettings::default()
        });
        for label in ["e₇.₀", "v₇.₀"] {
            assert!(format_structured_settings(&value, &settings).contains(label));
        }
        for label in ["e", "v"] {
            assert!(
                structured_to_latex(&value, &settings, None).contains(&format!("{label}_{{7.0}}"))
            );
            let typst = structured_to_typst_with_settings(&value, &settings);
            assert!(typst.contains(&format!(r#"{label}_(7 "." 0)"#)), "{typst}");
            let records = IndexAliases::for_atom(&encoded, "raw").typst_source("raw");
            assert!(
                records.contains(&format!(r#"{label}_(7 "." 0)"#)),
                "{records}"
            );
        }

        let zero = value.with_checked_expression(Atom::Zero).unwrap();
        let aliases = IndexAliases::for_descriptor(&zero, "raw");
        assert_eq!(aliases.source_indices.len(), 2);
        for (slot, label) in zero
            .structure()
            .logical_slots()
            .into_iter()
            .zip(["e₇.₀", "v₇.₀"])
        {
            assert_eq!(aliases.port_plain(slot, settings.as_core()), label);
        }
        assert!(zero.is_zero());
        assert_eq!(
            zero.structure().logical_slots(),
            before.structure().logical_slots()
        );

        let scalar = function!(symbol!("display_native_indices::opaque"; Scalar), encoded);
        let aliases = IndexAliases::for_atom(&scalar, "raw");
        assert!(aliases.source_indices.is_empty());
        assert!(value.same_value(&before));

        let edge_index = function!(edge, 7, 0);
        let first = cooking
            .cook_function(edge_index.as_fun_view().unwrap())
            .unwrap();
        let second = cooking
            .clone()
            .with_output_tags(["idenso::cooked", "display_native_indices::alternate"])
            .cook_function(edge_index.as_fun_view().unwrap())
            .unwrap();
        assert_ne!(first, second);
        let mink = LibraryRep::from(spenso::structure::representation::Minkowski {});
        let metric = function!(
            spenso::network::library::symbolic::ETS.metric,
            mink.to_symbolic([Atom::num(4), first]),
            mink.to_symbolic([Atom::num(4), second])
        );
        let aliases = IndexAliases::for_atom(&metric, "raw");
        assert_eq!(aliases.source_indices.len(), 2);
        let displayed = format_atom_with_settings(&metric, TensorDisplayMode::Plain, &settings);
        assert_eq!(
            displayed.matches("e₇.₀").count(),
            2,
            "equal source spellings must not contract distinct native indices: {displayed}"
        );
    }

    #[test]
    fn compound_index_aliases_share_dual_palettes_and_leave_scalar_metadata_opaque() {
        let rep = LibraryRep::new_dual_with_index_palette(
            "display_index_tests::custom",
            IndexPalette::cyclic(1, [IndexDisplay::symbol("zeta").unwrap()]).unwrap(),
        )
        .unwrap();
        let index = graph_index("gammalooprs::hedge", &[0, 1]);
        let slot = rep.to_symbolic([Atom::num(4), index.clone()]);
        let dual = rep.dual().to_symbolic([Atom::num(4), index.clone()]);
        let hidden = indexed_test_tensor([graph_index("display_index_tests::hedge", &[9, 1])]);
        let scalar = function!(symbol!("display_index_tests::scalar"; Scalar), hidden);
        let tensor = function!(
            spenso::tensor_symbol!("display_index_tests::Dual"),
            slot,
            dual
        ) * scalar.clone();
        let aliases = IndexAliases::for_atom(&tensor, "alphabet");
        assert_eq!(aliases.entries.len(), 1);
        assert_eq!(
            aliases.entries.values().next().unwrap().1,
            IndexDisplay::symbol("zeta").unwrap()
        );
        let formatted = format_atom_with_mode(&tensor, TensorDisplayMode::Typst, false);
        assert!(formatted.matches("ζ").count() >= 2, "{formatted}");
    }

    #[test]
    fn dimensions_are_opt_in_and_formatting_does_not_change_the_atom() {
        let atom = vector();
        let canonical = atom.to_canonical_string();

        let compact = format_atom(&atom, false);
        let dimensioned = format_atom(&atom, true);

        assert_ne!(compact, dimensioned);
        assert!(!compact.contains('4'));
        assert!(dimensioned.contains('4'));
        assert_eq!(atom.to_canonical_string(), canonical);
    }

    #[test]
    fn typst_automatically_uses_spenso_printers() {
        let atom = vector();
        let automatic = atom.render().typst().to_string();

        assert!(!automatic.contains("spenso::"));
        assert!(symbol!("display_test_vector").has_tag(&SPENSO_TAG.rank1));
    }
    #[test]
    fn tagged_components_render_without_a_registered_print_callback() {
        let head = symbolica::atom::SymbolBuilder::new(symbolica::wrap_symbol!(
            "component_display_test::A"
        ))
        .with_tags([SPENSO_TAG.tensor.clone()])
        .build()
        .unwrap();
        assert!(head.get_print_function().is_none());
        let component = function!(
            head,
            function!(spenso::structure::abstract_index::AIND_SYMBOLS.cind, 0, 12)
        );
        let settings = DisplaySettings::default();
        for (mode, expected) in [
            (TensorDisplayMode::Plain, "A^(0,12)"),
            (TensorDisplayMode::Latex, "A^{0,12}"),
            (TensorDisplayMode::Typst, r"A^(0\,12)"),
        ] {
            assert_eq!(
                format_atom_with_settings(&component, mode, &settings),
                expected
            );
        }
        let parameterized = function!(
            head,
            Atom::var(symbol!("component_display_test::x")),
            7,
            function!(spenso::structure::abstract_index::AIND_SYMBOLS.cind, 0, 12)
        );
        for symbol_scripts in [false, true] {
            let settings = DisplaySettings::from_core(TensorDisplaySettings {
                symbol_scripts,
                ..TensorDisplaySettings::default()
            });
            for (mode, expected) in [
                (TensorDisplayMode::Plain, "A(x,7)^(0,12)"),
                (TensorDisplayMode::Latex, "A(x,7)^{0,12}"),
                (TensorDisplayMode::Typst, r"A(x\,7)^(0\,12)"),
            ] {
                assert_eq!(
                    format_atom_with_settings(&parameterized, mode, &settings),
                    expected
                );
            }
        }
        let array = DisplaySettings::from_core(TensorDisplaySettings {
            component_style: "array".to_owned(),
            ..TensorDisplaySettings::default()
        });
        for (mode, bare, labeled) in [
            (TensorDisplayMode::Plain, "A[0,12]", "A(x,7)[0,12]"),
            (TensorDisplayMode::Latex, "A[0,12]", "A(x,7)[0,12]"),
            (TensorDisplayMode::Typst, r"A[0\,12]", r"A(x\,7)[0\,12]"),
        ] {
            assert_eq!(format_atom_with_settings(&component, mode, &array), bare);
            assert_eq!(
                format_atom_with_settings(&parameterized, mode, &array),
                labeled
            );
        }
        let squared = parameterized.clone().pow(2);
        assert_eq!(
            format_atom_with_settings(&squared, TensorDisplayMode::Typst, &array),
            r"A(x\,7)[0\,12]^2",
        );
        let scalar = function!(
            head,
            function!(spenso::structure::abstract_index::AIND_SYMBOLS.cind)
        );
        assert_eq!(
            format_atom_with_settings(&scalar, TensorDisplayMode::Typst, &array),
            "A"
        );
        assert!(head.get_print_function().is_none());
        assert_eq!(
            component,
            function!(
                head,
                function!(spenso::structure::abstract_index::AIND_SYMBOLS.cind, 0, 12)
            )
        );
    }

    #[test]
    fn display_selection_keeps_both_edges() {
        assert_eq!(
            displayed_indices(10, 2, true),
            vec![
                DisplayIndex::Index(0),
                DisplayIndex::Index(1),
                DisplayIndex::Ellipsis,
                DisplayIndex::Index(8),
                DisplayIndex::Index(9),
            ]
        );
        assert_eq!(
            displayed_indices(4, 2, true),
            (0..4).map(DisplayIndex::Index).collect::<Vec<_>>()
        );
    }

    #[test]
    fn leading_slice_coordinates_are_row_major() {
        assert_eq!(expanded_from_flat(0, &[2, 3]), vec![0, 0]);
        assert_eq!(expanded_from_flat(4, &[2, 3]), vec![1, 1]);
        assert_eq!(slice_label(&[1, 1]), "[1, 1, :, :]");
    }

    #[test]
    fn tensor_html_escapes_cell_content() {
        assert_eq!(escape_html("x < y & z"), "x &lt; y &amp; z");
    }

    #[test]
    fn scalar_latex_is_a_complete_notebook_math_fragment() {
        let interface = PartialStructure::from_logical_slots([]);
        let tensor = Spensor::scalar_with_descriptor(
            ConcreteOrParam::Concrete(RealOrComplex::Real(2.)),
            SymbolicTensor::new(Atom::Zero, interface).unwrap(),
            None,
            Vec::new(),
        );

        let settings = DisplaySettings::default();
        assert_eq!(
            format_concrete_with_settings(&tensor, TensorDisplayMode::Latex, &settings),
            "$$2$$"
        );
    }

    #[test]
    fn concrete_formatted_text_survives_html_export_failure() {
        let tensor = Spensor::scalar_with_descriptor(
            ConcreteOrParam::Concrete(RealOrComplex::Real(2.)),
            SymbolicTensor::new(Atom::Zero, PartialStructure::from_logical_slots([])).unwrap(),
            None,
            Vec::new(),
        );
        let settings = DisplaySettings::from_core(TensorDisplaySettings {
            tensor_layout: "invalid".into(),
            ..TensorDisplaySettings::default()
        });
        let output = format_concrete_tensor_output_rich(&tensor, &settings, None).unwrap();
        Python::initialize();
        Python::attach(|py| {
            assert_eq!(output.format_plain(py).unwrap(), "2");
            let error = output.render(py, FormattedOutputBackend::Html).unwrap_err();
            assert!(error.is_instance_of::<PyValueError>(py));
            assert!(
                error.to_string().contains("spenso.tensor_layout"),
                "{error}"
            );
            assert_eq!(output.format_plain(py).unwrap(), "2");
            assert_eq!(
                output
                    .render(py, FormattedOutputBackend::Latex)
                    .unwrap()
                    .as_deref(),
                Some("$$2$$")
            );
        });
    }

    #[test]
    fn sparse_preview_keeps_bounded_logical_edges() {
        let euc = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(1_000));
        let interface = PartialStructure::from_logical_slots([
            euc.slot(PartialIndex::Explicit(AbstractIndex::Normal(0)))
        ]);
        let structure = OrderedStructure::new(
            interface
                .logical_slots()
                .into_iter()
                .map(|slot| slot.rep().slot(AbstractIndex::Normal(0)))
                .collect(),
        )
        .map_canonical(|structure| ShadowedStructure {
            structure,
            global_name: None,
            additional_args: None,
        })
        .into_canonical();
        let tensor = Spensor::from_storage_with_descriptor(
            SparseTensor {
                elements: (0usize..=200)
                    .map(|index| (FlatIndex::from(index), index as f64))
                    .collect(),
                zero: -1.,
                structure,
            }
            .into(),
            SymbolicTensor::new(Atom::Zero, interface).unwrap(),
            None,
            Vec::new(),
        );
        let settings = DisplaySettings::default();
        let view = ConcreteTensorView::new(&tensor, TensorDisplayMode::Plain, &settings).unwrap();
        let preview = sparse_preview(&view);

        assert_eq!(preview.stored, 201);
        assert!(preview.truncated);
        assert_eq!(preview.entries.len(), MAX_DISPLAY_ELEMENTS);
        assert_eq!(
            preview
                .entries
                .iter()
                .map(|entry| entry.logical[0])
                .collect::<Vec<_>>(),
            (0..50).chain(151..=200).collect::<Vec<_>>()
        );
    }

    #[test]
    fn mixed_representation_tensor_displays_in_logical_order() {
        let mink = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(2));
        let euc = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(3));
        let interface = PartialStructure::from_logical_slots([
            mink.slot(PartialIndex::Explicit(AbstractIndex::Normal(0))),
            euc.slot(PartialIndex::Explicit(AbstractIndex::Normal(1))),
        ]);
        let tensor = OrderedStructure::new(
            interface
                .logical_slots()
                .into_iter()
                .enumerate()
                .map(|(index, slot)| slot.rep().slot(AbstractIndex::Normal(index)))
                .collect(),
        )
        .map_canonical(|structure| ShadowedStructure {
            structure,
            global_name: None,
            additional_args: None,
        })
        .map_canonical(|structure| {
            DenseTensor::from_storage_data(vec![1., 4000., 20., 50., 300., 6.], structure)
                .unwrap()
                .into()
        })
        .into_canonical();
        let tensor = Spensor::from_storage_with_descriptor(
            tensor,
            SymbolicTensor::new(Atom::Zero, interface).unwrap(),
            None,
            Vec::new(),
        );

        let settings = DisplaySettings::default();
        let plain = format_concrete_tensor(&tensor, false);
        assert!(
            plain.contains("[    1   20   300 ]\n[ 4000   50     6 ]"),
            "unexpected plain tensor display:\n{plain}"
        );
        assert!(concrete_tensor_to_typst(&tensor, &settings).contains("mat(1,20,300;4000,50,6)"));
        let view = ConcreteTensorView::new(&tensor, TensorDisplayMode::Plain, &settings).unwrap();
        let logical_values = (0..view.layout.size())
            .map(|index| view.value(&expanded_from_flat(index, view.layout.logical_shape())))
            .collect::<Vec<_>>();
        assert_eq!(logical_values, ["1", "20", "300", "4000", "50", "6"]);
        Python::initialize();
        let html =
            Python::attach(|py| concrete_tensor_to_table_html(py, &tensor, &settings)).unwrap();
        let positions = [1, 20, 300, 4000, 50, 6]
            .into_iter()
            .map(|value| {
                html.find(&format!("<math data-spenso-math><mn>{value}</mn>"))
                    .unwrap()
            })
            .collect::<Vec<_>>();
        assert!(positions.windows(2).all(|pair| pair[0] < pair[1]));
    }

    #[test]
    fn concrete_tensor_interface_uses_descriptor_indices() {
        let euc = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(2));
        let interface = PartialStructure::from_logical_slots([
            euc.slot(PartialIndex::Explicit(AbstractIndex::from(symbol!("row")))),
            euc.slot(PartialIndex::Explicit(AbstractIndex::from(symbol!(
                "column"
            )))),
        ]);
        let storage = OrderedStructure::new(vec![
            euc.slot(AbstractIndex::Open {
                owner: 101,
                axis: 0,
            }),
            euc.slot(AbstractIndex::Open {
                owner: 101,
                axis: 1,
            }),
        ])
        .map_canonical(|structure| ShadowedStructure {
            structure,
            global_name: None,
            additional_args: None,
        })
        .map_canonical(|structure| {
            DenseTensor::from_storage_data(vec![1., 2., 3., 4.], structure)
                .unwrap()
                .into()
        })
        .into_canonical();
        let tensor = Spensor::from_storage_with_descriptor(
            storage,
            SymbolicTensor::new(Atom::Zero, interface).unwrap(),
            None,
            Vec::new(),
        );

        let settings = DisplaySettings::default();
        Python::initialize();
        let html =
            Python::attach(|py| concrete_tensor_to_table_html(py, &tensor, &settings)).unwrap();
        let Some(row) = html.find(">row<") else {
            panic!("missing row descriptor index in HTML:\n{html}");
        };
        let Some(column) = html.find(">column<") else {
            panic!("missing column descriptor index in HTML:\n{html}");
        };
        assert!(row < column, "unexpected HTML descriptor order: {html}");
        assert!(
            !html.contains("open") && !html.contains("101"),
            "storage index leaked into HTML: {html}"
        );
        for rendered in [
            format_concrete_tensor(&tensor, false),
            concrete_tensor_to_typst(&tensor, &settings),
            format_concrete_with_settings(&tensor, TensorDisplayMode::Latex, &settings),
        ] {
            let row = rendered.find("row").unwrap();
            let column = rendered.find("column").unwrap();
            assert!(row < column, "unexpected descriptor order: {rendered}");
            assert!(
                !rendered.contains("open") && !rendered.contains("101"),
                "storage index leaked: {rendered}"
            );
        }

        // Zero carries no index syntax. Permuting its retained interface must
        // still change the displayed logical port order, without re-inference.
        let mut permuted = tensor;
        permuted.descriptor = permuted.descriptor.permuted(&[1, 0]).unwrap();
        assert!(permuted.descriptor.expression().is_zero());
        let html =
            Python::attach(|py| concrete_tensor_to_table_html(py, &permuted, &settings)).unwrap();
        let Some(column) = html.find(">column<") else {
            panic!("missing permuted column descriptor index in HTML:\n{html}");
        };
        let Some(row) = html.find(">row<") else {
            panic!("missing permuted row descriptor index in HTML:\n{html}");
        };
        assert!(
            column < row,
            "unexpected permuted HTML descriptor order: {html}"
        );
        assert!(
            html.contains(r#"data-rank="2""#),
            "retained rank missing: {html}"
        );
        assert!(
            !html.contains("open") && !html.contains("101"),
            "storage index leaked into permuted HTML: {html}"
        );
    }

    #[test]
    fn concrete_zero_interface_retains_dual_rows_and_optional_dimensions() {
        let name = LibraryRep::new_dual_with_index_palette_and_row(
            "display_zero_interface_tests::V",
            IndexPalette::cyclic(
                0,
                [
                    IndexDisplay::symbol("mu").unwrap(),
                    IndexDisplay::symbol("nu").unwrap(),
                ],
            )
            .unwrap(),
            IndexRow::Top,
        )
        .unwrap();
        let representation = name.new_rep(Dimension::Concrete(2));
        let slots = [
            representation
                .dual()
                .slot(PartialIndex::Explicit(AbstractIndex::Normal(0))),
            representation.slot(PartialIndex::Explicit(AbstractIndex::Normal(1))),
        ];
        let storage = OrderedStructure::new(vec![
            representation.dual().slot(AbstractIndex::Open {
                owner: 102,
                axis: 0,
            }),
            representation.slot(AbstractIndex::Open {
                owner: 102,
                axis: 1,
            }),
        ])
        .map_canonical(|structure| ShadowedStructure {
            structure,
            global_name: None,
            additional_args: None,
        })
        .map_canonical(|structure| {
            DenseTensor::from_storage_data(vec![1., 2., 3., 4.], structure)
                .unwrap()
                .into()
        })
        .into_canonical();
        let tensor = Spensor::from_storage_with_descriptor(
            storage,
            SymbolicTensor::new(Atom::Zero, PartialStructure::from_logical_slots(slots)).unwrap(),
            None,
            Vec::new(),
        );
        Python::initialize();
        for show_dimensions in [false, true] {
            let settings = DisplaySettings::from_core(TensorDisplaySettings {
                show_dimensions,
                ..TensorDisplaySettings::default()
            });
            let html =
                Python::attach(|py| concrete_tensor_to_table_html(py, &tensor, &settings)).unwrap();
            let Some(mu) = html.find(">μ<") else {
                panic!("missing dual port palette label in HTML:\n{html}");
            };
            let Some(nu) = html.find(">ν<") else {
                panic!("missing base port palette label in HTML:\n{html}");
            };
            assert!(mu < nu, "logical port order changed: {html}");
            assert!(
                html.contains(r#"data-spenso-axis="0" data-index-row="bottom""#)
                    && html.contains(r#"data-spenso-axis="1" data-index-row="top""#),
                "dualizable index rows changed: {html}"
            );
            assert_eq!(
                html.contains("data-spenso-port-dimension"),
                show_dimensions,
                "{html}"
            );
            assert_eq!(html.contains(">V<"), show_dimensions, "{html}");
            assert_eq!(html.contains("<mi>*</mi>"), show_dimensions, "{html}");
            assert!(!html.contains("open") && !html.contains("102"), "{html}");
        }
    }

    #[test]
    fn document_settings_cover_each_tensor_layout() {
        for layout in ["ports", "schoonschip", "call"] {
            let settings = DisplaySettings::new(
                layout,
                true,
                false,
                Some(layout == "call"),
                false,
                "0.04em",
                "0.1em",
                "alphabet",
                "superscript",
                "interactive",
                "compact",
            )
            .unwrap();
            let source = typst_settings_source(&settings, &Atom::Zero);
            assert!(source.contains(&format!("tensor-layout: {layout:?}")));
            assert!(source.contains("with-dim: true"));
            assert!(source.contains("parens: false"));
        }
    }

    #[test]
    fn spacing_requires_a_finite_number_and_supported_typst_unit() {
        let spaced = |gap: &str| TensorDisplaySettings {
            index_gap: gap.to_owned(),
            ..TensorDisplaySettings::default()
        };
        for valid in ["0pt", "0.08em", "-1.5mm", ".25%"] {
            assert!(spaced(valid).validate().is_ok(), "{valid}");
        }
        for invalid in ["", "10", "1garbage", "NaNem", "infpt"] {
            assert!(spaced(invalid).validate().is_err(), "{invalid}");
        }
    }

    #[test]
    fn standalone_typst_source_rejects_renderer_only_settings() {
        assert!(validate_typst_source_settings(&DisplaySettings::default()).is_ok());
        assert!(validate_plain_source_settings(&DisplaySettings::default()).is_ok());
        assert!(validate_typst_source_settings(&DisplaySettings::schoonschip()).is_err());
        assert!(validate_plain_source_settings(&DisplaySettings::call()).is_err());
        let spaced = DisplaySettings::from_core(TensorDisplaySettings {
            index_gap: "0.2em".to_owned(),
            ..TensorDisplaySettings::default()
        });
        assert!(validate_typst_source_settings(&spaced).is_err());
    }

    #[test]
    fn generated_project_reads_the_portable_render_tree_as_binary() {
        let source = typst_main_source(&DisplaySettings::default(), &Atom::Zero).unwrap();
        assert!(source.contains("cbor(read(\"tree.cbor\", encoding: none))"));
        assert!(source.contains("tensor-notation.render"));
    }

    #[test]
    fn source_project_keeps_custom_notation_and_binary_tree_without_compilation() {
        let tree = [0, 128, 255];
        let project = typst_sources("$ x $", Some("#let render() = [custom]"), Some(&tree));
        assert_eq!(project.len(), 4);
        assert_eq!(project["main.typ"], b"$ x $");
        assert_eq!(project["render.typ"], RENDER_TYP.as_bytes());
        assert_eq!(project["notation.typ"], b"#let render() = [custom]");
        assert_eq!(project["tree.cbor"], tree);
        let defaults = typst_sources("$ x $", None, Some(&tree));
        assert_eq!(defaults["notation.typ"], NOTATION_TYP.as_bytes());
    }

    #[test]
    fn notebook_fragment_preserves_direct_mathml_and_adds_shared_style() {
        let math = "<math><mi>x</mi></math>";
        let html = notebook_html_fragment(math);
        assert!(html.contains(NOTEBOOK_STYLE));
        assert!(html.ends_with(&format!("<div data-spenso-math>{math}</div>")));
    }
}
