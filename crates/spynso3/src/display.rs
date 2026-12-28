//! Native tensor presentation shared by Python and other Community extensions.
//!
//! Borrow expressions with [`atom_to_html`] or typed tensors with
//! [`structured_to_html`]; these examples avoid Python module lookup and tensor
//! inference. [`format_atom`] supplies the same default plain notation.

use linnet_render_py::PyErrExt;
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet, BinaryHeap, HashMap, HashSet};
use std::fmt::Write;
use std::sync::Arc;
use symbolica_notation::{IndexDisplay, Notation};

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
use spenso::network::tags::SPENSO_TAG;
use spenso::shadowing::symbolica_utils::SpensoPrintSettings;
use spenso::structure::TensorDataLayout;
use spenso::structure::partial::PartialStructureExt;
use spenso::structure::representation::{IndexPalette, IndexRow, RepName, RepresentationMetadata};
use spenso::structure::slot::IsAbstractSlot;
use spenso::tensors::complex::RealOrComplexTensor;
use spenso::tensors::data::{DataTensor, GetTensorData};
use spenso::tensors::parametric::{AtomViewOrConcrete, ParamOrConcrete};
use spenso_macros::track_usage;
use symbolica::api::python::{FormattedOutputBackend, PythonExpression, PythonFormattedOutput};
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::printer::{AnsiHtmlFormatter, ColorMode, PrintRole, RenderExt, RenderOptions};
use symbolica_typst_plugin::payload;
use symbolica_typst_plugin::payload::AttachmentSet;
use tabled::builder::Builder;
use tabled::settings::{Alignment, Style};

use crate::Spensor;
use crate::display::notation::TensorNotation;
use idenso::tensor::{SymbolicTensor, composition};
use idenso::{CookMode, CookSettings};
use spenso::structure::abstract_index::{AbstractIndex, DUMMY_INDEX_TAG};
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
mod labels;
pub(crate) mod library;
pub(crate) mod metadata;
pub(crate) mod network;
mod notation;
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
#[derive(Clone, Debug, PartialEq)]
pub struct DisplaySettings {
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
    #[pyo3(get)]
    tensor_layout: String,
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
    #[pyo3(get)]
    index_style: String,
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
    #[pyo3(get)]
    component_style: String,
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
    #[pyo3(get)]
    tensor_view: String,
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
    #[pyo3(get)]
    invariant_style: String,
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
    #[pyo3(get)]
    show_dimensions: bool,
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
    #[pyo3(get)]
    parentheses: bool,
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
    #[pyo3(get)]
    commas: Option<bool>,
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
    #[pyo3(get)]
    symbol_scripts: bool,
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
    #[pyo3(get)]
    index_gap: String,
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
    #[pyo3(get)]
    factor_gap: String,
}

impl Default for DisplaySettings {
    fn default() -> Self {
        Self {
            tensor_layout: "ports".to_owned(),
            index_style: "alphabet".to_owned(),
            component_style: "superscript".to_owned(),
            tensor_view: "interactive".to_owned(),
            invariant_style: "compact".to_owned(),
            show_dimensions: false,
            parentheses: true,
            commas: None,
            symbol_scripts: true,
            index_gap: "0.08em".to_owned(),
            factor_gap: "0.12em".to_owned(),
        }
    }
}

fn validate_typst_length(value: &str, field: &str) -> PyResult<()> {
    let number = ["pt", "mm", "cm", "in", "em", "%"]
        .into_iter()
        .find_map(|unit| value.strip_suffix(unit));
    let valid_number = number
        .filter(|number| !number.is_empty())
        .and_then(|number| number.parse::<f64>().ok())
        .is_some_and(f64::is_finite);
    if !valid_number {
        return Err(PyValueError::new_err(format!(
            "{field} must be a simple Typst length such as 0.08em"
        )));
    }
    Ok(())
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[pymethods]
impl DisplaySettings {
    /// Choose tensor notation, index labels, and component presentation.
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
    /// TensorExpression algebra or TensorNetwork graph rendering.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import DisplaySettings
    /// >>> settings = DisplaySettings(component_style="array", tensor_view="matrix")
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
        if !matches!(tensor_layout, "ports" | "schoonschip" | "call") {
            return Err(PyValueError::new_err(
                "tensor_layout must be 'ports', 'schoonschip', or 'call'",
            ));
        }
        if !matches!(index_style, "alphabet" | "graph" | "raw") {
            return Err(PyValueError::new_err(
                "index_style must be 'alphabet', 'graph', or 'raw'",
            ));
        }
        if !matches!(component_style, "superscript" | "array") {
            return Err(PyValueError::new_err(
                "component_style must be 'superscript' or 'array'",
            ));
        }
        validate_typst_length(index_gap, "index_gap")?;
        if !matches!(tensor_view, "interactive" | "matrix") {
            return Err(PyValueError::new_err(
                "tensor_view must be 'interactive' or 'matrix'",
            ));
        }
        if !matches!(invariant_style, "compact" | "explicit") {
            return Err(PyValueError::new_err(
                "invariant_style must be 'compact' or 'explicit'",
            ));
        }
        validate_typst_length(factor_gap, "factor_gap")?;
        Ok(Self {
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
        })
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
        Self {
            tensor_layout: "schoonschip".to_owned(),
            ..Self::default()
        }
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
        Self {
            tensor_layout: "call".to_owned(),
            commas: Some(true),
            ..Self::default()
        }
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
        resolved.show_dimensions = show_dimensions;
    }
    resolved
}

fn has_renderer_only_settings(settings: &DisplaySettings) -> bool {
    let defaults = DisplaySettings::default();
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

#[derive(Clone, Copy)]
enum TensorDisplayMode {
    Plain,
    Latex,
    Typst,
}

const MAX_DISPLAY_ELEMENTS: usize = 100;
const DISPLAY_EDGE: usize = 3;
const DISPLAY_SLICE_EDGE: usize = 1;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum DisplayIndex {
    Index(usize),
    Ellipsis,
}

fn display_options(mode: TensorDisplayMode, show_dimensions: bool) -> RenderOptions {
    let mut presentation = match mode {
        TensorDisplayMode::Plain => SpensoPrintSettings::compact(),
        TensorDisplayMode::Latex | TensorDisplayMode::Typst => SpensoPrintSettings::typst(),
    };
    presentation.with_dim = show_dimensions;
    presentation_options(mode, presentation)
}

/// Symbolica's default text without the colors and raised digits of a terminal.
pub(crate) fn colorless_text(atom: &Atom) -> String {
    let options = RenderOptions::new().color_mode(ColorMode::Never);
    atom.render().with(&options).to_string()
}

fn presentation_options(
    mode: TensorDisplayMode,
    presentation: SpensoPrintSettings,
) -> RenderOptions {
    match mode {
        TensorDisplayMode::Plain => presentation.nice_symbolica(),
        TensorDisplayMode::Latex => {
            RenderOptions::latex().custom_print_mode(presentation.print_mode())
        }
        TensorDisplayMode::Typst => {
            RenderOptions::typst().custom_print_mode(presentation.print_mode())
        }
    }
    // The other color settings do not affect brackets, and text returned to
    // Python must not depend on the terminal of the process.
    .color_mode(ColorMode::Never)
    .color_builtin_symbols(false)
    .color_top_level_sum(false)
    .terms_on_new_line(false)
    .max_line_length(None)
}

fn display_options_with_settings(
    mode: TensorDisplayMode,
    settings: &DisplaySettings,
) -> RenderOptions {
    let mut presentation = match mode {
        TensorDisplayMode::Plain => SpensoPrintSettings::compact(),
        TensorDisplayMode::Latex | TensorDisplayMode::Typst => SpensoPrintSettings::typst(),
    };
    presentation.with_dim = settings.show_dimensions;
    presentation.parens = settings.parentheses;
    presentation.commas = settings.commas.unwrap_or(settings.tensor_layout == "call");
    presentation.symbol_scripts = settings.symbol_scripts;
    presentation.array_components = settings.component_style == "array";
    presentation.explicit_invariants = settings.invariant_style == "explicit";
    presentation_options(mode, presentation)
}

/// The number of interleaved sequences of palette positions for generated indices.
const ALPHABET_LANES: u64 = 5;

/// Aliases belong to one display, never to the algebraic index namespace. Printers and
/// rich renderers apply them while they read the original Atom tree.
#[derive(Default)]
struct IndexAliases {
    entries: HashMap<(Symbol, Atom), (Option<usize>, IndexDisplay)>,
    // Source spellings belong only to presentation. Encoded indices remain
    // the identity keys of both ordinary aliases and portable render records.
    source_indices: HashMap<(Symbol, Atom), Atom>,
}

impl IndexAliases {
    // Classification is shared with full alias allocation. None labels are generated.
    fn index_label(
        representation: Symbol,
        source: AtomView<'_>,
        style: &str,
    ) -> Option<(IndexPalette, Option<IndexDisplay>)> {
        let metadata = RepresentationMetadata::from_symbol(representation)?;
        let IndexPalette::Cyclic { .. } = metadata.index_palette else {
            return None;
        };
        if Self::compound(source).is_some()
            || (style == "alphabet"
                && source
                    .get_symbol()
                    .is_some_and(|symbol| symbol.has_tag(DUMMY_INDEX_TAG)))
        {
            return Some((metadata.index_palette, None));
        }
        let label = usize::try_from(source)
            .ok()
            .and_then(|position| metadata.index_palette.resolve(position))
            .or_else(|| match source {
                AtomView::Var(variable) => IndexDisplay::from_symbol(variable.get_symbol())
                    .or_else(|| {
                        IndexDisplay::symbol(variable.get_symbol().get_stripped_name()).ok()
                    }),
                _ => None,
            })?;
        Some((metadata.index_palette, Some(label)))
    }

    /// The allocation order of a generated index.
    ///
    /// Contraction dummies `d_counter` and their collision spellings `d_counter_k`
    /// follow both numbers, so that d_9 < d_9_1 < d_10. For every other index,
    /// shorter names come first, so that h(9) precedes h(10).
    fn source_order(source: AtomView<'_>) -> (u8, usize, usize, String) {
        let name = source.to_canonical_string();
        let numbers = source
            .get_symbol()
            .filter(|symbol| symbol.has_tag(DUMMY_INDEX_TAG))
            .and_then(|symbol| {
                let suffix = symbol.get_stripped_name().strip_prefix("d_")?;
                let (counter, collision) = suffix.split_once('_').unwrap_or((suffix, "0"));
                Some((counter.parse().ok()?, collision.parse().ok()?))
            });
        match numbers {
            Some((counter, collision)) => (0, counter, collision, name),
            None => (1, name.len(), 0, name),
        }
    }

    /// Visit each distinct index slot once. Scalar metadata has no indices.
    fn collect_slots(
        atom: AtomView<'_>,
        seen: &mut HashSet<(Symbol, Atom)>,
        slots: &mut Vec<(Symbol, Atom)>,
    ) {
        if let AtomView::Fun(function) = atom {
            let representation = function.get_symbol();
            if representation.is_scalar() {
                return;
            }
            if representation.has_tag(&SPENSO_TAG.representation) && function.get_nargs() == 2 {
                let key = (representation, function.get(1).to_owned());
                if seen.insert(key.clone()) {
                    slots.push(key);
                }
                return;
            }
        }
        for child in atom.children() {
            Self::collect_slots(child, seen, slots);
        }
    }

    /// Labels for a tensor and its free ports, which a zero tensor only declares.
    fn for_descriptor(descriptor: &SymbolicTensor<PartialStructure>, style: &str) -> Self {
        let (mut seen, mut slots) = (HashSet::new(), Vec::new());
        Self::collect_slots(descriptor.expression().as_view(), &mut seen, &mut slots);
        for slot in descriptor.structure().logical_slots() {
            let port = composition::port_atom(slot);
            Self::collect_slots(port.as_view(), &mut seen, &mut slots);
        }
        Self::for_slots(slots, style)
    }

    fn for_atom(atom: &Atom, style: &str) -> Self {
        let mut slots = Vec::new();
        Self::collect_slots(atom.as_view(), &mut HashSet::new(), &mut slots);
        Self::for_slots(slots, style)
    }

    /// Whether every index keeps its own label.
    fn is_empty(&self) -> bool {
        self.entries.is_empty() && self.source_indices.is_empty()
    }

    fn for_slots(native: Vec<(Symbol, Atom)>, style: &str) -> Self {
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let mut source_indices = HashMap::new();
        let mut slots = Vec::with_capacity(native.len());
        for (representation, index) in native {
            // Decode only this terminal index payload, never the tensor or
            // scalar metadata surrounding it. Keep the native key distinct.
            let source = cooking.uncook(index.as_view());
            if source != index {
                source_indices.insert((representation, index.clone()), source.clone());
            }
            slots.push((representation, index, source));
        }
        if style == "raw" {
            return Self {
                source_indices,
                ..Self::default()
            };
        }
        let scoped = slots
            .iter()
            .filter_map(|(representation, index, source)| {
                let (scopes, base) = Self::scope_parts(source.as_view());
                (!scopes.is_empty())
                    .then(|| (*representation, index.clone(), scopes, base.to_owned()))
            })
            .collect::<Vec<_>>();
        let scope_order = scoped
            .iter()
            .map(|(_, _, scopes, _)| scopes.clone())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .enumerate()
            .map(|(i, scope)| (scope, i + 1))
            .collect::<BTreeMap<_, _>>();
        slots.extend(
            scoped
                .iter()
                .map(|(rep, _, _, base)| (*rep, base.clone(), base.clone())),
        );
        let mut occupied: HashMap<Symbol, HashSet<String>> = HashMap::new();
        let mut pending = BTreeMap::new();
        for (representation, index, source) in slots {
            let Some((palette, label)) = Self::index_label(representation, source.as_view(), style)
            else {
                continue;
            };
            if let Some(label) = label {
                occupied
                    .entry(representation)
                    .or_default()
                    .insert(Self::label_key(&label));
            } else {
                pending.insert(
                    (
                        representation.get_name().to_owned(),
                        Self::source_order(source.as_view()),
                        index.to_canonical_string(),
                    ),
                    (representation, index, source, palette),
                );
            }
        }
        let mut aliases = Self {
            source_indices,
            ..Self::default()
        };
        // Preferred letters are all taken before any displaced index moves, so
        // an explicit label only ever changes the indices that it collides with.
        let mut displaced = Vec::new();
        // The numbers of contraction dummies come from a global counter. They fill the
        // labels that all other indices leave free instead of exposing that counter.
        let mut dummies = Vec::new();
        for (_, (representation, index, source, palette)) in pending {
            let IndexPalette::Cyclic { start, labels } = &palette else {
                unreachable!()
            };
            let Some((head, arguments)) = Self::compound(source.as_view()) else {
                dummies.push((representation, index, palette, None));
                continue;
            };
            let (position, display) = if style == "graph" {
                let name = match head.get_name() {
                    "gammalooprs::hedge" => "h",
                    "gammalooprs::edge" => "e",
                    "gammalooprs::vertex" => "v",
                    name => name,
                };
                let suffix = match (name, arguments.as_slice()) {
                    ("h" | "e" | "v", [owner, 1]) => format!("{name}{owner}"),
                    ("h" | "e" | "v", [owner, local]) => format!("{name}{owner}.{local}"),
                    (_, arguments) => format!(
                        "{name}({})",
                        arguments
                            .iter()
                            .map(usize::to_string)
                            .collect::<Vec<_>>()
                            .join(",")
                    ),
                };
                let Some(base) = palette.resolve(*start) else {
                    continue;
                };
                let Ok(suffix) = IndexDisplay::text(suffix) else {
                    continue;
                };
                (*start, base.with_bottom(suffix))
            } else {
                let position = Self::alphabet_position(
                    source.as_view(),
                    head,
                    &arguments,
                    *start,
                    labels.len(),
                );
                let Some(display) = palette.resolve(position) else {
                    continue;
                };
                let used = occupied.entry(representation).or_default();
                if !used.insert(Self::label_key(&display)) {
                    displaced.push((representation, index, palette, Some(position)));
                    continue;
                }
                (position, display)
            };
            aliases
                .entries
                .insert((representation, index), (Some(position), display));
        }
        let mut dummy_positions = HashMap::new();
        for (representation, index, palette, preferred) in displaced.into_iter().chain(dummies) {
            let IndexPalette::Cyclic { start, .. } = &palette else {
                unreachable!()
            };
            let used = occupied.entry(representation).or_default();
            // Every position before the previous dummy is taken already.
            let first = preferred
                .or_else(|| dummy_positions.get(&representation).copied())
                .unwrap_or(*start);
            // Exhaustion is possible for a custom palette that starts near the last position.
            let free = (first..=Self::last_position())
                .chain(*start..first)
                .find_map(|position| {
                    let display = palette.resolve(position)?;
                    used.insert(Self::label_key(&display))
                        .then_some((position, display))
                });
            if let Some((position, display)) = free {
                if preferred.is_none() {
                    dummy_positions.insert(representation, position);
                }
                aliases
                    .entries
                    .insert((representation, index), (Some(position), display));
            }
        }
        let mut scoped_displays = Vec::new();
        for (representation, index, scopes, base) in scoped {
            let Some(metadata) = RepresentationMetadata::from_symbol(representation) else {
                continue;
            };
            let base_display = aliases
                .entries
                .get(&(representation, base.clone()))
                .map(|(_, display)| display.clone())
                .or_else(|| {
                    usize::try_from(base.as_view())
                        .ok()
                        .and_then(|position| metadata.index_palette.resolve(position))
                })
                .or_else(|| match base.as_view() {
                    AtomView::Var(var) => {
                        IndexDisplay::from_symbol(var.get_symbol()).or_else(|| {
                            IndexDisplay::symbol(var.get_symbol().get_stripped_name()).ok()
                        })
                    }
                    _ => IndexDisplay::text(base.to_canonical_string()).ok(),
                });
            if let Some(display) = base_display {
                scoped_displays.push((representation, index, scopes, display));
            }
        }
        for (scope, mut count) in scope_order {
            let group = scoped_displays
                .iter()
                .filter(|(_, _, scopes, _)| *scopes == scope)
                .collect::<Vec<_>>();
            let decorated = loop {
                // Text displays are bounded; retain a unique scope label even
                // when the number of scopes exceeds the prime-string limit.
                let primes = IndexDisplay::text(if count <= 1024 {
                    "′".repeat(count)
                } else {
                    format!("′({count})")
                })
                .unwrap();
                let decorated = group
                    .iter()
                    .map(|(rep, index, _, display)| {
                        (
                            *rep,
                            index.clone(),
                            display.clone().with_top(primes.clone()),
                        )
                    })
                    .collect::<Vec<_>>();
                if decorated.iter().all(|(rep, _, display)| {
                    let label = Self::label_key(display);
                    !occupied.get(rep).is_some_and(|used| used.contains(&label))
                }) {
                    break decorated;
                }
                count += 1;
            };
            for (rep, index, display) in decorated {
                occupied
                    .entry(rep)
                    .or_default()
                    .insert(Self::label_key(&display));
                aliases.entries.insert((rep, index), (None, display));
            }
        }
        aliases
    }

    /// The largest palette position that the target represents and can subscript.
    fn last_position() -> usize {
        usize::try_from(i64::MAX).unwrap_or(usize::MAX)
    }

    /// The palette position that a graph index takes in every display.
    fn alphabet_position(
        source: AtomView<'_>,
        head: Symbol,
        arguments: &[usize],
        start: usize,
        letters: usize,
    ) -> usize {
        let (lane, rank) = Self::alphabet_lane(head, arguments);
        let position = Self::palette_position(
            lane,
            rank,
            Self::stable_hash(&source.to_canonical_string()),
            start as u64,
            letters as u64,
            Self::last_position() as u64,
        );
        usize::try_from(position).expect("palette positions do not exceed the last usize position")
    }

    /// The position of a lane rank in a palette of `letters` labels from `start` to `last`.
    ///
    /// The first cycle, whose labels carry no subscript, belongs to the primary
    /// half-edges `hedge(0, 1)` to `hedge(letters - 1, 1)`: with the built-in palettes
    /// they read `a, b, c, d` or `μ, ν, ρ, σ`. Every other index takes its lane
    /// position in the later cycles, from `start + letters` on, where the remaining
    /// primary half-edges continue the half-edge lane from rank zero. A palette with
    /// no position after its first cycle reserves nothing and lays its lanes out from
    /// `start`.
    fn palette_position(
        lane: u64,
        rank: Option<u64>,
        hash: u64,
        start: u64,
        letters: u64,
        last: u64,
    ) -> u64 {
        if last - start < letters {
            return Self::lane_position(lane, rank, hash, start, last);
        }
        let lanes_start = start + letters;
        match (lane, rank) {
            (0, Some(rank)) if rank < letters => start + rank,
            (0, Some(rank)) => {
                Self::lane_position(lane, Some(rank - letters), hash, lanes_start, last)
            }
            (lane, rank) => Self::lane_position(lane, rank, hash, lanes_start, last),
        }
    }

    /// The position of a rank in its lane, between `start` and `last` inclusive.
    ///
    /// Positions interleave five lanes: half-edges, edges, vertices, a free lane and
    /// everything else. Five is coprime to the length of the built-in palettes, so
    /// consecutive owners cycle through different letters. The lower half of each lane
    /// holds exact ranks. Larger ranks are hashed into the upper half of the same lane.
    ///
    /// Preferred positions are injective only within the exact-rank range, and only
    /// while at least `2 * ALPHABET_LANES` positions remain from `start`. With fewer
    /// remaining positions, or for hashed larger ranks, distinct indices of one lane
    /// can share a preferred position; the allocator in [`Self::for_slots`] then
    /// displaces the later index to the next free label.
    fn lane_position(lane: u64, rank: Option<u64>, hash: u64, start: u64, last: u64) -> u64 {
        // A lower bound than 64-bit targets need keeps hashed subscripts shorter.
        const MAX_EXACT_RANKS: u64 = 1 << 48;
        let positions = last - start + 1;
        let exact_ranks = MAX_EXACT_RANKS.min(positions / ALPHABET_LANES / 2);
        if exact_ranks == 0 {
            // Only a custom palette that starts just below `last` has no room for lanes.
            return start + lane % positions;
        }
        let rank = rank
            .filter(|rank| *rank < exact_ranks)
            .unwrap_or_else(|| exact_ranks + hash % exact_ranks);
        start + rank * ALPHABET_LANES + lane
    }

    /// The lane of a graph index and its rank there, unless the rank overflows.
    ///
    /// Graph half-edges, edges and vertices are numbered from zero, so the primary
    /// index `head(n, 1)` of each takes rank `n` in the lane of its head. Every other
    /// index enters the last lane through an injective pairing of its arguments and
    /// head kind. The names of non-graph heads enter that pairing through a 16-bit
    /// hash, which keeps subscripts short.
    fn alphabet_lane(head: Symbol, arguments: &[usize]) -> (u64, Option<u64>) {
        const NAME_HASHES: u64 = 1 << 16;
        let kind = match head.get_name() {
            "gammalooprs::hedge" => 0,
            "gammalooprs::edge" => 1,
            "gammalooprs::vertex" => 2,
            _ => 3,
        };
        let owner = arguments[0] as u64;
        let local = arguments.get(1).map(|local| *local as u64);
        if kind < 3 && local == Some(1) {
            return (kind, Some(owner));
        }
        let rank = || {
            // Cantor pairing, where zero stands for an absent local label.
            let local = local.map_or(Some(0), |local| local.checked_add(1))?;
            let sum = owner.checked_add(local)?;
            let mut pair = sum
                .checked_mul(sum.checked_add(1)?)
                .map(|product| product / 2)?
                .checked_add(local)?;
            if kind == 3 {
                pair = pair
                    .checked_mul(NAME_HASHES)?
                    .checked_add(Self::stable_hash(head.get_name()) % NAME_HASHES)?;
            }
            pair.checked_mul(ALPHABET_LANES)?.checked_add(kind)
        };
        (4, rank())
    }

    /// FNV-1a, whose values do not depend on the process or the toolchain.
    fn stable_hash(text: &str) -> u64 {
        text.bytes().fold(0xcbf2_9ce4_8422_2325, |hash, byte| {
            (hash ^ u64::from(byte)).wrapping_mul(0x100_0000_01b3)
        })
    }

    fn scope_parts(mut index: AtomView<'_>) -> (Vec<String>, AtomView<'_>) {
        let mut scopes = Vec::new();
        while let AtomView::Fun(function) = index {
            if function.get_symbol() != AbstractIndex::scope_symbol() || function.get_nargs() != 2 {
                break;
            }
            let mut args = function.iter();
            let AtomView::Var(scope) = args.next().unwrap() else {
                break;
            };
            scopes.push(scope.get_symbol().get_name().to_owned());
            index = args.next().unwrap();
        }
        (scopes, index)
    }

    fn argument_key(index: AtomView<'_>) -> String {
        match index {
            AtomView::Var(var) => format!("(\"var\",{:?})", var.get_symbol().get_name()),
            AtomView::Fun(fun) => format!(
                "(\"fun\",{:?},({}))",
                fun.get_symbol().get_name(),
                fun.iter()
                    .map(|arg| format!("{},", Self::argument_key(arg)))
                    .collect::<String>()
            ),
            _ => usize::try_from(index).map_or_else(
                |_| format!("{:?}", index.to_canonical_string()),
                |n| n.to_string(),
            ),
        }
    }

    fn compound(index: AtomView<'_>) -> Option<(Symbol, Vec<usize>)> {
        let AtomView::Fun(function) = index else {
            return None;
        };
        if !function.get_symbol().has_tag(&SPENSO_TAG.index)
            || !(1..=2).contains(&function.get_nargs())
        {
            return None;
        }
        let arguments = function
            .iter()
            .map(usize::try_from)
            .collect::<Result<Vec<_>, _>>()
            .ok()?;
        Some((function.get_symbol(), arguments))
    }

    fn label_key(display: &IndexDisplay) -> String {
        // Unicode spellings and Typst's named Greek symbols have the same glyph.
        let mut key = display.to_typst_source();
        for (glyph, name) in [
            ('α', "alpha"),
            ('β', "beta"),
            ('γ', "gamma"),
            ('δ', "delta"),
            ('ε', "epsilon"),
            ('ζ', "zeta"),
            ('η', "eta"),
            ('θ', "theta"),
            ('ι', "iota"),
            ('κ', "kappa"),
            ('λ', "lambda"),
            ('μ', "mu"),
            ('ν', "nu"),
            ('ξ', "xi"),
            ('ο', "omicron"),
            ('π', "pi"),
            ('ρ', "rho"),
            ('σ', "sigma"),
            ('τ', "tau"),
            ('υ', "upsilon"),
            ('φ', "phi"),
            ('χ', "chi"),
            ('ψ', "psi"),
            ('ω', "omega"),
        ] {
            key = key.replace(glyph, name);
        }
        key
    }

    fn typst_source(&self, style: &str) -> String {
        let record = |representation: Symbol, index: &Atom, label: String| {
            let (head, arguments) = match index.as_view() {
                AtomView::Fun(function) => {
                    let arguments = function
                        .iter()
                        .map(|argument| format!("{},", Self::argument_key(argument)))
                        .collect::<String>();
                    (function.get_symbol(), format!("({arguments})"))
                }
                AtomView::Var(variable) => (variable.get_symbol(), "none".to_owned()),
                _ => unreachable!(),
            };
            format!(
                "({:?},{:?},{arguments},{label}),",
                representation.get_name(),
                head.get_name()
            )
        };
        let mut records = self
            .entries
            .iter()
            .map(|((representation, index), (position, display))| {
                let label = if style == "graph" || position.is_none() {
                    format!("${}$", display.to_typst_source())
                } else {
                    position.unwrap().to_string()
                };
                record(*representation, index, label)
            })
            .collect::<Vec<_>>();
        records.extend(
            self.source_indices
                .iter()
                .filter(|(key, _)| !self.entries.contains_key(*key))
                .map(|((representation, index), source)| {
                    record(
                        *representation,
                        index,
                        format!(
                            "${}$",
                            format_atom_with_mode(source, TensorDisplayMode::Typst, false)
                        ),
                    )
                }),
        );
        records.sort();
        format!("({})", records.join(""))
    }
}

fn format_atom_with_settings(
    atom: &Atom,
    mode: TensorDisplayMode,
    settings: &DisplaySettings,
) -> String {
    format_atom_with_options(
        atom,
        &display_options_with_settings(mode, settings),
        &settings.index_style,
    )
}

fn format_atom_with_mode(atom: &Atom, mode: TensorDisplayMode, show_dimensions: bool) -> String {
    format_atom_with_options(atom, &display_options(mode, show_dimensions), "alphabet")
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
        &display_options_with_settings(mode, settings),
        &settings.index_style,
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
        &display_options(TensorDisplayMode::Plain, show_dimensions),
        "alphabet",
    )
}

fn latex_options(settings: &DisplaySettings, max_line_length: Option<usize>) -> RenderOptions {
    display_options_with_settings(TensorDisplayMode::Latex, settings)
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
        &settings.index_style,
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
        &settings.index_style,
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
    let commas = match settings.commas {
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
        settings.tensor_layout,
        settings.component_style,
        settings.invariant_style,
        settings.show_dimensions,
        settings.parentheses,
        commas,
        settings.symbol_scripts,
        settings.index_gap,
        settings.factor_gap,
        IndexAliases::for_atom(atom, &settings.index_style).typst_source(&settings.index_style),
    )
}

fn typst_custom_print_source(settings: &DisplaySettings, atom: &Atom) -> PyResult<String> {
    let options = display_options_with_settings(TensorDisplayMode::Typst, settings);
    let attachments = portable_attachments(atom).map_err(PyRuntimeError::new_err)?;
    let mut heads = labels::typst_heads(atom);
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
    let aliases = IndexAliases::for_atom(atom, &settings.index_style);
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
    let aliases = IndexAliases::for_descriptor(value, &settings.index_style);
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
    let aliases = IndexAliases::for_descriptor(&tensor.descriptor, &settings.index_style);
    let options = display_options_with_settings(mode, settings);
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
    let aliases = IndexAliases::for_descriptor(&tensor.descriptor, &settings.index_style);
    let options = display_options_with_settings(TensorDisplayMode::Typst, settings);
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
        let aliases = IndexAliases::for_descriptor(&tensor.descriptor, &settings.index_style);
        let _ = write!(
            html,
            r#" <span data-spenso-interface data-rank="{}" aria-label="Logical ports" style="display:inline-grid;grid-template-rows:auto auto;vertical-align:middle;column-gap:{}">"#,
            slots.len(),
            escape_html(&settings.index_gap),
        );
        for (axis, slot) in slots.into_iter().enumerate() {
            let row = IndexAliases::port_row(slot);
            let grid_row = match row {
                IndexRow::Top => 1,
                IndexRow::Bottom => 2,
            };
            let label = aliases.port_html(py, slot, settings)?;
            let _ = write!(
                html,
                r#"<span data-spenso-axis="{axis}" data-index-row="{}" style="grid-column:{};grid-row:{grid_row}">{label}"#,
                row.as_str(),
                axis + 1,
            );
            if settings.show_dimensions {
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
    if settings.tensor_view == "interactive"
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
///
/// Examples
/// --------
/// >>> from symbolica import S
/// >>> expression = S("x") + 1
/// >>> from symbolica.community.tensor import format_tensor
/// >>> output = format_tensor(expression)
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
///
/// Examples
/// --------
/// >>> from symbolica import S
/// >>> expression = S("x") + 1
/// >>> from symbolica.community.tensor import to_typst
/// >>> output = to_typst(expression)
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
///
/// Examples
/// --------
/// >>> from symbolica import S
/// >>> from symbolica.community.tensor import to_typst_project
/// >>> project = to_typst_project(S("x") + 1)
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
///
/// Examples
/// --------
/// >>> from symbolica import S
/// >>> expression = S("x") + 1
/// >>> from symbolica.community.tensor import to_html
/// >>> output = to_html(expression)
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
///
/// Examples
/// --------
/// >>> from symbolica import S
/// >>> expression = S("x") + 1
/// >>> from symbolica.community.tensor import to_svg
/// >>> output = to_svg(expression)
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
///
/// Examples
/// --------
/// >>> from symbolica import S
/// >>> expression = S("x") + 1
/// >>> from symbolica.community.tensor import formatted
/// >>> output = formatted(expression)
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
    use symbolica::atom::{FunctionBuilder, NamespacedSymbol, SymbolBuilder};
    use symbolica::printer::RenderExt;
    use symbolica::{function, symbol};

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
            assert_eq!(settings.index_style, style);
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
        assert_eq!(DisplaySettings::default().index_style, "alphabet");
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
            assert_eq!(settings.component_style, style);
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
        assert_eq!(DisplaySettings::default().component_style, "superscript");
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
            Atom::num(5),
        ];
        indices.extend([0, 4, 5, 6, 7].map(|i| graph_index("gammalooprs::hedge", &[i, 1])));
        let atom = indexed_test_tensor(indices);
        let aliases = IndexAliases::for_atom(&atom, "alphabet");
        let mut positions = aliases
            .entries
            .values()
            .filter_map(|(position, _)| *position)
            .collect::<Vec<_>>();
        positions.sort();
        // Only hedge(0, 1) and hedge(4, 1) are displaced: the first past the taken
        // ν and ρ to σ, the second past the numeral 5 to the next position.
        assert_eq!(positions, [4, 6, 10, 15, 20]);
        let raw = DisplaySettings {
            index_style: "raw".to_owned(),
            ..DisplaySettings::default()
        };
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

        // hedge(0, 1) to hedge(3, 1) take the subscriptless cycle. The lanes start
        // with the next cycle, at position 5, where the half-edge lane continues.
        let hedge = |owner| graph_index("gammalooprs::hedge", &[owner, 1]);
        for (index, position) in [
            (hedge(0), 1),
            (hedge(1), 2),
            (hedge(2), 3),
            (hedge(3), 4),
            (hedge(4), 5),
            (hedge(5), 10),
            (graph_index("gammalooprs::edge", &[0, 1]), 6),
            (graph_index("gammalooprs::edge", &[2, 1]), 16),
            (graph_index("gammalooprs::vertex", &[0, 1]), 7),
            (graph_index("gammalooprs::vertex", &[1, 1]), 12),
        ] {
            assert_eq!(alphabet_label(&index), alphabet_label(&Atom::num(position)));
        }
    }

    #[test]
    fn primary_half_edges_take_the_subscriptless_cycle_in_every_display() {
        let hedge = |owner| graph_index("gammalooprs::hedge", &[owner, 1]);
        // hedge(0, 1) to hedge(3, 1) take the four letters without a subscript.
        // hedge(4, 1), edge(0, 1) and vertex(0, 1) start the next cycle.
        let graph_indices = [
            hedge(0),
            hedge(1),
            hedge(2),
            hedge(3),
            hedge(4),
            graph_index("gammalooprs::edge", &[0, 1]),
            graph_index("gammalooprs::vertex", &[0, 1]),
        ];
        for (rep, dimension, letters) in [
            (
                LibraryRep::from(ColorAdjoint {}),
                Atom::num(8),
                ["a", "b", "c", "d"].map(|letter| format!("<mi>{letter}</mi>")),
            ),
            (
                LibraryRep::from(Minkowski {}),
                Atom::var(symbol!("display_index_tests::D")),
                ["𝜇", "𝜈", "𝜌", "𝜎"]
                    .map(|letter| format!("<mi mathvariant=\"normal\">{letter}</mi>")),
            ),
        ] {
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
            let numbered = tensor(&(1..=7).map(Atom::num).collect::<Vec<_>>());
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

        // The explicit index has the letter of hedge(4, 1), which passes edge(0, 1)
        // at position 6 and takes the next free one.
        let (fifth, edge) = (hedge(4), graph_index("gammalooprs::edge", &[0, 1]));
        let indices = [Atom::num(5), fifth.clone(), edge.clone()];
        assert_eq!(position(&indices[..2], &fifth), Some(6));
        assert_eq!(position(&indices, &fifth), Some(7));
        assert_eq!(position(&indices, &edge), Some(6));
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
        // follow in numeric order and skip the edge and the vertex at 6 and 7.
        let hedge = |owner| graph_index("gammalooprs::hedge", &[owner, 1]);
        let indices = [
            (dummy(10), 5),
            (dummy(9), 4),
            (dummy(100), 8),
            (Atom::num(1), 0),
            (hedge(0), 3),
            (hedge(1), 2),
            (graph_index("gammalooprs::edge", &[0, 1]), 6),
            (graph_index("gammalooprs::vertex", &[0, 1]), 7),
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
    fn lane_positions_stay_in_their_lane_for_every_usize_width() {
        for last in [u64::from(u32::MAX), i64::MAX.unsigned_abs()] {
            for start in [0, 1, 1000] {
                let exact_ranks = (1 << 48).min((last - start + 1) / ALPHABET_LANES / 2);
                let hashed = start + exact_ranks * ALPHABET_LANES;
                for lane in 0..ALPHABET_LANES {
                    let position =
                        |rank, hash| IndexAliases::lane_position(lane, rank, hash, start, last);
                    assert_eq!(position(Some(0), 7), start + lane);
                    assert_eq!(
                        position(Some(exact_ranks - 1), 7),
                        hashed - ALPHABET_LANES + lane
                    );
                    for rank in [Some(exact_ranks), Some(u64::MAX), None] {
                        for hash in [0, 1, exact_ranks - 1, exact_ranks, u64::MAX] {
                            let position = position(rank, hash);
                            assert!((hashed..=last).contains(&position), "{position}");
                            assert_eq!((position - start) % ALPHABET_LANES, lane);
                        }
                    }
                }
            }
            for start in last - 9..=last {
                for lane in 0..ALPHABET_LANES {
                    let position = IndexAliases::lane_position(lane, None, u64::MAX, start, last);
                    assert!((start..=last).contains(&position), "{position}");
                }
            }
        }

        // Truncated to 32 bits, the position of edge(858993459, 1) is that of hedge(4, 1).
        let edge = graph_index("gammalooprs::edge", &[1]);
        let head = edge.as_fun_view().unwrap().get_symbol();
        let (lane, rank) = IndexAliases::alphabet_lane(head, &[858_993_459, 1]);
        let position = |last| IndexAliases::palette_position(lane, rank, 0, 1, 4, last);
        assert_eq!(position(i64::MAX.unsigned_abs()), (1 << 32) + 5);
        // On 32 bits it takes the first hashed position of the edge lane instead.
        assert_eq!(
            position(u64::from(u32::MAX)),
            429_496_729 * ALPHABET_LANES + 6
        );
    }

    #[test]
    fn colliding_preferred_positions_near_the_last_position_are_displaced() {
        let last = IndexAliases::last_position();
        let hedge = |owner| graph_index("gammalooprs::hedge", &[owner, 1]);
        let edge = |owner| graph_index("gammalooprs::edge", &[owner, 1]);
        let mut indices = (0..7).map(hedge).collect::<Vec<_>>();
        indices.extend((0..2).map(edge));
        let preferred = |index: &Atom, start| {
            let (head, arguments) = IndexAliases::compound(index.as_view()).unwrap();
            IndexAliases::alphabet_position(index.as_view(), head, &arguments, start, 4)
        };
        // A palette starting at `last - 12` leaves nine lane positions after its first
        // cycle, too few for exact ranks: edge(0, 1) and edge(1, 1) both prefer
        // `last - 7`. Starting at `last - 16` leaves thirteen, one exact rank per lane,
        // so hedge(5, 1) and hedge(6, 1) share their hashed position `last - 7`.
        for (start, colliding) in [
            (last - 12, [edge(0), edge(1)]),
            (last - 16, [hedge(5), hedge(6)]),
        ] {
            let [first, second] = colliding.map(|index| preferred(&index, start));
            assert_eq!((first, second), (last - 7, last - 7));
            let rep = LibraryRep::new_dual_with_index_palette(
                &format!("display_index_tests::near_last_{}", last - start),
                IndexPalette::cyclic(
                    start,
                    ["alpha", "beta", "gamma", "delta"]
                        .map(|name| IndexDisplay::symbol(name).unwrap()),
                )
                .unwrap(),
            )
            .unwrap();
            let tensor = indices.iter().fold(
                FunctionBuilder::new(spenso::tensor_symbol!("display_index_tests::NearLast")),
                |tensor, index| tensor.add_arg(rep.to_symbolic([Atom::num(4), index.clone()])),
            );
            // The allocator displaces each collision to a distinct free label.
            let aliases = IndexAliases::for_atom(&tensor.finish(), "alphabet");
            assert_eq!(aliases.entries.len(), indices.len());
            let positions = aliases
                .entries
                .values()
                .map(|(position, _)| position.unwrap())
                .collect::<HashSet<_>>();
            assert_eq!(positions.len(), indices.len(), "{positions:?}");
            assert!(
                positions
                    .iter()
                    .all(|position| (start..=last).contains(position))
            );
            let labels = aliases
                .entries
                .values()
                .map(|(_, display)| IndexAliases::label_key(display))
                .collect::<HashSet<_>>();
            assert_eq!(labels.len(), indices.len());
        }
    }

    #[test]
    fn palette_positions_reserve_the_first_cycle_and_stay_injective() {
        let heads = ["hedge", "edge", "vertex", "custom"].map(|head| {
            graph_index(&format!("gammalooprs::{head}"), &[1])
                .as_fun_view()
                .unwrap()
                .get_symbol()
        });
        for last in [u64::from(u32::MAX), i64::MAX.unsigned_abs()] {
            for letters in [1, 2, 3, 4, 64] {
                for start in [0, 1, 1000] {
                    let mut positions = HashSet::new();
                    for (kind, head) in heads.iter().enumerate() {
                        // The name hash of other heads lifts their pairings above the
                        // exact ranks of 32-bit targets beyond a few owners.
                        let owners = if kind < 3 {
                            3 * letters as usize + 10
                        } else {
                            8
                        };
                        for owner in 0..owners {
                            for local in [None, Some(0), Some(1), Some(2), Some(7)] {
                                let arguments = match local {
                                    Some(local) => vec![owner, local],
                                    None => vec![owner],
                                };
                                let (lane, rank) = IndexAliases::alphabet_lane(*head, &arguments);
                                let position = IndexAliases::palette_position(
                                    lane, rank, 7, start, letters, last,
                                );
                                assert!(positions.insert(position), "{arguments:?} {position}");
                                if kind == 0 && local == Some(1) && (owner as u64) < letters {
                                    assert_eq!(position, start + owner as u64);
                                } else {
                                    assert!(position >= start + letters, "{position}");
                                }
                            }
                        }
                    }
                }
                // Palettes that start near the last position stay in range, and
                // reserve the first cycle whenever a position follows it.
                for start in last - letters - 9..=last {
                    for (kind, head) in heads.iter().enumerate() {
                        for owner in [0, 1, letters as usize, usize::MAX] {
                            let arguments = [owner, 1];
                            let (lane, rank) = IndexAliases::alphabet_lane(*head, &arguments);
                            for hash in [0, u64::MAX] {
                                let position = IndexAliases::palette_position(
                                    lane, rank, hash, start, letters, last,
                                );
                                assert!((start..=last).contains(&position), "{position}");
                                if last - start >= letters {
                                    let primary = kind == 0 && (owner as u64) < letters;
                                    assert_eq!(position < start + letters, primary);
                                }
                            }
                        }
                    }
                }
            }
        }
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
        let settings = DisplaySettings {
            index_style: "graph".to_owned(),
            ..DisplaySettings::default()
        };
        let aliases = IndexAliases::for_atom(&atom, "graph");
        let labels = aliases
            .entries
            .values()
            .map(|(_, display)| display.to_native_string())
            .collect::<HashSet<_>>();
        assert_eq!(labels.len(), 6);
        for expected in [
            "mu_(h4)",
            "mu_(e4)",
            "mu_(v4)",
            "mu_(h(4))",
            "mu_(h4.0)",
            "mu_(h4.2)",
        ] {
            assert!(labels.contains(expected), "missing {expected}: {labels:?}");
        }
        for mode in [
            TensorDisplayMode::Plain,
            TensorDisplayMode::Latex,
            TensorDisplayMode::Typst,
        ] {
            let rendered = format_atom_with_settings(&atom, mode, &settings);
            assert!(
                !rendered.contains("spenso_index_"),
                "display symbol escaped into output: {rendered}"
            );
            assert!(
                rendered.contains("h4") && !rendered.contains("h4.1"),
                "graph identity absent: {rendered}"
            );
        }
        assert!(typst_settings_source(&settings, &atom).contains("$attach(mu,b:upright(\"h4\"))$"));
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
            let settings = DisplaySettings {
                index_style: style.to_owned(),
                ..DisplaySettings::default()
            };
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

        let settings = DisplaySettings {
            index_style: "raw".to_owned(),
            ..DisplaySettings::default()
        };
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
            assert_eq!(aliases.port_label(slot, &settings), label);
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
            let settings = DisplaySettings {
                symbol_scripts,
                ..DisplaySettings::default()
            };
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
        let array = DisplaySettings {
            component_style: "array".to_owned(),
            ..DisplaySettings::default()
        };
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
        let settings = DisplaySettings {
            tensor_layout: "invalid".into(),
            ..DisplaySettings::default()
        };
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
            let settings = DisplaySettings {
                show_dimensions,
                ..DisplaySettings::default()
            };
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
        for valid in ["0pt", "0.08em", "-1.5mm", ".25%"] {
            assert!(validate_typst_length(valid, "gap").is_ok(), "{valid}");
        }
        for invalid in ["", "10", "1garbage", "NaNem", "infpt"] {
            assert!(validate_typst_length(invalid, "gap").is_err(), "{invalid}");
        }
    }

    #[test]
    fn standalone_typst_source_rejects_renderer_only_settings() {
        assert!(validate_typst_source_settings(&DisplaySettings::default()).is_ok());
        assert!(validate_plain_source_settings(&DisplaySettings::default()).is_ok());
        assert!(validate_typst_source_settings(&DisplaySettings::schoonschip()).is_err());
        assert!(validate_plain_source_settings(&DisplaySettings::call()).is_err());
        let spaced = DisplaySettings {
            index_gap: "0.2em".to_owned(),
            ..DisplaySettings::default()
        };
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
