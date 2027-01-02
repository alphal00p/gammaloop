//! MathML strings of tensor notation for callers outside Symbolica's own printer.
//!
//! [`structured`](super::structured) describes the notation and Symbolica renders it.
//! This module only adapts that rendering to callers that embed fragments: it offers
//! the imported scalar labels, accepts index aliases as MathML, removes the `math` root
//! and the viewer metadata, and reports why an export failed.
//!
//! Use [`render`] to offer tensor notation to an interactive printer, [`expression`]
//! to export an entire expression, and [`fragment`] to embed a printer's output.
//! Each entry point has an example demonstrating its distinct boundary.
use super::structured::StructuredPrintContext;
use super::{TensorLayout, structured};
use crate::network::tags;
use std::collections::HashMap;
use std::num::ParseFloatError;
use std::sync::{LazyLock, RwLock};
use symbolica::atom::{AtomCore, AtomView, Symbol};
use symbolica::printer::mathml::MathMlLimits;
use symbolica::printer::{
    PrintError, PrintFragment, PrintMode, PrintOutput, PrintRole, PrintUserData, Render,
    RenderOptions,
};
use symbolica_notation::{MathMl, MathMlSubset};
use thiserror::Error;

const MAX_BYTES: usize = 4096;
/// Viewer metadata may exceed the fragment itself, which is checked after removal.
const MAX_LEAF_BYTES: usize = 16 * MAX_BYTES;
const MAX_LEAF_NODES: usize = 256;
const MAX_LEAF_DEPTH: usize = 32;
const MAX_EXPORT_BYTES: usize = 16 * 1024 * 1024;

// An interned Symbolica symbol cannot acquire a printer later. Preserve its
// algebraic identity and consult its imported display label only when drawing.
static SCALAR_LABELS: LazyLock<RwLock<HashMap<Symbol, MathMlSubset>>> =
    LazyLock::new(|| RwLock::new(HashMap::new()));

/// Set or clear the MathML label for a scalar that was interned without a
/// printer. Model-owned and user-defined native printers take precedence, as does
/// a `print` template, even if the symbol receives it later.
///
/// ```
/// use spenso::network::tags::mathml::{scalar_label_fragment, set_scalar_label};
/// use symbolica::{atom::{Atom, AtomCore}, symbol};
/// use symbolica_notation::MathMlSubset;
/// let x = symbol!("scalar_label_example::x");
/// let label = MathMlSubset::parse("<msub><mi>m</mi><mi>e</mi></msub>")?;
/// set_scalar_label(x, Some(&label));
/// assert!(scalar_label_fragment(Atom::var(x).as_view()).is_some());
/// set_scalar_label(x, None);
/// assert!(scalar_label_fragment(Atom::var(x).as_view()).is_none());
/// # Ok::<(), symbolica_notation::MathMlSubsetError>(())
/// ```
pub fn set_scalar_label(symbol: Symbol, label: Option<&MathMlSubset>) {
    if has_native_display(symbol) {
        return;
    }
    let mut labels = SCALAR_LABELS.write().unwrap();
    if let Some(label) = label {
        labels.insert(symbol, label.clone());
    } else {
        labels.remove(&symbol);
    }
}

fn has_native_display(symbol: Symbol) -> bool {
    symbol.get_print_function().is_some() || symbol.get_display().is_some()
}

/// A registered scalar label as a layout that Symbolica groups in its context.
///
/// Offer it from a scoped MathML printer beside
/// [`structured_print`](super::structured::structured_print). `None` leaves the atom
/// to its own native display, if it has one, or to the ordinary printer.
///
/// # Examples
///
/// ```
/// use spenso::network::tags::mathml;
/// use symbolica::prelude::*;
/// use symbolica::printer::mathml::MathMlLimits;
/// use symbolica_notation::MathMlSubset;
///
/// let x = symbol!("scalar_label_fragment_example::x");
/// let label = MathMlSubset::parse("<msub><mi>m</mi><mi>e</mi></msub>")?;
/// mathml::set_scalar_label(x, Some(&label));
/// let html = Render::new(RenderOptions::mathml())
///     .with_print(|atom, _| mathml::scalar_label_fragment(atom))
///     .mathml(&Atom::var(x).pow(2), &MathMlLimits::new())?;
/// assert!(html.contains(&label.to_mathml()));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn scalar_label_fragment(atom: AtomView<'_>) -> Option<PrintFragment> {
    let AtomView::Var(variable) = atom else {
        return None;
    };
    let symbol = variable.get_symbol();
    // A symbol can acquire a template after its label was imported.
    if has_native_display(symbol) {
        return None;
    }
    let labels = SCALAR_LABELS.read().unwrap();
    Some(structured::mathml_source(labels.get(&symbol)?.to_mathml()))
}

fn fits(atom: AtomView<'_>, remaining: &mut usize, depth: usize) -> bool {
    fn visit(atom: AtomView<'_>, remaining: &mut usize, bytes: &mut usize, depth: usize) -> bool {
        if *remaining == 0 || depth > MAX_LEAF_DEPTH || atom.get_byte_size() > MAX_BYTES {
            return false;
        }
        *remaining -= 1;
        let size = atom.get_symbol().map_or_else(
            || {
                if matches!(atom, AtomView::Num(_)) {
                    atom.get_byte_size()
                } else {
                    2
                }
            },
            |symbol| symbol.get_name().len() + 2,
        );
        let Some(left) = bytes.checked_sub(size) else {
            return false;
        };
        *bytes = left;
        atom.children()
            .all(|child| visit(child, remaining, bytes, depth + 1))
    }
    let mut bytes = MAX_BYTES;
    visit(atom, remaining, &mut bytes, depth)
}

/// Prepare a complete, path-free MathML fragment for embedding in a semantic leaf.
///
/// Native and custom printer output must fit within 4096 bytes and contain no
/// `math` root or omission placeholder. Remove actual `data-symbolica-*`
/// attributes while preserving token text and other attributes, including the
/// descriptions of open axes. Malformed opening attributes decline.
/// `None` means this fragment cannot be embedded under that contract; callers
/// offering optional notation may defer to their ordinary structural printer.
/// This removes viewer metadata, not arbitrary untrusted HTML.
///
/// # Examples
///
/// ```
/// use spenso::network::tags::mathml;
///
/// let native = r#"<mi data-symbolica-path="0">x</mi>"#.to_owned();
/// assert_eq!(mathml::fragment(native).as_deref(), Some("<mi>x</mi>"));
/// ```
pub fn fragment(value: String) -> Option<String> {
    MathMl::fragment(value, MAX_BYTES)
}

/// Render one complete, bounded semantic tensor leaf without a `<math>` root.
///
/// The index resolver receives the representation and the original index Atom;
/// returning `None` keeps its representation-owned palette or ordinary label.
/// The role is the position of the atom in a larger expression, so that the leaf is
/// grouped as a power base or a factor needs. Arithmetic roots remain owned by
/// Symbolica's structural expression viewer.
/// `None` declines this notation offer for an unsupported leaf, invalid settings,
/// or a leaf outside the interactive bounds. A registered printer that returns this
/// result also leaves its atom to the scoped printer of [`structured::scoped_options`].
/// Use [`expression`] when a complete export or a diagnostic is required.
///
/// # Examples
///
/// ```
/// use spenso::network::tags::mathml;
/// use spenso::tensor_symbol;
/// use symbolica::atom::{Atom, AtomCore};
/// use symbolica::printer::{PrintRole, RenderOptions};
///
/// let tensor = Atom::var(tensor_symbol!("mathml_example::T"));
/// let html = mathml::render(
///     tensor.as_view(), &RenderOptions::mathml(), PrintRole::Root, &|_, _| None,
/// );
/// assert_eq!(html.as_deref(), Some("<mi>T</mi>"));
/// ```
pub fn render(
    atom: AtomView<'_>,
    options: &RenderOptions,
    role: PrintRole,
    index: &dyn for<'a> Fn(Symbol, AtomView<'a>) -> Option<String>,
) -> Option<String> {
    if structured::yields_to_scope(options) || !fits(atom, &mut { MAX_LEAF_NODES }, 0) {
        return None;
    }
    validate_options(options).ok()?;
    let symbol = atom.get_symbol()?;
    let notation = Notation::new(index);
    let options = &structured::scoped_options(options);
    let mut described = notation.print(atom, options);
    if described.is_none() && !tags::tensor_has_custom_print(symbol) {
        return None;
    }
    let limits = MathMlLimits::new().max_bytes(MAX_LEAF_BYTES);
    let body = notation
        .export(atom, role, options, &limits, |child, options| {
            // The leaf itself is offered once, unless its own printer drew it.
            if described.is_some() && child == atom {
                Ok(described.take())
            } else {
                Ok(notation.print(child, options))
            }
        })
        .ok()?;
    fragment(body)
}

/// Validate tensor presentation options without rendering an expression.
///
/// [`render`] and [`expression`] accept the same settings. Symbolica chooses the space
/// between indices and factors, so `spenso.index_gap` and `spenso.factor_gap` no longer
/// change the output. They are still checked, so a misspelled value is reported.
///
/// # Errors
///
/// Returns [`ExportError::InvalidSettings`] for an unsupported tensor layout or
/// invalid index or factor spacing, preserving numeric parsing errors as sources.
///
/// # Examples
///
/// ```
/// use spenso::network::tags::mathml;
/// use spenso::network::tags::mathml::ExportError;
/// use symbolica::printer::{PrintUserData, RenderOptions};
///
/// let mut options = RenderOptions::mathml();
/// mathml::validate_options(&options)?;
/// options.custom_print_mode.insert(
///     "spenso.tensor_layout".into(), PrintUserData::String("unsupported".into()),
/// );
/// assert!(matches!(mathml::validate_options(&options), Err(ExportError::InvalidSettings { .. })));
/// # Ok::<(), ExportError>(())
/// ```
pub fn validate_options(options: &RenderOptions) -> Result<(), ExportError> {
    if TensorLayout::from_options(options).is_none() {
        return Err(ExportError::InvalidSettings {
            key: TensorLayout::OPTION,
            source: None,
        });
    }
    for key in ["spenso.index_gap", "spenso.factor_gap"] {
        let Some(PrintUserData::String(value)) = options.custom_print_mode.get(key) else {
            continue;
        };
        let invalid = |source| ExportError::InvalidSettings { key, source };
        let number = ["pt", "mm", "cm", "in", "em", "%", "ex", "px"]
            .into_iter()
            .find_map(|unit| value.strip_suffix(unit))
            .ok_or(invalid(None))?;
        let number = number
            .parse::<f64>()
            .map_err(|source| invalid(Some(source)))?;
        if !number.is_finite() {
            return Err(invalid(None));
        }
    }
    Ok(())
}

/// Render a complete static MathML fragment using the interactive tensor notation.
///
/// Symbolica lays out the arithmetic and every tensor leaf, as in
/// [`Render::mathml`]. No argument is paged or replaced by an
/// omission marker. The complete export accepts 1,000,000 nodes, 64 nested levels and
/// 16 MiB of output. The role and the index resolver have the same
/// contract as in [`render`].
///
/// # Errors
///
/// Returns [`ExportError::InvalidSettings`] for an unsupported layout or invalid
/// spacing, [`ExportError::SourceLimit`] when the expression has too many nodes or
/// levels, and [`ExportError::IncompleteOutput`] when the output is too long or a tensor
/// cannot be shown completely. No partial expression is returned.
///
/// # Examples
///
/// ```
/// use spenso::network::tags::mathml;
/// use spenso::network::tags::mathml::ExportError;
/// use symbolica::atom::{Atom, AtomCore};
/// use symbolica::printer::{PrintRole, RenderOptions};
///
/// let value = Atom::num(7);
/// let html = mathml::expression(
///     value.as_view(), &RenderOptions::mathml(), PrintRole::Root, &|_, _| None,
/// )?;
/// assert!(html.contains("<mn>7</mn>"));
/// # Ok::<(), ExportError>(())
/// ```
pub fn expression(
    atom: AtomView<'_>,
    options: &RenderOptions,
    role: PrintRole,
    index: &dyn for<'a> Fn(Symbol, AtomView<'a>) -> Option<String>,
) -> Result<String, ExportError> {
    validate_options(options)?;
    let options = structured::scoped_options(options).mode(PrintMode::MathML);
    let notation = Notation::new(index);
    let limits = MathMlLimits::new().max_bytes(MAX_EXPORT_BYTES);
    let body = notation.export(atom, role, &options, &limits, |child, options| {
        let output = notation.print(child, options);
        // Symbolica would show the ordinary call instead of a rejected template, so a
        // tensor would lose its index labels.
        match &output {
            Some(PrintOutput::Owned(layout)) if layout.validate_for(child).is_err() => Err(Aborted),
            _ => Ok(output),
        }
    })?;
    MathMl::fragment(body, MAX_EXPORT_BYTES).ok_or(ExportError::IncompleteOutput)
}

/// The contents of the `math` root in Symbolica's complete MathML output.
pub(super) fn body(html: &str) -> Option<&str> {
    let body = html.split_once('>')?.1.strip_suffix("</math>")?;
    // Symbolica encloses notation in a row, which one token does not need.
    let token = body
        .strip_prefix("<mrow>")
        .and_then(|body| body.strip_suffix("</mrow>"))
        .filter(|body| body.starts_with('<') && body.matches('<').count() == 2);
    Some(token.unwrap_or(body))
}

/// Why a complete MathML export could not be produced.
///
/// See [`expression`] for successful export and error propagation. Semantic
/// callback declines are instead represented by [`render`]'s optional result.
#[derive(Clone, Debug, Error, PartialEq, Eq)]
pub enum ExportError {
    /// An unsupported layout or malformed/non-finite spacing setting.
    #[error("invalid MathML rendering setting `{key}`")]
    InvalidSettings {
        /// The key in [`RenderOptions::custom_print_mode`] that could not be used.
        key: &'static str,
        /// The numeric parsing failure, when spacing failed to parse.
        #[source]
        source: Option<ParseFloatError>,
    },
    /// The input exceeds the limits on nodes and nested levels.
    #[error("MathML export source exceeds the supported size or depth limits")]
    SourceLimit,
    /// A complete fragment could not be rendered within its output constraints.
    ///
    /// These include the length of the output and tensors whose indices do not fit in
    /// one template. See [`expression`].
    #[error("MathML export could not produce a complete fragment within the rendering limits")]
    IncompleteOutput,
}

impl ExportError {
    fn from_print<E>(error: &PrintError<E>) -> Self {
        match error {
            PrintError::NodeLimit | PrintError::DepthLimit => Self::SourceLimit,
            _ => Self::IncompleteOutput,
        }
    }
}

/// An export stopped at a layout that Symbolica would replace by the ordinary call.
struct Aborted;

/// The notation that this module offers to Symbolica for every atom.
struct Notation<'a> {
    index: &'a dyn for<'b> Fn(Symbol, AtomView<'b>) -> Option<String>,
}

impl<'a> Notation<'a> {
    fn new(index: &'a dyn for<'b> Fn(Symbol, AtomView<'b>) -> Option<String>) -> Self {
        Self { index }
    }

    fn print(&self, atom: AtomView<'_>, options: &RenderOptions) -> Option<PrintOutput> {
        if let Some(label) = scalar_label_fragment(atom) {
            return Some(label.into());
        }
        let resolver = |representation: Symbol, index: AtomView<'_>| {
            (self.index)(representation, index).map(structured::mathml_source)
        };
        let context = StructuredPrintContext {
            index_resolver: Some(&resolver),
            ..StructuredPrintContext::default()
        };
        structured::structured_print(atom, options, &context)
    }

    /// Render an atom completely, without the `math` root.
    fn export(
        &self,
        atom: AtomView<'_>,
        role: PrintRole,
        options: &RenderOptions,
        limits: &MathMlLimits,
        mut print: impl FnMut(AtomView<'_>, &RenderOptions) -> Result<Option<PrintOutput>, Aborted>,
    ) -> Result<String, ExportError> {
        // A fragment continues the line of its caller, so it does not break lines itself,
        // and its products are juxtaposed as in the interactive viewer.
        let options = options
            .clone()
            .max_line_length(None)
            .multiplication_operator(None);
        let html = Render::new(options)
            .in_role(role)
            .with_try_print(|atom, context| print(atom, context.options()))
            .mathml(&atom, limits)
            .map_err(|error| ExportError::from_print(&error))?;
        body(&html)
            .map(str::to_owned)
            .ok_or(ExportError::IncompleteOutput)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::network::library::symbolic::ETS;
    use crate::network::tags::{COMPONENT_LABELS_SUBSCRIPT_TAG, SPENSO_TAG, tensor_print};
    use crate::shadowing::CYCLIC;
    use crate::shadowing::symbolica_utils::SpensoPrintSettings;
    use crate::structure::abstract_index::AIND_SYMBOLS;
    use crate::structure::dimension::Dimension;
    use crate::structure::representation::{IndexPalette, IndexRow, LibraryRep, Minkowski};
    use crate::{dind, euc, lor, mink, tensor_symbol, vector_symbol};
    use std::cell::Cell;
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::{Arc, Mutex};
    use symbolica::atom::{
        Atom, FunctionBuilder, NamespacedSymbol, SymbolAttribute, SymbolBuilder, UserData,
    };
    use symbolica::printer::RenderExt;
    use symbolica::{function, symbol, wrap_symbol};
    use symbolica_notation::{IndexDisplay, Notation};

    fn options() -> RenderOptions {
        RenderOptions::mathml()
            .hide_all_namespaces(true)
            .max_line_length(None)
    }

    /// Symbolica's own notation, without tensors.
    fn source(atom: AtomView<'_>, options: &RenderOptions) -> String {
        let html = fragment(atom.render().with(options).to_string()).unwrap();
        let token = html
            .strip_prefix("<mrow>")
            .and_then(|body| body.strip_suffix("</mrow>"))
            .filter(|body| body.starts_with('<') && body.matches('<').count() == 2);
        token.unwrap_or(&html).to_owned()
    }

    /// The parentheses that an enclosing power adds around a leaf.
    fn fences(html: &str) -> usize {
        html.matches("<mo>(</mo>").count()
    }

    fn scoped(atom: &Atom, options: &RenderOptions) -> String {
        render(atom.as_view(), options, PrintRole::Root, &|_, _| None).unwrap()
    }

    #[test]
    fn declined_hooks_do_not_exempt_incomplete_tensors_from_an_export() {
        let tensor_tag = SPENSO_TAG.tensor.as_str();
        let (declined, calls) =
            counted(wrap_symbol!("incomplete_mathml::D"), &[tensor_tag], |_| {
                None
            });
        let tensor = |rank: i64| {
            (0..rank)
                .fold(FunctionBuilder::new(declined), |call, index| {
                    call.add_arg(mink!(4, Atom::num(index)))
                })
                .finish()
        };
        let alias = |_: Symbol, _: AtomView<'_>| Some("<mi>a</mi>".to_owned());
        let export = |rank| {
            let role = PrintRole::Root;
            expression(tensor(rank).as_view(), &options(), role, &alias)
        };
        assert_eq!(export(3).unwrap().matches("<mi>a</mi>").count(), 3);
        assert_eq!(calls.swap(0, Ordering::SeqCst), 1);
        // The export stops at the rejected layout instead of calling the hook again.
        assert_eq!(export(600), Err(ExportError::IncompleteOutput));
        assert_eq!(calls.load(Ordering::SeqCst), 1);
    }

    #[test]
    fn callbacks_and_exports_share_logical_call_order_and_scripted_heads() {
        let symbol = tensor_symbol!("shared_mathml::T");
        Notation {
            mathml: Some(
                MathMlSubset::parse("<msubsup><mi>T</mi><mn>0</mn><mo>+</mo></msubsup>").unwrap(),
            ),
            ..Notation::default()
        }
        .register(symbol)
        .unwrap();
        let mu = mink!(4, symbol!("shared_mathml::μ"));
        let nu = dind!(lor!(4, symbol!("shared_mathml::ν")));
        let rho = mink!(4, symbol!("shared_mathml::ρ"));
        let a = function!(symbol, &mu, &nu, &rho);
        let b = function!(symbol, &mu, &rho, &nu);
        let mut options = options();
        options.custom_print_mode.insert(
            "spenso.tensor_layout".to_owned(),
            PrintUserData::String("call".to_owned()),
        );
        let role = PrintRole::Root;
        let first = scoped(&a, &options);
        let second = scoped(&b, &options);
        assert_ne!(first, second);
        assert!(
            first.find("<mi>ν</mi>").unwrap() < first.find("<mi>ρ</mi>").unwrap(),
            "{first}"
        );
        assert!(
            second.find("<mi>ρ</mi>").unwrap() < second.find("<mi>ν</mi>").unwrap(),
            "{second}"
        );
        assert_eq!(
            expression(a.as_view(), &options, role, &|_, _| None).unwrap(),
            first
        );
        let role = PrintRole::PowerBase;
        // A call is delimited already, unlike a head with a superscript of its own.
        assert_eq!(
            render(a.as_view(), &options, role, &|_, _| None),
            Some(first)
        );
        let scalar = Atom::var(symbol);
        let power = render(scalar.as_view(), &options, role, &|_, _| None).unwrap();
        assert_eq!(fences(&power), 1, "{power}");
    }

    #[test]
    fn static_expression_keeps_all_factors_past_native_arithmetic_and_page_limits() {
        let head = tensor_symbol!("static_mathml::Wide");
        let index = symbol!("static_mathml::wide_index");
        let mut value = Atom::num(1);
        for label in 0..320 {
            value *= function!(head, label, mink!(4, Atom::var(index)));
        }
        let original = value.as_view().get_data().to_vec();
        let mut options = options();
        options.layout.max_terms = Some(1);
        let html = expression(value.as_view(), &options, PrintRole::Root, &|_, _| {
            Some("<mi mathcolor=\"red\">α</mi>".to_owned())
        })
        .unwrap();
        assert_eq!(html.matches("<mi>Wide</mi>").count(), 320);
        assert_eq!(html.matches("<mi mathcolor=\"red\">α</mi>").count(), 320);
        for label in 0..320 {
            assert!(
                html.contains(&format!("<mn>{label}</mn>")),
                "missing {label}"
            );
        }
        assert!(html.len() > MAX_BYTES);
        assert!(!html.contains('⋯') && !html.contains("data-symbolica-"));
        assert_eq!(value.as_view().get_data(), original);
        assert!(render(value.as_view(), &options, PrintRole::Root, &|_, _| None).is_none());
    }

    #[test]
    fn static_templates_keep_every_term_of_a_large_argument() {
        let display = symbol!(
            "static_mathml::Display",
            print = PrintFragment::fenced("⟦", PrintFragment::arg(0), "⟧")
        );
        let vector = vector_symbol!(
            "static_mathml::displayed_vector",
            print = PrintFragment::arg(0).vec()
        );
        let tensor = tensor_symbol!("static_mathml::DisplayedTensor");
        let label = symbol!("static_mathml::displayed_label");
        let index = symbol!("static_mathml::displayed_index");
        let mut terms = Atom::Zero;
        for position in 0..600 {
            terms += function!(label, position);
        }
        terms += function!(tensor, mink!(4, Atom::var(index)));
        let port = mink!(4);
        for (value, template) in [
            (function!(display, &terms), "⟦"),
            (function!(vector, &terms, &port), "→"),
            (function!(tensor, function!(vector, &terms, &port)), "→"),
        ] {
            let mut options = options();
            // The interactive term limit must not reach the export either.
            options.layout.max_terms = Some(5);
            let html = expression(value.as_view(), &options, PrintRole::Root, &|_, _| {
                Some("<mi mathcolor=\"red\">α</mi>".to_owned())
            })
            .unwrap();
            assert_eq!(html.matches(template).count(), 1);
            assert_eq!(html.matches("<mi>displayed_label</mi>").count(), 600);
            for position in 0..600 {
                assert!(
                    html.contains(&format!("<mn>{position}</mn>")),
                    "missing {position}"
                );
            }
            // Tensors inside the template keep their notation and index aliases.
            assert!(html.contains("<mi mathcolor=\"red\">α</mi>"));
            assert!(!html.contains('⋯') && !html.contains("data-symbolica-"));
            assert!(!html.contains("<math"));
        }
        // The string entry point used by callers of static templates is complete too.
        let value = function!(vector, &terms, &port);
        let html = tags::tensor_custom_print(value.as_view(), &options(), PrintRole::Root).unwrap();
        assert_eq!(html.matches("<mi>displayed_label</mi>").count(), 600);
        assert!(html.contains('→') && !html.contains('⋯'));
        // An interactive leaf stays bounded, so the structural viewer pages it.
        assert!(
            render(value.as_view(), &options(), PrintRole::Root, &|_, _| {
                None
            })
            .is_none()
        );
    }

    /// Register a callable that owns its display, and count its invocations.
    fn counted(
        name: NamespacedSymbol,
        tags: &[&str],
        print: impl Fn(AtomView<'_>) -> Option<PrintFragment> + Send + Sync + 'static,
    ) -> (Symbol, Arc<AtomicUsize>) {
        let calls = Arc::new(AtomicUsize::new(0));
        let counter = Arc::clone(&calls);
        let symbol = SymbolBuilder::new(name)
            .with_tags(tags)
            .with_print_output(move |atom, context| {
                assert!(context.mode().is_mathml());
                counter.fetch_add(1, Ordering::SeqCst);
                print(atom)
            })
            .build()
            .unwrap();
        Notation {
            custom_print: true,
            ..Notation::default()
        }
        .register(symbol)
        .unwrap();
        (symbol, calls)
    }

    fn exported(atom: &Atom) -> String {
        expression(atom.as_view(), &options(), PrintRole::Root, &|_, _| None).unwrap()
    }

    #[test]
    fn static_expression_keeps_complete_callable_templates_and_calls_them_once() {
        let tensor = SPENSO_TAG.tensor.as_str();
        let long = "x".repeat(5000);
        let text = long.clone();
        let (oversized, oversized_calls) =
            counted(wrap_symbol!("static_mathml::long_text"), &[tensor], {
                move |_| Some(PrintFragment::text(text.clone()))
            });
        let text = long.clone();
        let (scalar, scalar_calls) =
            counted(wrap_symbol!("static_mathml::long_scalar"), &[], move |_| {
                Some(PrintFragment::text(text.clone()).hat())
            });
        let slot = mink!(4, Atom::var(symbol!("static_mathml::callable_index")));
        for (value, calls) in [
            (Atom::var(oversized), &oversized_calls),
            (function!(oversized, &slot), &oversized_calls),
            (Atom::var(scalar), &scalar_calls),
            (function!(scalar, 1), &scalar_calls),
            (function!(scalar, 1) + Atom::num(1), &scalar_calls),
        ] {
            calls.store(0, Ordering::SeqCst);
            let html = exported(&value);
            assert!(html.contains(&format!("<mi>{long}</mi>")));
            assert!(!html.contains("long_text") && !html.contains("long_scalar"));
            assert_eq!(calls.load(Ordering::SeqCst), 1);
        }

        let label = symbol!("static_mathml::callable_label");
        let terms = (0..600).fold(Atom::Zero, |sum, position| sum + function!(label, position));
        let (selects, calls) = counted(wrap_symbol!("static_mathml::Selects"), &[tensor], |_| {
            Some(
                PrintFragment::text("S")
                    .vec()
                    .subscript(PrintFragment::arg(0)),
            )
        });
        let html = exported(&function!(selects, &terms, &slot));
        assert_eq!(html.matches("<mi>callable_label</mi>").count(), 600);
        assert!(html.contains('→') && !html.contains('⋯') && !html.contains("data-"));
        assert_eq!(calls.load(Ordering::SeqCst), 1);
    }

    #[test]
    fn static_expression_declined_callables_keep_tensor_notation_once() {
        let tensor = SPENSO_TAG.tensor.as_str();
        let (declines, calls) =
            counted(wrap_symbol!("static_mathml::Declines"), &[tensor], |_| None);
        let plain = tensor_symbol!("static_mathml::Undeclined");
        let slot = || mink!(4, Atom::var(symbol!("static_mathml::declined_index")));
        let render = |value: &Atom, options: &RenderOptions| {
            expression(value.as_view(), options, PrintRole::Root, &|_, _| None).unwrap()
        };
        let mut arguments = vec![vec![], vec![Atom::num(2)], vec![Atom::num(2), slot()]];
        arguments.push(vec![function!(plain, slot()), slot()]);
        // A complete export accepts deeper arguments than an interactive leaf.
        let deep = symbol!("static_mathml::declined_depth");
        arguments.push(vec![
            (0..50).fold(Atom::var(deep), |atom, _| function!(deep, atom)),
            slot(),
        ]);
        for hide_all_namespaces in [true, false] {
            let options = options().hide_all_namespaces(hide_all_namespaces);
            for arguments in &arguments {
                let call = |head| {
                    FunctionBuilder::new(head)
                        .add_args(arguments.iter())
                        .finish()
                };
                calls.store(0, Ordering::SeqCst);
                let html = render(&call(declines), &options);
                assert_eq!(calls.load(Ordering::SeqCst), 1);
                let ordinary = render(&call(plain), &options);
                assert_eq!(html, ordinary.replacen("Undeclined", "Declines", 1));
            }
            calls.store(0, Ordering::SeqCst);
            let html = render(&Atom::var(declines), &options);
            assert_eq!(html, "<mi>Declines</mi>");
            assert_eq!(calls.load(Ordering::SeqCst), 1);
        }
    }

    #[test]
    fn static_expression_accepts_callback_source_that_resembles_a_call() {
        let source =
            "<mi>Resembles</mi><mo>&#x2061;</mo><mrow><mo>(</mo><mi>own</mi><mo>)</mo></mrow>";
        let (symbol, calls) = counted(
            wrap_symbol!("static_mathml::Resembles"),
            &[SPENSO_TAG.tensor.as_str()],
            move |_| Some(PrintFragment::raw(source)),
        );
        let slot = mink!(4, Atom::var(symbol!("static_mathml::resembling_index")));
        assert!(exported(&function!(symbol, slot)).contains(source));
        assert_eq!(calls.load(Ordering::SeqCst), 1);
    }

    #[test]
    fn static_expression_external_notation_nests_up_to_the_depth_of_symbolica() {
        let wrap = symbol!(
            "static_mathml::DeepTemplate",
            print = PrintFragment::fenced("⟦", PrintFragment::arg(0), "⟧")
        );
        let tensor = tensor_symbol!("static_mathml::DeepTensor");
        let slot = mink!(4, Atom::var(symbol!("static_mathml::deep_index")));
        let nested =
            |depth| (0..depth).fold(function!(tensor, &slot), |atom, _| function!(wrap, atom));
        let html = exported(&nested(50));
        assert_eq!(html.matches("⟦").count(), 50);
        assert!(html.contains("<mi>DeepTensor</mi>") && html.contains("<mi>deep_index</mi>"));
        let deeper = nested(150);
        assert_eq!(
            expression(deeper.as_view(), &options(), PrintRole::Root, &|_, _| {
                None
            }),
            Err(ExportError::SourceLimit)
        );
    }

    #[test]
    fn native_displays_take_precedence_over_imported_scalar_labels() {
        let symbol = symbol!("static_mathml::labelled_scalar");
        let label = MathMlSubset::parse("<mi>imported</mi>").unwrap();
        let atom = Atom::var(symbol);
        set_scalar_label(symbol, Some(&label));
        assert!(exported(&atom).contains("imported"));
        // A template registered afterwards owns the symbol in every entry point.
        let templated = symbol!(
            "static_mathml::labelled_scalar",
            print = PrintFragment::text("k").vec()
        );
        assert_eq!(templated, symbol);
        assert!(scalar_label_fragment(atom.as_view()).is_none());
        for html in [exported(&atom), scoped(&atom, &options())] {
            assert!(html.contains('→') && !html.contains("imported"), "{html}");
        }
        let built = SymbolBuilder::new(wrap_symbol!("static_mathml::built_scalar"))
            .with_display(PrintFragment::text("b").hat())
            .build()
            .unwrap();
        set_scalar_label(built, Some(&label));
        assert!(scalar_label_fragment(Atom::var(built).as_view()).is_none());
    }

    #[test]
    fn static_templates_group_tensor_leaves_by_their_notation() {
        let squared = symbol!(
            "static_mathml::Squared",
            print = PrintFragment::arg(0).superscript(PrintFragment::text("2"))
        );
        let vector = vector_symbol!("static_mathml::grouped_vector");
        let port = mink!(4);
        let dot = function!(
            SPENSO_TAG.dot,
            function!(vector, 1, &port),
            function!(vector, 2, &port)
        );
        let html = expression(
            function!(squared, &dot).as_view(),
            &options(),
            PrintRole::Root,
            &|_, _| None,
        )
        .unwrap();
        assert!(html.contains("<mo>(</mo>") && html.contains("·"), "{html}");
        let bare = expression(
            function!(squared, Atom::var(tensor_symbol!("static_mathml::Bare"))).as_view(),
            &options(),
            PrintRole::Root,
            &|_, _| None,
        )
        .unwrap();
        assert!(!bare.contains("<mo>(</mo>"), "{bare}");
    }

    #[test]
    fn static_expression_recurses_through_unsupported_calls_without_losing_tensors() {
        let head = tensor_symbol!("static_mathml::Nested");
        let plain = symbol!("static_mathml::outer");
        let tensor = function!(head, mink!(4, symbol!("static_mathml::mu")));
        let mut value = FunctionBuilder::new(plain)
            .add_arg(&tensor)
            .add_args((0..80).map(Atom::num))
            .finish();
        for _ in 0..40 {
            value = function!(plain, value);
        }
        let original = value.as_view().get_data().to_vec();
        let html = expression(value.as_view(), &options(), PrintRole::Root, &|_, _| None).unwrap();
        assert_eq!(html.matches("<mi>outer</mi>").count(), 41);
        assert!(html.contains("<mmultiscripts><mi>Nested</mi>"), "{html}");
        assert!(html.contains("<mi>mu</mi>"));
        for label in 0..80 {
            assert!(
                html.contains(&format!("<mn>{label}</mn>")),
                "missing {label}"
            );
        }
        assert!(!html.contains('⋯') && !html.contains("data-symbolica-"));
        assert_eq!(value.as_view().get_data(), original);

        // Declined semantic calls use the same recursive structural fallback.
        let malformed = function!(SPENSO_TAG.trace, mink!(4), &tensor, &tensor);
        let html = expression(malformed.as_view(), &options(), PrintRole::Root, &|_, _| {
            None
        })
        .unwrap();
        assert_eq!(html.matches("<mi>Nested</mi>").count(), 2);
        assert!(html.contains("<mi>mink</mi>") && !html.contains('⋯'));
    }

    #[test]
    fn static_expression_leaves_arithmetic_and_derivatives_to_symbolica() {
        let [f, x, y, z] = [
            "DerivativeFunction",
            "derivative_x",
            "derivative_y",
            "derivative_z",
        ]
        .map(|name| symbol!(format!("static_mathml::{name}")));
        let single = function!(f, Atom::var(x)).derivative(x);
        let multiple = function!(
            Symbol::DERIVATIVE,
            2,
            0,
            3,
            Atom::var(f),
            Atom::var(x),
            Atom::var(y),
            Atom::var(z)
        );
        let mut values = vec![single, multiple];
        for scalar in [
            Atom::num(-2),
            Atom::num((-2, 3)),
            Atom::num(-0.5),
            Atom::num((-2, 3)) + Atom::i() * Atom::num((5, 7)),
            -Atom::i(),
            Atom::num(2).pow(80) - Atom::i() * Atom::num((11, 13)),
            Atom::num((1, 2)),
        ] {
            values.extend([&scalar * Atom::var(x), scalar.pow(Atom::var(y)), scalar]);
        }
        values.extend([
            Atom::var(x) + Atom::var(y),
            Atom::var(Symbol::PI),
            Atom::num(0),
        ]);
        values.push(Atom::var(symbol!("static_mathml::γ")));
        for hide_all_namespaces in [false, true] {
            let options = options().hide_all_namespaces(hide_all_namespaces);
            for value in &values {
                let html = expression(value.as_view(), &options, PrintRole::Root, &|_, _| None);
                assert_eq!(html.unwrap(), source(value.as_view(), &options));
            }
        }
    }

    #[test]
    fn static_expression_derivatives_keep_rich_orders_heads_arguments_and_aliases() {
        let head = SymbolBuilder::new(wrap_symbol!("static_mathml::DerivativeHead"))
            .with_tags([SPENSO_TAG.tensor.as_str()])
            .with_print_output(tensor_print)
            .build()
            .unwrap();
        Notation {
            mathml: Some(MathMlSubset::parse("<mi mathcolor=\"purple\">𝒜</mi>").unwrap()),
            ..Notation::default()
        }
        .register(head)
        .unwrap();
        let tensor = tensor_symbol!("static_mathml::DerivativeArgument");
        let index = symbol!("static_mathml::derivative_index");
        let rich = function!(tensor, mink!(4, Atom::var(index)));
        // The native derivative shape admits any symbolic head. Its source
        // children and non-scalar orders must also survive static rendering.
        let value = function!(Symbol::DERIVATIVE, &rich, function!(head, &rich), &rich);
        let original = value.as_view().get_data().to_vec();
        let html = expression(
            value.as_view(),
            &options(),
            PrintRole::Root,
            &|_, original_index| {
                assert_eq!(original_index, Atom::var(index).as_view());
                Some("<mi mathcolor=\"orange\">α</mi>".to_owned())
            },
        )
        .unwrap();
        assert!(html.contains("<mi mathcolor=\"purple\">𝒜</mi>"), "{html}");
        assert_eq!(html.matches("<mi>DerivativeArgument</mi>").count(), 3);
        assert_eq!(html.matches("<mi mathcolor=\"orange\">α</mi>").count(), 3);
        assert!(!html.contains('⋯') && !html.contains("data-symbolica-"));
        assert_eq!(value.as_view().get_data(), original);
    }

    #[test]
    fn static_expression_invalid_derivative_shapes_keep_structural_arguments() {
        let f = symbol!("static_mathml::InvalidDerivativeFunction");
        let same_name = symbol!("static_mathml::der");
        let tensor = tensor_symbol!("static_mathml::InvalidDerivativeArgument");
        let rich = function!(
            tensor,
            mink!(4, symbol!("static_mathml::invalid_derivative_index"))
        );
        for (value, occurrences) in [
            (function!(Symbol::DERIVATIVE), 0),
            (function!(Symbol::DERIVATIVE, &rich), 1),
            (function!(Symbol::DERIVATIVE, 1, &rich), 1),
            (function!(Symbol::DERIVATIVE, 1, 2, &rich, &rich), 2),
            (function!(Symbol::DERIVATIVE, 1, 7, &rich), 1),
            (function!(same_name, 1, Atom::var(f), &rich), 1),
        ] {
            let original = value.as_view().get_data().to_vec();
            let html =
                expression(value.as_view(), &options(), PrintRole::Root, &|_, _| None).unwrap();
            assert!(html.contains("<mi>der</mi>"), "{html}");
            assert!(!html.contains('⋯'), "{html}");
            assert_eq!(
                html.matches("<mi>InvalidDerivativeArgument</mi>").count(),
                occurrences
            );
            assert_eq!(value.as_view().get_data(), original);
        }
    }

    #[test]
    fn static_expression_preserves_callback_options_role_and_shared_leaf_notation() {
        let roles = Arc::new(Mutex::new(Vec::new()));
        let callback_roles = Arc::clone(&roles);
        let callback = SymbolBuilder::new(wrap_symbol!("static_mathml::callback"))
            .with_print_output(move |_, context| {
                assert!(context.mode().is_mathml());
                assert!(matches!(
                    context.options().custom_print_mode.get("static-test"),
                    Some(PrintUserData::Integer(17))
                ));
                callback_roles.lock().unwrap().push(context.role());
                Some(PrintFragment::raw(
                    "<mi data-symbolica-path=\"hidden\">custom</mi>",
                ))
            })
            .build()
            .unwrap();
        let mut options = options();
        options
            .custom_print_mode
            .insert("static-test".to_owned(), PrintUserData::Integer(17));
        let role = PrintRole::PowerBase;
        let value = Atom::var(callback);
        assert_eq!(
            expression(value.as_view(), &options, role, &|_, _| None).as_deref(),
            Ok("<mi>custom</mi>")
        );
        let seen = || std::mem::take(&mut *roles.lock().unwrap());
        assert_eq!(seen(), [PrintRole::PowerBase]);
        let nested = function!(SPENSO_TAG.bracket, value.pow(2));
        expression(nested.as_view(), &options, role, &|_, _| None).unwrap();
        assert_eq!(seen(), [PrintRole::PowerBase]);
        let sum = &value + Atom::num(1);
        expression(sum.as_view(), &options, role, &|_, _| None).unwrap();
        assert_eq!(seen(), [PrintRole::Term]);

        let head = tensor_symbol!("static_mathml::Shared");
        let value = function!(head, 3, mink!(4, symbol!("static_mathml::shared_index")));
        for layout in ["ports", "schoonschip", "call"] {
            options.custom_print_mode.insert(
                "spenso.tensor_layout".to_owned(),
                PrintUserData::String(layout.to_owned()),
            );
            assert_eq!(
                expression(value.as_view(), &options, role, &|_, _| None).unwrap(),
                render(value.as_view(), &options, role, &|_, _| None).unwrap()
            );
        }
    }

    #[test]
    fn static_expression_declined_scalar_callback_runs_once_per_render() {
        let calls = Arc::new(AtomicUsize::new(0));
        let callback_calls = Arc::clone(&calls);
        let symbol = SymbolBuilder::new(wrap_symbol!("static_mathml::declined_scalar"))
            .with_attributes(vec![SymbolAttribute::Scalar])
            .with_print_output(move |atom, context| {
                assert!(matches!(atom, AtomView::Var(_)));
                assert!(context.mode().is_mathml());
                assert_eq!(context.role(), PrintRole::PowerBase);
                (callback_calls.fetch_add(1, Ordering::SeqCst) != 0)
                    .then(|| PrintFragment::raw("<mi>later-render</mi>"))
            })
            .build()
            .inspect(|symbol| {
                Notation {
                    custom_print: true,
                    ..Notation::default()
                }
                .register(*symbol)
                .unwrap();
            })
            .unwrap();
        let value = Atom::var(symbol);
        let original = value.as_view().get_data().to_vec();
        let role = PrintRole::PowerBase;
        assert_eq!(
            expression(value.as_view(), &options(), role, &|_, _| None).as_deref(),
            Ok("<mi>declined_scalar</mi>")
        );
        assert_eq!(calls.load(Ordering::SeqCst), 1);
        assert_eq!(
            expression(value.as_view(), &options(), role, &|_, _| None).as_deref(),
            Ok("<mi>later-render</mi>")
        );
        assert_eq!(calls.load(Ordering::SeqCst), 2);
        assert_eq!(value.as_view().get_data(), original);
    }

    #[test]
    fn static_expression_declined_function_callbacks_keep_source_namespaces_once() {
        let calls = Arc::new(AtomicUsize::new(0));
        let symbols = [
            ("static_mathml_declined_left::γ", true),
            ("static_mathml_declined_right::γ", false),
        ]
        .map(|(name, tagged)| {
            let calls = Arc::clone(&calls);
            SymbolBuilder::new(NamespacedSymbol::parse(name))
                .with_print_output(move |atom, context| {
                    assert!(matches!(atom, AtomView::Fun(function) if function.get_nargs() == 1));
                    assert!(context.mode().is_mathml());
                    assert_eq!(context.role(), PrintRole::Factor);
                    calls.fetch_add(1, Ordering::SeqCst);
                    None::<PrintFragment>
                })
                .build()
                .inspect(|symbol| {
                    if tagged {
                        Notation {
                            custom_print: true,
                            ..Notation::default()
                        }
                        .register(*symbol)
                        .unwrap();
                    }
                })
                .unwrap()
        });
        let argument = Atom::var(symbol!("static_mathml::declined_function_argument"));
        let role = PrintRole::Factor;
        for (hide_all_namespaces, hide_namespace) in [
            (false, None),
            (true, None),
            (false, Some("static_mathml_declined_left")),
            (false, Some("static_mathml_declined_right")),
        ] {
            let mut options = options().hide_all_namespaces(hide_all_namespaces);
            options.namespaces.hide_namespace = hide_namespace.map(Into::into);
            let rendered = symbols.map(|symbol| {
                calls.store(0, Ordering::SeqCst);
                let value = function!(symbol, &argument);
                let original = value.as_view().get_data().to_vec();
                let html = expression(value.as_view(), &options, role, &|_, _| None).unwrap();
                assert_eq!(calls.load(Ordering::SeqCst), 1);
                let qualified =
                    !hide_all_namespaces && hide_namespace != Some(symbol.get_namespace());
                assert!(html.contains("<mi>γ</mi>"), "{html}");
                assert!(
                    html.contains("<mi>declined_function_argument</mi>"),
                    "{html}"
                );
                assert_eq!(html.contains(symbol.get_namespace()), qualified, "{html}");
                assert_eq!(value.as_view().get_data(), original);
                html
            });
            if hide_all_namespaces {
                assert_eq!(rendered[0], rendered[1]);
            } else {
                assert_ne!(rendered[0], rendered[1]);
            }
        }
    }

    #[test]
    fn static_expression_declines_limits_without_returning_partial_output() {
        let plain = symbol!("static_mathml::depth");
        let mut value = Atom::var(plain);
        for _ in 0..70 {
            value = function!(plain, value);
        }
        assert_eq!(
            expression(value.as_view(), &options(), PrintRole::Root, &|_, _| {
                None
            }),
            Err(ExportError::SourceLimit)
        );

        let callback = SymbolBuilder::new(wrap_symbol!("static_mathml::oversized"))
            .with_tags([SPENSO_TAG.tensor.as_str()])
            .with_print_output(|_, _| {
                Some(PrintFragment::raw(format!(
                    "<mtext>{}</mtext>",
                    "x".repeat(MAX_EXPORT_BYTES)
                )))
            })
            .build()
            .inspect(|symbol| {
                Notation {
                    custom_print: true,
                    ..Notation::default()
                }
                .register(*symbol)
                .unwrap();
            })
            .unwrap();
        let value = function!(callback, 1);
        let original = value.as_view().get_data().to_vec();
        assert_eq!(
            expression(value.as_view(), &options(), PrintRole::Root, &|_, _| {
                None
            }),
            Err(ExportError::IncompleteOutput)
        );
        assert_eq!(value.as_view().get_data(), original);
        assert!(fragment(format!("<mtext>{}</mtext>", "x".repeat(MAX_BYTES))).is_none());
    }

    #[test]
    fn static_expression_reports_invalid_settings_and_retains_parse_errors() {
        let value = Atom::var(tensor_symbol!("static_mathml::InvalidSettings"));
        let role = PrintRole::Root;
        for (key, setting, parse_error) in [
            ("spenso.tensor_layout", "unknown", false),
            ("spenso.index_gap", "1unknown", false),
            ("spenso.factor_gap", "bad-em", true),
            ("spenso.index_gap", "infem", false),
        ] {
            let mut options = options();
            options
                .custom_print_mode
                .insert(key.to_owned(), PrintUserData::String(setting.to_owned()));
            let error = expression(value.as_view(), &options, role, &|_, _| None).unwrap_err();
            let ExportError::InvalidSettings {
                key: actual,
                source,
            } = error
            else {
                panic!("expected invalid settings for {key}={setting}");
            };
            assert_eq!(actual, key);
            assert_eq!(source.is_some(), parse_error, "parse source for {setting}");
            assert!(render(value.as_view(), &options, role, &|_, _| None).is_none());
        }
    }

    fn gamma() -> Symbol {
        tags::register_tensor_symbol(
            NamespacedSymbol::parse("spenso::gamma"),
            vec![SymbolAttribute::Linear],
            false,
        )
        .unwrap()
    }

    #[test]
    fn fragment_removes_only_opening_tag_metadata_and_preserves_quoted_text() {
        let value = r#"<mrow title="quoted > data-symbolica-path='keep'" data-symbolica-path = "0>1" class='kept' data-symbolica-hidden='yes'><mtext>literal data-symbolica-path="keep" text</mtext><annotation encoding="text/plain">literal data-symbolica-hidden='keep'</annotation><mo title='data-symbolica-path="keep" >'>&gt;</mo><annotation><![CDATA[<mrow data-symbolica-path="keep">]]></annotation></mrow>"#;
        let expected = r#"<mrow title="quoted > data-symbolica-path='keep'" class='kept'><mtext>literal data-symbolica-path="keep" text</mtext><annotation encoding="text/plain">literal data-symbolica-hidden='keep'</annotation><mo title='data-symbolica-path="keep" >'>&gt;</mo><annotation><![CDATA[<mrow data-symbolica-path="keep">]]></annotation></mrow>"#;
        assert_eq!(fragment(value.to_owned()).as_deref(), Some(expected));
        assert!(fragment(format!("<mtext>{}</mtext>", "x".repeat(MAX_BYTES))).is_none());
    }

    #[test]
    fn scoped_bracket_fences_numeric_power_bases_using_native_mathml_rule() {
        let options = options();
        let exponent = Atom::var(symbol!("scoped_mathml::numeric_exponent"));
        for (base, fenced) in [
            (Atom::num(-2), true),
            (Atom::num((1, 2)), true),
            (Atom::num((-1, 2)), true),
            (Atom::num(2), false),
        ] {
            let value = function!(SPENSO_TAG.bracket, base.pow(&exponent));
            let original = value.as_view().get_data().to_vec();
            let html = scoped(&value, &options);
            assert!(html.contains(&source(
                value.as_view().children().next().unwrap(),
                &options
            )));
            assert_eq!(html.contains(">(</mo>"), fenced, "{html}");
            assert_eq!(value.as_view().get_data(), original);
        }
    }

    #[test]
    fn scoped_metrics_accept_compatible_open_and_explicit_ports_only() {
        let rep = LibraryRep::new_dual("scoped_mathml::metric_open_space").unwrap();
        let open = |axis| function!(AIND_SYMBOLS.openind, 17, axis);
        let valid = [
            (mink!(4), mink!(4), 2),
            (euc!(3), euc!(3), 2),
            (
                function!(rep.symbol(), 5),
                dind!(function!(rep.symbol(), 5)),
                2,
            ),
            (mink!(4, open(0)), mink!(4, open(1)), 2),
            (mink!(4, symbol!("scoped_mathml::metric_i")), mink!(4), 1),
            (
                function!(rep.symbol(), 5, symbol!("scoped_mathml::metric_j")),
                dind!(function!(rep.symbol(), 5)),
                1,
            ),
        ];
        for (first, second, ports) in valid {
            let value = ETS.metric(first, second);
            let original = value.as_view().get_data().to_vec();
            let html = scoped(&value, &options());
            assert_eq!(
                html.matches("data-spenso-open-axis=").count(),
                ports,
                "{html}"
            );
            assert!(
                html.contains("data-spenso-open-axis=\"0\"")
                    || html.contains("data-spenso-open-axis=\"1\""),
                "{html}"
            );
            assert!(html.contains("title=\"Unresolved axis"), "{html}");
            if ports == 2 {
                assert!(
                    html.contains("data-spenso-open-axis=\"0\"")
                        && html.contains("data-spenso-open-axis=\"1\""),
                    "{html}"
                );
            }
            assert_eq!(value.as_view().get_data(), original);
        }
        for (first, second) in [
            (mink!(4), euc!(4)),
            (mink!(4), mink!(5)),
            (function!(rep.symbol(), 5), function!(rep.symbol(), 5)),
            (
                dind!(function!(rep.symbol(), 5)),
                dind!(function!(rep.symbol(), 5)),
            ),
            (
                function!(rep.symbol(), 5),
                dind!(function!(rep.symbol(), 6)),
            ),
        ] {
            let value = ETS.metric(first, second);
            assert!(
                render(value.as_view(), &options(), PrintRole::Root, &|_, _| {
                    None
                })
                .is_none()
            );
        }
        let open_metric = ETS.metric(mink!(4), mink!(4));
        assert_eq!(exported(&open_metric), scoped(&open_metric, &options()));
    }

    #[test]
    fn scoped_gamma_consumes_only_lorentz_port_and_styles_its_slash() {
        let spinor = LibraryRep::new_self_dual_with_index_palette_and_row(
            "scoped_mathml::spinor",
            IndexPalette::Numeric,
            IndexRow::Bottom,
        )
        .unwrap();
        let p = vector_symbol!("scoped_mathml::p");
        let momentum = function!(p, 7, mink!(4));
        for (left, right, ports) in [
            (
                function!(spinor.symbol(), 4),
                function!(spinor.symbol(), 4),
                2,
            ),
            (
                function!(spinor.symbol(), 4, symbol!("scoped_mathml::a")),
                function!(spinor.symbol(), 4),
                1,
            ),
            (
                Atom::var(SPENSO_TAG.chain_in),
                Atom::var(SPENSO_TAG.chain_out),
                0,
            ),
        ] {
            let value = function!(gamma(), left, right, &momentum);
            let original = value.as_view().get_data().to_vec();
            let html = scoped(&value, &options());
            assert_eq!(html.matches('□').count(), ports, "{html}");
            // Symbolica draws the stroke behind the momentum and its label.
            let stroke = "<mrow style=\"background:linear-gradient(to bottom right,";
            assert_eq!(html.matches(stroke).count(), 1, "{html}");
            assert!(!html.contains("<menclose"), "{html}");
            assert!(html.contains("<mn>7</mn>"), "{html}");
            assert!(!html.contains("data-symbolica-"), "{html}");
            assert!(
                !html.contains("<mi>in</mi>") && !html.contains("<mi>out</mi>"),
                "{html}"
            );
            assert_eq!(value.as_view().get_data(), original);
        }
        // The stroke of a single letter is steeper, as in print.
        let single = function!(
            gamma(),
            function!(spinor.symbol(), 4),
            function!(spinor.symbol(), 4),
            function!(p, mink!(4))
        );
        let html = scoped(&single, &options());
        let stroke = "<mrow style=\"background:linear-gradient(115deg,";
        assert_eq!(html.matches(stroke).count(), 1, "{html}");
        let indexed = function!(
            gamma(),
            function!(spinor.symbol(), 4, symbol!("scoped_mathml::a")),
            function!(spinor.symbol(), 4, symbol!("scoped_mathml::b")),
            mink!(4, symbol!("scoped_mathml::mu"))
        );
        let html = scoped(&indexed, &options());
        assert!(html.contains("<mi>γ</mi>"), "{html}");
        for name in ["a", "b", "mu"] {
            assert!(html.contains(&format!("<mi>{name}</mi>")), "{html}");
        }
        assert!(!html.contains("linear-gradient"), "{html}");
        // The Lorentz index precedes the matrix indices.
        assert!(html.find("<mi>mu</mi>").unwrap() < html.find("<mi>a</mi>").unwrap());
    }

    #[test]
    fn scoped_tensor_layouts_keep_bra_ket_polarity_and_representation_rows() {
        let rep = LibraryRep::new_dual("scoped_mathml::ports_space").unwrap();
        let u = vector_symbol!("scoped_mathml::u");
        let v = vector_symbol!("scoped_mathml::v");
        let value = function!(
            tensor_symbol!("scoped_mathml::A"),
            function!(u, 1, dind!(function!(rep.symbol(), 3))),
            function!(v, 2, function!(rep.symbol(), 3))
        );
        let mut options = options();
        let html = scoped(&value, &options);
        assert!(
            html.contains("<mo>⟨</mo>") && html.contains("<mo>⟩</mo>"),
            "{html}"
        );
        assert!(
            html.contains("<mo>▶</mo>") && html.contains("<mo>◀</mo>"),
            "{html}"
        );
        assert!(html.contains("<mrow><mo>▶</mo></mrow><none/>"), "{html}");
        assert!(
            html.contains("<none/><mrow><mo>◀</mo></mrow>") && !html.contains("<mspace"),
            "{html}"
        );
        for layout in ["schoonschip", "call"] {
            options.custom_print_mode.insert(
                "spenso.tensor_layout".to_owned(),
                PrintUserData::String(layout.to_owned()),
            );
            let html = scoped(&value, &options);
            assert!(html.contains('𝐮') && html.contains('𝐯'), "{html}");
            assert!(
                !html.contains('⟨')
                    && !html.contains('⟩')
                    && !html.contains('▶')
                    && !html.contains('◀'),
                "{html}"
            );
            if layout == "call" {
                assert!(
                    html.contains("<mo>↑</mo>") && html.contains("<mo>↓</mo>"),
                    "{html}"
                );
            }
        }
    }

    #[test]
    fn scoped_chain_trace_and_transposition_hide_internal_wiring() {
        let mu = symbol!("scoped_mathml::mu");
        let nu = symbol!("scoped_mathml::nu");
        let factor = function!(
            gamma(),
            Atom::var(SPENSO_TAG.chain_in),
            Atom::var(SPENSO_TAG.chain_out),
            mink!(4, Atom::var(mu))
        );
        let reversed = function!(
            gamma(),
            Atom::var(SPENSO_TAG.chain_out),
            Atom::var(SPENSO_TAG.chain_in),
            mink!(4, Atom::var(nu))
        );
        let value = function!(
            SPENSO_TAG.chain,
            mink!(4, symbol!("scoped_mathml::i")),
            mink!(4, symbol!("scoped_mathml::j")),
            &factor,
            &reversed
        );
        let mut options = options();
        options.custom_print_mode.insert(
            "spenso.factor_gap".to_owned(),
            PrintUserData::String("20pt".to_owned()),
        );
        let html = scoped(&value, &options);
        assert!(
            html.contains("<mo>[</mo>") && html.contains("<mo>]</mo>"),
            "{html}"
        );
        assert!(html.contains("mathvariant=\"normal\">T</mi>"), "{html}");
        // Factors are separated like any other product, whatever the former setting says.
        let product = "<mo>&#x2062;</mo><mspace width=\"0.167em\"/>";
        assert!(html.contains(product), "{html}");
        assert!(!html.contains("20pt"), "{html}");
        for name in ["i", "j", "mu", "nu"] {
            assert!(html.contains(&format!("<mi>{name}</mi>")), "{html}");
        }
        assert!(
            !html.contains("<mi>in</mi>") && !html.contains("<mi>out</mi>"),
            "{html}"
        );
        let left = function!(vector_symbol!("scoped_mathml::bra"), mink!(4));
        let right = function!(vector_symbol!("scoped_mathml::ket"), mink!(4));
        let saturated = function!(SPENSO_TAG.chain, &left, &right, &factor, &reversed);
        let html = scoped(&saturated, &options);
        for marker in ["<mo>⟨</mo>", "<mo>⟩</mo>", "<mi>mu</mi>", "<mi>nu</mi>"] {
            assert!(html.contains(marker), "{html}");
        }
        for marker in ["<mo>[</mo>", "<mo>]</mo>", "■", "●"] {
            assert!(!html.contains(marker), "{html}");
        }
        let trace = function!(
            SPENSO_TAG.trace,
            mink!(4),
            function!(*CYCLIC, &factor, &reversed)
        );
        let html = scoped(&trace, &options);
        assert!(html.contains(">Tr</mi>"), "{html}");
        assert!(
            !html.contains("cyclic") && !html.contains("<mi>in</mi>"),
            "{html}"
        );
        assert!(html.contains(product), "{html}");
        let malformed = function!(SPENSO_TAG.trace, mink!(4), &factor, &reversed);
        assert!(render(malformed.as_view(), &options, PrintRole::Root, &|_, _| None).is_none());
    }

    #[test]
    fn scoped_aliases_receive_original_indices_and_symbolic_dimensions_survive() {
        let head = tensor_symbol!("scoped_mathml::Aliases");
        let original = symbol!("scoped_mathml::original_index");
        let dimension = symbol!("scoped_mathml::D");
        let value = function!(
            head,
            mink!(Dimension::Symbolic(dimension.into()), Atom::var(original))
        );
        let mut options = options();
        let mut settings = SpensoPrintSettings::typst();
        settings.with_dim = true;
        options.custom_print_mode.extend(settings.print_mode());
        let calls = Cell::new(0);
        let html = render(value.as_view(), &options, PrintRole::Root, &|rep, index| {
            assert_eq!(rep, LibraryRep::from(Minkowski {}).symbol());
            assert_eq!(index, Atom::var(original).as_view());
            calls.set(calls.get() + 1);
            Some("<msub><mi>α</mi><mn>9</mn></msub>".to_owned())
        })
        .unwrap();
        assert_eq!(calls.get(), 1);
        assert!(
            html.contains("<mi>α</mi>") && html.contains("<mi>D</mi>"),
            "{html}"
        );
        assert!(
            !html.contains("original_index") && !html.contains("data-symbolica-"),
            "{html}"
        );
    }

    #[test]
    fn scoped_components_keep_scripts_and_grouping_without_custom_spacing() {
        let head = SymbolBuilder::new(wrap_symbol!("scoped_mathml::component"))
            .with_tags([SPENSO_TAG.tensor.as_str(), COMPONENT_LABELS_SUBSCRIPT_TAG])
            .with_print_output(tensor_print)
            .build()
            .unwrap();
        let component = function!(head, 7, function!(AIND_SYMBOLS.cind, 2, 3));
        let mut options = options();

        let html = scoped(&component, &options);
        assert!(html.contains("<msubsup><mi>component</mi>"), "{html}");
        let role = PrintRole::PowerBase;
        let power = render(component.as_view(), &options, role, &|_, _| None).unwrap();
        assert_eq!((fences(&html), fences(&power)), (0, 1), "{power}");
        let mut settings = SpensoPrintSettings::typst();
        settings.array_components = true;
        options.custom_print_mode.extend(settings.print_mode());
        let html = scoped(&component, &options);
        assert!(
            html.contains("<mo>[</mo>") && !html.contains("<msup>"),
            "{html}"
        );
        let indexed = function!(
            head,
            mink!(4, symbol!("scoped_mathml::i")),
            mink!(4, symbol!("scoped_mathml::j"))
        );
        for gap in ["-0.02em", "20pt", "1mm", "2cm", "0.1in", "25%"] {
            options.custom_print_mode.insert(
                "spenso.index_gap".to_owned(),
                PrintUserData::String(gap.to_owned()),
            );
            // The setting is accepted, and indices keep Symbolica's spacing.
            validate_options(&options).unwrap();
            assert!(!scoped(&indexed, &options).contains("<mspace"), "{gap}");
        }
        settings.symbol_scripts = false;
        settings.commas = true;
        settings.parens = false;
        options.custom_print_mode.extend(settings.print_mode());
        let labels = function!(head, 5, 6, mink!(4, symbol!("scoped_mathml::i")));
        let html = scoped(&labels, &options);
        let positions = [
            "<mo>(</mo>",
            "<mn>5</mn>",
            "<mo>,</mo>",
            "<mn>6</mn>",
            "<mo>)</mo>",
        ]
        .map(|token| html.find(token).expect("ordered scalar argument token"));
        assert!(positions.windows(2).all(|pair| pair[0] < pair[1]), "{html}");
        assert!(!html.contains("<msub>"), "{html}");
        let chain = function!(
            SPENSO_TAG.chain,
            Atom::var(SPENSO_TAG.chain_in),
            Atom::var(SPENSO_TAG.chain_out),
            &labels
        );
        assert!(!scoped(&chain, &options).contains("<mo>[</mo>"));
    }

    #[test]
    fn scoped_semantic_leaves_keep_native_callbacks_and_reject_unbounded_work() {
        let callback = symbol!(
            "scoped_mathml::custom_scalar",
            print = |_, context| {
                assert!(context.mode().is_mathml());
                Some(PrintFragment::raw(
                    if context.role() == PrintRole::PowerBase {
                        "<mi>power</mi>"
                    } else {
                        "<mi>ordinary</mi>"
                    },
                ))
            }
        );
        let role = PrintRole::PowerBase;
        assert_eq!(
            render(Atom::var(callback).as_view(), &options(), role, &|_, _| {
                None
            }),
            Some("<mi>power</mi>".to_owned())
        );
        let nested = function!(SPENSO_TAG.bracket, Atom::var(callback).pow(2));
        let nested = scoped(&nested, &options());
        assert!(nested.contains("<mi>power</mi>"), "{nested}");
        let head = tensor_symbol!("scoped_mathml::Bounded");
        let value = function!(head, mink!(4, symbol!("scoped_mathml::i")));
        let huge_alias =
            |_, _: AtomView<'_>| Some(format!("<mtext>{}</mtext>", "x".repeat(MAX_BYTES)));
        assert!(render(value.as_view(), &options(), role, &huge_alias).is_none());
        let many = FunctionBuilder::new(head)
            .add_args((0..256).map(Atom::num))
            .finish();
        assert!(render(many.as_view(), &options(), role, &|_, _| None).is_none());
        let coordinates = FunctionBuilder::new(AIND_SYMBOLS.cind)
            .add_args((0..70).map(Atom::num))
            .finish();
        let component = function!(head, coordinates);
        assert!(render(component.as_view(), &options(), role, &|_, _| None).is_some());
        let plain = symbol!("scoped_mathml::nested");
        let mut deep = Atom::var(plain);
        for _ in 0..34 {
            deep = function!(plain, deep);
        }
        let deep = function!(head, deep);
        assert!(render(deep.as_view(), &options(), role, &|_, _| None).is_none());
        let arithmetic = value + Atom::num(1);
        assert!(render(arithmetic.as_view(), &options(), role, &|_, _| None).is_none());
        assert_eq!(
            fragment("<mrow data-symbolica-path=\"0:1\"><mi>x</mi></mrow>".to_owned()),
            Some("<mrow><mi>x</mi></mrow>".to_owned())
        );
        assert!(fragment("<math><mi>x</mi></math>".to_owned()).is_none());
    }

    #[test]
    fn scoped_oversized_tensor_callable_declines_after_one_call() {
        let text = "x".repeat(5000);
        let (head, calls) = counted(
            wrap_symbol!("scoped_mathml::oversized_callable"),
            &[SPENSO_TAG.tensor.as_str()],
            move |_| Some(PrintFragment::text(text.clone())),
        );
        let value = function!(head, 1, 2);
        // Another notation must not replace the one that its owner asked for.
        assert!(
            render(value.as_view(), &options(), PrintRole::Root, &|_, _| {
                None
            })
            .is_none()
        );
        assert_eq!(calls.swap(0, Ordering::SeqCst), 1);
        assert!(exported(&value).len() > MAX_BYTES);
        assert_eq!(calls.load(Ordering::SeqCst), 1);
    }

    #[test]
    fn scoped_special_heads_keep_their_grouping() {
        let role = PrintRole::PowerBase;
        for (name, label) in [
            ("gamma0", "<mn>0</mn>"),
            ("gamma5", "<mn>5</mn>"),
            ("projp", "<mo>+</mo>"),
            ("projm", "<mo>−</mo>"),
        ] {
            let symbol = SymbolBuilder::new(NamespacedSymbol::parse(&format!("spenso::{name}")))
                .with_tags([SPENSO_TAG.tensor.clone()])
                .build()
                .unwrap();
            let value = function!(
                symbol,
                Atom::var(SPENSO_TAG.chain_in),
                Atom::var(SPENSO_TAG.chain_out)
            );
            let html = scoped(&value, &options());
            assert!(html.contains(label), "{html}");
            let power = render(value.as_view(), &options(), role, &|_, _| None).unwrap();
            let expected = usize::from(name.starts_with("proj"));
            assert_eq!((fences(&html), fences(&power)), (0, expected), "{power}");
        }
    }

    #[test]
    fn scoped_dots_are_products_in_scalar_arithmetic() {
        let p = vector_symbol!("scoped_mathml::dot_p");
        let q = vector_symbol!("scoped_mathml::dot_q");
        let value = function!(
            SPENSO_TAG.dot,
            function!(p, 1, mink!(4)),
            function!(q, 2, mink!(4))
        );
        let html = scoped(&value, &options());
        assert!(!html.contains("<mo>(</mo>"), "{html}");
        assert!(!html.contains('□'), "{html}");
        for (role, fenced) in [
            (PrintRole::Root, 0),
            (PrintRole::Factor, 1),
            (PrintRole::Term, 0),
            (PrintRole::PowerBase, 1),
        ] {
            let shown = render(value.as_view(), &options(), role, &|_, _| None).unwrap();
            assert_eq!(fences(&shown), fenced, "{shown}");
        }
    }

    #[test]
    fn tensor_scripts_keep_rows_arguments_and_power_grouping() {
        let head = tensor_symbol!("native_mathml_print::T");
        let value = function!(
            head,
            symbol!("native_mathml_print::parameter"),
            mink!(4, symbol!("native_mathml_print::mu")),
            dind!(lor!(4, symbol!("native_mathml_print::nu")))
        );
        let options = options();
        let role = PrintRole::Root;
        let html = render(value.as_view(), &options, role, &|_, _| None).unwrap();
        assert!(html.contains("<mi>parameter</mi>"), "{html}");
        // Rows are read from the columns: the parameter, the upper and the lower index.
        assert!(
            html.contains(
                "<mmultiscripts><mi>T</mi><mi>parameter</mi><none/>\
                 <none/><mrow><mi>mu</mi></mrow>\
                 <mrow><mrow><mi>nu</mi></mrow></mrow><none/></mmultiscripts>"
            ),
            "{html}"
        );
        let role = PrintRole::PowerBase;
        let power = render(value.as_view(), &options, role, &|_, _| None).unwrap();
        assert_eq!((fences(&html), fences(&power)), (0, 1), "{power}");

        // Exceed the traversal bound even when compact scripts reduce HTML size.
        let oversized = FunctionBuilder::new(head)
            .add_args((0..257).map(Atom::num))
            .finish();
        assert!(render(oversized.as_view(), &options, role, &|_, _| None).is_none());
    }

    #[test]
    fn dots_only_hide_compatible_contracted_representations() {
        let p = vector_symbol!("native_mathml_print::p");
        let q = vector_symbol!("native_mathml_print::q");
        let options = options();
        let role = PrintRole::Root;
        let valid = function!(
            SPENSO_TAG.dot,
            function!(p, 2, mink!(4)),
            function!(q, 3, mink!(4))
        );
        let html = render(valid.as_view(), &options, role, &|_, _| None).unwrap();
        assert!(html.contains("<mmultiscripts><mi>p</mi>"), "{html}");
        assert!(html.contains("<mn>2</mn>"), "{html}");
        assert!(html.contains(">·</mo>"), "{html}");
        assert!(!html.contains("□"), "{html}");
        for role in [PrintRole::Factor, PrintRole::PowerBase] {
            let grouped = render(valid.as_view(), &options, role, &|_, _| None).unwrap();
            assert_eq!(fences(&grouped), 1, "{grouped}");
        }
        let incompatible = function!(
            SPENSO_TAG.dot,
            function!(p, 2, mink!(4)),
            function!(q, 3, mink!(5))
        );
        assert!(render(incompatible.as_view(), &options, role, &|_, _| None).is_none());
    }

    #[test]
    fn custom_head_fragments_remain_one_script_base() {
        let symbol = SymbolBuilder::new(wrap_symbol!("native_mathml_print::multi_root_head"))
            .with_tags([SPENSO_TAG.tensor.as_str(), SPENSO_TAG.rank1.as_str()])
            .with_user_data(
                IndexDisplay::math("overline", vec![IndexDisplay::symbol("B").unwrap()])
                    .unwrap()
                    .symbol_user_data(),
            )
            .with_print_output(tensor_print)
            .build()
            .unwrap();
        Notation {
            mathml: Some(MathMlSubset::parse("<mi>A</mi><mo>′</mo>").unwrap()),
            ..Notation::default()
        }
        .register(symbol)
        .unwrap();
        let value = function!(symbol, 7, mink!(4, symbol!("native_mathml_print::mu")));
        let original = value.as_view().get_data().to_vec();
        let head = "<mrow><mi>A</mi><mo>′</mo></mrow>";
        // Scoped and static notation share one script layout.
        for html in [scoped(&value, &options()), exported(&value)] {
            let base = format!("<mmultiscripts><mrow>{head}</mrow>");
            assert!(html.contains(&base), "{html}");
            assert_eq!(html.matches(head).count(), 1, "{html}");
            assert_eq!(html.matches("<mi>A</mi>").count(), 1, "{html}");
            assert_eq!(html.matches("<mo>′</mo>").count(), 1, "{html}");
            assert_eq!(html.matches("<mn>7</mn>").count(), 1, "{html}");
            assert_eq!(html.matches("<mi>mu</mi>").count(), 1, "{html}");
            assert!(!html.contains("<mi>B</mi>"), "{html}");
        }
        assert_eq!(value.as_view().get_data(), original);
    }

    /// A registered MathML head, which Symbolica groups in an `<mrow>`, is read
    /// structurally: an index continuing the row of its own trailing script is
    /// fenced, `(T₄)ᵤ`, while an index on the other row is not. Primes written
    /// as operators are no script. Power grouping stays independent: an
    /// exponent fences heads with a superscript or of several parts only.
    #[test]
    fn registered_mathml_heads_fence_indices_continuing_their_script_row() {
        let fence = r#"<mo stretchy="false">(</mo>"#;
        let upper = mink!(4, symbol!("registered_script_heads::mu"));
        let lower = dind!(lor!(4, symbol!("registered_script_heads::nu")));
        // Per head: fenced with the lower index first, with the upper index
        // first, and as the base of an exponent.
        let cases = [
            (
                tensor_symbol!("registered_script_heads::T4"),
                "<msub><mi>T</mi><mn>4</mn></msub>",
                (true, false, false),
            ),
            (
                tensor_symbol!("registered_script_heads::T4star"),
                "<msubsup><mi>T</mi><mn>4</mn><mi>*</mi></msubsup>",
                (true, true, true),
            ),
            (
                tensor_symbol!("registered_script_heads::Aprime"),
                "<msup><mi>A</mi><mo>′</mo></msup>",
                (false, true, true),
            ),
            (
                tensor_symbol!("registered_script_heads::Aprimed"),
                "<mi>A′</mi>",
                (false, false, false),
            ),
            (
                tensor_symbol!("registered_script_heads::Aoperator"),
                "<mi>A</mi><mo>′</mo>",
                (false, false, true),
            ),
        ];
        let options = options();
        for (symbol, head, (lower_first, upper_first, power)) in cases {
            Notation {
                mathml: Some(MathMlSubset::parse(head).unwrap()),
                ..Notation::default()
            }
            .register(symbol)
            .unwrap();
            for (value, fenced) in [
                (function!(symbol, &lower, &upper), lower_first),
                (function!(symbol, &upper, &lower), upper_first),
            ] {
                for html in [scoped(&value, &options), exported(&value)] {
                    assert!(html.contains("<mmultiscripts>"), "{head}: {html}");
                    assert_eq!(
                        html.matches(fence).count(),
                        usize::from(fenced),
                        "{head}: {html}"
                    );
                    assert!(html.contains("<mi>mu</mi>"), "{head}: {html}");
                    assert!(html.contains("<mi>nu</mi>"), "{head}: {html}");
                }
            }
            let scalar = Atom::var(symbol);
            let role = PrintRole::PowerBase;
            let html = render(scalar.as_view(), &options, role, &|_, _| None).unwrap();
            assert_eq!(fences(&html), usize::from(power), "{head}: {html}");
        }
    }

    #[test]
    fn parsed_legacy_display_metadata_does_not_style_unregistered_heads() {
        let symbol = SymbolBuilder::new(NamespacedSymbol::parse("legacy_notation::LegacyHead"))
            .with_tags([
                SPENSO_TAG.tensor.as_str(),
                "spenso::tensor-label:Wrong",
                "spenso::print-head:mathml:<mi>Wrong</mi>",
            ])
            .with_user_data(IndexDisplay::symbol("Wrong").unwrap().symbol_user_data())
            .build()
            .unwrap();
        let atom = Atom::var(symbol);
        let parsed = Atom::parse(
            atom.to_canonical_string(),
            "legacy_notation",
            Default::default(),
        )
        .unwrap();
        assert!(
            Notation::lookup(parsed.as_view().get_symbol().unwrap())
                .unwrap()
                .is_none()
        );
        let html = expression(parsed.as_view(), &options(), PrintRole::Root, &|_, _| None).unwrap();
        assert!(html.contains("<mi>LegacyHead</mi>"), "{html}");
        assert!(!html.contains("Wrong"), "{html}");
        let literal = SymbolBuilder::new(NamespacedSymbol::parse("legacy_notation::\"<&>\""))
            .build()
            .unwrap();
        let escaped = exported(&Atom::var(literal));
        assert!(escaped.contains("&lt;&amp;&gt;"), "{escaped}");
        assert!(!escaped.contains("<&>"), "{escaped}");
    }

    #[test]
    fn structured_tensor_heads_use_existing_mathml_bounds() {
        let display = IndexDisplay::Sequence(vec![IndexDisplay::Symbol("<".repeat(128)); 10]);
        let symbol =
            SymbolBuilder::new(wrap_symbol!("native_mathml_print::bounded_structured_head"))
                .with_tags([SPENSO_TAG.tensor.as_str()])
                .build()
                .unwrap();
        Notation {
            head: Some(display),
            ..Notation::default()
        }
        .register(symbol)
        .unwrap();
        assert!(matches!(symbol.get_data(), UserData::None));
        // A label beyond the bounds of a template leaves the name of the symbol.
        let html = scoped(&Atom::var(symbol), &options());
        assert_eq!(html, "<mi>bounded_structured_head</mi>");
    }

    #[test]
    fn dot_compaction_defers_to_callable_owned_vector_notation() {
        let symbol = SymbolBuilder::new(wrap_symbol!("native_mathml_print::callable_vector"))
            .with_tags([SPENSO_TAG.tensor.as_str(), SPENSO_TAG.rank1.as_str()])
            .with_print_output(|_, context| {
                context
                    .mode()
                    .is_mathml()
                    .then(|| PrintFragment::raw("<mi>custom-vector</mi>"))
            })
            .build()
            .inspect(|symbol| {
                Notation {
                    custom_print: true,
                    ..Notation::default()
                }
                .register(*symbol)
                .unwrap();
            })
            .unwrap();
        let p = vector_symbol!("native_mathml_print::ordinary_vector");
        let value = function!(
            SPENSO_TAG.dot,
            function!(symbol, 2, mink!(4)),
            function!(p, 3, mink!(4))
        );
        let options = options();
        assert!(render(value.as_view(), &options, PrintRole::Root, &|_, _| None).is_none());
        let html = value.render().with(&options).to_string();
        assert!(html.contains("<mi>custom-vector</mi>"), "{html}");
    }

    #[test]
    fn native_metrics_keep_original_indices_variance_and_source_bytes() {
        let rep = LibraryRep::new_dual("native_mathml_print::metric_space").unwrap();
        let mu = symbol!("native_mathml_print::metric_mu");
        let nu = symbol!("native_mathml_print::metric_nu");
        let first = function!(rep.symbol(), 3, mu);
        let second = function!(rep.symbol(), 3, nu);
        let options = options();
        for (left, right, first_lower, second_lower) in [
            (first.clone(), second.clone(), false, false),
            (first.clone(), dind!(second.clone()), false, true),
            (dind!(first.clone()), second.clone(), true, false),
            (dind!(first.clone()), dind!(second.clone()), true, true),
        ] {
            let value = ETS.metric(left, right);
            let bytes = value.as_view().get_data().to_vec();
            // The printer keeps the viewer path of each index.
            let html = fragment(value.render().with(&options).to_string()).unwrap();
            // A metric with one port of each kind is the identity.
            let head = if first_lower == second_lower {
                "<mi>g</mi>"
            } else {
                "<mi mathvariant=\"normal\">𝛿</mi>"
            };
            assert!(html.contains(head), "{html}");
            assert!(html.contains("<mi>metric_mu</mi>"), "{html}");
            assert!(html.contains("<mi>metric_nu</mi>"), "{html}");
            let ordered = value
                .as_view()
                .children()
                .map(|argument| {
                    let slot = tags::tensor_slot(argument).unwrap();
                    let (label, lower) = if slot.index.get_symbol() == Some(mu) {
                        ("metric_mu", first_lower)
                    } else {
                        assert_eq!(slot.index.get_symbol(), Some(nu));
                        ("metric_nu", second_lower)
                    };
                    assert_eq!(slot.row == IndexRow::Bottom, lower);
                    (label, lower)
                })
                .collect::<Vec<_>>();
            assert_eq!(ordered.len(), 2);
            assert_eq!(html.matches("<mmultiscripts>").count(), 1, "{html}");
            assert!(!html.contains("<mspace"), "{html}");
            // Each column has one row, so the empty one shows the variance.
            for (label, lower) in &ordered {
                let (before, after) = html.split_once(&format!("<mi>{label}</mi>")).unwrap();
                assert!(
                    if *lower {
                        after.trim_start_matches("</mrow>").starts_with("<none/>")
                    } else {
                        before.trim_end_matches("<mrow>").ends_with("<none/>")
                    },
                    "{html}"
                );
            }
            assert!(
                html.find(&format!("<mi>{}</mi>", ordered[0].0)).unwrap()
                    < html.find(&format!("<mi>{}</mi>", ordered[1].0)).unwrap(),
                "{html}"
            );
            assert_eq!(html, scoped(&value, &options));
            assert!(!html.contains("metric_space"), "{html}");
            assert!(!html.contains("data-symbolica-path"), "{html}");
            assert_eq!(value.as_view().get_data(), bytes);
        }

        let value = ETS.metric(mink!(4, Atom::var(mu)), mink!(4, Atom::var(nu)));
        let role = PrintRole::Root;
        let html = render(value.as_view(), &options, role, &|_, _| None).unwrap();
        let role = PrintRole::PowerBase;
        let power = render(value.as_view(), &options, role, &|_, _| None).unwrap();
        assert_eq!((fences(&html), fences(&power)), (0, 1), "{power}");
    }

    #[test]
    fn native_metric_dispatch_defers_unsupported_calls() {
        let p = vector_symbol!("native_mathml_print::metric_p");
        let q = vector_symbol!("native_mathml_print::metric_q");
        let options = options();

        let mu = symbol!("native_mathml_print::unsupported_mu");
        let nu = symbol!("native_mathml_print::unsupported_nu");
        for value in [
            function!(ETS.metric, mink!(4, Atom::var(mu))),
            ETS.metric(mink!(4, Atom::var(mu)), mink!(5, Atom::var(nu))),
            ETS.metric(mink!(4, Atom::var(mu)), lor!(4, Atom::var(nu))),
            ETS.metric(function!(p, 2, mink!(4)), function!(q, 3, mink!(4))),
            ETS.metric(function!(p, 2, mink!(4)), function!(q, 3, mink!(5))),
        ] {
            assert!(render(value.as_view(), &options, PrintRole::Root, &|_, _| None).is_none());
            let html = value.render().with(&options).to_string();
            assert!(html.contains("<mi>g</mi>"), "{html}");
        }
        let ordinary_g = symbol!("native_mathml_print::g");
        let value = function!(ordinary_g, mink!(4, Atom::var(mu)), mink!(4, Atom::var(nu)));
        assert!(render(value.as_view(), &options, PrintRole::Root, &|_, _| None).is_none());
    }

    #[test]
    fn standalone_representations_keep_family_dimension_and_duality() {
        let rep = LibraryRep::new_dual("native_mathml_print::standalone_space").unwrap();
        let options = options();
        let dimension = symbol!("native_mathml_print::D");
        let index = symbol!("native_mathml_print::standalone_i");
        for value in [
            function!(rep.symbol(), dimension),
            function!(rep.symbol(), 3, index),
            dind!(function!(rep.symbol(), 3, index)),
        ] {
            let bytes = value.as_view().get_data().to_vec();
            let html = value.render().with(&options).to_string();
            assert!(html.contains("<mi>standalone_space</mi>"), "{html}");
            assert!(!html.contains("data-symbolica-path"), "{html}");
            if value == function!(rep.symbol(), dimension) {
                assert!(html.contains("<mi>D</mi>"), "{html}");
                assert!(!html.contains("<mmultiscripts>"), "{html}");
            } else {
                assert!(html.contains("<mn>3</mn>"), "{html}");
                assert!(html.contains("<mi>standalone_i</mi>"), "{html}");
            }
            assert_eq!(value.as_view().get_data(), bytes);
        }
        let dual = dind!(function!(rep.symbol(), 3, index));
        let html = render(dual.as_view(), &options, PrintRole::Root, &|_, _| None).unwrap();
        // The lower index continues the head's subscript row, so a fence keeps
        // it apart from the dimension, as plain text does: `(standalone_space₃*)ᵢ`.
        assert!(
            html.contains(
                "<mi>*</mi></msubsup><mrow><mo stretchy=\"false\">)</mo></mrow></mrow>\
                 <mi>standalone_i</mi>"
            ),
            "{html}"
        );
        let role = PrintRole::PowerBase;
        // The star is a superscript, so an exponent needs parentheses.
        let power = render(dual.as_view(), &options, role, &|_, _| None).unwrap();
        assert_eq!((fences(&html), fences(&power)), (0, 1), "{power}");

        let coad = LibraryRep::new_self_dual("coad").unwrap();
        for (value, family, dim) in [
            (
                function!(LibraryRep::from(Minkowski {}).symbol(), dimension),
                "mink",
                "<mi>D</mi>",
            ),
            (function!(coad.symbol(), 8), "coad", "<mn>8</mn>"),
        ] {
            let html = value.render().with(&options).to_string();
            assert!(html.contains(&format!("<mi>{family}</mi>")), "{html}");
            assert!(html.contains(dim), "{html}");
            assert!(!html.contains('*'), "{html}");
        }

        let value = function!(rep.symbol(), 3);
        assert!(render(value.as_view(), &options, PrintRole::Root, &|_, _| None).is_some());
        for value in [
            Atom::var(rep.symbol()),
            function!(rep.symbol()),
            function!(rep.symbol(), 3, index, index),
            function!(AIND_SYMBOLS.dind, symbol!("native_mathml_print::opaque")),
        ] {
            assert!(render(value.as_view(), &options, PrintRole::Root, &|_, _| None).is_none());
        }
    }
}
