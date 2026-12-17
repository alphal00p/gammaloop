//! Building blocks for symbols that describe their own tensor notation.
use super::structured;
use super::structured::StructuredPrintContext;
use crate::shadowing::symbolica_utils::SpensoPrintBackend;
use symbolica::atom::AtomView;
use symbolica::printer::{Precedence, PrintContext, PrintFragment, PrintOutput, RenderOptions};
use symbolica_notation::IndexDisplay;

/// Tensor notation with the default context, as a registered print callback.
///
/// This is [`structured_print`](super::structured::structured_print) in the form that
/// [`SymbolBuilder::with_print_output`](symbolica::atom::SymbolBuilder::with_print_output)
/// accepts. In `symbol!` and [`tensor_symbol!`](crate::tensor_symbol), write
/// `print = tags::tensor_print`. Symbolica renders, groups and pages the returned
/// layout, whose operands have the names in [`roles`](super::roles). It also prints an expression whose symbols lost their
/// callbacks, for example after an import, through
/// [`Render::with_print`](symbolica::printer::Render::with_print). `None` keeps the
/// ordinary printer, under the conditions listed for `structured_print`.
///
/// With [`scoped_options`](super::structured::scoped_options), the result is also `None`,
/// so that the scoped printer describes the tensor with its own labels and order.
///
/// # Examples
///
/// ```
/// use spenso::mink;
/// use spenso::network::tags;
/// use spenso::network::tags::SPENSO_TAG;
/// use symbolica::atom::SymbolBuilder;
/// use symbolica::prelude::*;
/// use symbolica::wrap_symbol;
///
/// let tensor = SymbolBuilder::new(wrap_symbol!("print_output_doc::T"))
///     .with_tags([&SPENSO_TAG.tensor])
///     .with_print_output(tags::tensor_print)
///     .build()
///     .expect("a new symbol");
/// let tensor = function!(tensor, mink!(4, 1));
/// assert_eq!(tensor.render().typst().to_string(), "T^(italic(μ))");
///
/// // An imported tensor has no callback of its own.
/// let imported = function!(symbol!("print_output_doc::R", tag = SPENSO_TAG.tensor), mink!(4, 1));
/// let mut render = Render::new(RenderOptions::typst()).with_print(tags::tensor_print);
/// assert_eq!(render.format(&imported)?, "R^(italic(μ))");
/// # Ok::<(), PrintError>(())
/// ```
pub fn tensor_print(atom: AtomView<'_>, context: PrintContext<'_>) -> Option<PrintOutput> {
    let options = context.options();
    if let Some(call) = structured::native_dot(atom, options) {
        return Some(call.into());
    }
    if structured::yields_to_scope(options) {
        return None;
    }
    structured::structured_print(atom, options, &StructuredPrintContext::default())
}

/// Trusted source of one symbol in every output syntax.
///
/// Use it for a head that [`PrintFragment::text`] and its styles cannot describe in
/// every mode. The source must be a single symbol, possibly with its own scripts, since
/// Symbolica never adds parentheses around it.
///
/// # Examples
///
/// ```
/// use spenso::network::tags::HeadSource;
/// use symbolica::prelude::*;
/// use symbolica::printer::ColorMode;
///
/// const PROJECTOR: HeadSource<'static> = HeadSource {
///     plain: "ℙₚ",
///     latex: r"\mathbb{P}_{+}",
///     typst: "ℙ_p",
///     mathml: "<msub><mi>ℙ</mi><mo>+</mo></msub>",
/// };
/// let projector = symbol!("head_doc::P", print = |_, ctx| {
///     Some(PROJECTOR.highlighted(ctx.options()))
/// });
/// let printed = |options: RenderOptions| Atom::var(projector).render().with(&options).to_string();
/// assert_eq!(printed(RenderOptions::latex()), r"\mathbb{P}_{+}");
/// let terminal = RenderOptions::new().color_mode(ColorMode::Always);
/// assert_eq!(printed(terminal), "\u{1b}[0;38;5;5mℙₚ\u{1b}[0m");
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct HeadSource<'a> {
    /// Text for terminals and every mode without a source of its own.
    pub plain: &'a str,
    /// LaTeX math source.
    pub latex: &'a str,
    /// Typst math source.
    pub typst: &'a str,
    /// A MathML element without the `math` root.
    pub mathml: &'a str,
}

impl HeadSource<'_> {
    /// The source for the selected output as one atom that is never fenced.
    /// See [`HeadSource`] for an example.
    pub fn fragment(&self, options: &RenderOptions) -> PrintFragment {
        let backend = if options.mode.is_mathml() {
            None
        } else if options.mode.is_latex() {
            Some(SpensoPrintBackend::Latex)
        } else if options.mode.is_typst() {
            Some(SpensoPrintBackend::Typst)
        } else {
            Some(SpensoPrintBackend::Plain)
        };
        PrintFragment::raw(self.source(backend)).with_precedence(Precedence::Atom)
    }

    /// Like [`Self::fragment`], colored as a built-in head in the terminal, see
    /// [`PrintFragment::as_head`] and [`HeadSource`] for an example.
    pub fn highlighted(&self, options: &RenderOptions) -> PrintFragment {
        self.fragment(options).as_head()
    }

    /// The source for a flat output, or for MathML when `backend` is `None`.
    pub(super) fn source(&self, backend: Option<SpensoPrintBackend>) -> &str {
        match backend {
            Some(SpensoPrintBackend::Plain) => self.plain,
            Some(SpensoPrintBackend::Latex) => self.latex,
            Some(SpensoPrintBackend::Typst) => self.typst,
            None => self.mathml,
        }
    }
}

/// The argument at `position` as an index, which is never mistaken for a power.
///
/// With [`RenderOptions::num_exp_as_superscript`], Symbolica shows a numeric
/// superscript in plain text as raised digits, so the index 11 of `u₁^(11)` would read
/// `u₁¹¹`. Such an index keeps its parentheses here. In every other output this is the
/// plain argument, which Symbolica groups beside other indices as usual.
///
/// # Examples
///
/// ```
/// use spenso::network::tags;
/// use symbolica::prelude::*;
///
/// let spinor = symbol!("index_doc::u", print = |_, ctx| {
///     Some(PrintFragment::text("u").superscript(tags::index_argument(0, ctx.options())))
/// });
/// let options = RenderOptions::new().num_exp_as_superscript(true);
/// assert_eq!(function!(spinor, 11).render().with(&options).to_string(), "u^(11)");
/// assert_eq!(function!(spinor, 11).render().latex().to_string(), "u^{11}");
/// ```
pub fn index_argument(position: usize, options: &RenderOptions) -> PrintFragment {
    index_label(PrintFragment::arg(position), options)
}

/// An index label as a template, or as its validated source when it has none.
///
/// [`IndexDisplay::to_print_fragment`] declines matrices, vectors, cases and braces.
/// Their source in the syntax of the selected output is complete as well, and it is
/// grouped as one symbol. `None` is a label that MathML cannot represent.
///
/// # Examples
///
/// ```
/// use spenso::network::tags;
/// use symbolica::prelude::*;
/// use symbolica_notation::IndexDisplay;
///
/// let label = IndexDisplay::math("vec", vec![IndexDisplay::symbol("x")?])?;
/// assert!(label.to_print_fragment().is_none());
/// let shown = tags::index_display_fragment(&label, &RenderOptions::typst());
/// let source = PrintFragment::raw(label.to_typst_source()).with_precedence(Precedence::Atom);
/// assert_eq!(shown, Some(source));
/// # Ok::<(), symbolica_notation::IndexDisplayError>(())
/// ```
pub fn index_display_fragment(
    display: &IndexDisplay,
    options: &RenderOptions,
) -> Option<PrintFragment> {
    display.to_print_fragment().or_else(|| {
        let source = if options.mode.is_mathml() {
            display.to_mathml()?
        } else if options.mode.is_latex() {
            display.to_latex_source()
        } else if options.mode.is_typst() {
            display.to_typst_source()
        } else {
            display.to_native_string()
        };
        Some(PrintFragment::raw(source).with_precedence(Precedence::Atom))
    })
}

/// Keep the parentheses around an index that may be a number, as [`index_argument`].
pub(super) fn index_label(label: PrintFragment, options: &RenderOptions) -> PrintFragment {
    if options.mode.is_symbolica() && options.style.num_exp_as_superscript {
        // Symbolica raises an integer also below a precedence, but not in a sequence.
        PrintFragment::sequence([label])
    } else {
        label
    }
}
