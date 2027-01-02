//! Tensor notation as structured Symbolica layouts, shared by every print mode.
//!
//! [`structured_print`] only describes one call: which arguments to show, where,
//! and how tightly the result binds. Symbolica renders the children, groups them,
//! pages long products and keeps the viewer path of each original argument. An
//! argument is therefore always addressed by its position in the unchanged call,
//! even when [`StructuredPrintContext::argument_order`] displays it elsewhere.
//!
//! See [`structured_print`] for a runnable example that registers a tensor head.
use super::{
    COMPONENT_LABELS_SUBSCRIPT_TAG, ChainOrientation, CompactPolarity, HeadSource, RankOneOperand,
    RepresentationValue, SPENSO_TAG, TensorLayout, derived_head, roles,
};
use crate::network::library::symbolic::ETS;
use crate::network::tags;
use crate::shadowing::symbolica_utils::{SpensoPrintBackend, SpensoPrintSettings};
use crate::shadowing::{CYCLIC, ORDERED, SYM};
use crate::structure::abstract_index::AIND_SYMBOLS;
use crate::structure::representation::{IndexRow, RepresentationClass, RepresentationMetadata};
use crate::utils;
use std::borrow::Cow;
use std::fmt;
use std::fmt::Write as _;
use std::ops::Range;
use std::sync::{Arc, LazyLock};
use std::{iter, mem};
use symbolica::atom::representation::FunView;
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol, UserData};
use symbolica::printer::mathml::{MathMlLimits, MathMlPageOptions};
use symbolica::printer::{
    ArgumentSeparator, Associativity, ColorMode, InfixOperator, MathStyle, Precedence,
    PrintFragment, PrintOutput, PrintRole, PrintUserData, PrinterOrder, Render, RenderExt,
    RenderOptions, ScriptPair,
};
use symbolica_notation::{IndexDisplay, MathMl, MathMlSubset, Notation};

/// Symbolica's limit on the nodes and the fixed argument positions of one template.
const MAX_TEMPLATE_NODES: usize = 1024;
/// Symbolica's limit on the nesting of one template.
const MAX_TEMPLATE_DEPTH: usize = 32;
/// Tensors with more open ports than this draw them without a description.
const MAX_DESCRIBED_PORTS: usize = 16;
/// Fixed MathML of all descriptions in one call, below Symbolica's 4096 byte limit
/// on template markup with room for the remaining columns.
const MAX_OPEN_PORT_MARKUP: usize = 2048;
/// Dimensions spelled out in the description of an open port.
const MAX_DESCRIBED_DIMENSION: usize = 256;
/// Key in [`RenderOptions::custom_print_mode`] that [`scoped_options`] sets and
/// [`unscoped_options`] removes. Its value is not read. A foreign callback interface can
/// remove the key itself from the settings that it passes on.
pub const SCOPED_OPTION: &str = "spenso.scoped";
/// Fixed markup of one template on a page: Symbolica's limit of 4096 bytes, less room
/// for the path of the atom and a fence.
const MAX_PAGE_MARKUP: usize = 3584;
const PAGE_MARKUP_RESERVE: usize = 4096 - MAX_PAGE_MARKUP;
/// Symbolica's limit on the elements of one template on a page, with room for a fence.
const MAX_PAGE_ELEMENTS: usize = 990;
/// Arguments of a permuted call that a page lists when it cannot list all of them.
const MAX_PAGE_ARGUMENTS: usize = 128;
/// Bytes of a head name that the last fallback keeps, so that the fixed markup of
/// that fallback stays far below [`MAX_PAGE_MARKUP`].
const MAX_FALLBACK_NAME: usize = 64;
/// Vector labels beyond this number are listed as one range instead of columns.
const MAX_LABEL_COLUMNS: usize = 16;

/// Heads of the built-in tensors. These symbols are known by name, so their notation
/// needs no registration and does not travel with exported expressions.
const BUILTIN_HEADS: [(&str, HeadSource<'static>); 7] = [
    (
        "spenso::gamma",
        HeadSource {
            plain: "γ",
            latex: r"\gamma",
            typst: "γ",
            mathml: "<mi>γ</mi>",
        },
    ),
    (
        "spenso::gamma0",
        HeadSource {
            plain: "γ⁰",
            latex: r"\gamma_{0}",
            typst: "γ_0",
            mathml: "<msub><mi>γ</mi><mn>0</mn></msub>",
        },
    ),
    (
        "spenso::gamma5",
        HeadSource {
            plain: "γ⁵",
            latex: r"\gamma_{5}",
            typst: "γ_5",
            mathml: "<msub><mi>γ</mi><mn>5</mn></msub>",
        },
    ),
    (
        "spenso::projp",
        HeadSource {
            plain: "ℙₚ",
            latex: r"\mathbb{P}_{+}",
            typst: "ℙ_p",
            mathml: "<msup><mi>ℙ</mi><mo>+</mo></msup>",
        },
    ),
    (
        "spenso::projm",
        HeadSource {
            plain: "ℙₘ",
            latex: r"\mathbb{P}_{-}",
            typst: "ℙ_m",
            mathml: "<msup><mi>ℙ</mi><mo>−</mo></msup>",
        },
    ),
    (
        "spenso::larin_axial_current",
        HeadSource {
            plain: "Γ_(5,L)",
            latex: r"\Gamma_{5,L}",
            typst: "Γ_(5,L)",
            mathml: "<msub><mi>Γ</mi><mrow><mn>5</mn><mo>,</mo><mi>L</mi></mrow></msub>",
        },
    ),
    (
        "spenso::larin_pseudoscalar",
        HeadSource {
            plain: "γ_(5,L)",
            latex: r"\gamma_{5,L}",
            typst: "γ_(5,L)",
            mathml: "<msub><mi>γ</mi><mrow><mn>5</mn><mo>,</mo><mi>L</mi></mrow></msub>",
        },
    ),
];

static BRACKET: LazyLock<PrintFragment> = LazyLock::new(|| PrintFragment::factors(0..));

/// How Symbolica describes a template beyond its size limits, as opposed to one
/// with invalid notation.
static OVERSIZED: LazyLock<&str> = LazyLock::new(|| {
    let parts = iter::repeat_with(|| PrintFragment::text("")).take(MAX_TEMPLATE_NODES);
    PrintFragment::sequence(parts)
        .validate()
        .expect_err("the sequence itself is one more node")
});

/// Resolve the label of one index from its representation and original index Atom.
///
/// The template is laid out relative to the index, usually as a plain label. See
/// [`StructuredPrintContext::index_resolver`] for an example.
pub type IndexResolver<'a> = dyn for<'b> Fn(Symbol, AtomView<'b>) -> Option<PrintFragment> + 'a;

/// Presentation choices that belong to an enclosing display, not to the Atom.
///
/// The default uses each representation's own index labels and the stored order.
///
/// # Examples
///
/// ```
/// use spenso::{mink, tensor_symbol};
/// use spenso::network::tags::structured;
/// use spenso::network::tags::structured::StructuredPrintContext;
/// use spenso::shadowing::symbolica_utils::SpensoPrintSettings;
/// use symbolica::prelude::*;
///
/// let alias = |_: Symbol, index: AtomView<'_>| {
///     (index == Atom::num(7).as_view()).then(|| PrintFragment::text("a"))
/// };
/// let context = StructuredPrintContext {
///     index_resolver: Some(&alias),
///     argument_order: Some(&[1, 0]),
///     ..StructuredPrintContext::default()
/// };
/// let i = symbol!("structured_context::i");
/// let tensor = function!(tensor_symbol!("structured_context::T"), mink!(4, i), mink!(4, 7));
/// let options = SpensoPrintSettings::typst_options();
/// let layout = structured::structured_print(tensor.as_view(), &options, &context);
/// let Some(PrintOutput::Owned(layout)) = layout else { panic!("a tensor has a layout") };
/// // The stored second argument comes first and keeps its own address.
/// let expected = PrintFragment::text("T").indices([
///     PrintFragment::at(1, PrintFragment::at(1, PrintFragment::text("a"))).upper(),
///     PrintFragment::at(0, PrintFragment::arg(1)).upper(),
/// ])?;
/// assert_eq!(layout, expected);
/// # Ok::<(), &'static str>(())
/// ```
#[derive(Clone, Copy, Default)]
pub struct StructuredPrintContext<'a> {
    /// Labels that take precedence over the representation's palette and over
    /// labels registered on the index itself. `None` keeps those labels.
    pub index_resolver: Option<&'a IndexResolver<'a>>,
    /// The original argument shown at each display position of the printed tensor,
    /// for example from the logical interface of a permuted tensor. It applies to
    /// this call only, not to tensors among its arguments. An order that is not a
    /// permutation of the arguments declines the layout.
    pub argument_order: Option<&'a [usize]>,
    /// Whether the layout is for an interactive MathML page, which limits the fixed
    /// markup of one template to 4096 bytes. Symbolica shows a larger one as the native
    /// call with its arguments in *stored* order. With this mark, a tensor in another
    /// `argument_order` becomes a call with its arguments in that order instead, which
    /// lists a prefix and the number of the remaining arguments if necessary. Other
    /// output has no such limit and ignores the mark.
    pub page: bool,
}

/// The options with which a scoped printer describes tensors with its own context.
///
/// A scoped printer knows the index labels and the argument order of one display, while
/// the printer registered on a symbol may draw that symbol entirely by itself. With
/// these options, Symbolica asks the registered printer first
/// ([`PrinterOrder::RegisteredFirst`]). A callback that returns a layout owns the
/// display and runs once. [`tensor_print`](super::tensor_print) and the representations
/// of Spenso instead leave the atom to the scoped [`structured_print`], as does a
/// callback that returns `None` or a layout that Symbolica rejects.
///
/// A callback receives the same options. If it formats an argument to text itself,
/// instead of placing it in the returned layout, it must apply [`unscoped_options`],
/// since no scoped printer follows there.
///
/// # Examples
///
/// ```
/// use spenso::{mink, tensor_symbol};
/// use spenso::network::tags;
/// use spenso::network::tags::SPENSO_TAG;
/// use spenso::network::tags::structured;
/// use spenso::network::tags::structured::StructuredPrintContext;
/// use symbolica::prelude::*;
///
/// // Show the bare head as a hat, and leave its indexed form to tensor notation.
/// let head = symbol!(
///     "scoped_options_doc::T",
///     print = |atom, _| {
///         matches!(atom, AtomView::Var(_)).then(|| PrintFragment::text("T").hat())
///     },
///     tag = SPENSO_TAG.tensor
/// );
/// let alias = |_: Symbol, _: AtomView<'_>| Some(PrintFragment::text("a"));
/// let context = StructuredPrintContext {
///     index_resolver: Some(&alias),
///     ..StructuredPrintContext::default()
/// };
/// let options = structured::scoped_options(&RenderOptions::typst());
/// let mut render = Render::new(options)
///     .with_print(|atom, ctx| structured::structured_print(atom, ctx.options(), &context));
/// assert_eq!(render.format(&Atom::var(head))?, "hat(T)");
/// assert_eq!(render.format(&function!(head, mink!(4, 1)))?, "T^(a)");
/// // A symbol with registered tensor notation uses the same context.
/// let registered = tensor_symbol!(
///     "scoped_options_doc::R",
///     print = tags::tensor_print
/// );
/// assert_eq!(render.format(&function!(registered, mink!(4, 1)))?, "R^(a)");
/// # Ok::<(), PrintError>(())
/// ```
pub fn scoped_options(options: &RenderOptions) -> RenderOptions {
    let mut options = options.clone().printer_order(PrinterOrder::RegisteredFirst);
    options
        .custom_print_mode
        .insert(SCOPED_OPTION.to_owned(), PrintUserData::Integer(1));
    options
}

/// The options for text that a print callback formats itself, outside the scoped printer
/// of [`scoped_options`]. Other options are returned unchanged.
///
/// # Examples
///
/// ```
/// use spenso::{mink, tensor_symbol};
/// use spenso::network::tags;
/// use spenso::network::tags::structured;
/// use symbolica::prelude::*;
///
/// let quoted = symbol!("unscoped_options_doc::quoted", print = |atom, ctx| {
///     let AtomView::Fun(call) = atom else { return None };
///     let options = structured::unscoped_options(ctx.options());
///     let text = call.get(0).render().with(&options).to_string();
///     Some(PrintFragment::fenced("[", PrintFragment::raw(text), "]"))
/// });
/// let tensor = tensor_symbol!(
///     "unscoped_options_doc::T",
///     print = tags::tensor_print
/// );
/// let printed = Render::new(structured::scoped_options(&RenderOptions::typst()))
///     .with_print(|atom, ctx| {
///         structured::structured_print(atom, ctx.options(), &Default::default())
///     })
///     .format(&function!(quoted, function!(tensor, mink!(4, 1))))?;
/// assert_eq!(printed, "[T^(italic(μ))]");
/// # Ok::<(), PrintError>(())
/// ```
pub fn unscoped_options(options: &RenderOptions) -> Cow<'_, RenderOptions> {
    if !options.custom_print_mode.contains_key(SCOPED_OPTION) {
        return Cow::Borrowed(options);
    }
    let mut options = options.clone().printer_order(PrinterOrder::ScopedFirst);
    options.custom_print_mode.remove(SCOPED_OPTION);
    Cow::Owned(options)
}

/// The ordinary call of a dot product without compact notation, such as one with a vector
/// that owns its display. `None` is every other atom.
///
/// The arguments learn from [`roles::DOT`] where they are shown. No scoped printer
/// describes such a call either, so it does not need to yield, see [`yields_to_scope`].
pub(super) fn native_dot(atom: AtomView<'_>, options: &RenderOptions) -> Option<PrintFragment> {
    let AtomView::Fun(call) = atom else {
        return None;
    };
    if call.get_symbol() != SPENSO_TAG.dot {
        return None;
    }
    TensorNotation::new(options, &StructuredPrintContext::default())?
        .dot(call)
        .is_none()
        .then(|| PrintFragment::Native.in_role(PrintRole::Custom(roles::DOT)))
}

/// Whether a registered printer leaves its atom to the scoped printer that follows it.
pub(crate) fn yields_to_scope(options: &RenderOptions) -> bool {
    options.printer_order == PrinterOrder::RegisteredFirst
        && options.custom_print_mode.contains_key(SCOPED_OPTION)
}

/// Describe the tensor notation of one variable or call.
///
/// Supports tensors and their component form, metrics, gamma matrices, vectors,
/// dot products, chains, traces, ordered products, representations, slots and
/// tagged indices. Vectors supplied to a port follow the `spenso.tensor_layout`
/// option. Grouping within the surrounding expression is left to Symbolica, which
/// knows the binding strength of the returned layout.
///
/// `None` keeps the ordinary printer, so this can be returned directly from
/// [`SymbolBuilder::with_print_output`](symbolica::atom::SymbolBuilder::with_print_output)
/// or offered to a scoped MathML printer. It is returned for
/// - atoms without tensor notation, such as sums and ordinary functions,
/// - symbols whose own callback or static template owns their display, see
///   [`tensor_has_custom_print`](super::tensor_has_custom_print). With
///   [`scoped_options`], Symbolica already asked that printer, so the atom is described,
/// - plain and LaTeX output without Spenso presentation settings, output that
///   requests lossless floats, and an unknown `spenso.tensor_layout`, and
/// - calls that do not have the shape of their notation, such as a dot product
///   of unrelated spaces.
///
/// # Limits
///
/// Symbolica accepts up to 1024 nodes per template, which holds a few hundred
/// indices. A larger tensor is shown as a call of its head, with its arguments in
/// the requested order. When that does not fit either, or would drop index aliases
/// or chain markers, the returned layout is one that Symbolica rejects. Ordinary
/// output then falls back to the native call, while strict output such as
/// [`Render::strict`] and
/// [`MathMlPage::check_prints`](symbolica::printer::mathml::MathMlPage::check_prints)
/// reports the [`PrintRejection`](symbolica::printer::PrintRejection).
///
/// An interactive MathML page additionally limits the fixed markup of one template
/// to 4096 bytes, which a complete export does not. Indices that print themselves
/// cost little, but labels from a palette, a resolver or a registration are part of
/// the template, so a tensor with a hundred of them exceeds that limit. The page then
/// shows the native call, whose arguments can be paged. Set
/// [`StructuredPrintContext::page`] to keep a requested argument order there.
///
/// # Examples
///
/// ```
/// use spenso::mink;
/// use spenso::network::tags::SPENSO_TAG;
/// use spenso::network::tags::structured;
/// use spenso::network::tags::structured::StructuredPrintContext;
/// use spenso::shadowing::symbolica_utils::SpensoPrintSettings;
/// use symbolica::atom::SymbolBuilder;
/// use symbolica::prelude::*;
/// use symbolica::wrap_symbol;
///
/// let tensor = SymbolBuilder::new(wrap_symbol!("structured_print::T"))
///     .with_tags([&SPENSO_TAG.tensor])
///     .with_print_output(|atom, ctx| {
///         structured::structured_print(
///             atom, ctx.options(), &StructuredPrintContext::default(),
///         )
///     })
///     .build()
///     .expect("a new symbol");
/// let tensor = function!(tensor, 3, mink!(4, 1), mink!(4, 2));
/// let latex = RenderOptions::latex()
///     .custom_print_mode(SpensoPrintSettings::typst().print_mode());
/// assert_eq!(
///     tensor.render().with(&latex).to_string(),
///     r"T_{3}{}^{\mathit{\mu}\,\mathit{\nu}}",
/// );
/// assert_eq!(
///     tensor.render().typst().to_string(),
///     r#"T_(3)""^(italic(μ) thin italic(ν))"#,
/// );
/// ```
pub fn structured_print(
    atom: AtomView<'_>,
    options: &RenderOptions,
    context: &StructuredPrintContext<'_>,
) -> Option<PrintOutput> {
    let notation = TensorNotation::new(options, context)?;
    let order = context.argument_order;
    if let AtomView::Fun(function) = atom
        && function.get_symbol() == SPENSO_TAG.bracket
        && function.get_nargs() != 0
    {
        return Some(PrintOutput::Borrowed(&BRACKET));
    }
    let layout = if yields_to_scope(options) {
        // The printer of the symbol declined, or its layout was rejected.
        notation.shared_layout(atom, order)
    } else {
        notation.layout(atom, order)
    }?;
    notation.paged(atom, order, layout).map(PrintOutput::Owned)
}

/// A tensor or vector head, and how it behaves as the base of further scripts.
struct Head {
    layout: PrintFragment,
    /// The head ends in a script of its own.
    scripted: bool,
    /// The head ends in a superscript, so it needs a fence as a power base.
    raised: bool,
}

impl Head {
    fn new(layout: PrintFragment) -> Self {
        fn scripts(layout: &PrintFragment) -> (bool, bool) {
            match layout {
                PrintFragment::WithPrecedence(_, body)
                | PrintFragment::WithRole(_, body)
                | PrintFragment::WithCustomRole(_, body) => scripts(body),
                PrintFragment::At(_, body) => scripts(body),
                PrintFragment::Head(body) => scripts(body),
                PrintFragment::MultiScripts { right, .. } => (
                    true,
                    right
                        .iter()
                        .any(|script| !matches!(script, ScriptPair::Lower(_))),
                ),
                PrintFragment::Subscript(..) => (true, false),
                PrintFragment::Superscript(..) | PrintFragment::Scripts(..) => (true, true),
                _ => (false, false),
            }
        }
        let (scripted, raised) = scripts(&layout);
        Self {
            layout,
            scripted,
            raised,
        }
    }

    /// Trusted source of a flat print mode, such as a registered override.
    fn source(source: String) -> Self {
        let scripts = SourceScripts::of(&source);
        Self::raw(source, scripts)
    }

    /// Trusted source of a MathML head.
    fn mathml(source: String) -> Self {
        let scripts = MathMlSubset::parse(&source).ok().and_then(|head| {
            (!head.is_compound()).then(|| SourceScripts {
                // A row of several symbols is a script base only as a whole,
                // like a head ending in a script on either row, such as `T₄`.
                scripted: head.needs_power_fence()
                    || head.ends_in_subscript()
                    || head.ends_in_superscript(),
                raised: head.needs_power_fence(),
            })
        });
        Self::raw(source, scripts)
    }

    /// `None` marks source that may contain operators, so Symbolica must fence it
    /// before scripts and powers.
    fn raw(source: String, scripts: Option<SourceScripts>) -> Self {
        let precedence = match &scripts {
            None => Precedence::Lowest,
            Some(scripts) if scripts.raised => Precedence::Power,
            Some(_) => Precedence::Atom,
        };
        let SourceScripts { scripted, raised } = scripts.unwrap_or_default();
        Self {
            layout: PrintFragment::raw(source).with_precedence(precedence),
            scripted,
            raised,
        }
    }

    /// Whether the head ends in a prime, which LaTeX typesets as a superscript.
    fn primed(&self) -> bool {
        fn primed(layout: &PrintFragment) -> bool {
            match layout {
                PrintFragment::Text(text)
                | PrintFragment::Styled(text, _)
                | PrintFragment::Raw(text) => text.ends_with(['\'', '′', '″', '‴']),
                PrintFragment::WithPrecedence(_, body)
                | PrintFragment::WithRole(_, body)
                | PrintFragment::WithCustomRole(_, body) => primed(body),
                PrintFragment::At(_, body) => primed(body),
                PrintFragment::Head(body) => primed(body),
                PrintFragment::Sequence(parts) => parts.last().is_some_and(primed),
                _ => false,
            }
        }
        primed(&self.layout)
    }

    /// Whether the head visibly ends in a script on `row`, which MathML would
    /// continue with a following script on that row: a subscript of a layout,
    /// or a trailing `<msub>` of MathML source, read from its structure inside
    /// any grouping `<mrow>`, as a registered head has. A prime written as an
    /// operator, as in `A′`, is no script.
    fn ends_in(&self, row: IndexRow) -> bool {
        fn ends_in(layout: &PrintFragment, row: IndexRow) -> bool {
            match layout {
                PrintFragment::WithPrecedence(_, body)
                | PrintFragment::WithRole(_, body)
                | PrintFragment::WithCustomRole(_, body) => ends_in(body, row),
                PrintFragment::At(_, body) => ends_in(body, row),
                PrintFragment::Head(body) => ends_in(body, row),
                PrintFragment::Sequence(parts) => {
                    parts.last().is_some_and(|part| ends_in(part, row))
                }
                PrintFragment::Subscript(..) => row == IndexRow::Bottom,
                PrintFragment::Superscript(..) => row == IndexRow::Top,
                PrintFragment::Scripts(..) => true,
                PrintFragment::MultiScripts { right, .. } => right.iter().any(|script| {
                    !matches!(
                        (script, row),
                        (ScriptPair::Lower(_), IndexRow::Top)
                            | (ScriptPair::Upper(_), IndexRow::Bottom)
                    )
                }),
                // Raw source is a script base only as a parsed MathML head
                // (see `Head::mathml`): read its rows from its structure, past
                // the `<mrow>` that groups a registered head.
                PrintFragment::Raw(source) => {
                    MathMlSubset::parse(source).is_ok_and(|source| match row {
                        IndexRow::Bottom => source.ends_in_subscript(),
                        IndexRow::Top => source.ends_in_superscript(),
                    })
                }
                _ => false,
            }
        }
        ends_in(&self.layout, row)
    }

    /// The head as the callee of parenthesized arguments, as in `(A+B)(x)`.
    fn callee(self) -> PrintFragment {
        fn compound(layout: &PrintFragment) -> bool {
            match layout {
                PrintFragment::WithPrecedence(precedence, _) => *precedence < Precedence::Power,
                PrintFragment::Infix(..)
                | PrintFragment::InfixArguments(_)
                | PrintFragment::Fraction(..)
                | PrintFragment::Raw(_) => true,
                PrintFragment::Sequence(parts) => match parts.as_slice() {
                    [part] => compound(part),
                    parts => !parts.is_empty(),
                },
                PrintFragment::At(_, body) => compound(body),
                PrintFragment::Head(body)
                | PrintFragment::WithRole(_, body)
                | PrintFragment::WithCustomRole(_, body) => compound(body),
                _ => false,
            }
        }
        if compound(&self.layout) {
            PrintFragment::fenced("(", self.layout, ")")
        } else {
            self.layout.with_precedence(Precedence::Atom)
        }
    }
}

/// The scripts at the end of trusted source that is otherwise one symbol.
#[derive(Default)]
struct SourceScripts {
    /// The source ends in a script of its own.
    scripted: bool,
    /// The source has a superscript.
    raised: bool,
}

impl SourceScripts {
    /// Recognize a single symbol with scripts. `None` is the conservative answer
    /// for anything else, for example `A+B`.
    fn of(source: &str) -> Option<Self> {
        let mut scripts = Self::default();
        // Empty text suppresses a label.
        if source.is_empty() {
            return Some(scripts);
        }
        // Typst attachments do not reveal their rows in the surrounding source.
        if let Some(arguments) = source.strip_prefix("attach") {
            return Self::group(arguments)?.is_empty().then_some(Self {
                scripted: true,
                raised: true,
            });
        }
        let mut rest = Self::symbol(source)?;
        while let Some(mark) = rest.chars().next() {
            let tail = &rest[mark.len_utf8()..];
            rest = match mark {
                '\'' | '′' | '″' | '‴' => tail,
                '_' | '^' => {
                    scripts.scripted = true;
                    scripts.raised |= mark == '^';
                    // The script itself is delimited, so it may contain anything.
                    if tail.starts_with(['{', '(']) {
                        Self::group(tail)?
                    } else if tail.starts_with(['+', '-', '*', '−']) {
                        &tail[tail.chars().next()?.len_utf8()..]
                    } else {
                        Self::symbol(tail)?
                    }
                }
                _ => return None,
            };
        }
        Some(scripts)
    }

    /// The source after one leading name, command, string or styling call.
    fn symbol(source: &str) -> Option<&str> {
        let combining = |c| matches!(c, '\u{300}'..='\u{36f}' | '\u{20d0}'..='\u{20ff}');
        let first = source.chars().next()?;
        let name = source.strip_prefix('\\').unwrap_or(source);
        let end = name
            .find(|c: char| !(c.is_alphanumeric() || combining(c) || c == '.' && first != '\\'))
            .unwrap_or(name.len());
        let rest = &name[end..];
        // `2x` reads as a product rather than as a name.
        if first.is_numeric() && !name[..end].chars().all(char::is_numeric) {
            return None;
        }
        if first == '"' {
            let (name, rest) = source[1..].split_once('"')?;
            return Self::plain(name).then_some(rest);
        }
        if end == 0 {
            // A lone glyph, such as a star or a musical sign.
            let glyph = first.len_utf8();
            let alone = source.len() == glyph || source[glyph..].starts_with(['_', '^']);
            return (alone && !first.is_ascii() && Self::plain(&source[..glyph]))
                .then(|| &source[glyph..]);
        }
        let open = if first == '\\' { '{' } else { '(' };
        if rest.starts_with(open) {
            let after = Self::group(rest)?;
            let argument = &rest[1..rest.len() - after.len() - 1];
            return Self::plain(argument.trim_matches('"')).then_some(after);
        }
        // LaTeX commands are often followed by a space that ends their name.
        Some(if first == '\\' {
            rest.trim_start()
        } else {
            rest
        })
    }

    /// The source after a leading balanced group.
    fn group(source: &str) -> Option<&str> {
        let mut depth = 0_usize;
        for (position, character) in source.char_indices() {
            match character {
                '(' | '{' | '[' => depth += 1,
                ')' | '}' | ']' => depth = depth.checked_sub(1)?,
                _ => {}
            }
            if depth == 0 {
                return (position != 0).then(|| &source[position + character.len_utf8()..]);
            }
        }
        None
    }

    /// Whether a styled name cannot be mistaken for an expression.
    fn plain(name: &str) -> bool {
        !name.contains(|c: char| c.is_whitespace() || "+-−±∓*/=<>|,;:·×⋅^".contains(c))
    }
}

/// Text of bounded length, which stops a formatter instead of growing.
struct Capped {
    text: String,
    limit: usize,
}

impl Capped {
    fn new(limit: usize) -> Self {
        Self {
            text: String::new(),
            limit,
        }
    }
}

impl fmt::Write for Capped {
    fn write_str(&mut self, text: &str) -> fmt::Result {
        if self.text.len() + text.len() > self.limit {
            return Err(fmt::Error);
        }
        self.text.push_str(text);
        Ok(())
    }
}

/// One index position of a tensor, in display order.
struct Column {
    layout: PrintFragment,
    row: IndexRow,
}

impl Column {
    fn script(self) -> ScriptPair {
        match self.row {
            IndexRow::Top => self.layout.upper(),
            IndexRow::Bottom => self.layout.lower(),
        }
    }
}

/// A rank-one tensor supplied to a port of another call.
struct Vector<'a> {
    label: PrintFragment,
    /// Position of the vector, when `label` is relative to the vector's call. A
    /// vector with its own printer is a child instead.
    scope: Option<usize>,
    representation: RepresentationValue<'a>,
    port: usize,
}

impl Vector<'_> {
    fn place(self, decorate: impl FnOnce(PrintFragment) -> PrintFragment) -> PrintFragment {
        let label = decorate(self.label);
        match self.scope {
            Some(position) => PrintFragment::at(position, label),
            None => label,
        }
    }
}

/// An argument together with its position in the original call.
type Positioned<'a> = (usize, AtomView<'a>);

/// Address a layout through the wrappers around argument `position`.
fn within(position: usize, depth: usize, layout: PrintFragment) -> PrintFragment {
    PrintFragment::at(position, nested(depth, layout))
}

fn nested(depth: usize, layout: PrintFragment) -> PrintFragment {
    (0..depth).fold(layout, |layout, _| PrintFragment::at(0, layout))
}

/// The number of dual markers around a slot.
///
/// Counting stops beyond the depth that Symbolica accepts. It then rejects the
/// template, without building a longer one first.
fn wrapper_depth(mut atom: AtomView<'_>) -> usize {
    let mut depth = 0;
    while depth <= MAX_TEMPLATE_DEPTH
        && let AtomView::Fun(wrapper) = atom
        && wrapper.get_symbol() == AIND_SYMBOLS.dind
        && wrapper.get_nargs() == 1
    {
        atom = wrapper.get(0);
        depth += 1;
    }
    depth
}

/// Keep several parts together as one operand.
fn unit(parts: impl IntoIterator<Item = PrintFragment>) -> PrintFragment {
    PrintFragment::sequence(parts).with_precedence(Precedence::Atom)
}

fn bold(layout: PrintFragment) -> PrintFragment {
    match layout {
        PrintFragment::Text(text) => PrintFragment::styled(text, MathStyle::Bold),
        PrintFragment::Styled(text, style) => PrintFragment::styled(text, style | MathStyle::Bold),
        PrintFragment::WithPrecedence(precedence, body) => {
            PrintFragment::WithPrecedence(precedence, Box::new(bold(*body)))
        }
        PrintFragment::Accent(accent, body) => bold(*body).accent(accent),
        PrintFragment::WithRole(role, body) => bold(*body).in_role(role),
        PrintFragment::WithCustomRole(role, body) => {
            PrintFragment::WithCustomRole(role, Box::new(bold(*body)))
        }
        PrintFragment::Head(body) => bold(*body).as_head(),
        PrintFragment::Sequence(parts) => PrintFragment::sequence(parts.into_iter().map(bold)),
        PrintFragment::Subscript(base, script) => bold(*base).subscript(*script),
        other => other,
    }
}

/// Trusted MathML as a layout that Symbolica groups by the scripts it contains.
pub(super) fn mathml_source(source: String) -> PrintFragment {
    Head::mathml(source).layout
}

/// A validated label, or its name as literal text when it has no template.
fn name(name: &str) -> PrintFragment {
    IndexDisplay::symbol(name)
        .ok()
        .and_then(|name| name.to_print_fragment())
        .unwrap_or_else(|| PrintFragment::text(name))
}

fn script_text(text: &str) -> PrintFragment {
    PrintFragment::styled(text, MathStyle::Upright)
}

struct TensorNotation<'a> {
    options: &'a RenderOptions,
    index_resolver: Option<&'a IndexResolver<'a>>,
    layout: TensorLayout,
    settings: SpensoPrintSettings,
    /// The flat output syntax, or `None` for MathML.
    backend: Option<SpensoPrintBackend>,
    /// Whether a layout must fit on an interactive page to keep the requested order.
    page: bool,
}

impl<'a> TensorNotation<'a> {
    fn new(options: &'a RenderOptions, context: &StructuredPrintContext<'a>) -> Option<Self> {
        // Registered callbacks are still called for output that must round-trip.
        if options.numbers.lossless_floats {
            return None;
        }
        let layout = TensorLayout::from_options(options)?;
        let (settings, backend) = if options.mode.is_mathml() {
            (layout.mathml_settings(options), None)
        } else {
            let resolved = SpensoPrintSettings::resolve(options)?;
            (resolved.presentation, Some(resolved.backend))
        };
        Some(Self {
            options,
            index_resolver: context.index_resolver,
            layout,
            settings,
            backend,
            page: backend.is_none()
                && context.page
                && context
                    .argument_order
                    .is_some_and(|order| !order.iter().copied().eq(0..order.len())),
        })
    }

    fn layout(&self, atom: AtomView<'_>, order: Option<&[usize]>) -> Option<PrintFragment> {
        let symbol = atom.get_symbol()?;
        if tags::tensor_has_custom_print(symbol) {
            return None;
        }
        self.shared_layout(atom, order)
    }

    /// A head name, cut to a prefix that keeps the fixed markup of a fallback small.
    fn short_name(name: &str) -> Cow<'_, str> {
        if name.len() <= MAX_FALLBACK_NAME {
            return Cow::Borrowed(name);
        }
        let mut end = MAX_FALLBACK_NAME;
        while !name.is_char_boundary(end) {
            end -= 1;
        }
        Cow::Owned(format!("{}…", &name[..end]))
    }

    /// Replace a reordered layout that does not fit on a page by a list of the arguments
    /// in that order. Symbolica would show them in stored order without a notice.
    fn paged(
        &self,
        atom: AtomView<'_>,
        order: Option<&[usize]>,
        layout: PrintFragment,
    ) -> Option<PrintFragment> {
        if self.fits_page(atom, &layout) {
            return Some(layout);
        }
        let symbol = atom.get_symbol()?;
        // The last fallbacks shorten a head that is itself too long for a page.
        let plain = || Head::new(name(&Self::short_name(symbol.get_stripped_name())));
        let AtomView::Fun(call) = atom else {
            return Some(plain().layout);
        };
        let total = call.get_nargs();
        let positions = Self::positions(call, order)?;
        let rest = positions.len().saturating_sub(MAX_PAGE_ARGUMENTS);
        let notice = |count: usize| {
            PrintFragment::raw(format!("<mtext>⋯ {count} more in this order</mtext>"))
        };
        // A registered head may itself be too long for a page.
        let lists = [self.head(symbol, None), plain()]
            .into_iter()
            .flat_map(|head| {
                let head = head.callee();
                let whole = self.ordered(&positions, total);
                let part = (rest != 0).then(|| {
                    let shown = self.ordered(&positions[..MAX_PAGE_ARGUMENTS], total);
                    PrintFragment::sequence([shown, self.comma(), notice(rest)])
                });
                iter::once(whole)
                    .chain(part)
                    .map(move |list| Self::listed(Head::new(head.clone()), list))
            })
            .find(|list| self.fits_page(atom, list));
        // No template addresses an argument beyond the first 1024, so show only the size.
        Some(lists.unwrap_or_else(|| {
            let count = positions.len();
            let notice = format!("<mtext>⋯ {count} arguments, reordered</mtext>");
            Self::listed(plain(), PrintFragment::raw(notice))
        }))
    }

    /// Whether Symbolica accepts a layout on the current page. Other output has no limit
    /// on fixed markup, and an invalid layout is reported there.
    fn fits_page(&self, atom: AtomView<'_>, layout: &PrintFragment) -> bool {
        if !self.page {
            return true;
        }
        if let PrintFragment::Raw(source) = layout {
            return source.len() <= MAX_PAGE_MARKUP
                && source.matches('<').count() <= MAX_PAGE_ELEMENTS;
        }
        // Only Symbolica knows the markup of a template. Render it with empty arguments,
        // and beside the space that this atom may need elsewhere in the expression.
        let reserve = PrintFragment::raw(" ".repeat(PAGE_MARKUP_RESERVE));
        let probe = PrintFragment::sequence([reserve, layout.clone()]);
        let mut probe = Some(PrintOutput::Owned(probe));
        // Symbolica would offer a rejected atom to the printer of its head, which may be
        // a callable that already ran. This head has no printer.
        let head = SPENSO_TAG.pure_scalar;
        // The empty arguments must also win against the callables of their symbols.
        let options = self
            .options
            .clone()
            .printer_order(PrinterOrder::ScopedFirst);
        let atom = match atom {
            AtomView::Fun(call) => FunctionBuilder::new(head).add_args(call.iter()).finish(),
            _ => Atom::var(head),
        };
        Render::new(options)
            .with_print(|_, _| {
                let empty = || PrintFragment::text("").into();
                Some(probe.take().unwrap_or_else(empty))
            })
            .mathml_page(&atom, &MathMlPageOptions::new())
            .is_ok_and(|page| page.check_prints().is_ok())
    }

    /// Tensor notation that does not depend on the symbol's own printer.
    fn shared_layout(&self, atom: AtomView<'_>, order: Option<&[usize]>) -> Option<PrintFragment> {
        let symbol = atom.get_symbol()?;
        let AtomView::Fun(function) = atom else {
            return self.variable(symbol);
        };
        if symbol == SPENSO_TAG.bracket {
            return (function.get_nargs() != 0).then(|| BRACKET.clone());
        }
        if symbol == SPENSO_TAG.dot {
            return self.dot(function);
        }
        if symbol == SPENSO_TAG.chain {
            return self.chain(function);
        }
        if symbol == SPENSO_TAG.trace {
            return self.trace(function);
        }
        if let Some(representation) = self.representation(atom) {
            return Some(representation);
        }
        if symbol.has_tag(&SPENSO_TAG.index) {
            return self.index_call(function, |position, _| Some(PrintFragment::arg(position)));
        }
        if symbol.has_tag(&SPENSO_TAG.tensor) {
            return self.tensor(function, order);
        }
        None
    }

    /// Source that Symbolica has no structured notation for, in the current mode.
    fn glyph(&self, plain: &str, latex: &str, typst: &str, mathml: &str) -> PrintFragment {
        let source = HeadSource {
            plain,
            latex,
            typst,
            mathml,
        };
        PrintFragment::raw(source.source(self.backend)).with_precedence(Precedence::Atom)
    }

    /// Integer labels as Unicode subscripts of plain text, as in `q₂₇` or `e₇.₀`.
    fn unicode_subscript<'b>(
        &self,
        labels: impl IntoIterator<Item = AtomView<'b>>,
    ) -> Option<PrintFragment> {
        if self.backend != Some(SpensoPrintBackend::Plain) {
            return None;
        }
        let labels = labels
            .into_iter()
            .map(|label| Some(utils::to_subscript(isize::try_from(label).ok()?)))
            .collect::<Option<Vec<_>>>()?;
        Some(PrintFragment::text(labels.join(".")))
    }

    fn comma(&self) -> PrintFragment {
        self.glyph(",", ",", r"\,", "<mo>,</mo>")
    }

    /// The separator of scalar arguments beside a tensor head.
    fn scalar_separator(&self) -> ArgumentSeparator {
        if self.settings.commas {
            ArgumentSeparator::Comma
        } else {
            ArgumentSeparator::Space
        }
    }

    fn separator(&self, separator: ArgumentSeparator) -> PrintFragment {
        if separator == ArgumentSeparator::Comma {
            self.comma()
        } else {
            self.glyph(" ", r"\,", "thin", "<mspace width=\"0.15em\"/>")
        }
    }

    fn separated(
        &self,
        parts: impl IntoIterator<Item = PrintFragment>,
        separator: &PrintFragment,
    ) -> PrintFragment {
        let mut parts = parts.into_iter();
        let first = parts.next();
        PrintFragment::sequence(
            first
                .into_iter()
                .chain(parts.flat_map(|part| [separator.clone(), part])),
        )
    }

    /// Original arguments in display order, as one pageable range when possible.
    fn list(&self, positions: &[usize], separator: ArgumentSeparator) -> PrintFragment {
        match positions {
            [first, .., last] if positions.windows(2).all(|pair| pair[0] + 1 == pair[1]) => {
                PrintFragment::join(*first..=*last, separator)
            }
            _ => self.listing(positions, &self.separator(separator)),
        }
    }

    /// Original arguments one by one in display order.
    fn listing(&self, positions: &[usize], separator: &PrintFragment) -> PrintFragment {
        self.separated(
            positions
                .iter()
                .map(|&position| PrintFragment::arg(position)),
            separator,
        )
    }

    /// Format an expression into the template instead of referencing it, because
    /// a template may reference each child only once.
    ///
    /// The expression is always complete. The interactive printer may reject the
    /// resulting markup as too large and then shows the native call, but visible
    /// notation is never abbreviated. An expression beyond the limits of a complete
    /// export becomes a layout that Symbolica rejects.
    fn literal(&self, atom: AtomView<'_>) -> PrintFragment {
        if let Some(number) = tags::natural_index(atom) {
            return PrintFragment::text(number.to_string());
        }
        // The label continues the line of its tensor, so it is not laid out as the
        // outermost sum of an output.
        let options = unscoped_options(self.options)
            .into_owned()
            .max_line_length(None)
            .terms_on_new_line(false)
            .color_top_level_sum(false);
        let head = if self.backend.is_none() {
            Render::new(options)
                .in_role(PrintRole::Argument)
                .mathml(&atom, &MathMlLimits::new())
                .ok()
                .and_then(|html| {
                    let (_, body) = html.split_once('>')?;
                    Some(Head::mathml(body.strip_suffix("</math>")?.to_owned()))
                })
        } else {
            Render::new(options.max_terms(None))
                .in_role(PrintRole::Argument)
                .format(&atom)
                .ok()
                .map(Head::source)
        };
        // No call has this many fixed arguments, so this position is rejected.
        head.map_or_else(
            || PrintFragment::arg(MAX_TEMPLATE_NODES),
            |head| head.layout,
        )
    }

    fn variable(&self, symbol: Symbol) -> Option<PrintFragment> {
        if symbol.has_tag(&SPENSO_TAG.index) {
            return self.index_label(symbol);
        }
        symbol
            .has_tag(&SPENSO_TAG.tensor)
            .then(|| self.head(symbol, None).layout)
    }

    /// A validated label in the current mode. One that MathML cannot represent is
    /// shown as text rather than replaced by the internal name of its index.
    fn display(&self, display: &IndexDisplay) -> PrintFragment {
        tags::index_display_fragment(display, self.options)
            .unwrap_or_else(|| PrintFragment::text(display.to_native_string()))
    }

    /// The label registered on an index, or retained in a reversible index.
    fn index_label(&self, symbol: Symbol) -> Option<PrintFragment> {
        if let Some(display) = IndexDisplay::from_symbol(symbol) {
            return Some(self.display(&display));
        }
        let UserData::Atom(label) = symbol.get_data() else {
            return None;
        };
        let AtomView::Fun(label) = label.as_view() else {
            return None;
        };
        if !label.get_symbol().has_tag(&SPENSO_TAG.index) {
            return None;
        }
        // The label is symbol data, so its arguments are not children of the Atom.
        self.index_call(label, |_, argument| match argument {
            AtomView::Num(_) => Some(self.literal(argument)),
            AtomView::Var(variable) => Some(name(variable.get_symbol().get_stripped_name())),
            _ => None,
        })
    }

    fn index_call(
        &self,
        call: FunView<'_>,
        argument: impl Fn(usize, AtomView<'_>) -> Option<PrintFragment>,
    ) -> Option<PrintFragment> {
        let notation =
            Notation::lookup(call.get_symbol()).expect("notation registry must not be poisoned")?;
        let label = notation.index_label.as_ref()?;
        let shown = match (label.to_native_string().as_str(), call.get_nargs()) {
            (_, 0) => return None,
            // The first slot of an endpoint is implicit.
            ("s" | "t", 2) if tags::natural_index(call.get(1)) == Some(1) => 1,
            (_, count) => count,
        };
        let base = self.display(label);
        if let Some(numbers) = self.unicode_subscript(call.iter().take(shown)) {
            return Some(unit([base, numbers]));
        }
        let arguments = call
            .iter()
            // One more than fits, so that Symbolica reports a longer label.
            .take(shown.min(MAX_TEMPLATE_NODES + 1))
            .enumerate()
            .map(|(position, value)| argument(position, value))
            .collect::<Option<Vec<_>>>()?;
        let base = self.script_base(Head::new(base), IndexRow::Bottom);
        Some(base.subscript(self.separated(arguments, &PrintFragment::text("."))))
    }

    /// The head of a tensor with the numeric label that belongs to it, if any.
    /// Built-in tensors and named vectors are highlighted in the terminal.
    fn head(&self, symbol: Symbol, number: Option<PrintFragment>) -> Head {
        let notation = Notation::lookup(symbol).expect("notation registry must not be poisoned");
        let named = notation.as_ref().is_some_and(|notation| {
            symbol.has_tag(&SPENSO_TAG.rank1)
                && (notation.head.is_some() || notation.text.plain.is_some())
        });
        let mut head = self.plain_head(symbol, notation);
        if let Some(number) = number {
            head = Head {
                layout: unit([head.callee(), number]),
                scripted: true,
                raised: false,
            };
        }
        let builtin = matches!(symbol.get_name(), "spenso::t" | "spenso::f")
            || Self::builtin_head(symbol).is_some();
        if builtin || named {
            let precedence = if head.raised {
                Precedence::Power
            } else {
                Precedence::Atom
            };
            let layout = match head.layout {
                layout @ PrintFragment::WithPrecedence(..) => layout,
                layout => layout.with_precedence(precedence),
            };
            head.layout = layout.as_head();
        }
        head
    }

    fn builtin_head(symbol: Symbol) -> Option<&'static HeadSource<'static>> {
        BUILTIN_HEADS
            .iter()
            .find(|(name, _)| *name == symbol.get_name())
            .map(|(_, source)| source)
    }

    fn plain_head(&self, symbol: Symbol, notation: Option<Arc<Notation>>) -> Head {
        if let Some(notation) = notation {
            let override_text = match self.backend {
                Some(SpensoPrintBackend::Plain) => &notation.text.plain,
                Some(SpensoPrintBackend::Latex) => &notation.text.latex,
                Some(SpensoPrintBackend::Typst) => &notation.text.typst,
                None => &None,
            };
            if let (None, Some(head)) = (self.backend, &notation.mathml) {
                return Head::mathml(head.to_mathml());
            }
            if override_text.is_none()
                && let Some(head) = &notation.head
            {
                if let Some(head) = head.to_print_fragment() {
                    return Head::new(head);
                }
                if self.backend.is_none()
                    && let Some(source) = head.to_mathml()
                {
                    return Head::mathml(source);
                }
            }
            if let Some(backend) = self.backend
                && let Some(source) = tags::tensor_head_print(symbol, backend)
            {
                return Head::source(source);
            }
            // A head named only in LaTeX or Typst keeps its shape in MathML.
            if self.backend.is_none()
                && let Some(source) = derived_head::mathml(&notation.text)
            {
                return Head::mathml(source);
            }
        }
        if let Some(source) = Self::builtin_head(symbol) {
            let source = source.source(self.backend).to_owned();
            return if self.backend.is_none() {
                Head::mathml(source)
            } else {
                Head::source(source)
            };
        }
        Head::new(if symbol == ETS.flat {
            self.glyph("♭", r"\flat ", r#"upright("♭")"#, "<mi>♭</mi>")
        } else if symbol == ETS.proj {
            name("Pi")
        } else {
            name(symbol.get_stripped_name())
        })
    }

    /// Protect a head that already has scripts, without showing a fence where the
    /// output format can nest scripts invisibly. `first` is the row of the script
    /// that follows: in LaTeX a prime continues in a superscript, as in `f'^{2}`, but
    /// a subscript ends it, and a later exponent would be a second superscript.
    ///
    /// MathML nests scripts invisibly only on the other row: browsers set a lower
    /// index of `bis₄` at the level of its `4`, reading `bis₄ₐ`, so a script that
    /// continues the head's own row shows a natural-size fence, `(bis₄)ₐ`, as plain
    /// text does. Typst and LaTeX instead step such a script past the head's own.
    fn script_base(&self, head: Head, first: IndexRow) -> PrintFragment {
        let primed = first == IndexRow::Bottom
            && self.backend == Some(SpensoPrintBackend::Latex)
            && head.primed();
        if !head.scripted && !primed {
            return head.layout;
        }
        match self.backend {
            Some(SpensoPrintBackend::Plain) => head.layout,
            Some(SpensoPrintBackend::Latex) => unit([
                PrintFragment::raw("{"),
                head.layout,
                PrintFragment::raw("}"),
            ]),
            Some(SpensoPrintBackend::Typst) => unit([
                PrintFragment::raw("class(\"normal\","),
                head.layout,
                PrintFragment::raw(")"),
            ]),
            None => {
                if head.ends_in(first) {
                    unit([
                        PrintFragment::raw(r#"<mo stretchy="false">(</mo>"#),
                        head.layout,
                        PrintFragment::raw(r#"<mo stretchy="false">)</mo>"#),
                    ])
                } else {
                    head.layout.with_precedence(Precedence::Atom)
                }
            }
        }
    }

    fn attach(&self, head: Head, columns: Vec<Column>) -> PrintFragment {
        let Some(first) = columns.first().map(|column| column.row) else {
            return head.layout;
        };
        // Lower indices on a raised head do not protect it from an exponent.
        let raised = head.raised && columns.iter().all(|column| column.row == IndexRow::Bottom);
        let scripts = PrintFragment::MultiScripts {
            base: Box::new(self.script_base(head, first)),
            left: Box::default(),
            right: columns.into_iter().map(Column::script).collect(),
        };
        if raised {
            scripts.with_precedence(Precedence::Power)
        } else {
            scripts
        }
    }

    fn call(&self, head: Head, columns: Vec<Column>) -> PrintFragment {
        if columns.is_empty() {
            return head.layout;
        }
        // Keep columns in logical port order; arrows carry the variance.
        let arguments = columns.into_iter().map(|column| {
            let arrow = match column.row {
                IndexRow::Top => self.glyph("↑", r"\uparrow ", "arrow.t", "<mo>↑</mo>"),
                IndexRow::Bottom => self.glyph("↓", r"\downarrow ", "arrow.b", "<mo>↓</mo>"),
            };
            unit([column.layout, arrow])
        });
        let arguments = self.separated(arguments, &self.separator(self.scalar_separator()));
        unit([head.callee(), PrintFragment::fenced("(", arguments, ")")])
    }

    fn representation_label(&self, symbol: Symbol) -> Option<PrintFragment> {
        Some(self.display(&RepresentationMetadata::from_symbol(symbol)?.label))
    }

    /// The label of a representation on its own. Like any identifier in MathML, it
    /// keeps Symbolica's namespace badge when the printer shows namespaces.
    fn namespaced_label(&self, symbol: Symbol) -> Option<PrintFragment> {
        let hidden = self.options.namespaces.hide_all_namespaces
            || self.options.namespaces.hide_namespace.as_deref() == Some(symbol.get_namespace());
        if self.backend.is_some() || hidden {
            return self.representation_label(symbol);
        }
        Some(self.literal(Atom::var(symbol).as_view()))
    }

    /// Add the representation and the given dimension when they are displayed.
    fn qualified(
        &self,
        layout: PrintFragment,
        representation: Symbol,
        dimension: impl FnOnce() -> PrintFragment,
    ) -> Option<PrintFragment> {
        if !self.settings.with_dim {
            return Some(layout);
        }
        let label = Head::new(self.representation_label(representation)?);
        let label = self
            .script_base(label, IndexRow::Bottom)
            .subscript(dimension());
        Some(
            self.script_base(Head::new(layout), IndexRow::Top)
                .superscript(label),
        )
    }

    /// The label of an index, relative to its slot.
    fn index(&self, representation: Symbol, index: AtomView<'_>) -> PrintFragment {
        self.index_resolver
            .and_then(|resolve| resolve(representation, index))
            .or_else(|| {
                let label = RepresentationMetadata::from_symbol(representation)?
                    .index_palette
                    .resolve(tags::natural_index(index)?)?;
                Some(self.display(&label))
            })
            .or_else(|| match index {
                AtomView::Var(variable) if variable.get_symbol().has_tag(&SPENSO_TAG.index) => {
                    Some(self.display(&IndexDisplay::from_symbol(variable.get_symbol())?))
                }
                _ => None,
            })
            .map_or_else(
                || self.index_argument(1, index),
                |label| match label {
                    // A label may be a number, which is not a power either.
                    label @ PrintFragment::Text(_) => {
                        PrintFragment::at(1, tags::index_label(label, self.options))
                    }
                    label => PrintFragment::at(1, label),
                },
            )
    }

    /// An argument in the place of an index. Only numbers need to opt out of raised
    /// digits, so other indices do not count twice towards the size of a template.
    fn index_argument(&self, position: usize, index: AtomView<'_>) -> PrintFragment {
        if matches!(index, AtomView::Num(_)) {
            tags::index_argument(position, self.options)
        } else {
            PrintFragment::arg(position)
        }
    }

    /// The column of a matrix or color index without a representation, such as the
    /// plain names in `t^(a,i)_(j)`.
    fn builtin_column(
        &self,
        symbol: Symbol,
        count: usize,
        (position, argument): Positioned<'_>,
    ) -> Option<Column> {
        let row = match (symbol.get_name(), count, position) {
            ("spenso::t", 3, 2) | ("spenso::larin_pseudoscalar", 3, 1 | 2) => IndexRow::Bottom,
            ("spenso::gamma" | "spenso::larin_axial_current" | "spenso::t" | "spenso::f", 3, _)
            | ("spenso::gamma0" | "spenso::gamma5" | "spenso::projp" | "spenso::projm", 2, _) => {
                IndexRow::Top
            }
            _ => return None,
        };
        // The row already shows that the index is lowered.
        let layout = match argument {
            AtomView::Fun(lowered)
                if row == IndexRow::Bottom
                    && lowered.get_symbol() == AIND_SYMBOLS.dind
                    && lowered.get_nargs() == 1 =>
            {
                PrintFragment::at(position, self.index_argument(0, lowered.get(0)))
            }
            argument => self.index_argument(position, argument),
        };
        Some(Column { layout, row })
    }

    fn slot_column(&self, (position, argument): Positioned<'_>) -> Option<Column> {
        let slot = tags::tensor_slot(argument)?;
        let index = self.index(slot.representation, slot.index);
        let layout = self.qualified(index, slot.representation, || PrintFragment::arg(0))?;
        Some(Column {
            layout: within(position, wrapper_depth(argument), layout),
            row: slot.row,
        })
    }

    /// Placeholders for the unresolved ports among `arguments`. Axes are numbered
    /// without scalar parameters, and only when several are unresolved.
    fn open_columns(&self, arguments: &[Positioned<'_>]) -> Option<Vec<Option<Column>>> {
        let open = arguments
            .iter()
            .filter(|(_, argument)| tags::is_open_port(*argument))
            .count();
        let numbered = open > 1;
        // Many ports keep their placeholders, but not the description of each.
        let described = self.backend.is_none() && open <= MAX_DESCRIBED_PORTS;
        let mut budget = described.then_some(MAX_OPEN_PORT_MARKUP);
        let mut axis = 0;
        arguments
            .iter()
            .map(|&(position, argument)| {
                let (symbol, dimension, row) = if let Some(slot) = tags::tensor_slot(argument) {
                    (slot.representation, slot.dimension, slot.row)
                } else if let Some(rep) = tags::representation_value(argument) {
                    (rep.symbol, rep.dimension, rep.row)
                } else {
                    return Some(None);
                };
                let current = axis;
                axis += 1;
                if !tags::is_open_port(argument) {
                    return Some(None);
                }
                let described = match &mut budget {
                    Some(budget) => {
                        Self::described_square(current, numbered, symbol, dimension, row, budget)?
                    }
                    None => None,
                };
                let square = described.unwrap_or_else(|| {
                    let square = self.glyph("□", r"\square ", "square.stroked", "<mo>□</mo>");
                    if numbered {
                        square.subscript(PrintFragment::text(current.to_string()))
                    } else {
                        square
                    }
                });
                let layout = self.qualified(square, symbol, || PrintFragment::arg(0))?;
                Some(Some(Column {
                    layout: within(position, wrapper_depth(argument), layout),
                    row,
                }))
            })
            .collect()
    }

    /// An open axis with a description that assistive tools and tooltips can show.
    /// The inner `None` is an axis whose description exceeds the remaining budget.
    fn described_square(
        axis: usize,
        numbered: bool,
        representation: Symbol,
        dimension: AtomView<'_>,
        row: IndexRow,
        budget: &mut usize,
    ) -> Option<Option<PrintFragment>> {
        let metadata = RepresentationMetadata::from_symbol(representation)?;
        let dual = metadata.class == RepresentationClass::Dualizable && row != metadata.index_row;
        let mut shown = Capped::new(MAX_DESCRIBED_DIMENSION);
        // A description is markup, whatever the terminal of the process can show.
        let plain = RenderOptions::new().color_mode(ColorMode::Never);
        if dimension.get_byte_size() > MAX_DESCRIBED_DIMENSION
            || write!(shown, "{}", dimension.render().with(&plain)).is_err()
        {
            shown.text = "…".to_owned();
        }
        let mut title = Capped::new(*budget);
        if write!(
            title,
            "Unresolved axis {axis} · {}({}){}",
            representation.get_name(),
            shown.text,
            if dual { " · dual" } else { "" },
        )
        .is_err()
        {
            return Some(None);
        }
        let square = if numbered {
            format!("<msub><mo>□</mo><mn>{axis}</mn></msub>")
        } else {
            "<mo>□</mo>".to_owned()
        };
        let square = format!(
            "<mrow title=\"{}\" data-spenso-open-axis=\"{axis}\">{square}</mrow>",
            MathMl::escape(&title.text),
        );
        Some(budget.checked_sub(square.len()).map(|left| {
            *budget = left;
            // Only the known square and its axis number are visible.
            PrintFragment::raw(square).with_precedence(Precedence::Atom)
        }))
    }

    /// Filled shapes retain the representation and polarity of a supplied vector.
    fn port_column(&self, vector: &Vector<'_>) -> Option<Column> {
        let rep = vector.representation;
        let port = match self.backend {
            // A LaTeX command needs a separator before the next letter.
            Some(SpensoPrintBackend::Latex) => {
                format!("{} ", tags::supplied_port(rep, SpensoPrintBackend::Latex))
            }
            Some(backend) => tags::supplied_port(rep, backend).to_owned(),
            // MathML operators do not need the plain-text variation selector.
            None => {
                let port = tags::supplied_port(rep, SpensoPrintBackend::Plain);
                format!("<mo>{}</mo>", port.trim_end_matches('\u{fe0e}'))
            }
        };
        let port = PrintFragment::raw(port).with_precedence(Precedence::Atom);
        Some(Column {
            // The bra or ket already references this argument.
            layout: self.qualified(port, rep.symbol, || self.literal(rep.dimension))?,
            row: rep.row,
        })
    }

    fn vector<'b>(&self, (position, argument): Positioned<'b>) -> Option<Vector<'b>> {
        let operand = tags::rank_one_operand(argument)?;
        let (representation, port) = (operand.representation, operand.port);
        // A hook alone may decline, so only a declared owner keeps its whole display.
        let (label, scope) = if tags::tensor_has_custom_print(operand.symbol) {
            (PrintFragment::arg(position), None)
        } else {
            (self.vector_label(&operand), Some(position))
        };
        Some(Vector {
            label,
            scope,
            representation,
            port,
        })
    }

    /// The head and labels of a vector, relative to its own call.
    fn vector_label(&self, operand: &RankOneOperand<'_>) -> PrintFragment {
        // One numeric label is part of the name of a momentum.
        let number = (operand.call.get_nargs() == 2)
            .then(|| self.unicode_subscript(operand.labels()))
            .flatten();
        let numbered = number.is_some();
        let mut head = self.head(operand.symbol, number);
        if self.layout != TensorLayout::Ports {
            head.layout = bold(head.layout);
        }
        if numbered || !operand.has_labels() {
            head.layout
        } else if self.settings.symbol_scripts && operand.call.get_nargs() - 1 <= MAX_LABEL_COLUMNS
        {
            let columns = operand
                .label_ranges()
                .into_iter()
                .flatten()
                .map(|label| Column {
                    layout: PrintFragment::arg(label),
                    row: IndexRow::Bottom,
                })
                .collect();
            self.attach(head, columns)
        } else {
            let labels = self.around(operand.label_ranges(), self.scalar_separator());
            self.applied(head, labels).layout
        }
    }

    /// Two slices of the original arguments, in order. Symbolica accepts one range
    /// per call, so the shorter slice is listed, with at most one argument more than
    /// fits in a template. Symbolica then reports the size.
    fn around(&self, slices: [Range<usize>; 2], separator: ArgumentSeparator) -> PrintFragment {
        let [before, after] = slices;
        let range = |slice: Range<usize>| match slice.len() {
            0 => None,
            1 => Some(PrintFragment::arg(slice.start)),
            _ => Some(PrintFragment::join(slice, separator)),
        };
        let listed = |slice: Range<usize>| {
            (!slice.is_empty()).then(|| {
                let positions = slice.take(MAX_TEMPLATE_NODES + 1).collect::<Vec<_>>();
                self.listing(&positions, &self.separator(separator))
            })
        };
        let parts = if before.len() > after.len() {
            [range(before), listed(after)]
        } else {
            [listed(before), range(after)]
        };
        self.separated(parts.into_iter().flatten(), &self.separator(separator))
    }

    /// Scalar arguments in parentheses after the head.
    fn applied(&self, head: Head, arguments: PrintFragment) -> Head {
        Head::new(unit([
            head.callee(),
            PrintFragment::fenced("(", arguments, ")"),
        ]))
    }

    fn dot(&self, call: FunView<'_>) -> Option<PrintFragment> {
        if call.get_nargs() != 2 {
            return None;
        }
        let [left, right] = [0, 1].map(|position| self.vector((position, call.get(position))));
        let (left, right) = (left?, right?);
        // A vector with its own printer shows its port itself, so the shorthand
        // for a contracted port would misstate it.
        if left.scope.is_none()
            || right.scope.is_none()
            || left.representation.symbol != right.representation.symbol
            || left.representation.dimension != right.representation.dimension
            || left.representation.class == RepresentationClass::Dualizable
        {
            return None;
        }
        let dot = InfixOperator::new("·", Precedence::Product, Associativity::NonAssociative);
        let operand =
            |vector: Vector<'_>| vector.place(|label| label.in_role(PrintRole::Custom(roles::DOT)));
        Some(PrintFragment::infix_between(
            operand(left),
            dot,
            operand(right),
        ))
    }

    fn chain(&self, call: FunView<'_>) -> Option<PrintFragment> {
        if call.get_nargs() < 2 {
            return None;
        }
        let endpoints = [(0, call.get(0)), (1, call.get(1))];
        let mut columns = Vec::new();
        let mut labels = [None, None];
        let open = self.open_columns(&endpoints)?;
        for ((endpoint, open), label) in endpoints.into_iter().zip(open).zip(&mut labels) {
            let (position, argument) = endpoint;
            if tags::is_chain_marker(argument, SPENSO_TAG.chain_in)
                || tags::is_chain_marker(argument, SPENSO_TAG.chain_out)
            {
                continue;
            }
            if let Some(vector) = self.vector(endpoint) {
                columns.push(self.port_column(&vector)?);
                *label = Some(vector.place(|label| label));
            } else if let Some(column) = open {
                columns.push(column);
            } else if let Some(column) = self.slot_column(endpoint) {
                columns.push(column);
            } else {
                *label = Some(PrintFragment::arg(position));
            }
        }
        let mut body = PrintFragment::factors(2..).in_role(PrintRole::Custom(roles::CHAIN));
        // Vectors at both ends enclose the factors and consume both ports.
        if !(labels.iter().all(Option::is_some) && columns.len() == 2) {
            if self.settings.parens {
                body = PrintFragment::fenced("[", body, "]");
            }
            body = self.attach(Head::new(body), columns);
        }
        let [bra, ket] = labels.map(|label| label.into_iter().collect());
        Some(self.braket(body, bra, ket))
    }

    /// Enclose a body between supplied vectors.
    fn braket(
        &self,
        body: PrintFragment,
        bras: Vec<PrintFragment>,
        kets: Vec<PrintFragment>,
    ) -> PrintFragment {
        if bras.is_empty() && kets.is_empty() {
            return body;
        }
        // A bracket on one side leaves the other side open to an exponent.
        let precedence = if bras.is_empty() || kets.is_empty() {
            Precedence::Power
        } else {
            Precedence::Atom
        };
        let operands = |vectors: Vec<PrintFragment>| {
            let role = PrintRole::Custom(roles::BRAKET);
            self.separated(
                vectors.into_iter().map(|vector| vector.in_role(role)),
                &self.comma(),
            )
        };
        let mark = |plain, latex, typst, mathml| {
            let mark = self.glyph(plain, latex, typst, mathml);
            // Symbolica writes no space beside source, where Typst would read a vector
            // and the next `upright` as one name. It separates nested sequences.
            if self.backend == Some(SpensoPrintBackend::Typst) {
                PrintFragment::sequence([mark])
            } else {
                mark
            }
        };
        let bar = || mark("|", "|", "upright(\"|\")", "<mo>|</mo>");
        let mut parts = Vec::new();
        if !bras.is_empty() {
            parts.push(mark("⟨", r"\langle ", "upright(\"⟨\")", "<mo>⟨</mo>"));
            parts.push(operands(bras));
            parts.push(bar());
        }
        parts.push(body);
        if !kets.is_empty() {
            parts.push(bar());
            parts.push(operands(kets));
            parts.push(mark("⟩", r"\rangle ", "upright(\"⟩\")", "<mo>⟩</mo>"));
        }
        PrintFragment::sequence(parts).with_precedence(precedence)
    }

    fn trace(&self, call: FunView<'_>) -> Option<PrintFragment> {
        let role = PrintRole::Custom(roles::TRACE);
        let factors = match call.get_nargs() {
            1 => None,
            2 => {
                let AtomView::Fun(payload) = call.get(1) else {
                    return None;
                };
                let symbol = payload.get_symbol();
                if symbol == *CYCLIC {
                    (payload.get_nargs() != 0).then(|| PrintFragment::factors(0..).in_role(role))
                } else if symbol == *ORDERED {
                    (payload.get_nargs() != 0).then(|| {
                        unit([
                            self.glyph("| ", r"\mid ", "bar.v ", "<mo>|</mo>"),
                            PrintFragment::factors(0..).in_role(role),
                        ])
                    })
                } else if symbol == *SYM {
                    Some(unit([
                        script_text("sym"),
                        PrintFragment::fenced("(", PrintFragment::args(0..).in_role(role), ")"),
                    ]))
                } else {
                    return None;
                }
            }
            _ => return None,
        };
        let mut head = script_text("Tr");
        if self.settings.with_dim {
            let representation = self.representation(call.get(0)).map_or_else(
                || PrintFragment::arg(0),
                |layout| PrintFragment::at(0, layout),
            );
            head = head.subscript(representation);
        }
        let Some(factors) = factors else {
            return Some(head);
        };
        Some(unit([
            head,
            PrintFragment::fenced("(", PrintFragment::at(1, factors), ")"),
        ]))
    }

    /// A slot or compact representation on its own, relative to itself.
    fn representation(&self, atom: AtomView<'_>) -> Option<PrintFragment> {
        let (symbol, row, index) = if let Some(slot) = tags::tensor_slot(atom) {
            (slot.representation, slot.row, Some(slot.index))
        } else {
            let rep = tags::representation_value(atom)?;
            (rep.symbol, rep.row, None)
        };
        let metadata = RepresentationMetadata::from_symbol(symbol)?;
        let dual = row != metadata.index_row;
        let label = self.script_base(Head::new(self.namespaced_label(symbol)?), IndexRow::Bottom);
        let dimension = PrintFragment::arg(0);
        let label = if dual {
            label.scripts(dimension, "*")
        } else {
            label.subscript(dimension)
        };
        let column = index.map(|index| Column {
            layout: self.index(symbol, index),
            row,
        });
        let layout = self.attach(Head::new(label), column.into_iter().collect());
        Some(nested(wrapper_depth(atom), layout))
    }

    /// The stored positions in display order, as [`Self::arguments`].
    fn positions(call: FunView<'_>, order: Option<&[usize]>) -> Option<Vec<usize>> {
        let arguments = Self::arguments(call, order)?;
        Some(arguments.iter().map(|(position, _)| *position).collect())
    }

    /// Arguments in display order, out of `total`. Only the whole call in stored order
    /// becomes the native pageable list, which always shows every argument.
    fn ordered(&self, positions: &[usize], total: usize) -> PrintFragment {
        if positions.len() == total && positions.iter().copied().eq(0..total) {
            return PrintFragment::arguments();
        }
        // Every node counts here, so the separators carry no precedence.
        let separator = match self.backend {
            Some(SpensoPrintBackend::Typst) => r"\,",
            Some(_) => ",",
            None => "<mo>,</mo>",
        };
        self.listing(positions, &PrintFragment::raw(separator))
    }

    /// The arguments in display order. `None` for an order that is no permutation.
    fn arguments<'b>(call: FunView<'b>, order: Option<&[usize]>) -> Option<Vec<Positioned<'b>>> {
        let arguments = call.iter().enumerate().collect::<Vec<_>>();
        let Some(order) = order else {
            return Some(arguments);
        };
        if order.len() != arguments.len() {
            return None;
        }
        let mut shown = vec![false; arguments.len()];
        order
            .iter()
            .map(|&position| {
                let repeated = mem::replace(shown.get_mut(position)?, true);
                (!repeated).then(|| arguments[position])
            })
            .collect()
    }

    fn tensor(&self, call: FunView<'_>, order: Option<&[usize]>) -> Option<PrintFragment> {
        let symbol = call.get_symbol();
        if symbol == ETS.metric && call.get_nargs() != 2 {
            return None;
        }
        if call.get_nargs() > MAX_TEMPLATE_NODES {
            return self.oversized(call, order);
        }
        let arguments = Self::arguments(call, order)?;
        // A malformed marker pair must not become a visible index or label.
        let values = arguments
            .iter()
            .map(|(_, argument)| *argument)
            .collect::<Vec<_>>();
        if tags::chain_markers(&values).is_none()
            && values.iter().any(|argument| {
                tags::is_chain_marker(*argument, SPENSO_TAG.chain_in)
                    || tags::is_chain_marker(*argument, SPENSO_TAG.chain_out)
            })
        {
            return None;
        }
        let number = if symbol.get_name() == "spenso::larin_pseudoscalar" && arguments.len() == 3 {
            None
        } else {
            self.leading_number(symbol, &arguments)
        };
        let numbered = number.is_some();
        let mut head = self.head(symbol, number);
        if symbol == ETS.metric {
            let [first, second] = values[..] else {
                unreachable!("a metric has two arguments");
            };
            if !tags::metric_ports_match(first, second) {
                return None;
            }
            if Self::mixed_variance(first, second) {
                head = Head::new(name("delta"));
            }
        }
        if let Some(((position, AtomView::Fun(component)), labels)) = arguments.split_last()
            && component.get_symbol() == AIND_SYMBOLS.cind
        {
            return self.component(symbol, head, labels, *position, *component);
        }
        let layout = self.tensor_body(head, symbol, &arguments, numbered, order.is_some())?;
        if layout.validate() != Err(*OVERSIZED) {
            return Some(layout);
        }
        // A plain list would show chain markers as arguments and lose the aliases
        // of the resolver, so Symbolica reports those tensors as too large.
        if self.index_resolver.is_some() || tags::chain_markers(&values).is_some() {
            return Some(layout);
        }
        let positions = arguments
            .iter()
            .map(|(position, _)| *position)
            .collect::<Vec<_>>();
        let compact = Self::listed(
            self.head(symbol, None),
            self.ordered(&positions, call.get_nargs()),
        );
        Some(if compact.validate().is_ok() {
            compact
        } else {
            layout
        })
    }

    /// A tensor with more arguments than a template can address individually. Only
    /// the stored order is representable, as one pageable range.
    fn oversized(&self, call: FunView<'_>, order: Option<&[usize]>) -> Option<PrintFragment> {
        if order.is_some_and(|order| order.len() != call.get_nargs()) {
            return None;
        }
        let stored = order.is_none_or(|order| {
            order
                .iter()
                .enumerate()
                .all(|(display, position)| display == *position)
        });
        let marked = call.iter().any(|argument| {
            tags::is_chain_marker(argument, SPENSO_TAG.chain_in)
                || tags::is_chain_marker(argument, SPENSO_TAG.chain_out)
        });
        Some(if stored && !marked && self.index_resolver.is_none() {
            Self::listed(
                self.head(call.get_symbol(), None),
                PrintFragment::arguments(),
            )
        } else {
            // Symbolica reports that this position is out of range.
            PrintFragment::arg(call.get_nargs() - 1)
        })
    }

    fn listed(head: Head, arguments: PrintFragment) -> PrintFragment {
        unit([head.callee(), PrintFragment::fenced("(", arguments, ")")])
    }

    /// Whether a metric has one port of each orientation, acting as an identity.
    fn mixed_variance(first: AtomView<'_>, second: AtomView<'_>) -> bool {
        let row = |argument| {
            tags::tensor_slot(argument)
                .map(|slot| slot.row)
                .or_else(|| tags::representation_value(argument).map(|rep| rep.row))
        };
        row(first) != row(second)
    }

    /// Concrete coordinates belong to the tensor head, not to its parameters.
    fn component(
        &self,
        symbol: Symbol,
        mut head: Head,
        labels: &[Positioned<'_>],
        position: usize,
        component: FunView<'_>,
    ) -> Option<PrintFragment> {
        if component
            .iter()
            .any(|coordinate| tags::natural_index(coordinate).is_none())
        {
            return None;
        }
        let labels = labels
            .iter()
            .map(|(position, _)| *position)
            .collect::<Vec<_>>();
        let mut lower = None;
        if !labels.is_empty() {
            if symbol.has_tag(COMPONENT_LABELS_SUBSCRIPT_TAG) {
                lower = Some(self.list(&labels, ArgumentSeparator::Comma));
            } else {
                head = self.applied(head, self.list(&labels, ArgumentSeparator::Comma));
            }
        }
        let coordinates = (component.get_nargs() != 0)
            .then(|| PrintFragment::at(position, PrintFragment::args(0..)));
        let subscripted = |head: Head, lower: Option<PrintFragment>| match lower {
            Some(lower) => self.script_base(head, IndexRow::Bottom).subscript(lower),
            None => head.layout,
        };
        Some(match (coordinates, lower) {
            (None, lower) => subscripted(head, lower),
            (Some(coordinates), lower) if self.settings.array_components => unit([
                Head::new(subscripted(head, lower)).callee(),
                PrintFragment::fenced("[", coordinates, "]"),
            ]),
            (Some(coordinates), Some(lower)) => self
                .script_base(head, IndexRow::Bottom)
                .scripts(lower, coordinates),
            (Some(coordinates), None) => self
                .script_base(head, IndexRow::Top)
                .superscript(coordinates),
        })
    }

    /// The only scalar argument of a tensor, when it is a number before every port
    /// and can be part of the name, as in `q₂₇^(mu)`.
    fn leading_number(
        &self,
        symbol: Symbol,
        arguments: &[Positioned<'_>],
    ) -> Option<PrintFragment> {
        if !self.settings.symbol_scripts && !symbol.has_tag(&SPENSO_TAG.rank1) {
            return None;
        }
        let [first, ports @ ..] = arguments else {
            return None;
        };
        let has_port = |(_, argument): &Positioned<'_>| {
            tags::tensor_slot(*argument).is_some()
                || tags::representation_value(*argument).is_some()
                || tags::rank_one_operand(*argument).is_some()
        };
        if !ports.iter().all(has_port)
            || self
                .builtin_column(symbol, arguments.len(), *first)
                .is_some()
        {
            return None;
        }
        self.unicode_subscript([first.1])
    }

    /// The stored position of the vector index of a gamma matrix. It comes last, but
    /// permuting the axes of a matrix can store it before a spinor index. It is then
    /// the argument whose representation differs from the other two.
    fn lorentz_port(arguments: &[Positioned<'_>]) -> usize {
        let space = |position: usize| {
            let (_, argument) = arguments.iter().find(|(stored, _)| *stored == position)?;
            if tags::is_chain_marker(*argument, SPENSO_TAG.chain_in)
                || tags::is_chain_marker(*argument, SPENSO_TAG.chain_out)
            {
                return Some(SPENSO_TAG.chain);
            }
            tags::tensor_slot(*argument)
                .map(|slot| slot.representation)
                .or_else(|| tags::representation_value(*argument).map(|rep| rep.symbol))
                .or_else(|| {
                    tags::rank_one_operand(*argument).map(|operand| operand.representation.symbol)
                })
        };
        let spaces = [0, 1, 2].map(space);
        [2, 0, 1]
            .into_iter()
            .find(|&position| {
                let first = spaces[(position + 1) % 3];
                first == spaces[(position + 2) % 3] && first != spaces[position]
            })
            .unwrap_or(2)
    }

    /// Lay out the ports and scalar arguments of a call. `numbered` tells that the
    /// head already shows the first argument, and `ordered` that the caller chose the
    /// order of the arguments.
    fn tensor_body(
        &self,
        mut head: Head,
        symbol: Symbol,
        arguments: &[Positioned<'_>],
        numbered: bool,
        ordered: bool,
    ) -> Option<PrintFragment> {
        let count = arguments.len();
        let mut arguments = arguments[usize::from(numbered)..].to_vec();
        // `larin_pseudoscalar(dim, s1, s2)` carries its continuation dimension
        // in stored slot 0 rather than as a tensor index.
        if symbol.get_name() == "spenso::larin_pseudoscalar"
            && count == 3
            && let Some(dim_index) = arguments.iter().position(|(stored, _)| *stored == 0)
        {
            let (dim_position, _) = arguments.remove(dim_index);
            if self.settings.with_dim {
                head = self.applied(head, PrintFragment::arg(dim_position));
            }
        }
        let lorentz = (symbol.get_name() == "spenso::gamma" && count == 3)
            .then(|| {
                let lorentz = Self::lorentz_port(&arguments);
                arguments
                    .iter()
                    .position(|(position, _)| *position == lorentz)
            })
            .flatten();
        let momentum = lorentz.and_then(|lorentz| self.vector(arguments[lorentz]));
        let slashed = momentum.is_some();
        if let (Some(lorentz), Some(momentum)) = (lorentz, momentum) {
            // The slash consumes the Lorentz port, leaving only the spinor ports.
            let slash = match self.backend {
                // KaTeX and MathJax, which show LaTeX in notebooks, know `\cancel` but not
                // the `slashed` package. The slash that Symbolica draws in Typst has a
                // fixed angle, so it rises far above and below a wide label.
                Some(SpensoPrintBackend::Latex | SpensoPrintBackend::Typst) => {
                    PrintFragment::cancel
                }
                Some(SpensoPrintBackend::Plain) | None => PrintFragment::slashed,
            };
            head = Head::new(
                momentum.place(|label| slash(label.in_role(PrintRole::Custom(roles::SLASH)))),
            );
            arguments.remove(lorentz);
        }
        // Open axes are numbered in logical order, also where the matrix shows its
        // Lorentz index before the spinor ports.
        let mut ports = iter::zip(0.., &arguments)
            .zip(self.open_columns(&arguments)?)
            .collect::<Vec<_>>();
        if let Some(lorentz) = lorentz
            && !slashed
            && !ordered
        {
            ports[..=lorentz].rotate_right(1);
        }
        let values = arguments
            .iter()
            .map(|(_, argument)| *argument)
            .collect::<Vec<_>>();
        let markers = tags::chain_markers(&values);
        let mut columns = Vec::new();
        let mut scalars = Vec::new();
        let mut bras = Vec::new();
        let mut kets = Vec::new();
        for ((display, argument), open) in ports {
            if markers.is_some_and(|markers| display == markers.input || display == markers.output)
            {
                continue;
            }
            if let Some(column) = open {
                columns.push(column);
            } else if let Some(column) = self.slot_column(*argument) {
                columns.push(column);
            } else if let Some(vector) = self.vector(*argument) {
                if self.layout == TensorLayout::Ports {
                    columns.push(self.port_column(&vector)?);
                    let supplied = match vector.representation.polarity {
                        CompactPolarity::Bra => &mut bras,
                        CompactPolarity::Ket => &mut kets,
                    };
                    supplied.push(vector.place(|label| label));
                } else {
                    columns.push(self.contracted_column(vector, argument.1)?);
                }
            } else if let Some(column) = self.builtin_column(symbol, count, *argument) {
                columns.push(column);
            } else if self.settings.symbol_scripts {
                columns.push(Column {
                    layout: PrintFragment::arg(argument.0),
                    row: IndexRow::Bottom,
                });
            } else {
                scalars.push(argument.0);
            }
        }
        if !scalars.is_empty() {
            head = self.applied(head, self.list(&scalars, self.scalar_separator()));
        }
        let mut body = if self.layout == TensorLayout::Call {
            self.call(head, columns)
        } else {
            self.attach(head, columns)
        };
        if markers.is_some_and(|markers| markers.orientation == ChainOrientation::Transposed) {
            body = self
                .script_base(Head::new(body), IndexRow::Top)
                .superscript(script_text("T"));
        }
        Some(self.braket(body, bras, kets))
    }

    /// A vector in place of the index it is contracted with.
    fn contracted_column(&self, vector: Vector<'_>, argument: AtomView<'_>) -> Option<Column> {
        let rep = vector.representation;
        // A vector with its own printer already displays its representation.
        let layout = match vector.scope {
            None => vector.label,
            Some(position) => {
                let AtomView::Fun(call) = argument else {
                    return None;
                };
                let dimension = within(
                    vector.port,
                    wrapper_depth(call.get(vector.port)),
                    PrintFragment::arg(0),
                );
                let label = self.qualified(vector.label, rep.symbol, || dimension)?;
                PrintFragment::at(position, label)
            }
        };
        Some(Column {
            layout,
            row: rep.row,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::network::tags::mathml::expression;
    use crate::network::tags::tensor_print;
    use crate::shadowing;
    use crate::structure::dimension::Dimension;
    use crate::structure::representation::{IndexPalette, LibraryRep, Minkowski, RepName};
    use crate::{dind, euc, lor, mink};
    use PrintFragment as P;
    use std::process::Command;
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::{env, ptr, thread};
    use symbolica::atom::{NamespacedSymbol, SymbolBuilder};
    use symbolica::printer::mathml::{MathMlLayout, MathMlLimits, MathMlPage, MathMlPageOptions};
    use symbolica::printer::{
        ColorMode, PrintContext, PrintError, PrintRejection, PrintUserData, RenderExt,
    };
    use symbolica::{function, symbol, wrap_symbol};
    use symbolica_notation::{DisplayText, TextOverrides};

    const DEFAULT: StructuredPrintContext<'static> = StructuredPrintContext {
        index_resolver: None,
        argument_order: None,
        page: false,
    };

    /// A tensor head whose own callback is the structured printer.
    fn register(name: NamespacedSymbol, tags: &[&str]) -> Symbol {
        if let Some(symbol) = Symbol::get_symbol(name.clone()) {
            return symbol;
        }
        SymbolBuilder::new(name)
            .with_tags([&[SPENSO_TAG.tensor.as_str()], tags].concat())
            .with_print_output(tensor_print)
            .build()
            .unwrap()
    }

    macro_rules! tensor {
        ($name:literal) => {
            register(wrap_symbol!(concat!("structured_tests::", $name)), &[])
        };
    }

    macro_rules! vector {
        ($name:literal) => {
            register(
                wrap_symbol!(concat!("structured_tests::", $name)),
                &[SPENSO_TAG.rank1.as_str()],
            )
        };
    }

    macro_rules! builtin {
        ($name:literal) => {
            register(wrap_symbol!(concat!("spenso::", $name)), &[])
        };
    }

    fn variable(name: &str) -> Atom {
        Atom::var(symbol!(format!("structured_tests::{name}")))
    }

    /// `gamma(in, out, lorentz)` as it appears inside a chain.
    fn gamma(lorentz: Atom) -> Atom {
        function!(
            builtin!("gamma"),
            Atom::var(SPENSO_TAG.chain_in),
            Atom::var(SPENSO_TAG.chain_out),
            lorentz
        )
    }

    fn transposed_gamma(lorentz: Atom) -> Atom {
        function!(
            builtin!("gamma"),
            Atom::var(SPENSO_TAG.chain_out),
            Atom::var(SPENSO_TAG.chain_in),
            lorentz
        )
    }

    fn trace(factors: impl IntoIterator<Item = Atom>) -> Atom {
        let cyclic = factors
            .into_iter()
            .fold(FunctionBuilder::new(*CYCLIC), |list, factor| {
                list.add_arg(factor)
            })
            .finish();
        function!(SPENSO_TAG.trace, euc!(4), cyclic)
    }

    fn with_settings(
        options: RenderOptions,
        settings: SpensoPrintSettings,
        layout: &str,
    ) -> RenderOptions {
        let mut options = options
            .hide_all_namespaces(true)
            .custom_print_mode(settings.print_mode());
        options.custom_print_mode.insert(
            TensorLayout::OPTION.to_owned(),
            PrintUserData::String(layout.to_owned()),
        );
        options
    }

    fn qualified_settings() -> SpensoPrintSettings {
        SpensoPrintSettings {
            with_dim: true,
            ..SpensoPrintSettings::typst()
        }
    }

    fn flat(atom: &Atom, settings: SpensoPrintSettings, layout: &str) -> [String; 3] {
        [
            RenderOptions::new(),
            RenderOptions::latex(),
            RenderOptions::typst(),
        ]
        .map(|options| {
            strict(atom, &with_settings(options, settings, layout), &DEFAULT)
                .unwrap_or_else(|rejection| panic!("{rejection}"))
        })
    }

    /// Print with the structured printer offered for every atom, and report a
    /// layout that Symbolica did not accept.
    fn strict(
        atom: &Atom,
        options: &RenderOptions,
        context: &StructuredPrintContext<'_>,
    ) -> Result<String, PrintRejection> {
        let printed = Render::new(scoped_options(options))
            .strict(true)
            .with_print(|atom, print| structured_print(atom, print.options(), context))
            .format(atom);
        match printed {
            Ok(output) => Ok(output),
            Err(PrintError::Rejected(rejection)) => Err(rejection),
            Err(error) => panic!("{error}"),
        }
    }

    /// Complete MathML, without paging or the interactive markup limit.
    fn export(
        atom: &Atom,
        options: &RenderOptions,
        context: &StructuredPrintContext<'_>,
    ) -> Result<String, PrintRejection> {
        let exported = Render::new(scoped_options(options))
            .strict(true)
            .with_print(|atom, print| structured_print(atom, print.options(), context))
            .mathml(atom, &MathMlLimits::new());
        match exported {
            Ok(html) => Ok(html),
            Err(PrintError::Rejected(rejection)) => Err(rejection),
            Err(error) => panic!("{error}"),
        }
    }

    #[track_caller]
    fn assert_flat(atom: &Atom, expected: [&str; 3]) {
        assert_eq!(flat(atom, SpensoPrintSettings::typst(), "ports"), expected);
    }

    /// Render with the structured printer offered for every atom.
    fn page(
        atom: &Atom,
        settings: SpensoPrintSettings,
        layout: &str,
        page: MathMlPageOptions<'_>,
        context: &StructuredPrintContext<'_>,
    ) -> MathMlPage {
        let options = with_settings(RenderOptions::mathml(), settings, layout);
        Render::new(scoped_options(&options))
            .with_print(|atom, print| structured_print(atom, print.options(), context))
            .mathml_page(atom, &page)
            .unwrap()
    }

    fn mathml(atom: &Atom) -> String {
        let options = MathMlPageOptions::new();
        page(
            atom,
            SpensoPrintSettings::typst(),
            "ports",
            options,
            &DEFAULT,
        )
        .html()
    }

    fn declines(atom: &Atom, options: &RenderOptions) -> bool {
        structured_print(atom.as_view(), options, &DEFAULT).is_none()
    }

    /// Require these fragments in this order.
    #[track_caller]
    fn assert_ordered(html: &str, fragments: &[&str]) {
        let mut rest = html;
        for fragment in fragments {
            let Some(position) = rest.find(fragment) else {
                panic!("missing {fragment} in order: {html}");
            };
            rest = &rest[position + fragment.len()..];
        }
    }

    fn path(path: &str) -> String {
        format!("data-symbolica-path=\"{path}\"")
    }

    /// One expression for every supported notation.
    fn constructs() -> Vec<(&'static str, Atom)> {
        let (t, p, q) = (tensor!("T"), vector!("p"), vector!("q"));
        let (mu, nu) = (variable("mu"), variable("nu"));
        let momentum = function!(p, 1, mink!(4));
        let factors = [
            gamma(mink!(4, &mu)),
            transposed_gamma(mink!(4, &nu)),
            gamma(momentum.clone()),
        ];
        let [first, second, slash] = &factors;
        let (i, j) = (euc!(4, variable("i")), euc!(4, variable("j")));
        let chain = SPENSO_TAG.chain;
        vec![
            ("bracket", function!(SPENSO_TAG.bracket, first, second)),
            (
                "dot",
                function!(SPENSO_TAG.dot, &momentum, function!(q, mink!(4))),
            ),
            (
                "slots",
                function!(t, 3, mink!(4, &mu), dind!(lor!(4, &nu)), lor!(4, 2)),
            ),
            ("open", function!(t, mink!(4), dind!(lor!(4)), mink!(4, 1))),
            (
                "supplied",
                function!(t, 7, function!(p, lor!(4)), function!(q, dind!(lor!(4)))),
            ),
            (
                "metric",
                function!(ETS.metric, mink!(4, &mu), mink!(4, &nu)),
            ),
            (
                "identity",
                function!(ETS.metric, dind!(lor!(4, &mu)), lor!(4, &nu)),
            ),
            ("flat", function!(ETS.flat, lor!(4, &mu), lor!(4, &nu))),
            ("gamma", first.clone()),
            ("transposed", second.clone()),
            (
                "slash",
                function!(builtin!("gamma"), &i, euc!(4), function!(q, mink!(4))),
            ),
            ("gamma5", function!(builtin!("gamma5"), &i, &j)),
            ("projector", function!(builtin!("projm"), &i, &j)),
            ("chain", function!(chain, &i, &j, first, second, slash)),
            ("open_chain", function!(chain, euc!(4), euc!(4), first)),
            (
                "braket",
                function!(chain, function!(p, euc!(4)), function!(q, euc!(4)), slash),
            ),
            (
                "half_chain",
                function!(chain, function!(p, euc!(4)), &j, first),
            ),
            ("trace", trace([first.clone(), slash.clone()])),
            (
                "projected_trace",
                function!(SPENSO_TAG.trace, euc!(4), function!(*SYM, first, slash)),
            ),
            ("empty_trace", function!(SPENSO_TAG.trace, euc!(4))),
            ("representation", mink!(4)),
            ("dual_representation", dind!(lor!(4))),
            ("slot", mink!(4, &mu)),
            ("dual_slot", dind!(lor!(4, &mu))),
            (
                "component",
                function!(t, 1, function!(AIND_SYMBOLS.cind, 0, 2)),
            ),
            ("head", Atom::var(t)),
        ]
    }

    #[test]
    fn every_notation_is_structured_in_every_mode_and_layout() {
        let settings = [
            SpensoPrintSettings::typst(),
            qualified_settings(),
            SpensoPrintSettings {
                commas: true,
                array_components: true,
                ..SpensoPrintSettings::compact()
            },
        ];
        for (name, atom) in constructs() {
            for settings in settings {
                for layout in ["ports", "schoonschip", "call"] {
                    for output in flat(&atom, settings, layout) {
                        assert!(!output.contains("spenso::"), "{name}: {output}");
                    }
                    let options = with_settings(RenderOptions::typst(), settings, layout);
                    assert!(!declines(&atom, &options), "{name}");
                    let options = MathMlPageOptions::new();
                    let page = page(&atom, settings, layout, options, &DEFAULT);
                    page.check_prints().unwrap();
                    let html = page.html();
                    // Only the description of an open axis names its representation.
                    let visible = html.replace("· spenso::", "");
                    assert!(!visible.contains("spenso::"), "{name}: {html}");
                    for hidden in [">in<", ">out<", ">cyclic<", ">dot<", ">chain<", ">trace<"] {
                        assert!(!html.contains(hidden), "{name}: {html}");
                    }
                }
            }
        }
    }

    #[test]
    fn flat_notation_follows_each_output_syntax() {
        let expected = [
            (
                "bracket",
                [
                    "γ^(mu)*(γ^(nu))^(T)",
                    r"\gamma^{mu} {\gamma^{nu}}^{\mathrm{T}}",
                    r#"γ^("mu") class("normal",γ^("nu"))^(upright(T))"#,
                ],
            ),
            ("dot", ["p₁·q", r"p_{1}\cdot q", "p_(1) dot q"]),
            (
                "slots",
                [
                    "T₃^(mu)_(nu)^(𝜈)",
                    r"T_{3}{}^{mu}{}_{nu}{}^{\mathit{\nu}}",
                    r#"T_(3)""^("mu")""_("nu")""^(italic(ν))"#,
                ],
            ),
            (
                "open",
                [
                    "T^(□_(0))_(□_(1))^(𝜇)",
                    r"T^{\square _{0}}{}_{\square _{1}}{}^{\mathit{\mu}}",
                    r#"T^(square.stroked_(0))""_(square.stroked_(1))""^(italic(μ))"#,
                ],
            ),
            (
                "supplied",
                [
                    "⟨q|T₇^(◀︎)_(▶︎)|p⟩",
                    r"\langle q|T_{7}{}^{\blacktriangleleft }{}_{\blacktriangleright }|p\rangle ",
                    r#"upright("⟨") q upright("|") T_(7)""^(triangle.filled.l)""_(triangle.filled.r) upright("|") p upright("⟩")"#,
                ],
            ),
            (
                "metric",
                ["g^(mu,nu)", r"g^{mu\,nu}", r#"g^("mu" thin "nu")"#],
            ),
            (
                "identity",
                [
                    "𝛿_(mu)^(nu)",
                    r"\mathit{\delta}_{mu}{}^{nu}",
                    r#"italic(δ)_("mu")""^("nu")"#,
                ],
            ),
            (
                "flat",
                [
                    "♭^(mu,nu)",
                    r"\flat ^{mu\,nu}",
                    r#"upright("♭")^("mu" thin "nu")"#,
                ],
            ),
            (
                "slash",
                [
                    "slashed(q)^(i,□)",
                    r"\cancel{q}^{i\,\square }",
                    "cancel(q)^(i thin square.stroked)",
                ],
            ),
            (
                "gamma5",
                [
                    "γ⁵^(i,j)",
                    r"{\gamma_{5}}^{i\,j}",
                    r#"class("normal",γ_5)^(i thin j)"#,
                ],
            ),
            (
                "projector",
                [
                    "ℙₘ^(i,j)",
                    r"{\mathbb{P}_{-}}^{i\,j}",
                    r#"class("normal",ℙ_m)^(i thin j)"#,
                ],
            ),
            (
                "open_chain",
                [
                    "[γ^(mu)]^(□_(0),□_(1))",
                    r"[\gamma^{mu}]^{\square _{0}\,\square _{1}}",
                    r#"[γ^("mu")]^(square.stroked_(0) thin square.stroked_(1))"#,
                ],
            ),
            (
                "half_chain",
                [
                    "⟨p|[γ^(mu)]^(●,j)",
                    r"\langle p|[\gamma^{mu}]^{\bullet \,j}",
                    r#"upright("⟨") p upright("|") [γ^("mu")]^(● thin j)"#,
                ],
            ),
            ("empty_trace", ["Tr", r"\mathrm{Tr}", r#"upright("Tr")"#]),
            ("representation", ["mink_(4)", "mink_{4}", r#""mink"_(4)"#]),
            (
                "dual_slot",
                [
                    "(lor_(4)^(*))_(mu)",
                    "{lor_{4}^{*}}_{mu}",
                    r#"class("normal","lor"_(4)^("*"))_("mu")"#,
                ],
            ),
            ("component", ["T(1)^(0,2)", "T(1)^{0,2}", r"T(1)^(0\,2)"]),
        ];
        let constructs = constructs();
        for (name, expected) in expected {
            let (_, atom) = constructs
                .iter()
                .find(|(construct, _)| *construct == name)
                .unwrap();
            assert_flat(atom, expected);
        }
        let factors = [
            gamma(mink!(4, variable("mu"))),
            gamma(function!(vector!("q"), mink!(4))),
        ];
        assert_flat(
            &trace(factors),
            [
                "Tr(γ^(mu)*slashed(q))",
                r"\mathrm{Tr}(\gamma^{mu} \cancel{q})",
                r#"upright("Tr")(γ^("mu") cancel(q))"#,
            ],
        );
    }

    /// `gamma(i, j, lorentz)` outside of a chain.
    fn open_gamma(lorentz: Atom) -> Atom {
        let (i, j) = (euc!(4, variable("i")), euc!(4, variable("j")));
        function!(builtin!("gamma"), i, j, lorentz)
    }

    #[test]
    fn builtin_matrices_share_their_notation_in_every_mode() {
        let name = |name: &str| variable(name);
        let (i, j) = (euc!(4, name("i")), euc!(4, name("j")));
        let (a, b, c) = (name("a"), name("b"), name("c"));
        let lowered = function!(AIND_SYMBOLS.dind, &c);
        let cases = [
            // The Lorentz index comes first, as in the component formulas.
            (
                open_gamma(mink!(4, name("mu"))),
                [
                    "γ^(mu,i,j)",
                    r"\gamma^{mu\,i\,j}",
                    r#"γ^("mu" thin i thin j)"#,
                ],
                "<mi>γ</mi>",
            ),
            (
                function!(builtin!("gamma"), &a, &b, name("mu")),
                [
                    "γ^(mu,a,b)",
                    r"\gamma^{mu\,a\,b}",
                    r#"γ^("mu" thin a thin b)"#,
                ],
                "<mi>γ</mi>",
            ),
            (
                transposed_gamma(mink!(4, name("mu"))),
                [
                    "(γ^(mu))^(T)",
                    r"{\gamma^{mu}}^{\mathrm{T}}",
                    r#"class("normal",γ^("mu"))^(upright(T))"#,
                ],
                "<mi>γ</mi>",
            ),
            (
                function!(builtin!("gamma0"), &i, &j),
                [
                    "γ⁰^(i,j)",
                    r"{\gamma_{0}}^{i\,j}",
                    r#"class("normal",γ_0)^(i thin j)"#,
                ],
                "<msub><mi>γ</mi><mn>0</mn></msub>",
            ),
            (
                function!(builtin!("gamma5"), &i, &j),
                [
                    "γ⁵^(i,j)",
                    r"{\gamma_{5}}^{i\,j}",
                    r#"class("normal",γ_5)^(i thin j)"#,
                ],
                "<msub><mi>γ</mi><mn>5</mn></msub>",
            ),
            (
                function!(builtin!("projp"), &i, &j),
                [
                    "ℙₚ^(i,j)",
                    r"{\mathbb{P}_{+}}^{i\,j}",
                    r#"class("normal",ℙ_p)^(i thin j)"#,
                ],
                "<msup><mi>ℙ</mi><mo>+</mo></msup>",
            ),
            (
                function!(builtin!("projm"), &i, &j),
                [
                    "ℙₘ^(i,j)",
                    r"{\mathbb{P}_{-}}^{i\,j}",
                    r#"class("normal",ℙ_m)^(i thin j)"#,
                ],
                "<msup><mi>ℙ</mi><mo>−</mo></msup>",
            ),
            (
                function!(builtin!("t"), &a, &b, &lowered),
                ["t^(a,b)_(c)", r"t^{a\,b}{}_{c}", r#"t^(a thin b)""_(c)"#],
                "<mi>t</mi>",
            ),
            (
                function!(builtin!("t"), &a, &b, &c),
                ["t^(a,b)_(c)", r"t^{a\,b}{}_{c}", r#"t^(a thin b)""_(c)"#],
                "<mi>t</mi>",
            ),
            (
                function!(builtin!("f"), &a, &b, &c),
                ["f^(a,b,c)", r"f^{a\,b\,c}", "f^(a thin b thin c)"],
                "<mi>f</mi>",
            ),
        ];
        for (atom, flat, head) in cases {
            assert_flat(&atom, flat);
            let html = mathml(&atom);
            assert!(html.contains(head), "{html}");
            assert!(!html.contains("dind"), "{html}");
        }
        // Every argument keeps its position in the stored call.
        assert_ordered(
            &mathml(&open_gamma(mink!(4, name("mu")))),
            &[&path("2"), &path("0"), &path("1")],
        );
        // An explicit order is shown as requested.
        let context = StructuredPrintContext {
            index_resolver: None,
            argument_order: Some(&[1, 0, 2]),
            ..DEFAULT
        };
        let options = with_settings(RenderOptions::new(), SpensoPrintSettings::typst(), "ports");
        let gamma = open_gamma(mink!(4, name("mu")));
        assert_eq!(strict(&gamma, &options, &context).unwrap(), "γ^(j,i,mu)");
        // Axis numbers belong to the stored axes, not to the displayed columns.
        // Permuted axes keep the notation and the order of the spinor ports.
        let [i, j] = ["i", "j"].map(|label| euc!(4, name(label)));
        let mu = mink!(4, name("mu"));
        let momentum = function!(vector!("q"), mink!(4));
        for (lorentz, expected) in [(&mu, "γ^(mu,i,j)"), (&momentum, "slashed(q)^(i,j)")] {
            for arguments in [[lorentz, &i, &j], [&i, lorentz, &j], [&i, &j, lorentz]] {
                let [first, second, third] = arguments;
                let gamma = function!(builtin!("gamma"), first, second, third);
                assert_eq!(strict(&gamma, &options, &DEFAULT).unwrap(), expected);
            }
        }
        let open = function!(builtin!("gamma"), euc!(4), euc!(4), mink!(4));
        let [plain, ..] = flat(&open, SpensoPrintSettings::typst(), "ports");
        assert_eq!(plain, "γ^(□_(2),□_(0),□_(1))");
    }

    #[test]
    fn terminal_heads_are_colored_and_numeric_indices_are_not_powers() {
        let terminal = |color_mode| {
            SpensoPrintSettings::typst()
                .nice_symbolica()
                .color_mode(color_mode)
        };
        let printed =
            |atom: &Atom, color_mode| strict(atom, &terminal(color_mode), &DEFAULT).unwrap();
        let named = vector!("named_momentum");
        Notation {
            head: Some(IndexDisplay::symbol("q").unwrap()),
            ..Notation::default()
        }
        .register(named)
        .unwrap();
        // This representation numbers its indices.
        let numbered = LibraryRep::new_self_dual_with_index_palette_and_row(
            "structured_tests::numbered",
            IndexPalette::Numeric,
            IndexRow::Top,
        )
        .unwrap();
        let slot = |index: i32| function!(numbered.symbol(), 4, index);
        let gamma5 = function!(builtin!("gamma5"), 11, 12);
        for (atom, plain, head) in [
            (
                gamma(mink!(4, variable("mu"))),
                "γ^(mu)",
                "\u{1b}[0;38;5;5mγ\u{1b}[0m^",
            ),
            (gamma5.clone(), "γ⁵^(11,12)", "\u{1b}[0;38;5;5mγ⁵\u{1b}[0m^"),
            (
                function!(named, 27, mink!(4, variable("mu"))),
                "q₂₇^(mu)",
                "\u{1b}[0;38;5;5mq₂₇\u{1b}[0m^",
            ),
            // Only built-in and named heads are highlighted.
            (function!(tensor!("T"), 3, slot(11)), "T₃^(11)", "T₃^"),
        ] {
            assert_eq!(printed(&atom, ColorMode::Never), plain);
            // Symbolica colors the parentheses of the script by itself.
            let colored = printed(&atom, ColorMode::Always);
            assert!(colored.starts_with(head), "{colored:?}");
        }
        // Palette and alias labels may be numbers, too.
        let alias = |_: Symbol, _: AtomView<'_>| Some(P::text("7"));
        let context = StructuredPrintContext {
            index_resolver: Some(&alias),
            argument_order: None,
            ..DEFAULT
        };
        let atom = function!(tensor!("T"), mink!(4, variable("mu")));
        let options = terminal(ColorMode::Never);
        assert_eq!(strict(&atom, &options, &context).unwrap(), "T^(7)");
        // An actual exponent keeps its raised digits.
        assert_eq!(printed(&variable("x").pow(2), ColorMode::Never), "x²");
        // Other outputs never contain terminal escapes.
        for options in [
            RenderOptions::latex(),
            RenderOptions::typst(),
            RenderOptions::mathml(),
        ] {
            let options = with_settings(options, SpensoPrintSettings::typst(), "ports")
                .color_mode(ColorMode::Always)
                .color_builtin_symbols(true);
            let output = if options.mode.is_mathml() {
                export(&gamma5, &options, &DEFAULT)
            } else {
                strict(&gamma5, &options, &DEFAULT)
            };
            assert!(!output.unwrap().contains('\u{1b}'));
        }
    }

    #[test]
    fn index_labels_join_their_numbers_below_the_line_in_plain_text() {
        let edge = symbol!("structured_tests::edge", tag = SPENSO_TAG.index);
        Notation {
            index_label: Some(IndexDisplay::symbol("e").unwrap()),
            ..Notation::default()
        }
        .register(edge)
        .unwrap();
        let index = function!(edge, 7, 0);
        assert_flat(
            &function!(tensor!("T"), mink!(4, &index)),
            ["T^(e₇.₀)", "T^{e_{7.0}}", r#"T^(e_(7 "." 0))"#],
        );
        // A symbolic owner has no Unicode subscript.
        let [plain, ..] = flat(
            &function!(edge, variable("n"), 0),
            SpensoPrintSettings::typst(),
            "ports",
        );
        assert_eq!(plain, "e_(n.0)");
    }

    #[test]
    fn visible_dimensions_ignore_the_term_limit_of_the_printer() {
        let dimension = variable("n") + variable("m") + variable("k") + 4;
        let port = function!(LibraryRep::from(Minkowski {}).symbol(), dimension);
        let atom = function!(tensor!("T"), function!(vector!("p"), port));
        for options in [
            RenderOptions::new(),
            RenderOptions::latex(),
            RenderOptions::typst(),
            RenderOptions::mathml(),
        ] {
            let options = with_settings(options, qualified_settings(), "ports").max_terms(1);
            let output = if options.mode.is_mathml() {
                export(&atom, &options, &DEFAULT)
            } else {
                strict(&atom, &options, &DEFAULT)
            }
            .unwrap();
            // The port shows its dimension, which the template itself spells out.
            let (_, port) = output.split_once('T').unwrap();
            for part in ["n", "m", "k", "4"] {
                assert!(port.contains(part), "missing {part}: {output}");
            }
            for omission in ["…", "⋯", r"\ldots", "dots", "..."] {
                assert!(!port.contains(omission), "{omission}: {output}");
            }
        }
    }

    /// Register a print hook that counts its calls, beside the same callback.
    fn counted(
        name: NamespacedSymbol,
        tags: &[&str],
        print: impl Fn(AtomView<'_>) -> Option<P> + Send + Sync + 'static,
    ) -> (Symbol, Arc<AtomicUsize>) {
        let calls = Arc::new(AtomicUsize::new(0));
        let callback = {
            let calls = Arc::clone(&calls);
            move |atom: AtomView<'_>, _: PrintContext<'_>| {
                calls.fetch_add(1, Ordering::Relaxed);
                print(atom)
            }
        };
        let symbol = SymbolBuilder::new(name)
            .with_tags(tags)
            .with_print_output(callback)
            .build()
            .unwrap();
        (symbol, calls)
    }

    #[test]
    fn nested_callables_run_once_and_declined_tensors_keep_their_notation() {
        let tensor = [SPENSO_TAG.tensor.as_str()];
        let (child, child_calls) =
            counted(wrap_symbol!("structured_tests::counted_c"), &[], |_| {
                Some(P::fenced("[", P::arg(0), "]"))
            });
        let (declined, declined_calls) =
            counted(wrap_symbol!("structured_tests::counted_d"), &tensor, |_| {
                None
            });
        Notation {
            head: Some(IndexDisplay::symbol("D").unwrap()),
            custom_print: true,
            ..Notation::default()
        }
        .register(declined)
        .unwrap();
        let (outer, outer_calls) =
            counted(wrap_symbol!("structured_tests::counted_o"), &[], |_| {
                Some(P::fenced("{", P::arg(0), "}"))
            });
        let x = variable("x");
        let scalar = function!(declined, function!(child, &x), mink!(4, 1));
        let nested = function!(outer, function!(declined, &x, mink!(4, 1)));
        let bare = function!(declined, mink!(4, 1));
        for (atom, plain, counts) in [
            (&scalar, "D_([x])^(𝜇)", [0, 1, 1]),
            (&nested, "{D_(x)^(𝜇)}", [1, 1, 0]),
            (&bare, "D^(𝜇)", [0, 1, 0]),
        ] {
            for options in [
                RenderOptions::new(),
                RenderOptions::latex(),
                RenderOptions::typst(),
                RenderOptions::mathml(),
            ] {
                for calls in [&outer_calls, &declined_calls, &child_calls] {
                    calls.store(0, Ordering::Relaxed);
                }
                let options = with_settings(options, SpensoPrintSettings::typst(), "ports");
                let output = if options.mode.is_mathml() {
                    export(atom, &options, &DEFAULT)
                } else {
                    strict(atom, &options, &DEFAULT)
                }
                .unwrap();
                if options.mode.is_symbolica() {
                    assert_eq!(output, plain);
                }
                assert!(output.contains('D'), "{output}");
                assert!(!output.contains("counted_"), "{output}");
                assert!(!output.contains("mink"), "{output}");
                let calls = [&outer_calls, &declined_calls, &child_calls]
                    .map(|calls| calls.load(Ordering::Relaxed));
                assert_eq!(calls, counts, "{output}");
            }
        }
    }

    #[test]
    fn accepted_callbacks_are_complete_and_shapeless_declined_calls_run_once() {
        let tensor = [SPENSO_TAG.tensor.as_str()];
        let (all, calls) = counted(
            wrap_symbol!("structured_tests::callback_all"),
            &tensor,
            |_| Some(P::fenced("[", P::arg(0), "]")),
        );
        let sum = (0..600).fold(Atom::Zero, |sum, index| {
            sum + variable(&format!("h{index}z"))
        });
        let options = with_settings(
            RenderOptions::mathml(),
            SpensoPrintSettings::typst(),
            "ports",
        );
        let html = export(&function!(all, sum), &options, &DEFAULT).unwrap();
        assert!((0..600).all(|index| html.contains(&format!("h{index}z"))));
        assert_eq!(calls.load(Ordering::Relaxed), 1);
        // Lone chain markers have no tensor notation, but the printer already declined.
        let (shapeless, calls) = counted(
            wrap_symbol!("structured_tests::callback_shapeless"),
            &tensor,
            |_| None,
        );
        let atom = function!(shapeless, Atom::var(SPENSO_TAG.chain_in), 1);
        let html = export(&atom, &options, &DEFAULT).unwrap();
        assert!(html.contains("callback_shapeless"), "{html}");
        assert_eq!(calls.load(Ordering::Relaxed), 1);
    }

    /// Render an interactive page that keeps the requested order.
    fn marked_page(atom: &Atom, context: &StructuredPrintContext<'_>) -> MathMlPage {
        page(
            atom,
            SpensoPrintSettings::typst(),
            "ports",
            MathMlPageOptions::new().limit(100),
            &StructuredPrintContext {
                page: true,
                ..*context
            },
        )
    }

    #[test]
    fn inapplicable_templates_of_callbacks_become_tensors_without_a_second_call() {
        let tensor = [SPENSO_TAG.tensor.as_str()];
        let (missing, calls) = counted(
            wrap_symbol!("structured_tests::template_missing"),
            &tensor,
            |_| Some(P::text("W").subscript(P::arg(1))),
        );
        let atom = function!(missing, variable("only"));
        for options in [
            RenderOptions::new(),
            RenderOptions::latex(),
            RenderOptions::typst(),
            RenderOptions::mathml(),
        ] {
            let options = with_settings(options, SpensoPrintSettings::typst(), "ports");
            calls.store(0, Ordering::Relaxed);
            let output = Render::new(scoped_options(&options))
                .with_print(|atom, print| structured_print(atom, print.options(), &DEFAULT))
                .format(&atom)
                .unwrap();
            assert_eq!(calls.load(Ordering::Relaxed), 1, "{output}");
            assert!(output.contains("only") && !output.contains('W'), "{output}");
            // Strict output reports the template instead.
            calls.store(0, Ordering::Relaxed);
            let rejection = if options.mode.is_mathml() {
                export(&atom, &options, &DEFAULT)
            } else {
                strict(&atom, &options, &DEFAULT)
            }
            .unwrap_err();
            assert!(rejection.path.is_empty(), "{rejection}");
            assert_eq!(calls.load(Ordering::Relaxed), 1);
        }
        calls.store(0, Ordering::Relaxed);
        let shown = marked_page(&atom, &DEFAULT);
        assert!(shown.check_prints().is_err());
        assert_eq!(calls.load(Ordering::Relaxed), 1);
        assert_ordered(&shown.html(), &["template", "only"]);
        assert!(!shown.html().contains(">W<"));
    }

    #[test]
    fn oversized_custom_displays_give_way_to_tensors_on_pages_only() {
        let tensor = [SPENSO_TAG.tensor.as_str()];
        let markup = |body: &str| P::raw(format!("<mtext>{body}</mtext>"));
        let layouts = [
            ("raw", markup(&"x".repeat(5000))),
            // Shorter than the limit in characters, but not in bytes.
            ("multibyte", markup(&"𝜇".repeat(1100))),
            ("text", P::text("y".repeat(5000))),
            (
                "grouped",
                markup(&"z".repeat(5000)).with_precedence(Precedence::Atom),
            ),
            ("elements", P::raw("<b>".repeat(1100))),
        ];
        for (name, layout) in layouts {
            let display = layout.clone();
            let (called, calls) = counted(
                wrap_symbol!(format!("structured_tests::large_{name}")),
                &tensor,
                move |_| Some(display.clone()),
            );
            let shown = symbol!(
                format!("structured_tests::static_{name}"),
                print = layout.clone(),
                tag = SPENSO_TAG.tensor
            );
            // An ordinary function has no tensor notation, but keeps its arguments.
            let scalar = symbol!(format!("structured_tests::scalar_{name}"), print = layout);
            let outer = symbol!("structured_tests::large_outer");
            for symbol in [called, shown, scalar] {
                let leaf = function!(symbol, variable("kept"), mink!(4, 1));
                for atom in [leaf.clone(), function!(outer, &leaf), leaf.pow(2)] {
                    calls.store(0, Ordering::Relaxed);
                    let page = marked_page(&atom, &DEFAULT);
                    // The page reports the display that it replaced.
                    assert!(page.check_prints().is_err());
                    let html = page.html();
                    assert!(
                        html.contains("kept") && html.contains('𝜇'),
                        "{name}: {html}"
                    );
                    assert!(!html.contains('⋯'), "{name}: {html}");
                    assert!(html.len() < 4096, "{name}: {html}");
                    assert_eq!(
                        calls.load(Ordering::Relaxed),
                        usize::from(symbol == called),
                        "{name}"
                    );
                }
                // A complete export has no such limit and keeps the display.
                let options = with_settings(
                    RenderOptions::mathml(),
                    SpensoPrintSettings::typst(),
                    "ports",
                );
                let html = export(&leaf, &options, &DEFAULT).unwrap();
                assert!(html.len() > 3300 && !html.contains("kept"), "{name}");
            }
        }
        // Displays within the limit are kept on a page.
        let body = "e".repeat(MAX_PAGE_MARKUP - "<mtext></mtext>".len());
        let edge = symbol!(
            "structured_tests::static_edge",
            print = markup(&body),
            tag = SPENSO_TAG.tensor
        );
        let page = marked_page(&function!(edge, 1), &DEFAULT);
        page.check_prints().unwrap();
        assert!(page.html().contains(&body));
    }

    #[test]
    fn complex_labels_keep_their_notation_in_every_mode() {
        let symbol = |name| IndexDisplay::symbol(name).unwrap();
        let row = |items: [IndexDisplay; 2]| IndexDisplay::List(items.into());
        let matrix = IndexDisplay::math(
            "mat",
            vec![
                row([symbol("alpha"), IndexDisplay::Number(1)]),
                row([
                    IndexDisplay::text("rate").unwrap(),
                    IndexDisplay::math("frac", vec![symbol("x"), symbol("y")]).unwrap(),
                ]),
            ],
        )
        .unwrap()
        .with_top(symbol("nu"));
        let vector = IndexDisplay::math("vec", vec![symbol("v"), symbol("w")]).unwrap();
        for (name, display) in [("matrix", matrix), ("vector", vector)] {
            assert!(display.to_print_fragment().is_none());
            let manual = SymbolBuilder::new(wrap_symbol!(format!("spenso::index_{name}")))
                .with_tags([&SPENSO_TAG.index])
                .with_user_data(display.symbol_user_data())
                .build()
                .unwrap();
            assert_eq!(IndexDisplay::from_symbol(manual), Some(display.clone()));
            let palette = LibraryRep::new_self_dual_with_index_palette(
                &format!("structured_labels_{name}"),
                IndexPalette::cyclic(0, [display.clone()]).unwrap(),
            )
            .unwrap();
            let alias = |_: Symbol, index: AtomView<'_>| {
                (index == variable("aliased").as_view())
                    .then(|| tags::index_display_fragment(&display, &RenderOptions::typst()))
                    .flatten()
            };
            let aliased = StructuredPrintContext {
                index_resolver: Some(&alias),
                argument_order: None,
                ..DEFAULT
            };
            let tensor = |slot: Atom| function!(tensor!("T"), slot);
            let registered = tensor(mink!(4, Atom::var(manual)));
            let cyclic = tensor(palette.to_symbolic([Atom::num(4), Atom::num(0)]));
            for (options, source) in [
                (RenderOptions::new(), display.to_native_string()),
                (RenderOptions::latex(), display.to_latex_source()),
                (RenderOptions::typst(), display.to_typst_source()),
                (RenderOptions::mathml(), display.to_mathml().unwrap()),
            ] {
                let options = with_settings(options, SpensoPrintSettings::typst(), "ports");
                let shown = |atom: &Atom, context: &StructuredPrintContext<'_>| {
                    if options.mode.is_mathml() {
                        export(atom, &options, context).unwrap()
                    } else {
                        strict(atom, &options, context).unwrap()
                    }
                };
                for atom in [&registered, &cyclic, &Atom::var(manual)] {
                    let output = shown(atom, &DEFAULT);
                    assert!(output.contains(&source), "{source} in {output}");
                    assert!(!output.contains("index_"), "{output}");
                }
                if options.mode.is_typst() {
                    let output = shown(&tensor(mink!(4, variable("aliased"))), &aliased);
                    assert!(output.contains(&source), "{source} in {output}");
                }
            }
        }
    }

    #[test]
    fn text_callbacks_and_static_displays_stay_with_symbolica() {
        // A callback that returns text owns its notation as well.
        let calls = Arc::new(AtomicUsize::new(0));
        let text = SymbolBuilder::new(wrap_symbol!("structured_tests::text"))
            .with_tags([&SPENSO_TAG.tensor])
            .with_print_output({
                let calls = Arc::clone(&calls);
                move |_, context| {
                    calls.fetch_add(1, Ordering::Relaxed);
                    Some(P::raw(if context.mode().is_mathml() {
                        "<mi>L</mi>"
                    } else {
                        "L"
                    }))
                }
            })
            .build()
            .unwrap();
        Notation {
            custom_print: true,
            ..Notation::default()
        }
        .register(text)
        .unwrap();
        let shown = symbol!(
            "structured_tests::shown",
            print = P::fenced("[", P::arg(0), "]"),
            tag = SPENSO_TAG.tensor
        );
        let atom = function!(text, mink!(4, 1));
        assert_flat(&atom, ["L", "L", "L"]);
        assert_eq!(calls.swap(0, Ordering::Relaxed), 3);
        let options = with_settings(
            RenderOptions::mathml(),
            SpensoPrintSettings::typst(),
            "ports",
        );
        assert!(
            export(&atom, &options, &DEFAULT)
                .unwrap()
                .contains("<mi>L</mi>")
        );
        assert_eq!(calls.load(Ordering::Relaxed), 1);
        let sum = (0..600).fold(Atom::Zero, |sum, index| {
            sum + variable(&format!("s{index}z"))
        });
        let atom = function!(shown, sum);
        assert!(declines(&atom, &options));
        let html = export(&atom, &options, &DEFAULT).unwrap();
        assert!((0..600).all(|index| html.contains(&format!("s{index}z"))));
    }

    #[test]
    fn layouts_place_supplied_vectors_with_their_dimension() {
        let atom = function!(
            tensor!("T"),
            function!(vector!("p"), 1, mink!(4)),
            mink!(4, 1)
        );
        for (layout, expected) in [
            ("ports", "⟨p₁|T^(■^(mink_(4)),𝜇^(mink_(4)))"),
            ("schoonschip", "T^(𝐩₁^(mink_(4)),𝜇^(mink_(4)))"),
            ("call", "T(𝐩₁^(mink_(4))↑ 𝜇^(mink_(4))↑)"),
        ] {
            let [plain, ..] = flat(&atom, qualified_settings(), layout);
            assert_eq!(plain, expected);
        }
        // The bra owns the vector's path; its port repeats the dimension literally.
        let symbolic = symbol!("structured_tests::D");
        let vector = function!(vector!("p"), mink!(Dimension::Symbolic(symbolic.into())));
        let atom = function!(tensor!("T"), vector);
        let options = MathMlPageOptions::new();
        let html = page(&atom, qualified_settings(), "ports", options, &DEFAULT).html();
        assert_ordered(
            &html,
            &["⟨", &path("0"), "<mi>p</mi>", "■", "mink", "<mi>D</mi>"],
        );
        let html = page(
            &atom,
            qualified_settings(),
            "schoonschip",
            options,
            &DEFAULT,
        )
        .html();
        assert_ordered(&html, &[&path("0"), "𝐩", &path("0/0"), "<mi>D</mi>"]);
    }

    #[test]
    fn component_coordinates_follow_label_and_array_settings() {
        let head = register(
            wrap_symbol!("structured_tests::labelled"),
            &[COMPONENT_LABELS_SUBSCRIPT_TAG],
        );
        let coordinates = function!(AIND_SYMBOLS.cind, 0, 3);
        let atom = function!(head, 2, 5, &coordinates);
        let arrays = SpensoPrintSettings {
            array_components: true,
            ..SpensoPrintSettings::typst()
        };
        assert_flat(
            &atom,
            [
                "labelled_(2,5)^(0,3)",
                "labelled_{2,5}^{0,3}",
                r#""labelled"_(2\,5)^(0\,3)"#,
            ],
        );
        assert_eq!(
            flat(&atom, arrays, "ports"),
            [
                "labelled_(2,5)[0,3]",
                "labelled_{2,5}[0,3]",
                r#""labelled"_(2\,5)[0\,3]"#,
            ]
        );
        assert_ordered(
            &mathml(&atom),
            &["<msubsup>", "labelled", &path("2"), "</msubsup>"],
        );
        // Coordinates that are not concrete are not components.
        let symbolic = function!(head, function!(AIND_SYMBOLS.cind, variable("a")));
        assert!(declines(
            &symbolic,
            &with_settings(RenderOptions::new(), arrays, "ports")
        ));
    }

    #[test]
    fn index_labels_prefer_the_resolver_then_the_palette_then_the_index() {
        let labelled = SymbolBuilder::new(wrap_symbol!("structured_tests::labelled_index"))
            .with_tags([SPENSO_TAG.index.as_str()])
            .with_user_data(
                IndexDisplay::symbol("rho")
                    .unwrap()
                    .with_bottom(IndexDisplay::Number(1))
                    .symbol_user_data(),
            )
            .build()
            .unwrap();
        let atom = function!(
            tensor!("T"),
            mink!(4, 1),
            mink!(4, Atom::var(labelled)),
            dind!(lor!(4, variable("raw")))
        );
        assert_flat(
            &atom,
            [
                "T^(𝜇,𝜌_(1))_(raw)",
                r"T^{\mathit{\mu}\,\mathit{\rho}_{1}}{}_{raw}",
                r#"T^(italic(μ) thin italic(ρ)_(1))""_("raw")"#,
            ],
        );
        let representation = LibraryRep::from(Minkowski {}).symbol();
        let alias = |symbol: Symbol, index: AtomView<'_>| {
            (symbol == representation && index == Atom::num(1).as_view())
                .then(|| P::text("a").subscript(P::text("b")))
        };
        let context = StructuredPrintContext {
            index_resolver: Some(&alias),
            argument_order: None,
            ..DEFAULT
        };
        let options = MathMlPageOptions::new();
        let html = page(&atom, qualified_settings(), "ports", options, &context).html();
        // Labels stay addressable as the original index, and dimensions as theirs.
        assert_ordered(
            &html,
            &[
                &path("0"),
                &path("0/1"),
                "<mi>a</mi>",
                "<mi>b</mi>",
                "<mi>mink</mi>",
                &path("1/1"),
                "𝜌",
                &path("2"),
                &path("2/0"),
                "<mi>raw</mi>",
            ],
        );
        assert!(!html.contains('𝜇'), "{html}");
    }

    #[test]
    fn argument_order_moves_indices_without_moving_their_paths() {
        let head = tensor!("T");
        let atom = function!(head, mink!(4, 1), lor!(4, 2), mink!(4, variable("z")));
        let context = StructuredPrintContext {
            index_resolver: None,
            argument_order: Some(&[2, 0, 1]),
            ..DEFAULT
        };
        let render = |context| {
            let options = MathMlPageOptions::new();
            page(
                &atom,
                SpensoPrintSettings::typst(),
                "ports",
                options,
                context,
            )
            .html()
        };
        assert_ordered(
            &render(&context),
            &[
                &path("2"),
                "<mi>z</mi>",
                &path("0/1"),
                "𝜇",
                &path("1/1"),
                "𝜈",
            ],
        );
        assert_ordered(&render(&DEFAULT), &["𝜇", "𝜈", "<mi>z</mi>"]);
        // Scalar arguments that are no longer adjacent stay separate children.
        let compact = with_settings(
            RenderOptions::new(),
            SpensoPrintSettings::compact(),
            "ports",
        );
        let scalars = function!(head, 1, 2, 3, mink!(4, 1));
        for (order, expected) in [
            (&[0, 1, 2, 3][..], Some("123")),
            (&[2, 0, 3, 1], Some("312")),
            (&[0, 1, 2], None),
            (&[0, 0, 1, 2], None),
            (&[0, 1, 2, 4], None),
        ] {
            let context = StructuredPrintContext {
                index_resolver: None,
                argument_order: Some(order),
                ..DEFAULT
            };
            let layout = structured_print(scalars.as_view(), &compact, &context);
            let Some(expected) = expected else {
                assert!(layout.is_none());
                continue;
            };
            let options = MathMlPageOptions::new();
            let settings = SpensoPrintSettings::compact();
            let html = page(&scalars, settings, "ports", options, &context).html();
            let digits = html
                .split("<mn>")
                .skip(1)
                .filter_map(|part| part.chars().next())
                .collect::<String>();
            assert_eq!(digits, expected);
        }
    }

    #[test]
    fn dots_bras_and_traces_group_like_their_notation() {
        let (p, q) = (vector!("p"), vector!("q"));
        let dot = function!(
            SPENSO_TAG.dot,
            function!(p, mink!(4)),
            function!(q, mink!(4))
        );
        let a = variable("a");
        assert_flat(&dot.pow(2), ["(p·q)^2", r"(p\cdot q)^{2}", "(p dot q)^2"]);
        assert_flat(&(&a * &dot), ["a*(p·q)", r"a (p\cdot q)", "a (p dot q)"]);
        assert_flat(&(&a + &dot), ["a+p·q", r"a+p\cdot q", "a+p dot q"]);
        // Self-delimited notation needs no further parentheses.
        let factor = gamma(function!(q, mink!(4)));
        let braket = function!(
            SPENSO_TAG.chain,
            function!(p, euc!(4)),
            function!(q, euc!(4)),
            &factor
        );
        let trace = trace([factor.clone()]);
        let [plain, ..] = flat(&braket.pow(2), SpensoPrintSettings::typst(), "ports");
        assert_eq!(plain, "⟨p|slashed(q)|q⟩^2");
        let [plain, ..] = flat(&trace.pow(2), SpensoPrintSettings::typst(), "ports");
        assert_eq!(plain, "Tr(slashed(q))^2");
        let [plain, ..] = flat(&(&a * &trace), SpensoPrintSettings::typst(), "ports");
        assert_eq!(plain, "a*Tr(slashed(q))");
        // An open side or an upper index would capture the exponent.
        let half = function!(
            SPENSO_TAG.chain,
            function!(p, euc!(4)),
            euc!(4, variable("j")),
            &factor
        );
        for base in [half, function!(tensor!("T"), mink!(4, 1))] {
            for output in flat(&base.pow(2), SpensoPrintSettings::typst(), "ports") {
                assert!(output.starts_with('('), "{output}");
            }
            let html = mathml(&base.pow(2));
            assert!(html.contains("<mo>(</mo>"), "{html}");
        }
        let html = mathml(&trace.pow(2));
        assert_eq!(html.matches("<mo>(</mo>").count(), 1, "{html}");
        // Compound indices are grouped beside an open axis, which is not.
        let sum = function!(tensor!("T"), mink!(4, variable("a") + 1), mink!(4));
        assert_flat(
            &sum,
            [
                "T^(1+a,□)",
                r"T^{(1+a)\,\square }",
                "T^((1+a) thin square.stroked)",
            ],
        );
    }

    #[test]
    fn mathml_representations_keep_the_namespaces_of_the_printer() {
        for (hide_all_namespaces, hide_namespace, badge) in [
            (true, None, false),
            (false, None, true),
            (false, Some("spenso".into()), false),
        ] {
            let mut options = RenderOptions::mathml().hide_all_namespaces(hide_all_namespaces);
            options.namespaces.hide_namespace = hide_namespace;
            for atom in [mink!(4), mink!(4, 1)] {
                let html = atom.render().with(&options).to_string();
                assert_eq!(html.contains("title=\"spenso::mink\""), badge, "{html}");
                assert_eq!(html.matches("<mi>mink</mi>").count(), 1, "{html}");
            }
        }
    }

    #[test]
    fn open_axes_describe_their_port_in_escaped_attributes() {
        let dimension = symbol!("structured_tests::N");
        let atom = function!(
            tensor!("T"),
            mink!(4),
            dind!(lor!(Dimension::Symbolic(dimension.into())))
        );
        let html = mathml(&atom);
        assert_ordered(
            &html,
            &[
                "title=\"Unresolved axis 0 · spenso::mink(4)\" data-spenso-open-axis=\"0\"",
                "title=\"Unresolved axis 1 · spenso::lor(",
                "N) · dual\" data-spenso-open-axis=\"1\"",
            ],
        );
        assert!(!html.contains("<mo>(</mo>"), "{html}");
    }

    #[test]
    fn long_chains_page_their_factors_at_the_root() {
        let factors = (0..45).map(|index| gamma(mink!(4, variable(&format!("m{index}")))));
        let endpoints = [euc!(4, variable("i")), euc!(4, variable("j"))];
        let chain = endpoints
            .into_iter()
            .chain(factors)
            .fold(FunctionBuilder::new(SPENSO_TAG.chain), |chain, argument| {
                chain.add_arg(argument)
            })
            .finish();
        let render = |start| {
            let options = MathMlPageOptions::new().start(start).limit(10);
            page(
                &chain,
                SpensoPrintSettings::typst(),
                "ports",
                options,
                &DEFAULT,
            )
        };
        let first = render(0);
        assert_eq!((first.start, first.end, first.total), (0, 10, 45));
        assert_ordered(&first.html(), &[&path("2"), ">m0<", &path("11"), ">m9<"]);
        let second = render(first.end);
        assert_eq!((second.start, second.end, second.total), (10, 20, 45));
        let html = second.html();
        assert_ordered(&html, &[&path("12"), ">m10<", &path("21"), ">m19<"]);
        // Both endpoints remain attached to every page.
        assert_ordered(
            &html,
            &["]", &path("0"), "<mi>i</mi>", &path("1"), "<mi>j</mi>"],
        );
        assert!(!html.contains(">m9<") && !html.contains(">m20<"), "{html}");
    }

    #[test]
    fn long_traces_omit_factors_inside_their_parentheses() {
        let trace = trace((0..400).map(|index| gamma(mink!(4, variable(&format!("t{index}"))))));
        for settings in [SpensoPrintSettings::typst(), qualified_settings()] {
            let options = MathMlPageOptions::new().layout(MathMlLayout::COMPACT);
            let page = page(&trace, settings, "ports", options, &DEFAULT);
            let html = page.html();
            assert_ordered(
                &html,
                &[">Tr<", "<mo>(</mo>", &path("1"), &path("1/0"), "<mo>)</mo>"],
            );
            // The hidden representation is selected only together with dimensions.
            assert_eq!(html.contains(&path("0")), settings.with_dim, "{html}");
            let marker = page.markers.iter().find(|marker| marker.path == [1]);
            let marker = marker.unwrap_or_else(|| panic!("no nested omission: {html}"));
            assert!(marker.start > 0 && html.contains("data-symbolica-marker"));
        }
    }

    #[test]
    fn long_brackets_page_at_the_root_and_share_one_layout() {
        let bracket = (0..60)
            .map(|index| function!(tensor!("T"), index))
            .fold(
                FunctionBuilder::new(SPENSO_TAG.bracket),
                |bracket, factor| bracket.add_arg(factor),
            )
            .finish();
        let options = MathMlPageOptions::new().start(50).limit(20);
        let last = page(
            &bracket,
            SpensoPrintSettings::typst(),
            "ports",
            options,
            &DEFAULT,
        );
        assert_eq!((last.start, last.end, last.total), (50, 60, 60));
        assert_ordered(&last.html(), &[&path("50"), &path("59")]);
        let options = SpensoPrintSettings::typst_options();
        let layouts = [(); 2].map(|()| structured_print(bracket.as_view(), &options, &DEFAULT));
        let [
            Some(PrintOutput::Borrowed(a)),
            Some(PrintOutput::Borrowed(b)),
        ] = layouts
        else {
            panic!("an ordered product has a cached layout");
        };
        assert!(ptr::eq(a, b));
        let (a, b) = (variable("a"), variable("b"));
        let product = function!(SPENSO_TAG.bracket, &a, &b);
        assert_flat(&product.pow(2), ["(a*b)^2", "(a b)^{2}", "(a b)^2"]);
        let sum = function!(SPENSO_TAG.bracket, &a, &b + 1);
        assert_flat(&sum, ["a*(1+b)", "a (1+b)", "a (1+b)"]);
        let single = function!(SPENSO_TAG.bracket, &a + 1);
        assert_flat(&single.pow(2), ["(1+a)^2", "(1+a)^{2}", "(1+a)^2"]);
        assert!(declines(&function!(SPENSO_TAG.bracket), &options));
    }

    #[test]
    fn large_vector_labels_page_below_a_dot() {
        let sum = (0..400).fold(Atom::Zero, |sum, index| {
            sum + variable(&format!("s{index}"))
        });
        let dot = function!(
            SPENSO_TAG.dot,
            function!(vector!("p"), &sum, mink!(4)),
            function!(vector!("q"), 3, mink!(4))
        );
        let options = MathMlPageOptions::new().layout(MathMlLayout::new(3).unwrap());
        let page = page(
            &dot,
            SpensoPrintSettings::typst(),
            "ports",
            options,
            &DEFAULT,
        );
        let html = page.html();
        assert_ordered(
            &html,
            &[&path("0"), "<mi>p</mi>", &path("0/0"), "·", "<mi>q</mi>"],
        );
        assert!(
            page.markers.iter().any(|marker| marker.path == [0, 0]),
            "{html}"
        );
    }

    fn ranked(rank: usize, argument: impl Fn(usize) -> Atom) -> Atom {
        (0..rank)
            .fold(FunctionBuilder::new(tensor!("T")), |call, index| {
                call.add_arg(argument(index))
            })
            .finish()
    }

    fn reversed(order: &[usize]) -> StructuredPrintContext<'_> {
        StructuredPrintContext {
            index_resolver: None,
            argument_order: Some(order),
            ..DEFAULT
        }
    }

    #[test]
    fn hundred_index_tensors_stay_attached_in_any_order() {
        let order = (0..100).rev().collect::<Vec<_>>();
        let permuted = reversed(&order);
        let named = ranked(100, |index| mink!(4, variable(&format!("x{index}z"))));
        let palette = ranked(100, |index| mink!(4, index as i64));
        for context in [&DEFAULT, &permuted] {
            let names = (0..100)
                .map(|display| {
                    context
                        .argument_order
                        .map_or(display, |order| order[display])
                })
                .map(|index| format!("x{index}z"))
                .collect::<Vec<_>>();
            let names = names.iter().map(String::as_str).collect::<Vec<_>>();
            for options in [
                RenderOptions::new(),
                RenderOptions::latex(),
                RenderOptions::typst(),
                RenderOptions::mathml(),
            ] {
                let options = with_settings(options, SpensoPrintSettings::typst(), "ports");
                let output = strict(&named, &options, context).unwrap();
                assert_ordered(&output, &names);
                assert!(!output.contains("T(") && !output.contains("<mo>(</mo>"));
            }
            for output in flat(&palette, SpensoPrintSettings::typst(), "ports") {
                assert!(output.starts_with("T^"), "{output}");
            }
            let options = MathMlPageOptions::new();
            let settings = SpensoPrintSettings::typst();
            let shown = page(&named, settings, "ports", options, context);
            shown.check_prints().unwrap();
            // Every index keeps the address of its original argument.
            for index in 0..100 {
                assert!(shown.html().contains(&path(&index.to_string())));
            }
            // A complete export has no limit on the markup of palette labels.
            let options = with_settings(RenderOptions::mathml(), settings, "ports");
            let html = export(&palette, &options, context).unwrap();
            assert!(html.contains("<mi>T</mi>") && !html.contains("<mo>(</mo>"));
            assert!(!html.contains('⋯'));
            // Indices 1 to 99 cycle through the eight Minkowski letters from 𝜇.
            assert_eq!(html.matches('𝜇').count(), 13, "{html}");
        }
        // The interactive page reports its fixed markup limit and stays navigable.
        for index in [0, 99] {
            let options = MathMlPageOptions::new().start(index).limit(10);
            let settings = SpensoPrintSettings::typst();
            let shown = page(&palette, settings, "ports", options, &DEFAULT);
            assert!(shown.check_prints().is_err());
            assert_eq!(shown.total, 100);
            assert!(shown.html().contains(&path(&index.to_string())));
        }
    }

    #[test]
    fn reversed_palette_labels_exceed_an_interactive_page_but_not_an_export() {
        let order = (0..100).rev().collect::<Vec<_>>();
        let palette = ranked(100, |index| mink!(4, index as i64));
        let settings = SpensoPrintSettings::typst();
        let ports = |order: &[usize]| {
            order
                .iter()
                .map(|position| path(&position.to_string()))
                .collect::<Vec<_>>()
        };
        let assert_order = |html: &str, order: &[usize]| {
            let ports = ports(order);
            let ports = ports.iter().map(String::as_str).collect::<Vec<_>>();
            assert_ordered(html, &ports);
        };
        let limits = || MathMlPageOptions::new().limit(100);
        let shown = page(&palette, settings, "ports", limits(), &reversed(&order));
        let rejection = shown.check_prints().unwrap_err();
        assert_eq!(
            (rejection.path.as_slice(), rejection.reason),
            (&[][..], "custom MathML exceeds the fixed markup budget")
        );
        // The rejected page is the native call, which keeps the stored order.
        assert_eq!(shown.total, 100);
        assert!(shown.html().contains("&#x2061;"));
        assert_order(&shown.html(), &(0..shown.end).collect::<Vec<_>>());
        // Fewer labels fit and follow the requested order.
        let few = ranked(40, |index| mink!(4, index as i64));
        let shown = page(&few, settings, "ports", limits(), &reversed(&order[60..]));
        shown.check_prints().unwrap();
        assert_order(&shown.html(), &order[60..]);
        // The complete export has every label in the requested order.
        let options = with_settings(RenderOptions::mathml(), settings, "ports");
        let html = export(&palette, &options, &reversed(&order)).unwrap();
        let labels = |order: &[usize]| {
            let tensor = ranked(100, |index| mink!(4, order[index] as i64));
            export(&tensor, &options, &DEFAULT).unwrap()
        };
        assert_eq!(html, labels(&order));
        assert_ne!(html, labels(&(0..100).collect::<Vec<_>>()));
        // A list of references in display order would fit on the page.
        let listed = P::sequence([
            P::text("T"),
            P::fenced(
                "(",
                P::sequence(order.iter().flat_map(|&port| [P::arg(port), P::text(",")])),
                ")",
            ),
        ]);
        let listed = Render::new(options.clone())
            .with_print(|atom, print| {
                if atom == palette.as_view() {
                    Some(listed.clone().into())
                } else {
                    structured_print(atom, print.options(), &DEFAULT)
                }
            })
            .mathml_page(&palette, &limits())
            .unwrap();
        listed.check_prints().unwrap();
        assert_order(&listed.html(), &order);
    }

    #[test]
    fn marked_pages_never_show_a_stored_order_in_place_of_the_requested_one() {
        let alias = |_: Symbol, _: AtomView<'_>| Some(P::text("aliased"));
        let reverse = |rank: usize| (0..rank).rev().collect::<Vec<_>>();
        let palette = |rank| ranked(rank, |index| mink!(4, index as i64));
        // The whole order fits as a list, and indices keep their labels or aliases.
        let order = reverse(100);
        for (resolver, label) in [(None, "𝜇"), (Some(&alias as &IndexResolver<'_>), "aliased")] {
            let context = StructuredPrintContext {
                index_resolver: resolver,
                argument_order: Some(&order),
                ..DEFAULT
            };
            let shown = marked_page(&palette(100), &context);
            shown.check_prints().unwrap();
            let html = shown.html();
            assert!(html.contains(label), "{html}");
            let paths = order
                .iter()
                .map(|port| path(&port.to_string()))
                .collect::<Vec<_>>();
            assert_ordered(&html, &paths.iter().map(String::as_str).collect::<Vec<_>>());
        }
        // The stored order remains one pageable list.
        let stored = marked_page(&palette(400), &DEFAULT);
        assert_eq!((stored.end, stored.total), (100, 400));
        // A longer order is shown up to a notice, and one without addresses as a notice.
        for (rank, listed, notice) in [
            (600, 128, "⋯ 472 more in this order"),
            (1100, 0, "⋯ 1100 arguments, reordered"),
        ] {
            let order = reverse(rank);
            let shown = marked_page(&palette(rank), &reversed(&order));
            shown.check_prints().unwrap();
            let html = shown.html();
            assert!(html.contains(notice), "{html}");
            assert!(!html.contains(&path("0")), "{html}");
            assert_eq!(html.contains(&path(&(rank - 1).to_string())), listed != 0);
        }
    }

    #[test]
    fn truncated_identity_prefixes_list_their_arguments_one_by_one() {
        // Only the stored positions 128 and 129 trade places, beyond the listed prefix.
        let mut order = (0..600).collect::<Vec<_>>();
        order.swap(128, 129);
        let palette = ranked(600, |index| mink!(4, index as i64));
        let shown = marked_page(&palette, &reversed(&order));
        shown.check_prints().unwrap();
        let html = shown.html();
        assert!(html.contains("⋯ 472 more in this order"), "{html}");
        let prefix = (0..128)
            .map(|port| path(&port.to_string()))
            .collect::<Vec<_>>();
        assert_ordered(
            &html,
            &prefix.iter().map(String::as_str).collect::<Vec<_>>(),
        );
        for port in [128, 129, 130, 599] {
            assert!(!html.contains(&path(&port.to_string())), "{port}: {html}");
        }
    }

    #[test]
    fn declined_callbacks_of_oversized_reordered_calls_run_once() {
        let tensor = [SPENSO_TAG.tensor.as_str()];
        let (declined, calls) = counted(
            wrap_symbol!("structured_tests::declined_wide"),
            &tensor,
            |_| None,
        );
        let wide = (0..600)
            .fold(FunctionBuilder::new(declined), |call, index| {
                call.add_arg(mink!(4, index as i64))
            })
            .finish();
        let order = (0..600).rev().collect::<Vec<_>>();
        let context = reversed(&order);
        let settings = SpensoPrintSettings::typst();
        // Ordinary flat output keeps the complete call instead of the rejected notation.
        for options in [
            RenderOptions::new(),
            RenderOptions::latex(),
            RenderOptions::typst(),
        ] {
            calls.store(0, Ordering::Relaxed);
            let options = with_settings(options, settings, "ports");
            let output = Render::new(scoped_options(&options))
                .with_print(|atom, print| structured_print(atom, print.options(), &context))
                .format(&wide)
                .unwrap();
            assert!(output.contains("declined"), "{output}");
            assert!(!output.contains('⋯'), "{output}");
            assert_eq!(calls.load(Ordering::Relaxed), 1, "{output}");
        }
        // Strict flat output reports the oversized notation, and does not offer it to the
        // declining callback again.
        for options in [
            RenderOptions::new(),
            RenderOptions::latex(),
            RenderOptions::typst(),
        ] {
            calls.store(0, Ordering::Relaxed);
            let options = with_settings(options, settings, "ports");
            let rejection = strict(&wide, &options, &context)
                .expect_err("strict output must report the oversized notation");
            assert!(rejection.path.is_empty(), "{rejection}");
            assert_eq!(calls.load(Ordering::Relaxed), 1, "{rejection}");
        }
    }

    #[test]
    fn the_last_page_fallback_shortens_an_oversized_head() {
        let tensor = [SPENSO_TAG.tensor.as_str()];
        let long = "a".repeat(4050);
        let (head, calls) = counted(
            wrap_symbol!(format!("structured_tests::{long}")),
            &tensor,
            |_| None,
        );
        let call = |rank: usize| {
            (0..rank)
                .fold(FunctionBuilder::new(head), |call, index| {
                    call.add_arg(mink!(4, index as i64))
                })
                .finish()
        };
        let order = (0..1100).rev().collect::<Vec<_>>();
        calls.store(0, Ordering::Relaxed);
        let shown = marked_page(&call(1100), &reversed(&order));
        shown.check_prints().unwrap();
        let html = shown.html();
        assert!(html.len() < MAX_PAGE_MARKUP, "{}", html.len());
        assert!(!html.contains(&long[..MAX_FALLBACK_NAME + 1]), "{html}");
        assert!(html.contains('…'), "{html}");
        assert!(html.contains("⋯ 1100 arguments, reordered"), "{html}");
        assert!(!html.contains(&path("0")), "{html}");
        assert_eq!(calls.load(Ordering::Relaxed), 1);
    }

    #[test]
    fn larger_tensors_become_calls_or_report_their_size() {
        let settings = SpensoPrintSettings::typst();
        let options = with_settings(RenderOptions::new(), settings, "ports");
        let order = (0..1100).rev().collect::<Vec<_>>();
        let slot = |index| mink!(4, variable(&format!("x{index}z")));
        // Beyond the nodes of one template, the arguments are listed in order.
        for rank in [600, 1100] {
            let tensor = ranked(rank, slot);
            for output in flat(&tensor, settings, "ports") {
                assert!(output.starts_with("T("), "{output}");
                assert_ordered(&output, &["x0z", "x1z", &format!("x{}z", rank - 1)]);
            }
            let page_options = MathMlPageOptions::new().limit(10);
            let first = page(&tensor, settings, "ports", page_options, &DEFAULT);
            first.check_prints().unwrap();
            assert_eq!((first.end, first.total), (10, rank));
            assert_ordered(&first.html(), &["<mi>T</mi>", "<mo>(</mo>", &path("9")]);
        }
        let palette = ranked(400, |index| mink!(4, index as i64 + 1000));
        let listed = strict(&palette, &options, &reversed(&order[700..])).unwrap();
        assert!(listed.starts_with("T("), "{listed}");
        let in_order = strict(&palette, &options, &DEFAULT).unwrap();
        let separated = |output: &str| {
            output[2..output.len() - 1]
                .split(',')
                .map(str::to_owned)
                .collect::<Vec<_>>()
        };
        let mut restored = separated(&listed);
        restored.reverse();
        assert_eq!(restored, separated(&in_order));
        // An order that no template can show is rejected, never silently dropped.
        for (rank, reason) in [
            (600, "display template exceeds 32 levels or 1024 nodes"),
            (1100, "use arguments() for large argument lists"),
        ] {
            let tensor = ranked(rank, slot);
            let context = reversed(&order[1100 - rank..]);
            let expected = PrintRejection {
                path: Vec::new(),
                reason,
            };
            assert_eq!(strict(&tensor, &options, &context), Err(expected.clone()));
            let mathml = with_settings(RenderOptions::mathml(), settings, "ports");
            assert_eq!(export(&tensor, &mathml, &context), Err(expected.clone()));
            let page_options = MathMlPageOptions::new().limit(10);
            let shown = page(&tensor, settings, "ports", page_options, &context);
            assert_eq!(shown.check_prints(), Err(expected));
            assert!(shown.html().contains(&path("9")));
        }
        // The same holds for index aliases, including their ordinary output.
        let alias = |_: Symbol, _: AtomView<'_>| Some(P::text("a"));
        let aliased = StructuredPrintContext {
            index_resolver: Some(&alias),
            argument_order: None,
            ..DEFAULT
        };
        for rank in [600, 1100] {
            assert!(strict(&ranked(rank, slot), &options, &aliased).is_err());
        }
        // The path of a rejection leads to the tensor that requested it.
        let nested = function!(symbol!("structured_tests::f"), 1, ranked(600, slot));
        assert_eq!(
            strict(&nested, &options, &aliased).map_err(|rejection| rejection.path),
            Err(vec![1])
        );
    }

    #[test]
    fn open_axis_descriptions_do_not_depend_on_the_terminal() {
        // Symbolica reads this variable once per process.
        if env::var("SYMBOLICA_COLOR").as_deref() != Ok("1") {
            let test = thread::current().name().unwrap().to_owned();
            let status = Command::new(env::current_exe().unwrap())
                .args([test.as_str(), "--exact"])
                .env("SYMBOLICA_COLOR", "1")
                .status()
                .unwrap();
            assert!(status.success());
            return;
        }
        let dimension = variable("n") + 4;
        assert!(dimension.to_string().contains('\u{1b}'));
        let port = function!(LibraryRep::from(Minkowski {}).symbol(), dimension);
        let html = mathml(&function!(tensor!("T"), port));
        assert!(html.contains("title=\"Unresolved axis 0"), "{html}");
        assert!(!html.contains('\u{1b}') && !html.contains("[0m"), "{html}");
    }

    #[test]
    fn open_axes_are_bounded_before_they_are_built() {
        // Descriptions of open axes count towards the fixed MathML markup.
        for (rank, described) in [(8, true), (40, false), (200, false)] {
            let options = MathMlPageOptions::new();
            let settings = SpensoPrintSettings::typst();
            let tensor = ranked(rank, |_| mink!(4));
            let shown = page(&tensor, settings, "ports", options, &DEFAULT);
            if rank <= 40 {
                shown.check_prints().unwrap();
                assert_eq!(shown.html().matches('□').count(), rank);
            }
            assert_eq!(shown.html().contains("data-spenso-open-axis"), described);
        }
        let name = "long".repeat(200);
        let long = mink!(Dimension::Symbolic(
            symbol!(format!("structured_tests::{name}")).into()
        ));
        let wide = (0..400).fold(Atom::Zero, |sum, index| {
            sum + variable(&format!("w{index}"))
        });
        let wide = function!(LibraryRep::from(Minkowski {}).symbol(), wide);
        for port in [long, wide] {
            let html = mathml(&function!(tensor!("T"), port));
            assert!(html.contains("spenso::mink(…)"), "{html}");
            assert!(!html.contains("longlong") && !html.contains("w7"), "{html}");
        }
    }

    #[test]
    fn long_vector_labels_are_one_range() {
        // Many vector labels are one range, so their dot product stays compact.
        let labels = (0..200).fold(FunctionBuilder::new(vector!("p")), |vector, label| {
            vector.add_arg(label)
        });
        let vector = labels.add_arg(mink!(4)).finish();
        let dot = function!(SPENSO_TAG.dot, vector, function!(vector!("q"), mink!(4)));
        let [plain, ..] = flat(&dot, SpensoPrintSettings::typst(), "ports");
        assert!(
            plain.starts_with("p(0 1 2") && plain.ends_with("199)·q"),
            "{plain}"
        );
    }

    #[test]
    fn huge_vectors_are_classified_without_collecting_their_labels() {
        let huge = |before: usize, after: usize| {
            (0..before)
                .map(Atom::num)
                .chain([mink!(4)])
                .chain((before..before + after).map(Atom::num))
                .fold(FunctionBuilder::new(vector!("p")), |vector, argument| {
                    vector.add_arg(argument)
                })
                .finish()
        };
        let momentum = function!(vector!("q"), mink!(4));
        let settings = SpensoPrintSettings::typst();
        let options = with_settings(RenderOptions::new(), settings, "ports");
        let size = |layout: &P| format!("{layout:?}").len();
        for (before, after) in [(50_000, 0), (0, 50_000), (3, 50_000), (50_000, 3)] {
            let vector = huge(before, after);
            let count = before + after;
            for atom in [
                function!(SPENSO_TAG.dot, &vector, &momentum),
                gamma(vector.clone()),
            ] {
                let layout = structured_print(atom.as_view(), &options, &DEFAULT);
                let Some(PrintOutput::Owned(layout)) = layout else {
                    panic!("a vector has a layout");
                };
                assert!(size(&layout) < 4000, "{layout:?}");
            }
            let dot = function!(SPENSO_TAG.dot, &vector, &momentum);
            // Only ranges and positions within Symbolica's limits are displayed.
            let printed = strict(&dot, &options, &DEFAULT);
            if (before, after) == (50_000, 3) {
                assert_eq!(
                    printed.unwrap_err().reason,
                    "use arguments() for large argument lists"
                );
                continue;
            }
            let printed = printed.unwrap();
            // Symbolica orders the two vectors.
            assert!(printed.contains("p(0 1 2 3"));
            assert!(printed.contains(&format!(" {})", count - 1)));
            let shown = page(&dot, settings, "ports", MathMlPageOptions::new(), &DEFAULT);
            shown.check_prints().unwrap();
            assert!(shown.is_partial());
        }
        // Neither side of the port fits, which Symbolica reports.
        let middle = function!(SPENSO_TAG.dot, huge(50_000, 50_000), &momentum);
        let layout = structured_print(middle.as_view(), &options, &DEFAULT);
        let Some(PrintOutput::Owned(layout)) = layout else {
            panic!("a vector has a layout");
        };
        assert_eq!(layout.validate(), Err(*OVERSIZED));
        let few = function!(SPENSO_TAG.dot, huge(1, 2), &momentum);
        let few = strict(&few, &options, &DEFAULT).unwrap();
        assert!(few.contains("p_(0,1,2)"), "{few}");
    }

    #[test]
    fn supplied_vector_dimensions_are_never_abbreviated() {
        let name = "dimension".repeat(150);
        let long = |name: &str| {
            let dimension = symbol!(format!("structured_tests::{name}"));
            mink!(Dimension::Symbolic(dimension.into()))
        };
        let wide = (0..700).fold(Atom::Zero, |sum, index| {
            sum + variable(&format!("d{index}z"))
        });
        let wide = function!(LibraryRep::from(Minkowski {}).symbol(), wide);
        let settings = qualified_settings();
        let supplied = |port: &Atom| function!(tensor!("T"), function!(vector!("p"), port));
        for (port, expected) in [
            (long(&name), vec![name.clone()]),
            (wide, (0..700).map(|index| format!("d{index}z")).collect()),
        ] {
            let atom = supplied(&port);
            for options in [
                RenderOptions::new(),
                RenderOptions::latex(),
                RenderOptions::typst(),
                RenderOptions::mathml(),
            ] {
                let options = with_settings(options, settings, "ports");
                let output = if options.mode.is_mathml() {
                    export(&atom, &options, &DEFAULT)
                } else {
                    strict(&atom, &options, &DEFAULT)
                }
                .unwrap();
                for part in &expected {
                    assert!(output.contains(part.as_str()), "missing {part}");
                }
                for omission in ["…", "⋯", r"\ldots", "dots.h", "..."] {
                    assert!(!output.contains(omission), "{omission}");
                }
            }
            // The interactive page reports its markup limit and keeps the call.
            let options = MathMlPageOptions::new();
            let shown = page(&atom, settings, "ports", options, &DEFAULT);
            if shown.check_prints().is_err() {
                assert!(shown.html().contains(&path("0")));
            }
            // Only the description of an open axis may be abbreviated.
            assert!(!shown.html().contains("<mi>…</mi>"));
        }
    }

    #[test]
    fn primed_heads_never_collide_with_a_later_superscript() {
        let component_labels = &[COMPONENT_LABELS_SUBSCRIPT_TAG];
        let source = register(wrap_symbol!("structured_tests::primed"), component_labels);
        let accent = register(wrap_symbol!("structured_tests::accent"), component_labels);
        let named = register(
            wrap_symbol!("structured_tests::primed_name"),
            component_labels,
        );
        for (symbol, latex, mathml) in [
            (source, "f'", "<mi>f</mi><mo>′</mo>"),
            (
                accent,
                r"\tilde{A}'",
                "<mover><mi>A</mi><mo>~</mo></mover><mo>′</mo>",
            ),
        ] {
            let text = |source: &str| Some(DisplayText::new(source).unwrap());
            Notation {
                text: TextOverrides {
                    plain: text("f'"),
                    latex: text(latex),
                    typst: text("f'"),
                },
                mathml: Some(MathMlSubset::parse(mathml).unwrap()),
                ..Notation::default()
            }
            .register(symbol)
            .unwrap();
        }
        Notation {
            head: Some(IndexDisplay::symbol("f'").unwrap()),
            ..Notation::default()
        }
        .register(named)
        .unwrap();
        let (upper, lower) = (mink!(4, variable("a")), dind!(lor!(4, variable("b"))));
        for (symbol, head) in [(source, "f'"), (accent, r"\tilde{A}'"), (named, "f'")] {
            let call = |arguments: &[&Atom]| {
                arguments
                    .iter()
                    .fold(FunctionBuilder::new(symbol), |call, argument| {
                        call.add_arg(*argument)
                    })
                    .finish()
            };
            // A subscript ends a prime in LaTeX, so a later exponent needs the group.
            for (atom, plain, latex) in [
                (Atom::var(symbol), "f'", "@"),
                (Atom::var(symbol).pow(2), "f'^2", "@^{2}"),
                (call(&[&upper]), "f'^(a)", "@^{a}"),
                (call(&[&upper]).pow(2), "(f'^(a))^2", "(@^{a})^{2}"),
                (call(&[&lower]), "f'_(b)", "{@}_{b}"),
                (call(&[&lower]).pow(2), "f'_(b)^2", "{@}_{b}^{2}"),
                (call(&[&upper, &lower]), "f'^(a)_(b)", "@^{a}{}_{b}"),
                (call(&[&lower, &upper]), "f'_(b)^(a)", "{@}_{b}{}^{a}"),
                (
                    call(&[&Atom::num(3), &function!(AIND_SYMBOLS.cind, 0)]),
                    "f'_(3)^(0)",
                    "{@}_{3}^{0}",
                ),
            ] {
                let printed = flat(&atom, SpensoPrintSettings::typst(), "ports");
                assert_eq!(printed[0], plain);
                assert_eq!(printed[1], latex.replace('@', head));
                // Primes are attachments of their symbol in Typst, beside its scripts.
                let primed = printed[2].replace("\"f'\"", "f'");
                assert!(primed.trim_start_matches('(').starts_with("f'"), "{primed}");
                let html = mathml(&atom);
                assert!(
                    html.contains("<mo>′</mo>") || html.contains("f&#39;"),
                    "{html}"
                );
            }
        }
    }

    #[test]
    fn external_notation_owns_its_symbol_in_every_context() {
        let templated = symbol!(
            "structured_tests::templated",
            print = P::text("k").vec(),
            tags = [&SPENSO_TAG.tensor, &SPENSO_TAG.rank1]
        );
        let callable = SymbolBuilder::new(wrap_symbol!("structured_tests::callable"))
            .with_tags([&SPENSO_TAG.tensor, &SPENSO_TAG.rank1])
            .with_print_output(|_, _| Some(P::text("c").hat()))
            .build()
            .unwrap();
        Notation {
            custom_print: true,
            ..Notation::default()
        }
        .register(callable)
        .unwrap();
        let options = with_settings(
            RenderOptions::latex(),
            SpensoPrintSettings::typst(),
            "ports",
        );
        for (symbol, latex) in [(templated, r"\vec{k}"), (callable, r"\hat{c}")] {
            let vector = function!(symbol, mink!(4));
            for atom in [Atom::var(symbol), vector.clone()] {
                let layout = structured_print(atom.as_view(), &options, &DEFAULT);
                assert!(layout.is_none());
                assert_eq!(atom.render().with(&options).to_string(), latex);
            }
            // The shorthand for a contraction would drop part of that notation.
            let dot = function!(SPENSO_TAG.dot, &vector, function!(vector!("q"), mink!(4)));
            assert!(structured_print(dot.as_view(), &options, &DEFAULT).is_none());
            let slash = gamma(vector.clone());
            assert!(slash.render().with(&options).to_string().contains(latex));
            let chain = function!(
                SPENSO_TAG.chain,
                function!(symbol, euc!(4)),
                function!(vector!("q"), euc!(4)),
                &slash
            );
            let printed = strict(&chain, &options, &DEFAULT).unwrap();
            assert!(
                printed.starts_with(&format!(r"\langle {latex}|")),
                "{printed}"
            );
            assert!(mathml(&chain).contains(&path("0")));
        }
    }

    /// A symbol that shows the custom roles around it, from the innermost one.
    fn role_probe(name: NamespacedSymbol, tags: &[&str]) -> Symbol {
        let probe = SymbolBuilder::new(name)
            .with_tags(tags)
            .with_print_output(|_, context| {
                let roles: Vec<_> = context
                    .custom_roles()
                    .map(|role| role.trim_start_matches("spenso::"))
                    .collect();
                assert_eq!(context.custom_role().is_some(), !roles.is_empty());
                Some(P::text(format!("[{}]", roles.join("<"))))
            })
            .build()
            .unwrap();
        Notation {
            custom_print: true,
            ..Notation::default()
        }
        .register(probe)
        .unwrap();
        probe
    }

    #[test]
    fn every_notation_tells_printers_where_they_are() {
        let vector = role_probe(
            wrap_symbol!("structured_tests::role_vector"),
            &[&SPENSO_TAG.tensor, &SPENSO_TAG.rank1],
        );
        let operator = Atom::var(role_probe(
            wrap_symbol!("structured_tests::role_operator"),
            &[],
        ));
        let q = vector!("q");
        let (i, j) = (euc!(4, variable("i")), euc!(4, variable("j")));
        let slash = gamma(function!(vector, mink!(4)));
        let bra = function!(vector, euc!(4));
        let dot = function!(
            SPENSO_TAG.dot,
            function!(vector, mink!(4)),
            function!(q, mink!(4))
        );
        let chain = |start: &Atom, factor: &Atom| function!(SPENSO_TAG.chain, start, &j, factor);
        let symmetrized = function!(SPENSO_TAG.trace, euc!(4), function!(*SYM, &operator));
        for (atom, expected) in [
            (operator.clone(), "[]"),
            (trace([operator.clone()]), "[trace]"),
            (symmetrized, "[trace]"),
            (chain(&i, &operator), "[chain]"),
            (dot.clone(), "[dot]"),
            (slash.clone(), "[slash]"),
            (chain(&bra, &gamma(mink!(4, 1))), "[braket]"),
            // Names nest, and each occurrence sees only the notation around it.
            (trace([slash.clone()]), "[slash<trace]"),
            (chain(&i, &slash), "[slash<chain]"),
            (trace([dot]), "[dot<trace]"),
            (trace([chain(&i, &operator)]), "[chain<trace]"),
            (trace([operator.clone()]) + &operator, "[]"),
        ] {
            for options in [
                RenderOptions::new(),
                RenderOptions::latex(),
                RenderOptions::typst(),
            ] {
                let options = with_settings(options, SpensoPrintSettings::typst(), "ports");
                let printed = strict(&atom, &options, &DEFAULT).unwrap();
                // LaTeX and Typst escape these characters, so compare the names there.
                if options.mode.is_symbolica() {
                    assert!(printed.contains(expected), "{expected}: {printed}");
                }
                for role in expected.trim_matches(['[', ']']).split('<') {
                    assert!(printed.contains(role), "{expected}: {printed}");
                }
            }
            let expected = expected.replace('<', "&lt;");
            let options = with_settings(
                RenderOptions::mathml(),
                SpensoPrintSettings::typst(),
                "ports",
            );
            let page = mathml(&atom);
            assert!(page.contains(&expected), "{expected}: {page}");
            let exported =
                expression(atom.as_view(), &options, PrintRole::Root, &|_, _| None).unwrap();
            assert!(exported.contains(&expected), "{expected}: {exported}");
        }
    }

    #[test]
    fn roles_keep_the_paths_of_the_original_factors() {
        let factor = gamma(mink!(4, 1));
        let html = mathml(&trace([factor.clone(), factor.clone()]));
        for position in ["1/0", "1/1"] {
            assert!(html.contains(&path(position)), "{html}");
        }
        let chain = function!(SPENSO_TAG.chain, euc!(4, 1), euc!(4, 2), &factor, &factor);
        let html = mathml(&chain);
        for position in ["2", "3"] {
            assert!(html.contains(&path(position)), "{html}");
        }
    }

    #[test]
    fn declining_callbacks_do_not_own_contracted_vectors() {
        let tags = [SPENSO_TAG.tensor.as_str(), SPENSO_TAG.rank1.as_str()];
        let (declining, calls) =
            counted(wrap_symbol!("structured_tests::declining"), &tags, |_| None);
        Notation {
            head: Some(IndexDisplay::symbol("h").unwrap()),
            ..Notation::default()
        }
        .register(declining)
        .unwrap();
        let options = with_settings(
            RenderOptions::latex(),
            SpensoPrintSettings::typst(),
            "ports",
        );
        let vector = function!(declining, 1, mink!(4));
        let dot = function!(SPENSO_TAG.dot, &vector, function!(vector!("q"), mink!(4)));
        assert_eq!(strict(&dot, &options, &DEFAULT).unwrap(), r"h_{1}\cdot q");
        let slash = strict(&gamma(vector), &options, &DEFAULT).unwrap();
        assert!(slash.starts_with(r"\cancel{h_{1}}"), "{slash}");
        assert_eq!(calls.load(Ordering::Relaxed), 0);
    }

    #[test]
    fn registered_heads_and_static_layouts_compose_with_indices() {
        static LAYOUT: LazyLock<P> = LazyLock::new(|| P::text("S").subscript(P::arg(0)));
        let cached = SymbolBuilder::new(wrap_symbol!("structured_tests::cached"))
            .with_print_output(|_, _| Some(&*LAYOUT))
            .build()
            .unwrap();
        let cached = function!(cached, function!(tensor!("T"), mink!(4, 1)));
        assert_flat(
            &cached,
            ["S_(T^(𝜇))", r"S_{T^{\mathit{\mu}}}", "S_(T^(italic(μ)))"],
        );
        let named = tensor!("named");
        Notation {
            head: Some(
                IndexDisplay::symbol("R")
                    .unwrap()
                    .with_top(IndexDisplay::Number(2)),
            ),
            ..Notation::default()
        }
        .register(named)
        .unwrap();
        assert_flat(
            &function!(named, mink!(4, 1)),
            [
                "(R^(2))^(𝜇)",
                r"{R^{2}}^{\mathit{\mu}}",
                r#"class("normal",R^(2))^(italic(μ))"#,
            ],
        );
        // Lower indices leave the head's own superscript open to an exponent.
        let lowered = function!(named, dind!(lor!(4, 1)));
        assert_flat(
            &lowered.pow(2),
            [
                "((R^(2))_(𝜇))^2",
                r"({R^{2}}_{\mathit{\mu}})^{2}",
                r#"(class("normal",R^(2))_(italic(μ)))^2"#,
            ],
        );
    }

    #[test]
    fn source_heads_are_atoms_only_when_they_are_one_symbol() {
        for (source, expected) in [
            ("T", Some((false, false))),
            ("T'", Some((false, false))),
            ("★", Some((false, false))),
            ("q\u{20d7}", Some((false, false))),
            (r"\gamma", Some((false, false))),
            (r"\mathcal{A}", Some((false, false))),
            (r"\mathcal{A}_{i+1}", Some((true, false))),
            (r"\mathbb{P}^{+}", Some((true, true))),
            (r"\mathbb{P}^+", Some((true, true))),
            (r#"upright("A")"#, Some((false, false))),
            ("ℙ_p", Some((true, false))),
            ("attach(T,b:0)", Some((true, true))),
            ("A+B", None),
            ("A - B", None),
            ("A B", None),
            ("2x", None),
            ("(A+B)/2", None),
            (r"\frac{A}{B}", None),
            (r"\mathrm{A+B}", None),
            (r"\alpha\beta", None),
            (r#"upright("A+B")"#, None),
            ("f(x,y)", None),
            ("T^", None),
            ("{T", None),
            ("", Some((false, false))),
        ] {
            let scripts = SourceScripts::of(source);
            let scripts = scripts.map(|scripts| (scripts.scripted, scripts.raised));
            assert_eq!(scripts, expected, "{source}");
        }
    }

    #[test]
    fn registered_source_heads_are_fenced_when_they_are_compound() {
        let register_source = |symbol, [plain, latex, typst, mathml]: [&str; 4]| {
            let text = |source: &str| Some(DisplayText::new(source).unwrap());
            Notation {
                text: TextOverrides {
                    plain: text(plain),
                    latex: text(latex),
                    typst: text(typst),
                },
                mathml: Some(MathMlSubset::parse(mathml).unwrap()),
                ..Notation::default()
            }
            .register(symbol)
            .unwrap();
        };
        let sum = tensor!("source_sum");
        register_source(sum, ["A+B", "A+B", "A+B", "<mi>A</mi><mo>+</mo><mi>B</mi>"]);
        let index = mink!(4, variable("mu"));
        assert_flat(&Atom::var(sum), ["A+B", "A+B", "A+B"]);
        assert_flat(&Atom::var(sum).pow(2), ["(A+B)^2", "(A+B)^{2}", "(A+B)^2"]);
        assert_flat(
            &function!(sum, &index),
            ["(A+B)^(mu)", "(A+B)^{mu}", r#"(A+B)^("mu")"#],
        );
        // Arguments and coordinates apply to the sum as a whole, too.
        let compact = SpensoPrintSettings::compact();
        for output in flat(&function!(sum, 3, &index), compact, "ports") {
            assert!(output.starts_with("(A+B)(3)"), "{output}");
        }
        for output in flat(&function!(sum, &index), compact, "call") {
            assert!(output.starts_with("(A+B)("), "{output}");
        }
        let component = function!(sum, 3, function!(AIND_SYMBOLS.cind, 0));
        for output in flat(&component, SpensoPrintSettings::typst(), "ports") {
            assert!(output.starts_with("(A+B)(3)"), "{output}");
        }
        for atom in [Atom::var(sum).pow(2), function!(sum, &index)] {
            assert_ordered(
                &mathml(&atom),
                &["<mo>(</mo>", "<mi>A</mi>", "<mi>B</mi>", "<mo>)</mo>"],
            );
        }
        assert!(!mathml(&Atom::var(sum)).contains("<mo>(</mo>"));
        // A script of the head itself only needs a fence below an exponent.
        let raised = tensor!("source_raised");
        register_source(
            raised,
            ["R^2", "R^{2}", "R^2", "<msup><mi>R</mi><mn>2</mn></msup>"],
        );
        assert_flat(
            &Atom::var(raised).pow(2),
            ["(R^2)^2", "(R^{2})^{2}", "(R^2)^2"],
        );
        assert_flat(
            &function!(raised, &index),
            [
                "(R^2)^(mu)",
                "{R^{2}}^{mu}",
                r#"class("normal",R^2)^("mu")"#,
            ],
        );
        assert!(!mathml(&function!(raised, &index)).contains("<mo>(</mo>"));
        assert!(mathml(&Atom::var(raised).pow(2)).contains("<mo>(</mo>"));
    }

    #[test]
    fn derivatives_keep_the_notation_of_their_head() {
        let head = tensor!("named_function");
        Notation {
            head: Some(IndexDisplay::symbol("H").unwrap()),
            ..Notation::default()
        }
        .register(head)
        .unwrap();
        let x = variable("x");
        let applied = function!(head, mink!(4, variable("mu")));
        for (argument, scripted) in [(Atom::var(head), false), (applied, true)] {
            let derivative = function!(Symbol::DERIVATIVE, 1, argument, &x);
            for options in [
                RenderOptions::new(),
                RenderOptions::latex(),
                RenderOptions::typst(),
                RenderOptions::mathml(),
            ] {
                let options = with_settings(options, SpensoPrintSettings::typst(), "ports");
                let output = strict(&derivative, &options, &DEFAULT).unwrap();
                assert!(output.contains('H'), "{output}");
                assert!(!output.contains("named_function"), "{output}");
                assert_eq!(output.contains("mu"), scripted, "{output}");
            }
        }
    }

    #[test]
    fn every_construct_follows_the_settings_of_the_printer() {
        let invalid = with_settings(
            SpensoPrintSettings::typst_options(),
            SpensoPrintSettings::typst(),
            "unknown",
        );
        let lossless = SpensoPrintSettings::typst_options().lossless_floats(true);
        for (name, atom) in constructs() {
            for options in [
                &RenderOptions::new(),
                &RenderOptions::latex(),
                &RenderOptions::file(),
                &invalid,
                &lossless,
            ] {
                assert!(declines(&atom, options), "{name}");
            }
            assert!(!declines(&atom, &RenderOptions::typst()), "{name}");
            assert!(!declines(&atom, &RenderOptions::mathml()), "{name}");
        }
    }

    #[test]
    fn unsupported_shapes_and_modes_keep_the_ordinary_printer() {
        let (p, q) = (vector!("p"), vector!("q"));
        let tensor = function!(tensor!("T"), mink!(4, 1));
        // Plain and LaTeX output opt into tensor notation, Typst and MathML always use it.
        assert!(declines(&tensor, &RenderOptions::new()));
        assert!(declines(&tensor, &RenderOptions::latex()));
        assert!(!declines(&tensor, &RenderOptions::typst()));
        assert!(!declines(&tensor, &RenderOptions::mathml()));
        let options = SpensoPrintSettings::typst_options();
        let unknown = with_settings(options.clone(), SpensoPrintSettings::typst(), "unknown");
        assert!(declines(&tensor, &unknown));
        let a = variable("a");
        let malformed = [
            a.clone(),
            &a + &tensor,
            // A contraction needs two equal spaces without orientation.
            function!(
                SPENSO_TAG.dot,
                function!(p, mink!(4)),
                function!(q, mink!(5))
            ),
            function!(SPENSO_TAG.dot, function!(p, lor!(4)), function!(q, lor!(4))),
            function!(SPENSO_TAG.dot, &a, &a),
            function!(SPENSO_TAG.chain, &a),
            function!(SPENSO_TAG.trace, euc!(4), &a),
            function!(ETS.metric, mink!(4, 1), euc!(4, 1)),
            function!(tensor!("T"), Atom::var(SPENSO_TAG.chain_in), mink!(4, 1)),
        ];
        for atom in malformed {
            assert!(declines(&atom, &options), "{atom}");
        }
    }

    #[test]
    fn ordered_trace_prints_with_reading_point_bar() {
        let p = vector!("p");
        let ordered = shadowing::trace_ordered(
            euc!(4),
            [
                function!(
                    builtin!("gamma5"),
                    Atom::var(SPENSO_TAG.chain_in),
                    Atom::var(SPENSO_TAG.chain_out)
                ),
                gamma(function!(p, mink!(4))),
            ],
        );
        assert_flat(
            &ordered,
            [
                "Tr(| γ⁵*slashed(p))",
                r"\mathrm{Tr}(\mid \gamma_{5} \cancel{p})",
                r#"upright("Tr")(bar.v γ_5 cancel(p))"#,
            ],
        );
        let mathml_options = with_settings(
            RenderOptions::mathml(),
            SpensoPrintSettings::typst(),
            "ports",
        );
        let mathml = export(&ordered, &mathml_options, &DEFAULT)
            .unwrap_or_else(|rejection| panic!("{rejection}"));
        assert!(mathml.contains("<mo>|</mo>"), "mathml: {mathml}");
    }

    #[test]
    fn larin_pseudoscalar_separates_dimension_from_spinor_indices() {
        let pseudo = builtin!("larin_pseudoscalar");
        let dim_d = variable("d");
        let with_dim = qualified_settings();
        let without_dim = SpensoPrintSettings::typst();

        for (dim, plain_dim, latex_dim, typst_dim) in [
            (dim_d.clone(), "d", "d", "d"),
            (Atom::num(4), "4", "4", "4"),
        ] {
            let open = function!(pseudo, &dim, euc!(4, variable("i")), euc!(4, variable("j")));
            let [plain, latex, typst] = flat(&open, with_dim, "ports");
            assert!(
                plain.starts_with(&format!("γ_(5,L)({plain_dim})")),
                "plain: {plain}"
            );
            assert!(
                latex.starts_with(&format!(r"\gamma_{{5,L}}({latex_dim})")),
                "latex: {latex}"
            );
            assert!(
                typst.contains(&format!("γ_(5,L)({typst_dim})")),
                "typst: {typst}"
            );

            let [plain_no_dim, latex_no_dim, typst_no_dim] = flat(&open, without_dim, "ports");
            assert!(
                !plain_no_dim.contains(&format!("({plain_dim})")),
                "plain: {plain_no_dim}"
            );
            assert!(plain_no_dim.starts_with("γ_(5,L)"), "plain: {plain_no_dim}");
            assert!(
                !latex_no_dim.contains(&format!("({latex_dim})")),
                "latex: {latex_no_dim}"
            );
            assert!(
                !typst_no_dim.contains(&format!("({typst_dim})")),
                "typst: {typst_no_dim}"
            );

            let in_trace = trace([function!(
                pseudo,
                &dim,
                Atom::var(SPENSO_TAG.chain_in),
                Atom::var(SPENSO_TAG.chain_out)
            )]);
            let [tr_plain, tr_latex, tr_typst] = flat(&in_trace, with_dim, "ports");
            assert!(
                tr_plain.contains(&format!("γ_(5,L)({plain_dim})")),
                "plain: {tr_plain}"
            );
            assert!(
                tr_latex.contains(&format!(r"\gamma_{{5,L}}({latex_dim})")),
                "latex: {tr_latex}"
            );
            assert!(
                tr_typst.contains(&format!("γ_(5,L)({typst_dim})")),
                "typst: {tr_typst}"
            );

            let [tr_plain_no, tr_latex_no, tr_typst_no] = flat(&in_trace, without_dim, "ports");
            assert_eq!(tr_plain_no, "Tr(γ_(5,L))");
            assert_eq!(tr_latex_no, r"\mathrm{Tr}(\gamma_{5,L})");
            assert_eq!(tr_typst_no, r#"upright("Tr")(γ_(5,L))"#);

            let mathml_options = with_settings(RenderOptions::mathml(), with_dim, "ports");
            let mathml = export(&in_trace, &mathml_options, &DEFAULT)
                .unwrap_or_else(|rejection| panic!("{rejection}"));
            assert!(
                mathml.contains("<mo>(</mo>") && mathml.contains("<mo>)</mo>"),
                "mathml: {mathml}"
            );
        }

        // Bare spinor names without representation map positions 1 and 2 to
        // bottom indices and keep position 0 as the dimension parameter.
        let bare = function!(pseudo, &dim_d, variable("i"), variable("j"));
        let [bare_plain, bare_latex, bare_typst] = flat(&bare, with_dim, "ports");
        assert!(
            bare_plain.contains("γ_(5,L)(d)_(i,j)"),
            "plain: {bare_plain}"
        );
        assert!(
            bare_latex.contains(r"\gamma_{5,L}(d)_{i\,j}"),
            "latex: {bare_latex}"
        );
        assert!(
            bare_typst.contains("γ_(5,L)(d)_(i thin j)")
                || bare_typst.contains(r#"class("normal",γ_(5,L)(d))_(i thin j)"#),
            "typst: {bare_typst}"
        );
    }
}
