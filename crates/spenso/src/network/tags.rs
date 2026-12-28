use crate::shadowing::symbolica_utils::{SpensoPrintBackend, SpensoPrintSettings};
use crate::structure::abstract_index::AIND_SYMBOLS;
use crate::structure::representation::{IndexRow, RepresentationClass, RepresentationMetadata};
use crate::structure::slot::{SlotMatch, SlotMatcher};
use std::ops::Range;
use symbolica::atom::representation::FunView;
use symbolica::atom::{
    Atom, AtomCore, AtomOrView, AtomView, FunctionBuilder, NamespacedSymbol, Symbol,
    SymbolAttribute, SymbolBuilder,
};
use symbolica::coefficient::CoefficientView;
use symbolica::printer::mathml::MathMlLimits;
use symbolica::printer::{
    PrintContext, PrintOutput, PrintRole, PrintUserData, PrinterOrder, Render, RenderOptions,
};
use symbolica::{symbol, tag};
use symbolica_notation::{MathMl, Notation};

mod derived_head;
pub mod mathml;
mod notation;
pub mod roles;
pub mod structured;

use notation::index_label;
pub use notation::{HeadSource, index_argument, index_display_fragment, tensor_print};

/// Component labels that identify indexed objects, rather than function arguments.
pub const COMPONENT_LABELS_SUBSCRIPT_TAG: &str = "spenso::component-labels:subscript";

/// Resolve a process-local head without reading serialized presentation tags.
pub fn tensor_head_print(symbol: Symbol, backend: SpensoPrintBackend) -> Option<String> {
    let notation = Notation::lookup(symbol).expect("notation registry must not be poisoned")?;
    let text = match backend {
        SpensoPrintBackend::Plain => &notation.text.plain,
        SpensoPrintBackend::Latex => &notation.text.latex,
        SpensoPrintBackend::Typst => &notation.text.typst,
    };
    text.as_ref()
        .map(|text| match backend {
            SpensoPrintBackend::Plain => text.as_str().to_owned(),
            SpensoPrintBackend::Latex => text.to_latex_source(),
            SpensoPrintBackend::Typst => text.to_typst_source(),
        })
        .or_else(|| {
            notation.head.as_ref().map(|head| match backend {
                SpensoPrintBackend::Typst => head.to_typst_source(),
                SpensoPrintBackend::Plain => head.to_native_string(),
                SpensoPrintBackend::Latex => head.to_latex_source(),
            })
        })
}

/// Whether a printer owns a complete leaf instead of delegating to Spenso.
///
/// This is the single place that decides between a symbol's own notation and
/// tensor notation:
///
/// - A static template, from `print = PrintFragment` in `symbol!` or
///   [`vector_symbol!`](crate::vector_symbol), always owns its leaf. It never
///   re-enters Spenso because Symbolica excludes callbacks beside it.
/// - A callback on a scalar symbol always owns its leaf.
/// - A callback on a tagged tensor, index or representation is assumed to delegate
///   back into Spenso, as [`tensor_print`] does. If it draws the complete leaf
///   itself, register [`Notation::custom_print`] for the symbol as well. Otherwise
///   tensor notation replaces it inside dots, slashes, chains and tensor ports.
///
/// See [`tensor_custom_print`] for invocation through this predicate.
///
/// # Examples
///
/// ```
/// use spenso::network::tags;
/// use spenso::{tensor_symbol, vector_symbol};
/// use symbolica::prelude::*;
/// use symbolica_notation::Notation;
///
/// let momentum = symbol!("custom_print_doc::k", print = PrintFragment::text("k").vec());
/// assert!(tags::tensor_has_custom_print(momentum));
/// assert!(!tags::tensor_has_custom_print(tensor_symbol!("custom_print_doc::T")));
///
/// // A callback on a tagged vector needs an explicit ownership flag.
/// let callable = vector_symbol!(
///     "custom_print_doc::p",
///     print = |_, _| Some(PrintFragment::raw("P"))
/// );
/// assert!(!tags::tensor_has_custom_print(callable));
/// Notation { custom_print: true, ..Notation::default() }.register(callable)?;
/// assert!(tags::tensor_has_custom_print(callable));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn tensor_has_custom_print(symbol: Symbol) -> bool {
    Notation::has_custom_print(symbol).expect("notation registry must not be poisoned")
        || symbol.get_display().is_some()
        || (symbol.get_print_function().is_some()
            && !symbol.has_tag("spenso::tensor")
            && !symbol.has_tag("spenso::index")
            && !symbol.has_tag("spenso::representation")
            && ![
                SPENSO_TAG.dot,
                SPENSO_TAG.chain,
                SPENSO_TAG.trace,
                SPENSO_TAG.bracket,
                AIND_SYMBOLS.dind,
            ]
            .contains(&symbol))
}

/// A callable or static template owns the complete tensor display; `None` defers
/// to tensor notation. In every output mode, `None` is returned when
/// - a callable declines the atom or returns a layout that does not fit it,
/// - a static template does not fit the atom, for example because an argument that it
///   shows is missing, or
/// - the options request lossless floats. Such text is read back, so Symbolica ignores
///   templates there.
///
/// MathML output keeps every term of a template's arguments, instead of the interactive
/// preview. The `role` is the position of the atom in a larger expression, for example a
/// power base.
///
/// # Examples
///
/// ```
/// use spenso::network::tags;
/// use symbolica::prelude::*;
///
/// let momentum = symbol!("custom_print_doc::q", print = PrintFragment::text("q").vec());
/// let latex = tags::tensor_custom_print(
///     Atom::var(momentum).as_view(), &RenderOptions::latex(), PrintRole::Root,
/// );
/// assert_eq!(latex.as_deref(), Some(r"\vec{q}"));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn tensor_custom_print(
    atom: AtomView<'_>,
    options: &RenderOptions,
    role: PrintRole,
) -> Option<String> {
    let symbol = match atom {
        AtomView::Fun(function) => function.get_symbol(),
        AtomView::Var(variable) => variable.get_symbol(),
        _ => return None,
    };
    if options.numbers.lossless_floats || !tensor_has_custom_print(symbol) {
        return None;
    }
    let options = structured::unscoped_options(options)
        .into_owned()
        .printer_order(PrinterOrder::ScopedFirst);
    let output = symbol.print_output(atom, PrintContext::new(&options).with_role(role))?;
    let layout = match &output {
        PrintOutput::Owned(layout) => layout,
        PrintOutput::Borrowed(layout) => layout,
        PrintOutput::Shared(layout) => layout,
    };
    // Symbolica would otherwise show the ordinary call.
    layout.validate_for(atom).ok()?;
    if options.mode.is_mathml() && symbol.get_display().is_some() {
        return mathml::expression(atom, &options, role, &|_, _| None).ok();
    }
    // The atom itself is printed first and has its layout, so its callable runs once.
    let mut output = Some(output);
    let mut render = Render::new(options)
        .in_role(role)
        .with_print(|_, _| output.take());
    if !render.options().mode.is_mathml() {
        return render.format(&atom).ok();
    }
    let html = render.mathml(&atom, &MathMlLimits::new()).ok()?;
    // Remove the viewer metadata, as for a static template.
    MathMl::fragment(mathml::body(&html)?.to_owned(), html.len())
}

pub struct SpensoTags {
    pub broadcast: String,
    /// Marks rank-one tensor symbols whose final argument is the tensor slot.
    ///
    /// Symbols carrying this tag must not use representation slots in earlier
    /// arguments; rank-one shorthand rewrites assume that contract.
    pub rank1: String,
    pub rank1_: Symbol,
    /// Reserved chain wiring markers registered in Spenso's Symbolica namespace.
    pub chain_in: Symbol,
    pub chain_out: Symbol,
    pub chain: Symbol,
    pub trace: Symbol,
    pub upper: String,
    pub lower: String,
    pub bracket: Symbol,
    pub pure_scalar: Symbol,
    pub scalar: Symbol,
    /// Head of the internal handles that component-sharing execution gives
    /// the definitions it introduces, until it registers the retained ones as
    /// scalar-store aliases.
    pub(crate) shared_definition: Symbol,
    pub tensor: String,
    pub tensor_: Symbol,
    pub index: String,
    pub representation: String,
    pub i_: Symbol,
    /// Scalar inner product of two compatible rank-one tensors.
    pub dot: Symbol,
    pub rep_: Symbol,
    pub self_dual: String,
    pub self_dual_: Symbol,
    pub dualizable: String,
    pub dualizable_: Symbol,
}

crate::symbolica_init_lazy_static! {
    pub static SPENSO_TAG, SPENSO_TAG_INNER: SpensoTags = SpensoTags::new;
}

pub fn scalar_store_alias(index: usize) -> Atom {
    FunctionBuilder::new(SPENSO_TAG.scalar)
        .add_arg(Atom::num(
            i64::try_from(index).expect("scalar alias index must fit in i64"),
        ))
        .finish()
}

pub fn scalar_store_alias_index(value: AtomView<'_>) -> Option<usize> {
    let AtomView::Fun(fun) = value else {
        return None;
    };
    if fun.get_symbol() != SPENSO_TAG.scalar || fun.get_nargs() != 1 {
        return None;
    }

    let AtomView::Num(index) = fun.iter().next()? else {
        return None;
    };
    match index.get_coeff_view() {
        CoefficientView::Natural(index, 1, 0, 1) => usize::try_from(index).ok(),
        _ => None,
    }
}

/// Returns the internal handle of definition `definition` introduced by the
/// component-sharing execution identified by `run`.
pub(crate) fn shared_definition(run: u64, definition: usize) -> Atom {
    FunctionBuilder::new(SPENSO_TAG.shared_definition)
        .add_arg(Atom::num(
            i64::try_from(run).expect("component-sharing run must fit in i64"),
        ))
        .add_arg(Atom::num(
            i64::try_from(definition).expect("shared definition index must fit in i64"),
        ))
        .finish()
}

/// Returns the run and definition index of an internal component-sharing
/// handle built by [`shared_definition`].
pub(crate) fn shared_definition_index(value: AtomView<'_>) -> Option<(u64, usize)> {
    let AtomView::Fun(fun) = value else {
        return None;
    };
    if fun.get_symbol() != SPENSO_TAG.shared_definition || fun.get_nargs() != 2 {
        return None;
    }
    let mut args = fun.iter();
    let run = natural_u64(args.next()?)?;
    let definition = natural_index(args.next()?)?;
    Some((run, definition))
}

fn natural_u64(index: AtomView<'_>) -> Option<u64> {
    let AtomView::Num(index) = index else {
        return None;
    };
    match index.get_coeff_view() {
        CoefficientView::Natural(index, 1, 0, 1) => u64::try_from(index).ok(),
        _ => None,
    }
}

fn natural_index(index: AtomView<'_>) -> Option<usize> {
    let AtomView::Num(index) = index else {
        return None;
    };
    match index.get_coeff_view() {
        CoefficientView::Natural(index, 1, 0, 1) => usize::try_from(index).ok(),
        _ => None,
    }
}

/// How tensor ports are arranged, selected by the `spenso.tensor_layout` option.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum TensorLayout {
    /// Attached indices, with supplied vectors as bras and kets.
    Ports,
    /// Attached indices, with supplied vectors in place of their index.
    Schoonschip,
    /// Ports in call order, each with an arrow for its variance.
    Call,
}

impl TensorLayout {
    const OPTION: &str = "spenso.tensor_layout";

    fn from_options(options: &RenderOptions) -> Option<Self> {
        match options.custom_print_mode.get(Self::OPTION) {
            Some(PrintUserData::String(layout)) => match layout.as_str() {
                "ports" => Some(Self::Ports),
                "schoonschip" => Some(Self::Schoonschip),
                "call" => Some(Self::Call),
                _ => None,
            },
            _ => Some(Self::Ports),
        }
    }

    /// MathML always presents tensors, so it needs settings without an opt-in.
    fn mathml_settings(self, options: &RenderOptions) -> SpensoPrintSettings {
        SpensoPrintSettings::presentation(options).unwrap_or_else(|| SpensoPrintSettings {
            commas: self == Self::Call,
            ..SpensoPrintSettings::typst()
        })
    }
}

fn is_chain_marker(atom: AtomView<'_>, marker: Symbol) -> bool {
    matches!(atom, AtomView::Var(variable) if variable.get_symbol() == marker)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ChainOrientation {
    Forward,
    Transposed,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct ChainMarkers {
    input: usize,
    output: usize,
    orientation: ChainOrientation,
}

/// Locate the two direct chain placeholders without imposing an argument order.
///
/// Spenso's chain materializer permits ordinary tensor arguments before,
/// between, and after the placeholders. Ambiguous factors with a missing or
/// repeated placeholder are deliberately left alone.
fn chain_markers(arguments: &[AtomView<'_>]) -> Option<ChainMarkers> {
    let mut input = None;
    let mut output = None;

    for (position, argument) in arguments.iter().enumerate() {
        if is_chain_marker(*argument, SPENSO_TAG.chain_in) {
            if input.replace(position).is_some() {
                return None;
            }
        } else if is_chain_marker(*argument, SPENSO_TAG.chain_out)
            && output.replace(position).is_some()
        {
            return None;
        }
    }

    let input = input?;
    let output = output?;
    Some(ChainMarkers {
        input,
        output,
        orientation: if input < output {
            ChainOrientation::Forward
        } else {
            ChainOrientation::Transposed
        },
    })
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum CompactPolarity {
    Bra,
    Ket,
}

#[derive(Clone, Copy)]
struct RepresentationValue<'a> {
    symbol: Symbol,
    dimension: AtomView<'a>,
    class: RepresentationClass,
    row: IndexRow,
    polarity: CompactPolarity,
}

fn representation_value(argument: AtomView<'_>) -> Option<RepresentationValue<'_>> {
    let (representation, dual) = if let AtomView::Fun(dual) = argument
        && dual.get_symbol() == AIND_SYMBOLS.dind
        && dual.get_nargs() == 1
    {
        (dual.iter().next()?, true)
    } else {
        (argument, false)
    };

    let AtomView::Fun(representation) = representation else {
        return None;
    };
    if representation.get_nargs() != 1
        || !representation
            .get_symbol()
            .has_tag(&SPENSO_TAG.representation)
    {
        return None;
    }

    let metadata = RepresentationMetadata::from_symbol(representation.get_symbol())?;
    let row = if dual && metadata.class == RepresentationClass::Dualizable {
        metadata.index_row.opposite()
    } else {
        metadata.index_row
    };
    let polarity = match metadata.class {
        RepresentationClass::Dualizable if !dual => CompactPolarity::Ket,
        RepresentationClass::SelfDual
        | RepresentationClass::InlineMetric
        | RepresentationClass::Dualizable => CompactPolarity::Bra,
    };

    Some(RepresentationValue {
        symbol: representation.get_symbol(),
        dimension: representation.iter().next()?,
        class: metadata.class,
        row,
        polarity,
    })
}

fn supplied_port(
    representation: RepresentationValue<'_>,
    backend: SpensoPrintBackend,
) -> &'static str {
    // Filled shapes retain the representation and polarity of a supplied
    // argument; unresolved AUTO positions use a hollow square instead.
    match representation.class {
        RepresentationClass::InlineMetric => match backend {
            SpensoPrintBackend::Latex => r"\blacksquare",
            _ => "■",
        },
        RepresentationClass::SelfDual => match backend {
            SpensoPrintBackend::Latex => r"\bullet",
            _ => "●",
        },
        RepresentationClass::Dualizable => match (backend, representation.polarity) {
            (SpensoPrintBackend::Typst, CompactPolarity::Bra) => "triangle.filled.r",
            (SpensoPrintBackend::Typst, CompactPolarity::Ket) => "triangle.filled.l",
            (SpensoPrintBackend::Latex, CompactPolarity::Bra) => r"\blacktriangleright",
            (SpensoPrintBackend::Latex, CompactPolarity::Ket) => r"\blacktriangleleft",
            (SpensoPrintBackend::Plain, CompactPolarity::Bra) => "▶︎",
            (SpensoPrintBackend::Plain, CompactPolarity::Ket) => "◀︎",
        },
    }
}

/// A rank-one tensor with one compact port, ready for bra/ket, slash or dot notation.
struct RankOneOperand<'a> {
    symbol: Symbol,
    call: FunView<'a>,
    representation: RepresentationValue<'a>,
    /// Position of the compact port in the vector's call.
    port: usize,
}

impl<'a> RankOneOperand<'a> {
    /// Positions of the labels before and after the port. A vector may have any
    /// number of labels, so they are never collected just to classify it.
    fn label_ranges(&self) -> [Range<usize>; 2] {
        [0..self.port, self.port + 1..self.call.get_nargs()]
    }

    fn has_labels(&self) -> bool {
        self.call.get_nargs() > 1
    }

    fn labels(&self) -> impl Iterator<Item = AtomView<'a>> + use<'a> {
        let port = self.port;
        self.call
            .iter()
            .enumerate()
            .filter(move |(position, _)| *position != port)
            .map(|(_, label)| label)
    }
}

fn rank_one_operand(atom: AtomView<'_>) -> Option<RankOneOperand<'_>> {
    let AtomView::Fun(function) = atom else {
        return None;
    };
    let symbol = function.get_symbol();
    if !symbol.has_tag(&SPENSO_TAG.tensor) || !symbol.has_tag(&SPENSO_TAG.rank1) {
        return None;
    }
    let mut representation = None;
    let mut matcher = SlotMatcher::default();
    for (position, argument) in function.iter().enumerate() {
        if tensor_slot(argument).is_some()
            || matches!(matcher.classify(argument), SlotMatch::Explicit(_))
        {
            return None;
        }
        if let Some(candidate) = representation_value(argument)
            && representation.replace((position, candidate)).is_some()
        {
            return None;
        }
    }
    let (port, representation) = representation?;
    Some(RankOneOperand {
        symbol,
        call: function,
        representation,
        port,
    })
}

#[derive(Clone, Copy)]
struct TensorSlot<'a> {
    representation: Symbol,
    dimension: AtomView<'a>,
    index: AtomView<'a>,
    row: IndexRow,
}

fn tensor_slot(index: AtomView<'_>) -> Option<TensorSlot<'_>> {
    let (slot, dual) = if let AtomView::Fun(dual) = index
        && dual.get_symbol() == AIND_SYMBOLS.dind
        && dual.get_nargs() == 1
    {
        (dual.iter().next()?, true)
    } else {
        (index, false)
    };

    let AtomView::Fun(representation) = slot else {
        return None;
    };
    if !representation
        .get_symbol()
        .has_tag(&SPENSO_TAG.representation)
        || representation.get_nargs() != 2
    {
        return None;
    }

    let mut arguments = representation.iter();
    let metadata = RepresentationMetadata::from_symbol(representation.get_symbol())?;
    let row = if dual && metadata.class == RepresentationClass::Dualizable {
        metadata.index_row.opposite()
    } else {
        metadata.index_row
    };

    Some(TensorSlot {
        representation: representation.get_symbol(),
        dimension: arguments.next()?,
        index: arguments.next()?,
        row,
    })
}

/// Whether an argument is an unresolved port: a compact representation or a slot
/// whose index is an open marker.
fn is_open_port(argument: AtomView<'_>) -> bool {
    representation_value(argument).is_some()
        || tensor_slot(argument).is_some_and(|slot| {
            matches!(slot.index, AtomView::Fun(index)
                if index.get_symbol() == AIND_SYMBOLS.openind && index.get_nargs() == 2)
        })
}

/// Whether two arguments are the ports of one metric.
///
/// Explicit indices may occupy either row. Open slots additionally need a
/// compatible contraction orientation.
fn metric_ports_match(first: AtomView<'_>, second: AtomView<'_>) -> bool {
    if let (Some(first), Some(second)) = (tensor_slot(first), tensor_slot(second)) {
        return first.representation == second.representation
            && first.dimension == second.dimension;
    }
    let mut matcher = SlotMatcher::default();
    let mut representation = |argument| {
        if tensor_slot(argument).is_none() && representation_value(argument).is_none() {
            return None;
        }
        match matcher.classify(argument) {
            SlotMatch::Explicit(slot) => Some(slot.representation()),
            _ => matcher.compact_representation(argument),
        }
    };
    representation(first)
        .zip(representation(second))
        .is_some_and(|(first, second)| first.matches(second))
}

/// Register a generic tensor or vector head, returning an equivalent existing
/// symbol when it has already been declared.
///
/// Reusing an existing symbol is essential for dynamic frontends: Symbolica
/// deliberately rejects attempts to register the same Rust callback twice.
pub fn register_tensor_symbol(
    name: NamespacedSymbol,
    attributes: Vec<SymbolAttribute>,
    rank_one: bool,
) -> Result<Symbol, String> {
    // Bootstrap before taking the registration lock: Symbolica's initializers
    // can themselves register vectors through this boundary.
    let tags = &*SPENSO_TAG;
    // The lookup and callback-bearing registration must be atomic with respect
    // to other callers of this boundary. Symbolica rejects a second callback
    // even when two concurrent declarations use this same tensor printer.
    static REGISTRATION: std::sync::Mutex<()> = std::sync::Mutex::new(());
    let _registration = REGISTRATION
        .lock()
        .expect("tensor symbol registration lock is not poisoned");
    if let Some(existing) = Symbol::get_symbol(name.clone()) {
        if !existing.has_tag(&tags.tensor)
            || existing.has_tag(&tags.rank1) != rank_one
            || existing.get_attributes() != attributes
        {
            return Err(format!(
                "symbol {} already exists with a different tensor declaration",
                existing.get_name()
            ));
        }
        return Ok(existing);
    }

    let tags = if rank_one {
        vec![tags.tensor.clone(), tags.rank1.clone()]
    } else {
        vec![tags.tensor.clone()]
    };
    SymbolBuilder::new(name)
        .with_attributes(attributes)
        .with_tags(tags)
        .with_print_output(tensor_print)
        .build()
        .map_err(|error| error.to_string())
}

/// Builds Symbolica atoms from a symbol and an optional argument list.
///
/// Spenso wildcard heads use the convention that a bare head with no arguments
/// is a variable atom, while a head with arguments is a function atom. This
/// helper keeps that convention in one place.
pub trait SymbolAtomExt {
    fn atom_with_args<'a, A>(self, args: impl IntoIterator<Item = A>) -> Atom
    where
        A: Into<AtomOrView<'a>>;
}

impl SymbolAtomExt for Symbol {
    fn atom_with_args<'a, A>(self, args: impl IntoIterator<Item = A>) -> Atom
    where
        A: Into<AtomOrView<'a>>,
    {
        let mut function = FunctionBuilder::new(self);
        let mut has_args = false;
        for arg in args {
            has_args = true;
            function = function.add_arg(arg);
        }

        if has_args {
            function.finish()
        } else {
            Atom::var(self)
        }
    }
}

macro_rules! define_numbered_tag_family_methods {
    ($(
        $(#[$meta:meta])*
        $vis:vis fn $method:ident => $base_field:ident, $prefix:literal, $symbol_method:ident;
    )*) => {
        $(
            $(#[$meta])*
            $vis fn $method<'a, const N: usize, A: Into<AtomOrView<'a>>>(
                &self,
                args: impl IntoIterator<Item = A>,
            ) -> Atom {
                let symbol = if N == 0 {
                    self.$base_field
                } else {
                    self.$symbol_method(&format!("{}{}_", $prefix, N))
                };
                symbol.atom_with_args(args)
            }
        )*
    };
}

macro_rules! define_numbered_tag_macros {
    ($d:tt; $($macro_name:ident => $method:ident;)*) => {
        $(
            #[macro_export]
            macro_rules! $macro_name {
                ($d n:literal; $d($d arg:expr),* $d(,)?) => {
                    $crate::network::tags::SPENSO_TAG.$method::<$d n, _>(
                        vec![$d($crate::shadowing::IntoAtom::into_atom($d arg)),*],
                    )
                };
                ($d n:literal $d(;)?) => {
                    $crate::network::tags::SPENSO_TAG.$method::<$d n, symbolica::atom::Atom>(
                        std::iter::empty::<symbolica::atom::Atom>(),
                    )
                };
            }
        )*
    };
}

define_numbered_tag_macros!($;
    rank1_ => rank1_;
    tensor_ => tensor_;
    rep_ => rep_;
    self_dual_ => self_dual_;
    dualizable_ => dualizable_;
    dualizable_dual_ => dualizable_dual_;
);

/// Forward the settings of [`tensor_symbol!`](crate::tensor_symbol) and
/// [`vector_symbol!`](crate::vector_symbol) to `symbolica::symbol!` without a
/// trailing comma, which that macro rejects. The settings remain plain tokens, so
/// Symbolica can still infer closure parameters and recognize print templates.
/// Several tokens are moved per step to stay within the default recursion limit.
#[doc(hidden)]
#[macro_export]
macro_rules! symbol_with_settings {
    ([$($head:tt)*] [$($settings:tt)*] $(,)?) => {
        symbolica::symbol!($($head)* $($settings)*)
    };
    ([$($head:tt)*] [$($settings:tt)*]
        $a:tt $b:tt $c:tt $d:tt $e:tt $f:tt $g:tt $h:tt $($rest:tt)+) => {
        $crate::symbol_with_settings!(
            [$($head)*] [$($settings)* $a $b $c $d $e $f $g $h] $($rest)+
        )
    };
    ([$($head:tt)*] [$($settings:tt)*] $next:tt $($rest:tt)*) => {
        $crate::symbol_with_settings!([$($head)*] [$($settings)* $next] $($rest)*)
    };
}

/// Creates a tensor-head symbol tagged with Spenso's generic tensor tag.
///
/// This expands `symbolica::symbol!` at the call site, so the symbol keeps the
/// caller's crate namespace while automatically receiving the Spenso tag. Any
/// Symbolica attributes and settings such as `print = ...` are forwarded, while
/// `tag`/`tags` remain owned by this macro so the tensor tag cannot be skipped.
/// See [`tensor_has_custom_print`](crate::network::tags::tensor_has_custom_print)
/// for when `print = ...` replaces tensor notation.
#[macro_export]
macro_rules! tensor_symbol {
    ($name:ident) => {
        $crate::tensor_symbol!(stringify!($name))
    };
    ($name:ident; $($attr:ident),*) => {
        $crate::tensor_symbol!(stringify!($name); $($attr),*)
    };
    ($name:ident, $key:ident = $($value:tt)+) => {
        $crate::tensor_symbol!(stringify!($name), $key = $($value)+)
    };
    ($name:ident; $($attr:ident),+; $key:ident = $($value:tt)+) => {
        $crate::tensor_symbol!(stringify!($name); $($attr),+; $key = $($value)+)
    };
    ($id:expr) => {
        $crate::network::tags::register_tensor_symbol(
            symbolica::wrap_symbol!($id),
            Vec::new(),
            false,
        )
        .unwrap_or_else(|error| panic!("{error}"))
    };
    ($id:expr, tag = $tag:expr $(, $($rest:tt)*)?) => {
        compile_error!("tensor_symbol! owns the Spenso tensor tag; do not pass tag = ...")
    };
    ($id:expr, tags = $tags:expr $(, $($rest:tt)*)?) => {
        compile_error!("tensor_symbol! owns the Spenso tensor tag; do not pass tags = ...")
    };
    ($id:expr, $key:ident = $($value:tt)+) => {
        $crate::symbol_with_settings!(
            [$id, tag = &$crate::network::tags::SPENSO_TAG.tensor,] [] $key = $($value)+
        )
    };
    ($id:expr; $($attr:ident),*) => {
        $crate::network::tags::register_tensor_symbol(
            symbolica::wrap_symbol!($id),
            vec![$(symbolica::atom::SymbolAttribute::$attr),*],
            false,
        )
        .unwrap_or_else(|error| panic!("{error}"))
    };
    ($id:expr; $($attr:ident),+; tag = $tag:expr $(, $($rest:tt)*)?) => {
        compile_error!("tensor_symbol! owns the Spenso tensor tag; do not pass tag = ...")
    };
    ($id:expr; $($attr:ident),+; tags = $tags:expr $(, $($rest:tt)*)?) => {
        compile_error!("tensor_symbol! owns the Spenso tensor tag; do not pass tags = ...")
    };
    ($id:expr; $($attr:ident),+; $key:ident = $($value:tt)+) => {
        $crate::symbol_with_settings!(
            [$id; $($attr),+; tag = &$crate::network::tags::SPENSO_TAG.tensor,]
            [] $key = $($value)+
        )
    };
}

/// Creates a tensor-head symbol tagged as a Spenso vector.
///
/// This is the rank-one tensor head constructor. It expands
/// `symbolica::symbol!` at the call site, so `vector_symbol!(p)` gets the
/// caller's namespace plus the `tensor` and `rank1` tags.
///
/// `print = PrintFragment` owns the vector's notation everywhere, including inside
/// dots and slashes. A callback needs [`Notation::custom_print`] for that, see
/// [`tensor_has_custom_print`](crate::network::tags::tensor_has_custom_print).
///
/// [`Notation::custom_print`]: symbolica_notation::Notation::custom_print
#[macro_export]
macro_rules! vector_symbol {
    ($name:ident) => {
        $crate::network::tags::register_tensor_symbol(
            symbolica::wrap_symbol!(stringify!($name)),
            Vec::new(),
            true,
        )
        .unwrap_or_else(|error| panic!("{error}"))
    };
    ($name:ident, $key:ident = $($value:tt)+) => {
        $crate::symbol_with_settings!(
            [stringify!($name), tags = [
                &$crate::network::tags::SPENSO_TAG.tensor,
                &$crate::network::tags::SPENSO_TAG.rank1
            ],]
            [] $key = $($value)+
        )
    };
    ($name:literal) => {
        $crate::network::tags::register_tensor_symbol(
            symbolica::wrap_symbol!($name),
            Vec::new(),
            true,
        )
        .unwrap_or_else(|error| panic!("{error}"))
    };
    ($name:literal, $key:ident = $($value:tt)+) => {
        $crate::symbol_with_settings!(
            [$name, tags = [
                &$crate::network::tags::SPENSO_TAG.tensor,
                &$crate::network::tags::SPENSO_TAG.rank1
            ],]
            [] $key = $($value)+
        )
    };
}

/// Creates a representation symbol tagged with Spenso's representation tag.
///
/// This expands `symbolica::symbol!` at the call site and adds only the generic
/// representation tag.
#[macro_export]
macro_rules! representation_symbol {
    ($name:ident) => {
        symbolica::symbol!(
            stringify!($name),
            tag = &$crate::network::tags::SPENSO_TAG.representation
        )
    };
    ($name:literal) => {
        symbolica::symbol!(
            $name,
            tag = &$crate::network::tags::SPENSO_TAG.representation
        )
    };
}

/// Creates a self-dual representation symbol.
///
/// This expands `symbolica::symbol!` at the call site and adds the
/// `representation` and `self_dual` tags.
#[macro_export]
macro_rules! self_dual_symbol {
    ($name:ident) => {
        symbolica::symbol!(
            stringify!($name),
            tags = [
                &$crate::network::tags::SPENSO_TAG.representation,
                &$crate::network::tags::SPENSO_TAG.self_dual
            ]
        )
    };
    ($name:literal) => {
        symbolica::symbol!(
            $name,
            tags = [
                &$crate::network::tags::SPENSO_TAG.representation,
                &$crate::network::tags::SPENSO_TAG.self_dual
            ]
        )
    };
}

/// Creates a dualizable representation symbol.
///
/// This expands `symbolica::symbol!` at the call site and adds the
/// `representation` and `dualizable` tags.
#[macro_export]
macro_rules! dualizable_symbol {
    ($name:ident) => {
        symbolica::symbol!(
            stringify!($name),
            tags = [
                &$crate::network::tags::SPENSO_TAG.representation,
                &$crate::network::tags::SPENSO_TAG.dualizable
            ]
        )
    };
    ($name:literal) => {
        symbolica::symbol!(
            $name,
            tags = [
                &$crate::network::tags::SPENSO_TAG.representation,
                &$crate::network::tags::SPENSO_TAG.dualizable
            ]
        )
    };
}

/// Creates an abstract-index symbol tagged with Spenso's index tag.
///
/// This expands `symbolica::symbol!` at the call site and adds the Spenso
/// index tag.
#[macro_export]
macro_rules! index_symbol {
    ($name:ident) => {
        symbolica::symbol!(
            stringify!($name),
            tag = &$crate::network::tags::SPENSO_TAG.index
        )
    };
    ($name:literal) => {
        symbolica::symbol!($name, tag = &$crate::network::tags::SPENSO_TAG.index)
    };
}

/// Creates a function symbol tagged with Spenso's broadcast tag.
///
/// This expands `symbolica::symbol!` at the call site and adds the Spenso
/// broadcast tag.
#[macro_export]
macro_rules! broadcast_symbol {
    ($name:ident) => {
        symbolica::symbol!(
            stringify!($name),
            tag = &$crate::network::tags::SPENSO_TAG.broadcast
        )
    };
    ($name:literal) => {
        symbolica::symbol!($name, tag = &$crate::network::tags::SPENSO_TAG.broadcast)
    };
}

impl SpensoTags {
    /// Whether a scalar function owns opaque metadata rather than tensor operands.
    ///
    /// `dot` is scalar-valued, but its operands must still be validated and
    /// materialized by the tensor parser.
    pub fn is_scalar_metadata(&self, symbol: Symbol) -> bool {
        (symbol.is_scalar() && symbol != self.dot)
            || symbol == self.scalar
            || symbol == self.pure_scalar
    }

    fn new() -> Self {
        let broadcast = tag!("broadcast");
        let upper = tag!("upper");
        let lower = tag!("lower");
        let rank1 = tag!("rank1");
        let tensor = tag!("tensor");
        let index = tag!("index");
        let representation = tag!("representation");
        let self_dual = tag!("self_dual");
        let dualizable = tag!("dualizable");
        Self {
            chain_in: symbol!("in"),
            chain_out: symbol!("out"),
            chain: symbol!(
                "chain";Linear;
                print = tensor_print
            ),
            trace: symbol!(
                "trace";Linear;
                print = tensor_print
            ),
            rank1_: symbol!("rank1_", tags = [&tensor, &rank1], print = tensor_print),
            bracket: symbol!("bracket", print = tensor_print),
            pure_scalar: symbol!("pure_scalar"),
            scalar: symbol!("scalar"),
            shared_definition: symbol!("shared_definition"),
            dot: symbol!("dot";Symmetric,Linear,Scalar; print = tensor_print,
            norm = |value, out| {
                if let Some(result) = crate::network::library::symbolic::MetricNormalization::normalize_fixed_basis(value) {
                    **out = result;
                }
            }),
            tensor_: symbol!("tensor_", tag = tensor, print = tensor_print),
            i_: symbol!("i_", tag = &index),
            rep_: symbol!("rep_", tag = &representation),
            self_dual_: symbol!("self_dual_", tags = [&representation, &self_dual]),
            dualizable_: symbol!("dualizable_", tags = [&representation, &dualizable]),
            broadcast,
            upper,
            lower,
            rank1,
            tensor,
            index,
            representation,
            self_dual,
            dualizable,
        }
    }

    define_numbered_tag_family_methods! {
        pub fn rank1_ => rank1_, "rank1", rank_one_tensor_symbol;
        pub fn rep_ => rep_, "rep", representation_symbol;
    }

    pub fn tensor_symbol(&self, name: &str) -> Symbol {
        register_tensor_symbol(symbolica::wrap_symbol!(name), Vec::new(), false)
            .unwrap_or_else(|error| panic!("{error}"))
    }

    pub fn representation_symbol(&self, name: &str) -> Symbol {
        symbol!(name, tag = &self.representation)
    }

    pub fn self_dual_symbol(&self, name: &str) -> Symbol {
        symbol!(name, tags = [&self.representation, &self.self_dual])
    }

    pub fn dualizable_symbol(&self, name: &str) -> Symbol {
        symbol!(name, tags = [&self.representation, &self.dualizable])
    }

    pub fn rank_one_tensor_symbol(&self, name: &str) -> Symbol {
        register_tensor_symbol(symbolica::wrap_symbol!(name), Vec::new(), true)
            .unwrap_or_else(|error| panic!("{error}"))
    }

    define_numbered_tag_family_methods! {
        pub fn tensor_ => tensor_, "tensor", tensor_symbol;
    }

    pub fn chain<'a, 'b, 'c, A, B, F>(
        &self,
        start: A,
        end: B,
        factors: impl IntoIterator<Item = F>,
    ) -> Atom
    where
        A: Into<AtomOrView<'a>>,
        B: Into<AtomOrView<'b>>,
        F: Into<AtomOrView<'c>>,
    {
        let mut f = FunctionBuilder::new(self.chain).add_arg(start).add_arg(end);
        for factor in factors {
            f = f.add_arg(factor);
        }
        f.finish()
    }

    pub fn trace<'a, 'b, R, F>(&self, rep: R, factors: impl IntoIterator<Item = F>) -> Atom
    where
        R: Into<AtomOrView<'a>>,
        F: Into<AtomOrView<'b>>,
    {
        let mut f = FunctionBuilder::new(self.trace).add_arg(rep);
        for factor in factors {
            f = f.add_arg(factor);
        }
        f.finish()
    }

    pub fn reverse_flip_factor(&self, factor: AtomView<'_>) -> Atom {
        let tmp = symbol!("spenso::chain_flip_tmp");
        factor
            .to_owned()
            .replace(self.chain_in)
            .with(tmp)
            .replace(self.chain_out)
            .with(self.chain_in)
            .replace(tmp)
            .with(self.chain_out)
    }

    pub fn reverse_flip_factors(&self, factors: impl IntoIterator<Item = Atom>) -> Vec<Atom> {
        let mut factors = factors.into_iter().collect::<Vec<_>>();
        factors.reverse();
        factors
            .into_iter()
            .map(|factor| self.reverse_flip_factor(factor.as_view()))
            .collect()
    }

    define_numbered_tag_family_methods! {
        pub fn self_dual_ => self_dual_, "self_dual", self_dual_symbol;
        pub fn dualizable_ => dualizable_, "dualizable", dualizable_symbol;
    }

    pub fn dualizable_dual_<'a, const N: usize, A: Into<AtomOrView<'a>>>(
        &self,
        args: impl IntoIterator<Item = A>,
    ) -> Atom {
        AIND_SYMBOLS.dual(self.dualizable_::<N, A>(args))
    }
}

#[cfg(test)]
mod tests {

    use crate::shadowing::symbolica_utils::SpensoPrintSettings;
    use crate::structure::representation::{IndexPalette, IndexRow, LibraryRep};
    use crate::{cyclic, dind, lor, mink};
    use symbolica::atom::{
        Atom, AtomCore, AtomView, FunctionBuilder, NamespacedSymbol, Symbol, SymbolAttribute,
        SymbolBuilder, UserData,
    };
    use symbolica::printer::{PrintFragment, PrintRole, Render, RenderExt, RenderOptions};
    use symbolica::{function, symbol, wrap_symbol};
    use symbolica_notation::{DisplayText, IndexDisplay, Notation, TextOverrides};

    use super::{
        COMPONENT_LABELS_SUBSCRIPT_TAG, ChainMarkers, ChainOrientation, SPENSO_TAG, SymbolAtomExt,
        chain_markers, mathml, register_tensor_symbol, structured,
        structured::StructuredPrintContext, tensor_custom_print, tensor_has_custom_print,
        tensor_print,
    };

    /// Print as an imported expression, whose tensors have no callbacks.
    fn notation(atom: &Atom, options: RenderOptions) -> String {
        Render::new(options)
            .with_print(tensor_print)
            .format(atom)
            .unwrap()
    }

    fn typst_options(settings: SpensoPrintSettings) -> RenderOptions {
        RenderOptions::typst().custom_print_mode(settings.print_mode())
    }

    fn palette_metadata() -> UserData {
        let label = UserData::List(vec![
            UserData::String("symbol".to_owned()),
            UserData::String("M".to_owned()),
        ]);
        let palette_label = |name: &str| {
            UserData::List(vec![
                UserData::String("symbol".to_owned()),
                UserData::String(name.to_owned()),
            ])
        };
        UserData::List(vec![
            UserData::String("spenso::representation-v1".to_owned()),
            UserData::String("self-dual".to_owned()),
            label,
            UserData::List(vec![
                UserData::String("cyclic".to_owned()),
                UserData::Integer(1),
                UserData::List(vec![palette_label("mu"), palette_label("nu")]),
            ]),
        ])
    }

    fn palette_representation(index: i64) -> Atom {
        let representation =
            SymbolBuilder::new(wrap_symbol!("spenso_typst_tests::palette_representation"))
                .with_tags([
                    SPENSO_TAG.representation.clone(),
                    SPENSO_TAG.self_dual.clone(),
                ])
                .with_user_data(palette_metadata())
                .build()
                .unwrap();
        FunctionBuilder::new(representation)
            .add_arg(Atom::num(4))
            .add_arg(Atom::num(index))
            .finish()
    }

    fn bottom_representation(index: Option<Symbol>) -> Atom {
        let representation = LibraryRep::new_self_dual_with_index_palette_and_row(
            "spenso_typst_tests::B",
            IndexPalette::Numeric,
            IndexRow::Bottom,
        )
        .unwrap();
        let mut atom = FunctionBuilder::new(representation.symbol()).add_arg(Atom::num(4));
        if let Some(index) = index {
            atom = atom.add_arg(Atom::var(index));
        }
        atom.finish()
    }

    fn gamma_symbol() -> Symbol {
        register_tensor_symbol(
            NamespacedSymbol::parse("spenso::gamma"),
            vec![SymbolAttribute::Linear],
            false,
        )
        .unwrap()
    }

    fn compact_vector_atom(symbol: Symbol, label: i64, representation: Atom) -> Atom {
        FunctionBuilder::new(symbol)
            .add_arg(Atom::num(label))
            .add_arg(representation)
            .finish()
    }

    fn compact_vector_atom_rep_first(symbol: Symbol, label: i64, representation: Atom) -> Atom {
        FunctionBuilder::new(symbol)
            .add_arg(representation)
            .add_arg(Atom::num(label))
            .finish()
    }

    #[test]
    fn concurrent_tensor_registration_reuses_one_declared_symbol() {
        use std::sync::{Arc, Barrier};

        let start = Arc::new(Barrier::new(8));
        let results = std::thread::scope(|scope| {
            (0..8)
                .map(|_| {
                    let start = Arc::clone(&start);
                    scope.spawn(move || {
                        (0..32)
                            .map(|index| {
                                let name = format!("concurrent_tensor_registration::t{index}");
                                start.wait();
                                register_tensor_symbol(
                                    NamespacedSymbol::parse(&name),
                                    vec![],
                                    index % 2 == 0,
                                )
                            })
                            .collect::<Vec<_>>()
                    })
                })
                .collect::<Vec<_>>()
                .into_iter()
                .map(|worker| {
                    worker
                        .join()
                        .unwrap()
                        .into_iter()
                        .collect::<Result<Vec<_>, _>>()
                        .unwrap()
                })
                .collect::<Vec<_>>()
        });
        for symbols in &results {
            assert_eq!(symbols, &results[0]);
            for (index, symbol) in symbols.iter().enumerate() {
                assert!(symbol.has_tag(&SPENSO_TAG.tensor));
                assert_eq!(symbol.has_tag(&SPENSO_TAG.rank1), index % 2 == 0);
                assert!(symbol.get_print_function().is_some());
                assert!(
                    register_tensor_symbol(
                        NamespacedSymbol::parse(symbol.get_name()),
                        vec![],
                        index % 2 != 0,
                    )
                    .is_err()
                );
            }
        }
    }

    #[test]
    fn numbered_wildcard_macros_build_variables_without_args() {
        let expr = rank1_!(0);
        let AtomView::Var(var) = expr.as_view() else {
            panic!("empty wildcard head should be a variable");
        };

        assert_eq!(var.get_symbol(), SPENSO_TAG.rank1_);
    }

    #[test]
    fn numbered_wildcard_macros_build_functions_with_args() {
        let expr = rank1_!(
            1;
            Atom::var(symbol!("a___")),
            rep_!(2; Atom::var(symbol!("d_")))
        );

        let AtomView::Fun(fun) = expr.as_view() else {
            panic!("wildcard head with args should be a function");
        };

        assert_eq!(
            fun.get_symbol(),
            SPENSO_TAG.rank_one_tensor_symbol("rank11_")
        );
        assert_eq!(fun.get_nargs(), 2);
    }

    #[test]
    fn numbered_representation_families_use_their_own_prefixes() {
        let self_dual = self_dual_!(1; Atom::var(symbol!("d_")));
        let dualizable = dualizable_!(1; Atom::var(symbol!("d_")));

        let AtomView::Fun(self_dual) = self_dual.as_view() else {
            panic!("self-dual wildcard should be a function");
        };
        let AtomView::Fun(dualizable) = dualizable.as_view() else {
            panic!("dualizable wildcard should be a function");
        };

        assert_eq!(
            self_dual.get_symbol(),
            SPENSO_TAG.self_dual_symbol("self_dual1_")
        );
        assert_eq!(
            dualizable.get_symbol(),
            SPENSO_TAG.dualizable_symbol("dualizable1_")
        );
    }

    #[test]
    fn symbol_atom_ext_uses_variable_for_empty_args() {
        let symbol = SPENSO_TAG.tensor_symbol("empty_tensor_pattern");

        assert_eq!(
            symbol.atom_with_args(std::iter::empty::<Atom>()),
            Atom::var(symbol)
        );
        assert!(matches!(
            tensor_!(0; Atom::var(symbol!("a___"))).as_view(),
            AtomView::Fun(_)
        ));
    }

    #[test]
    fn trace_uses_typst_operator_only_in_typst_print_mode() {
        let trace = SPENSO_TAG.trace(Atom::var(symbol!("rep")), [cyclic!(Atom::num(1))]);

        assert_eq!(
            trace
                .render()
                .with(&SpensoPrintSettings::typst_options())
                .to_string(),
            r#"upright("Tr")(1)"#
        );
        assert_eq!(
            trace
                .render()
                .with(&SpensoPrintSettings::compact().nice_symbolica())
                .to_string(),
            "Tr(1)"
        );
        assert_eq!(
            trace
                .render()
                .with(&SpensoPrintSettings::typst().nice_symbolica())
                .to_string(),
            "Tr(1)"
        );
    }
    #[test]
    fn chain_hides_namespaced_endpoint_placeholders() {
        assert_eq!(SPENSO_TAG.chain_in.get_namespace(), "spenso");
        assert_eq!(SPENSO_TAG.chain_out.get_namespace(), "spenso");

        let chain = SPENSO_TAG.chain(
            Atom::var(SPENSO_TAG.chain_in),
            Atom::var(SPENSO_TAG.chain_out),
            [Atom::var(SPENSO_TAG.tensor_symbol("factor"))],
        );

        let compact = chain
            .render()
            .with(&SpensoPrintSettings::compact().nice_symbolica())
            .to_string();
        let typst = chain.render().typst().to_string();

        assert_eq!(compact, "[factor]");
        assert_eq!(typst, r#"["factor"]"#);
        assert!(!compact.contains("in"));
        assert!(!compact.contains("out"));
    }

    #[test]
    fn reverse_flip_swaps_namespaced_endpoint_placeholders() {
        let factor = FunctionBuilder::new(SPENSO_TAG.tensor_symbol("flip_factor"))
            .add_arg(Atom::var(SPENSO_TAG.chain_in))
            .add_arg(Atom::var(SPENSO_TAG.chain_out))
            .finish();
        let flipped = SPENSO_TAG.reverse_flip_factor(factor.as_view());
        let AtomView::Fun(flipped) = flipped.as_view() else {
            panic!("expected a tensor factor")
        };
        let arguments = flipped.iter().collect::<Vec<_>>();

        assert!(
            matches!(arguments[0], AtomView::Var(var) if var.get_symbol() == SPENSO_TAG.chain_out)
        );
        assert!(
            matches!(arguments[1], AtomView::Var(var) if var.get_symbol() == SPENSO_TAG.chain_in)
        );
    }

    #[test]
    fn bare_tensor_names_use_the_shared_typst_head_notation() {
        let gamma = SPENSO_TAG.tensor_symbol("tensor_name_tests::gamma");
        let atom = Atom::var(gamma);
        assert_eq!(
            notation(&atom, SpensoPrintSettings::typst_options()),
            "italic(γ)"
        );
    }

    #[test]
    fn bracket_prints_as_an_ordered_product() {
        let bracket = FunctionBuilder::new(SPENSO_TAG.bracket)
            .add_arg(Atom::var(symbol!("z")))
            .add_arg(Atom::var(symbol!("a")))
            .finish();
        let mut compact = SpensoPrintSettings::compact().nice_symbolica();
        compact.style.color_builtin_symbols = false;

        assert_eq!(bracket.render().with(&compact).to_string(), "z·a");
        assert_eq!(bracket.render().typst().to_string(), "z a");
    }

    #[test]
    fn tensor_components_print_coordinates_without_changing_atoms() {
        let head =
            register_tensor_symbol(wrap_symbol!("component_print_test::A"), vec![], false).unwrap();
        let component =
            crate::shadowing::symbolica_utils::atomic_expanded_label_id(&[0, 12], head, &[]);
        let original = component.to_string();
        let mut plain = SpensoPrintSettings::compact().nice_symbolica();
        plain.style.color_builtin_symbols = false;
        let latex =
            RenderOptions::latex().custom_print_mode(SpensoPrintSettings::compact().print_mode());
        assert_eq!(component.render().with(&plain).to_string(), "A^(0,12)");
        assert_eq!(component.render().with(&latex).to_string(), "A^{0,12}");
        assert_eq!(component.render().typst().to_string(), r"A^(0\,12)");
        assert_eq!(component.to_string(), original);
        assert_eq!(
            component,
            function!(
                head,
                function!(crate::structure::abstract_index::AIND_SYMBOLS.cind, 0, 12)
            )
        );

        let scalar = crate::shadowing::symbolica_utils::atomic_expanded_label_id(&[], head, &[]);
        assert_eq!(scalar.render().typst().to_string(), "A");
    }

    #[test]
    fn tensor_component_printing_preserves_labels_and_groups_powers() {
        let head = SymbolBuilder::new(wrap_symbol!("component_print_test::Momentum"))
            .with_tags([SPENSO_TAG.tensor.as_str(), SPENSO_TAG.rank1.as_str()])
            .with_print_output(tensor_print)
            .build()
            .unwrap();
        Notation {
            head: Some(IndexDisplay::symbol("q").unwrap()),
            ..Notation::default()
        }
        .register(head)
        .unwrap();
        let component = crate::shadowing::symbolica_utils::atomic_expanded_label_id(
            &[0],
            head,
            &[Atom::num(7)],
        );
        assert_eq!(
            component
                .render()
                .with(&SpensoPrintSettings::typst_options())
                .to_string(),
            "q(7)^(0)"
        );
        let latex =
            RenderOptions::latex().custom_print_mode(SpensoPrintSettings::typst().print_mode());
        assert_eq!(component.render().with(&latex).to_string(), "q(7)^{0}");
        assert_eq!(
            component.clone().pow(2).render().with(&latex).to_string(),
            "(q(7)^{0})^{2}"
        );
        assert!(
            component
                .pow(2)
                .render()
                .typst()
                .to_string()
                .contains("(q(7)^(0))^2")
        );
    }

    #[test]
    fn tensor_print_mappings_keep_components_and_abstract_indices() {
        let head = SymbolBuilder::new(wrap_symbol!("mapped_tensor_print::Jbar"))
            .with_tags([SPENSO_TAG.tensor.as_str()])
            .build()
            .unwrap();
        Notation {
            text: TextOverrides {
                plain: Some(DisplayText::new("Jbar").unwrap()),
                latex: Some(DisplayText::new(r"\bar{J}").unwrap()),
                typst: Some(DisplayText::new("overline(J)").unwrap()),
            },
            ..Notation::default()
        }
        .register(head)
        .unwrap();
        let abstract_tensor = function!(head, mink!(4, symbol!("a")));
        let rendered = notation(&abstract_tensor, RenderOptions::typst());
        assert!(rendered.contains("overline(J)"));
        assert!(!rendered.contains("Jbar"));
        let component = function!(
            head,
            function!(crate::structure::abstract_index::AIND_SYMBOLS.cind, 0, 1)
        );
        assert_eq!(
            notation(&component, RenderOptions::typst()),
            r"overline(J)^(0\,1)"
        );
        let latex =
            RenderOptions::latex().custom_print_mode(SpensoPrintSettings::typst().print_mode());
        assert_eq!(notation(&component, latex), r"\bar{J}^{0,1}");
        // MathML follows the LaTeX head, rather than the plain or stripped name.
        let bar = "<mover accent=\"true\"><mi>J</mi><mo stretchy=\"false\">‾</mo></mover>";
        for atom in [&abstract_tensor, &component] {
            let html = notation(atom, RenderOptions::mathml());
            assert!(html.contains(bar), "{html}");
            assert!(!html.contains("Jbar"), "{html}");
        }
    }

    #[test]
    fn vectors_named_in_flat_syntaxes_keep_their_head_everywhere() {
        let vector = register_tensor_symbol(
            NamespacedSymbol::parse("mapped_tensor_print::v_arrow"),
            Vec::new(),
            true,
        )
        .unwrap();
        Notation {
            text: TextOverrides {
                plain: None,
                latex: Some(DisplayText::new(r"\vec{v}").unwrap()),
                typst: Some(DisplayText::new("arrow(v)").unwrap()),
            },
            ..Notation::default()
        }
        .register(vector)
        .unwrap();
        let indexed = function!(vector, mink!(4, symbol!("mu")));
        let printed = |options: &RenderOptions| indexed.render().with(options).to_string();
        let latex =
            RenderOptions::latex().custom_print_mode(SpensoPrintSettings::typst().print_mode());
        assert!(printed(&RenderOptions::typst()).starts_with("arrow(v)"));
        assert!(printed(&latex).starts_with(r"\vec{v}"));
        let html = printed(&RenderOptions::mathml());
        assert!(
            html.contains("<mover accent=\"true\"><mi>v</mi><mo stretchy=\"true\">→</mo></mover>"),
            "{html}"
        );
        assert!(!html.contains("v_arrow"), "{html}");
        // Plain text without Spenso settings stays parseable.
        assert_eq!(indexed.to_string(), "v_arrow(mink(4,mu))");
    }

    #[test]
    fn registered_tensors_show_concrete_components_in_mathml() {
        let current = register_tensor_symbol(
            NamespacedSymbol::parse("mapped_tensor_print::Q"),
            Vec::new(),
            true,
        )
        .unwrap();
        let component = function!(
            current,
            2,
            function!(crate::structure::abstract_index::AIND_SYMBOLS.cind, 0)
        );
        let mathml = |atom: &Atom| atom.render().with(&RenderOptions::mathml()).to_string();
        // Labels are arguments of the head, and coordinates its superscript.
        let html = mathml(&component);
        assert!(
            html.contains("<msup><mrow><mi>Q</mi><mrow><mo>(</mo>"),
            "{html}"
        );
        assert!(
            html.contains("<mn>0</mn>") && !html.contains("cind"),
            "{html}"
        );
        assert_eq!(component.to_string(), "Q(2,cind(0))");
        // Labels that identify the object are subscripts instead.
        let labelled = SymbolBuilder::new(wrap_symbol!("mapped_tensor_print::Q_labelled"))
            .with_tags([SPENSO_TAG.tensor.as_str(), COMPONENT_LABELS_SUBSCRIPT_TAG])
            .with_print_output(tensor_print)
            .build()
            .unwrap();
        let labelled = function!(
            labelled,
            2,
            function!(crate::structure::abstract_index::AIND_SYMBOLS.cind, 0)
        );
        let html = mathml(&labelled);
        assert!(
            html.contains("<msubsup>") && !html.contains("cind"),
            "{html}"
        );
    }

    #[test]
    fn symbol_macros_accept_trailing_commas_after_every_setting() {
        let tensor = tensor_symbol!("trailing_comma::T", print = PrintFragment::text("T").hat(),);
        let attributed = tensor_symbol!(
            "trailing_comma::S";
            Symmetric, Linear;
            print = PrintFragment::text("S").bar(),
        );
        let vector = vector_symbol!("trailing_comma::p", print = PrintFragment::text("p").vec(),);
        let named = vector_symbol!(
            trailing_comma_named,
            print = PrintFragment::text("n").tilde(),
        );
        // Closure parameters are still inferred, beside further settings.
        let callable = vector_symbol!(
            "trailing_comma::k",
            print = |atom, ctx| {
                (ctx.mode().is_latex()
                    && ctx.role() == PrintRole::Root
                    && atom.get_symbol().is_some())
                .then(|| PrintFragment::raw("k"))
            },
            data = UserData::Integer(3),
        );
        let without = tensor_symbol!("trailing_comma::W", print = PrintFragment::text("W").dot());
        for (symbol, latex) in [
            (tensor, r"\hat{T}"),
            (attributed, r"\bar{S}"),
            (vector, r"\vec{p}"),
            (named, r"\tilde{n}"),
            (callable, "k"),
            (without, r"\dot{W}"),
        ] {
            assert!(symbol.has_tag(&SPENSO_TAG.tensor));
            let printed = Atom::var(symbol).render().latex().to_string();
            assert_eq!(printed, latex);
        }
        assert!(attributed.is_symmetric() && attributed.is_linear());
        assert_eq!(callable.get_data(), &UserData::Integer(3));
        for vector in [vector, named, callable] {
            assert!(vector.has_tag(&SPENSO_TAG.rank1));
        }
    }

    #[test]
    fn tensor_custom_printers_override_or_defer_to_component_notation() {
        let head = SymbolBuilder::new(wrap_symbol!("callable_tensor_print::Jbar"))
            .with_tags([SPENSO_TAG.tensor.as_str()])
            .with_print_output(|_, ctx| {
                ctx.mode()
                    .is_typst()
                    .then(|| PrintFragment::raw("overline(J)"))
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
        let component = function!(
            head,
            function!(crate::structure::abstract_index::AIND_SYMBOLS.cind, 0)
        );
        assert_eq!(notation(&component, RenderOptions::typst()), "overline(J)");
        let latex =
            RenderOptions::latex().custom_print_mode(SpensoPrintSettings::typst().print_mode());
        // A scoped printer runs before the callback by default, and leaves an owned symbol
        // to it. The scoped options offer an atom that the callback declined once more.
        assert!(notation(&component, latex.clone()).starts_with(r"Jbar\!\left("));
        let notation = |options: &RenderOptions| {
            Render::new(structured::scoped_options(options))
                .with_print(|atom, ctx| {
                    structured::structured_print(
                        atom,
                        ctx.options(),
                        &StructuredPrintContext::default(),
                    )
                })
                .format(&component)
                .unwrap()
        };
        assert_eq!(notation(&RenderOptions::typst()), "overline(J)");
        assert_eq!(notation(&latex), "Jbar^{0}");
    }

    #[test]
    fn static_templates_own_their_leaf_inside_tensor_notation() {
        let momentum = symbol!(
            "static_tensor_print::k",
            print = PrintFragment::text("k").vec(),
            tags = [&SPENSO_TAG.tensor, &SPENSO_TAG.rank1]
        );
        assert!(momentum.get_print_function().is_none());
        assert!(tensor_has_custom_print(momentum));
        let vector = function!(momentum, mink!(4, 1));
        for (options, expected) in [
            (RenderOptions::latex(), r"\vec{k}"),
            (RenderOptions::typst(), "arrow(k)"),
        ] {
            assert_eq!(
                tensor_custom_print(vector.as_view(), &options, PrintRole::Root).as_deref(),
                Some(expected)
            );
        }
        // The tensor callback leaves such a leaf to its template.
        assert_eq!(
            notation(&vector, SpensoPrintSettings::typst_options()),
            "arrow(k)"
        );
        let html = mathml::render(
            vector.as_view(),
            &RenderOptions::mathml(),
            PrintRole::Root,
            &|_, _| None,
        )
        .unwrap();
        assert!(html.contains("<mi>k</mi>") && html.contains('→'), "{html}");
        assert!(!html.contains("data-symbolica-path"), "{html}");
    }

    /// Print with tensor notation enabled in each text backend.
    fn printed(atom: &Atom) -> [String; 3] {
        let settings = SpensoPrintSettings::typst();
        [
            RenderOptions::new(),
            RenderOptions::latex(),
            RenderOptions::typst(),
        ]
        .map(|options| {
            atom.render()
                .with(
                    &options
                        .custom_print_mode(settings.print_mode())
                        .color_builtin_symbols(false)
                        .color_top_level_sum(false)
                        .hide_all_namespaces(true),
                )
                .to_string()
        })
    }

    #[test]
    fn vectors_keep_their_own_notation_inside_every_tensor_construct() {
        let arrowed = vector_symbol!(
            "owned_vector_print::k",
            print = PrintFragment::text("k").vec()
        );
        let callable = vector_symbol!(
            "owned_vector_print::q",
            print = |_, ctx| {
                Some(PrintFragment::raw(if ctx.mode().is_latex() {
                    r"\vec{q}"
                } else if ctx.mode().is_typst() {
                    "arrow(q)"
                } else {
                    "vec(q)"
                }))
            }
        );
        Notation {
            custom_print: true,
            ..Notation::default()
        }
        .register(callable)
        .unwrap();
        let plain = vector_symbol!("owned_vector_print::p");
        let tensor = tensor_symbol!("owned_vector_print::T");
        let port = mink!(4);
        for (owned, name) in [(arrowed, "k"), (callable, "q")] {
            let vector = function!(owned, &port);
            let other = function!(plain, 2, &port);
            let constructs = [
                function!(SPENSO_TAG.dot, &vector, &other),
                function!(SPENSO_TAG.dot, &other, &vector),
                function!(
                    gamma_symbol(),
                    mink!(4, symbol!("owned_vector_print::a")),
                    mink!(4, symbol!("owned_vector_print::b")),
                    &vector
                ),
                function!(tensor, &vector, mink!(4, symbol!("owned_vector_print::mu"))),
                function!(SPENSO_TAG.chain, &vector, &other, Atom::var(tensor)),
                function!(SPENSO_TAG.chain, &other, &vector, Atom::var(tensor)),
            ];
            let arrows = [
                format!("vec({name})"),
                format!(r"\vec{{{name}}}"),
                format!("arrow({name})"),
            ];
            for construct in constructs {
                for (output, arrow) in printed(&construct).iter().zip(&arrows) {
                    assert_eq!(output.matches(arrow.as_str()).count(), 1, "{output}");
                }
            }
        }
    }

    #[test]
    fn dots_of_self_printing_vectors_stay_calls() {
        let sum = vector_symbol!(
            "owned_vector_print::shifted",
            print = PrintFragment::infix_between(
                PrintFragment::text("k"),
                "+",
                PrintFragment::text("l")
            )
        );
        let port = mink!(4);
        let dot = function!(
            SPENSO_TAG.dot,
            function!(sum, &port),
            function!(vector_symbol!("owned_vector_print::p"), &port)
        );
        // The shorthand would misstate a vector that prints its own ports.
        let [plain, latex, typst] = printed(&dot);
        assert_eq!(plain, "dot(k+l,p^(□))");
        assert!(latex.contains("k+l,p^"), "{latex}");
        assert!(typst.contains("k+l,p^"), "{typst}");
    }

    #[test]
    fn tensor_indices_interleave_as_typst_scripts() {
        let head = crate::tensor_symbol!("spenso_typst_tests::T");
        let tensor = function!(
            head,
            Atom::num(1),
            mink!(4, symbol!("mu")),
            dind!(lor!(4, symbol!("nu")))
        );

        assert_eq!(
            notation(&tensor, SpensoPrintSettings::typst_options()),
            r#"T_(1)""^("mu")""_("nu")"#
        );
    }

    #[test]
    fn vectors_default_self_dual_slots_to_the_top_row() {
        let head = crate::vector_symbol!("spenso_typst_tests::p");
        let vector = function!(head, mink!(4, symbol!("rho")));

        assert_eq!(
            notation(&vector, SpensoPrintSettings::typst_options()),
            r#"p^("rho")"#
        );
    }

    #[test]
    fn metric_uses_tensor_attachments_in_spenso_typst_mode() {
        let metric = crate::network::library::symbolic::ETS
            .metric(mink!(4, symbol!("mu")), mink!(4, symbol!("nu")));

        assert_eq!(
            metric
                .render()
                .with(&SpensoPrintSettings::typst_options())
                .to_string(),
            r#"g^("mu" thin "nu")"#
        );
    }

    #[test]
    fn tagged_imports_can_recover_the_generic_tensor_printer() {
        let head = SymbolBuilder::new(wrap_symbol!("spenso_typst_tests::R"))
            .with_tags([SPENSO_TAG.tensor.clone()])
            .build()
            .unwrap();
        let tensor = FunctionBuilder::new(head)
            .add_arg(mink!(4, symbol!("sigma")))
            .finish();
        assert!(head.get_print_function().is_none());

        assert_eq!(
            notation(&tensor, SpensoPrintSettings::typst_options()),
            r#"R^("sigma")"#
        );
    }

    #[test]
    fn tensor_indices_resolve_the_representations_fixed_palette() {
        let head = crate::tensor_symbol!("spenso_typst_tests::PaletteTensor");
        let tensor = function!(head, palette_representation(3));

        assert_eq!(
            notation(&tensor, SpensoPrintSettings::typst_options()),
            r#""PaletteTensor"^(italic(μ)_(1))"#
        );
    }

    #[test]
    fn tensor_dimension_qualification_decorates_the_index_inside_its_variance() {
        let head = crate::tensor_symbol!("spenso_typst_tests::QualifiedTensor");
        let tensor = function!(head, palette_representation(3));
        let mut settings = SpensoPrintSettings::typst();
        settings.with_dim = true;

        assert_eq!(
            notation(&tensor, typst_options(settings)),
            r#""QualifiedTensor"^(class("normal",italic(μ)_(1))^(M_(4)))"#
        );
    }

    #[test]
    fn tensor_indices_use_portable_manual_display_metadata() {
        let index_display = IndexDisplay::symbol("mu")
            .unwrap()
            .with_bottom(IndexDisplay::Number(1));
        let index = SymbolBuilder::new(wrap_symbol!("spenso_typst_tests::manual_index"))
            .with_tags([SPENSO_TAG.index.clone()])
            .with_user_data(index_display.symbol_user_data())
            .build()
            .unwrap();
        let head = crate::vector_symbol!("spenso_typst_tests::manual_vector");
        let vector = function!(head, mink!(4, Atom::var(index)));

        assert_eq!(
            notation(&vector, SpensoPrintSettings::typst_options()),
            r#""manual_vector"^(italic(μ)_(1))"#
        );
    }

    #[test]
    fn representation_owned_rows_interleave_in_original_argument_order() {
        let head = crate::tensor_symbol!("spenso_typst_tests::Interleaved");
        let tensor = function!(
            head,
            mink!(4, symbol!("mu")),
            bottom_representation(Some(symbol!("a"))),
            mink!(4, symbol!("nu")),
            bottom_representation(Some(symbol!("b")))
        );

        assert_eq!(
            notation(&tensor, SpensoPrintSettings::typst_options()),
            r#""Interleaved"^("mu")""_(a)""^("nu")""_(b)"#
        );
    }

    #[test]
    fn chain_markers_are_found_anywhere_and_reversal_is_transposed() {
        let head = crate::tensor_symbol!("spenso_typst_tests::MarkerTensor");
        let forward = function!(
            head,
            mink!(4, symbol!("mu")),
            Atom::var(SPENSO_TAG.chain_in),
            bottom_representation(Some(symbol!("a"))),
            Atom::var(SPENSO_TAG.chain_out),
            mink!(4, symbol!("nu"))
        );
        let reversed = SPENSO_TAG.reverse_flip_factor(forward.as_view());
        let body = r#""MarkerTensor"^("mu")""_(a)""^("nu")"#;

        assert_eq!(
            notation(&forward, SpensoPrintSettings::typst_options()),
            body
        );
        assert_eq!(
            notation(&reversed, SpensoPrintSettings::typst_options()),
            format!(r#"class("normal",{body})^(upright(T))"#)
        );

        let duplicate_input = [
            Atom::var(SPENSO_TAG.chain_in),
            Atom::var(SPENSO_TAG.chain_out),
            Atom::var(SPENSO_TAG.chain_in),
        ];
        let duplicate_views = duplicate_input
            .iter()
            .map(Atom::as_view)
            .collect::<Vec<_>>();
        assert_eq!(chain_markers(&duplicate_views), None);

        let valid_arguments = if let AtomView::Fun(function) = forward.as_view() {
            function.iter().collect::<Vec<_>>()
        } else {
            unreachable!()
        };
        assert_eq!(
            chain_markers(&valid_arguments),
            Some(ChainMarkers {
                input: 1,
                output: 3,
                orientation: ChainOrientation::Forward,
            })
        );
    }

    #[test]
    fn gamma_uses_bispinor_rows_and_schoonschip_slash_notation() {
        let gamma = gamma_symbol();
        let explicit = function!(
            gamma,
            bottom_representation(Some(symbol!("a"))),
            bottom_representation(Some(symbol!("b"))),
            mink!(4, symbol!("mu"))
        );
        assert_eq!(
            notation(&explicit, SpensoPrintSettings::typst_options()),
            r#"γ^("mu")""_(a thin b)"#
        );

        let p = crate::vector_symbol!("spenso_typst_tests::p");
        let factor = function!(
            gamma,
            Atom::var(SPENSO_TAG.chain_in),
            Atom::var(SPENSO_TAG.chain_out),
            compact_vector_atom_rep_first(p, 1, mink!(4))
        );
        assert_eq!(
            notation(&factor, SpensoPrintSettings::typst_options()),
            "cancel(p_(1))"
        );
    }

    #[test]
    fn contracted_spinors_are_bras_with_filled_positions_not_nested_indices() {
        let spinor = function!(
            crate::vector_symbol!("supplied_gamma_print::Q"),
            bottom_representation(None)
        );
        let momentum = function!(crate::vector_symbol!("supplied_gamma_print::p"), mink!(4));
        let contracted = function!(
            gamma_symbol(),
            &spinor,
            bottom_representation(None),
            &momentum
        );
        let original = contracted.clone();
        let options = SpensoPrintSettings::typst_options();
        let printed = notation(&contracted, options);
        assert!(
            printed.starts_with(r#"upright("⟨") Q upright("|")"#),
            "{printed}"
        );
        assert!(printed.contains("cancel(p)"), "{printed}");
        assert_eq!(printed.matches('●').count(), 1, "{printed}");
        assert_eq!(printed.matches("square.stroked").count(), 1, "{printed}");
        assert!(
            !printed.contains("Q_") && !printed.contains("Q^"),
            "{printed}"
        );
        assert_eq!(contracted, original);

        let generic = function!(
            crate::tensor_symbol!("supplied_gamma_print::A"),
            spinor,
            bottom_representation(None),
            momentum
        );
        let printed = notation(&generic, SpensoPrintSettings::typst_options());
        assert!(
            printed.starts_with(r#"upright("⟨") Q\,p upright("|")"#),
            "{printed}"
        );
        assert_eq!(printed.matches('●').count(), 1, "{printed}");
        assert_eq!(printed.matches('■').count(), 1, "{printed}");
        assert_eq!(printed.matches("square.stroked").count(), 1, "{printed}");
    }

    #[test]
    fn standalone_slashes_keep_only_their_actual_spinor_ports() {
        let p = function!(crate::vector_symbol!("slash_ports::p"), mink!(4));
        for (first, second, open) in [
            (
                bottom_representation(Some(symbol!("a"))),
                bottom_representation(Some(symbol!("b"))),
                0,
            ),
            (bottom_representation(None), bottom_representation(None), 2),
            (
                bottom_representation(Some(symbol!("a"))),
                bottom_representation(None),
                1,
            ),
        ] {
            let tensor = function!(gamma_symbol(), first, second, &p);
            for (options, slash, square) in [
                (
                    SpensoPrintSettings::typst_options(),
                    "cancel(p)",
                    "square.stroked",
                ),
                (
                    RenderOptions::latex()
                        .custom_print_mode(SpensoPrintSettings::typst().print_mode()),
                    r"\cancel{p}",
                    r"\square",
                ),
                (
                    SpensoPrintSettings::compact().nice_symbolica(),
                    "slashed(p)",
                    "□",
                ),
            ] {
                let rendered = notation(&tensor, options);
                assert!(rendered.contains(slash), "{rendered}");
                assert_eq!(rendered.matches(square).count(), open, "{rendered}");
            }
        }
    }

    #[test]
    fn consumed_compact_vectors_do_not_acquire_open_placeholders() {
        let p = function!(crate::vector_symbol!("compact_ports::p"), mink!(4));
        let q = function!(crate::vector_symbol!("compact_ports::q"), mink!(4));
        let tensor = function!(crate::tensor_symbol!("compact_ports::T"), &p, mink!(4));
        let dot = function!(SPENSO_TAG.dot, &p, &q);
        let matrix = function!(
            crate::tensor_symbol!("compact_ports::M"),
            Atom::var(SPENSO_TAG.chain_in),
            Atom::var(SPENSO_TAG.chain_out)
        );
        let chain = SPENSO_TAG.chain(p.clone(), q.clone(), [matrix]);
        for (options, square) in [
            (SpensoPrintSettings::typst_options(), "square.stroked"),
            (
                RenderOptions::latex().custom_print_mode(SpensoPrintSettings::typst().print_mode()),
                r"\square",
            ),
            (SpensoPrintSettings::compact().nice_symbolica(), "□"),
        ] {
            for (atom, open) in [(&p, 1), (&tensor, 1), (&dot, 0), (&chain, 0)] {
                let rendered = notation(atom, options.clone());
                assert_eq!(rendered.matches(square).count(), open, "{rendered}");
            }
        }
    }

    #[test]
    fn compact_vectors_render_as_dot_products_and_chain_endpoints() {
        let p = crate::vector_symbol!("spenso_typst_tests::dot_p");
        let q = crate::vector_symbol!("spenso_typst_tests::dot_q");
        let left = compact_vector_atom(p, 1, mink!(4));
        let right = compact_vector_atom_rep_first(q, 2, mink!(4));
        let dot = function!(SPENSO_TAG.dot, left, right);

        assert_eq!(
            notation(&dot, SpensoPrintSettings::typst_options()),
            r#""dot_p"_(1) dot "dot_q"_(2)"#
        );

        let u = crate::vector_symbol!("spenso_typst_tests::u");
        let v = crate::vector_symbol!("spenso_typst_tests::v");
        let gamma = gamma_symbol();
        let factor = function!(
            gamma,
            Atom::var(SPENSO_TAG.chain_in),
            Atom::var(SPENSO_TAG.chain_out),
            mink!(4, symbol!("mu"))
        );
        let chain = SPENSO_TAG.chain(
            compact_vector_atom(u, 1, bottom_representation(None)),
            compact_vector_atom_rep_first(v, 2, bottom_representation(None)),
            [factor],
        );
        assert_eq!(
            notation(&chain, SpensoPrintSettings::typst_options()),
            r#"upright("⟨") u_(1) upright("|") γ^("mu") upright("|") v_(2) upright("⟩")"#
        );
    }

    #[test]
    fn dot_products_group_factors_and_power_bases() {
        let vectors = [
            crate::vector_symbol!("dot_spacing::p"),
            crate::vector_symbol!("dot_spacing::q"),
            crate::vector_symbol!("dot_spacing::r"),
            crate::vector_symbol!("dot_spacing::s"),
        ]
        .map(|name| function!(name, mink!(4)));
        let [p, q, r, s] = &vectors;
        let left = function!(SPENSO_TAG.dot, p, q);
        let right = function!(SPENSO_TAG.dot, r, s);
        let product = &left * &right;
        let options = SpensoPrintSettings::typst_options();
        assert_eq!(left.render().with(&options).to_string(), "p dot q");
        // The scalar factors commute.
        let printed = product.render().with(&options).to_string();
        assert!(matches!(
            printed.as_str(),
            "(p dot q) (r dot s)" | "(r dot s) (p dot q)"
        ));
        let power = left.pow(2).render().with(&options).to_string();
        assert_eq!(power, "(p dot q)^2");
    }

    #[test]
    fn custom_print_passes_the_role_to_a_callback_and_reports_its_decline() {
        let symbol = symbol!(
            "custom_print_role::f",
            print = |_, ctx| {
                let source = match ctx.role() {
                    PrintRole::PowerBase => "<mi>base</mi>",
                    _ => "<mi>root</mi>",
                };
                (!ctx.mode().is_typst()).then(|| PrintFragment::raw(source))
            }
        );
        for atom in [Atom::var(symbol), function!(symbol, 1)] {
            let print =
                |options: RenderOptions, role| tensor_custom_print(atom.as_view(), &options, role);
            for options in [RenderOptions::mathml(), RenderOptions::latex()] {
                let root = print(options.clone(), PrintRole::Root);
                assert_eq!(root.as_deref(), Some("<mi>root</mi>"));
                let base = print(options, PrintRole::PowerBase);
                assert_eq!(base.as_deref(), Some("<mi>base</mi>"));
            }
            assert_eq!(print(RenderOptions::typst(), PrintRole::Root), None);
        }
    }

    #[test]
    fn custom_print_declines_templates_that_do_not_fit_in_every_mode() {
        let fixed = symbol!(
            "custom_print_template::fixed",
            print = PrintFragment::arg(1)
        );
        let callable = symbol!(
            "custom_print_template::callable",
            print = |_, _| Some(PrintFragment::arg(1))
        );
        for symbol in [fixed, callable] {
            for (options, shown) in [
                (RenderOptions::new(), "7"),
                (RenderOptions::latex(), "7"),
                (RenderOptions::typst(), "7"),
                (
                    RenderOptions::mathml(),
                    "<mrow><mrow><mn>7</mn></mrow></mrow>",
                ),
            ] {
                let print =
                    |atom: Atom| tensor_custom_print(atom.as_view(), &options, PrintRole::Root);
                assert_eq!(print(function!(symbol, 5, 7)).as_deref(), Some(shown));
                assert_eq!(print(function!(symbol, 5)), None);
            }
        }
    }

    #[test]
    fn custom_print_leaves_lossless_output_to_symbolica() {
        let template = symbol!(
            "custom_print_lossless::template",
            print = PrintFragment::raw("T")
        );
        let callable = symbol!(
            "custom_print_lossless::callable",
            print = |_, _| Some(PrintFragment::raw("C"))
        );
        let declining = symbol!(
            "custom_print_lossless::declining",
            print = |_, _| None::<PrintFragment>
        );
        assert!(RenderOptions::file().numbers.lossless_floats);
        for symbol in [template, callable, declining] {
            for atom in [Atom::var(symbol), function!(symbol, 1)] {
                for options in [
                    RenderOptions::file(),
                    RenderOptions::typst().lossless_floats(true),
                    RenderOptions::mathml().lossless_floats(true),
                ] {
                    assert_eq!(
                        tensor_custom_print(atom.as_view(), &options, PrintRole::Root),
                        None
                    );
                }
            }
        }
    }

    #[test]
    fn dot_notation_requires_equal_self_dual_representations() {
        let p = crate::vector_symbol!("spenso_typst_tests::checked_dot_p");
        let q = crate::vector_symbol!("spenso_typst_tests::checked_dot_q");
        let options = SpensoPrintSettings::typst_options();
        let invalid_pairs = [
            (
                compact_vector_atom(p, 1, mink!(4)),
                compact_vector_atom(q, 2, mink!(5)),
            ),
            (
                compact_vector_atom(p, 1, mink!(4)),
                compact_vector_atom(q, 2, bottom_representation(None)),
            ),
            (
                compact_vector_atom(p, 1, lor!(4)),
                compact_vector_atom(q, 2, lor!(4)),
            ),
        ];

        for (left, right) in invalid_pairs {
            let dot = function!(SPENSO_TAG.dot, left, right);
            assert!(
                structured::structured_print(
                    dot.as_view(),
                    &options,
                    &StructuredPrintContext::default()
                )
                .is_none()
            );
        }
    }

    #[test]
    fn numeric_vector_arguments_are_labels_below_the_head() {
        let head = SymbolBuilder::new(wrap_symbol!("spenso_typst_tests::Momentum"))
            .with_tags([SPENSO_TAG.tensor.as_str(), SPENSO_TAG.rank1.as_str()])
            .with_print_output(tensor_print)
            .build()
            .unwrap();
        Notation {
            head: Some(IndexDisplay::symbol("q").unwrap()),
            ..Notation::default()
        }
        .register(head)
        .unwrap();
        let momentum = function!(head, 6, 16);
        assert_eq!(
            momentum
                .render()
                .with(&SpensoPrintSettings::typst_options())
                .to_string(),
            "q_(6 thin 16)"
        );
        let mut plain = SpensoPrintSettings::typst().nice_symbolica();
        plain.style.color_builtin_symbols = false;
        assert_eq!(momentum.render().with(&plain).to_string(), "q_(6,16)");
        let latex =
            RenderOptions::latex().custom_print_mode(SpensoPrintSettings::typst().print_mode());
        assert_eq!(momentum.render().with(&latex).to_string(), r"q_{6\,16}");
        assert_eq!(notation(&Atom::var(head), RenderOptions::typst()), "q");
        assert!(momentum.to_string().contains("Momentum"));
    }

    #[test]
    fn graph_index_labels_use_subscripts_and_keep_nondefault_slots() {
        for label in ["s", "t", "e", "v"] {
            let head = SymbolBuilder::new(NamespacedSymbol::parse(&format!(
                "spenso_index_label_tests::{label}"
            )))
            .with_tags(["spenso::index".to_owned()])
            .with_print_output(tensor_print)
            .build()
            .unwrap();
            Notation {
                index_label: Some(IndexDisplay::symbol(label).unwrap()),
                ..Notation::default()
            }
            .register(head)
            .unwrap();
            for (slot, decimal, unicode) in
                [(0, "7.0", "₇.₀"), (1, "7.1", "₇.₁"), (2, "7.2", "₇.₂")]
            {
                let index = function!(head, 7, slot);
                let canonical = index.to_canonical_string();
                let (decimal, unicode) = if matches!(label, "s" | "t") && slot == 1 {
                    ("7", "₇")
                } else {
                    (decimal, unicode)
                };
                let mut plain = SpensoPrintSettings::typst().nice_symbolica();
                plain.style.color_builtin_symbols = false;
                assert_eq!(
                    index.render().with(&plain).to_string(),
                    format!("{label}{unicode}")
                );
                let latex = RenderOptions::latex()
                    .custom_print_mode(SpensoPrintSettings::typst().print_mode());
                assert_eq!(
                    index.render().with(&latex).to_string(),
                    format!("{label}_{{{decimal}}}")
                );
                assert_eq!(
                    index
                        .render()
                        .with(&SpensoPrintSettings::typst_options())
                        .to_string(),
                    format!("{label}_({})", decimal.replace('.', r#" "." "#))
                );
                assert_eq!(index.to_canonical_string(), canonical);
            }
        }
    }

    #[test]
    fn typst_preparation_overrides_callbacks_and_preserves_idenso_heads() {
        let callback_head = SymbolBuilder::new(wrap_symbol!("spenso_typst_tests::CallbackTensor"))
            .with_tags([SPENSO_TAG.tensor.clone()])
            .with_print_output(|_, _| Some(PrintFragment::raw("wrong-callback")))
            .build()
            .unwrap();
        let tensor = function!(callback_head, mink!(4, symbol!("mu")));
        assert_eq!(
            notation(&tensor, SpensoPrintSettings::typst_options()),
            r#""CallbackTensor"^("mu")"#
        );

        for (name, expected) in [
            ("spenso::projp", "ℙ_p"),
            ("spenso::projm", "ℙ_m"),
            ("spenso::gamma5", "γ_5"),
            ("spenso::gamma0", "γ_0"),
        ] {
            let symbol = SymbolBuilder::new(NamespacedSymbol::parse(name))
                .with_tags([SPENSO_TAG.tensor.clone()])
                .build()
                .unwrap();
            assert_eq!(
                notation(&Atom::var(symbol), RenderOptions::typst()),
                expected
            );
        }
    }

    #[test]
    fn canonical_trace_flattens_only_the_cyclic_factor_container() {
        let gamma = gamma_symbol();
        let gamma_mu = function!(
            gamma,
            Atom::var(SPENSO_TAG.chain_in),
            Atom::var(SPENSO_TAG.chain_out),
            mink!(4, symbol!("mu"))
        );
        let gamma_nu = function!(
            gamma,
            Atom::var(SPENSO_TAG.chain_in),
            Atom::var(SPENSO_TAG.chain_out),
            mink!(4, symbol!("nu"))
        );
        let trace = SPENSO_TAG.trace(mink!(4), [cyclic!(gamma_mu, gamma_nu)]);

        assert_eq!(
            notation(&trace, SpensoPrintSettings::typst_options()),
            r#"upright("Tr")(γ^("mu") γ^("nu"))"#
        );
    }
}
