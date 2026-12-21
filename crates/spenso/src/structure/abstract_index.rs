#[cfg(feature = "symbolica")]
use eyre::Result;

use serde::Deserialize;
use serde::Serialize;
use std::fmt::Debug;
use std::hash::Hash;
#[cfg(feature = "symbolica")]
use std::iter;
use std::ops::AddAssign;
use std::sync::atomic::AtomicUsize;
use std::sync::atomic::Ordering;
#[cfg(feature = "symbolica")]
use symbolica::atom::AtomOrView;
#[cfg(feature = "symbolica")]
use symbolica::{
    atom::Symbol,
    atom::{Atom, AtomView},
    get_symbol,
    printer::{Precedence, PrintFragment, PrintUserData, RenderExt, RenderOptions},
    symbol, try_parse, try_symbol,
};

#[cfg(feature = "symbolica")]
use nu_ansi_term::Color::DarkGray;

#[cfg(feature = "symbolica")]
use symbolica::coefficient::CoefficientView;

#[cfg(feature = "symbolica")]
use crate::network::tags::structured::yields_to_scope;
#[cfg(feature = "symbolica")]
use crate::network::tags::{SPENSO_TAG, mathml};
#[cfg(feature = "symbolica")]
use crate::shadowing::symbolica_utils::{SpensoPrintBackend, SpensoPrintSettings};
#[cfg(feature = "symbolica")]
use crate::structure::slot::{ParseableAind, SlotMatcher};
use crate::utils::{to_subscript, to_superscript};
#[cfg(feature = "symbolica")]
use symbolica_utils::SerializableSymbol;

use thiserror::Error;

use super::slot::AbsInd;
use super::slot::DummyAind;

#[cfg(feature = "symbolica")]
mod scoped;
#[cfg(feature = "symbolica")]
pub use scoped::ScopedIndex;

/// Marks generated dummy symbols whose visible names may use an index palette.
pub const DUMMY_INDEX_TAG: &str = "spenso::dummy-index";

pub const ABSTRACTIND: &str = "aind";

pub const UPIND: &str = "uind";

pub const DOWNIND: &str = "dind";

pub const SELFDUALIND: &str = "sind";

#[cfg(feature = "symbolica")]
const OPENIND: &str = "spenso::open_index";

#[cfg(feature = "symbolica")]
pub struct AindSymbols {
    pub aind: Symbol,
    pub uind: Symbol,
    pub dind: Symbol,
    pub selfdualind: Symbol,
    pub openind: Symbol,
    pub scope: Symbol,
    pub cind: Symbol,
    pub find: Symbol,
}

#[cfg(feature = "symbolica")]
#[cfg(test)]
mod test {
    use std::collections::{BTreeSet, HashSet};
    use symbolica::printer::ColorMode;

    use symbolica::atom::{AtomCore, FunctionBuilder};
    use symbolica::function;
    use symbolica::id::Replacement;

    use crate::shadowing::symbolica_utils::SpensoPrintSettings;

    use super::*;

    #[test]
    fn normalisation() {
        let f = symbol!("f");
        let g = symbol!("g");
        let f1 = function!(f, Atom::num(1));
        let f2 = function!(f, Atom::num(2));

        let atom = function!(
            AIND_SYMBOLS.dind,
            function!(AIND_SYMBOLS.dind, function!(AIND_SYMBOLS.uind, Atom::Zero))
        );
        assert_eq!(atom, Atom::Zero, "{atom}");

        let atom = function!(AIND_SYMBOLS.dind, function!(AIND_SYMBOLS.dind, f1.clone()));
        assert_eq!(atom, f1, "{atom}");
        let fa = function!(f, symbol!("a__"));

        let atom = function!(g, function!(AIND_SYMBOLS.dind, f1.clone()), f2.clone());
        let tgt = function!(g, f1.clone(), function!(AIND_SYMBOLS.dind, f2.clone()));

        let rep = atom
            .replace(fa.clone())
            .with(function!(AIND_SYMBOLS.dind, fa));

        assert_eq!(rep, tgt, "{rep} not equal to {tgt}");

        let atom = function!(g, function!(AIND_SYMBOLS.aind, f1.clone()), f2.clone());
        let tgt = function!(g, f1, function!(AIND_SYMBOLS.aind, f2));
        let rep = atom.replace_multiple(&[
            Replacement::new(
                fa.clone().to_pattern(),
                function!(AIND_SYMBOLS.aind, fa).to_pattern(),
            ),
            Replacement::new(function!(AIND_SYMBOLS.aind, fa).to_pattern(), fa.clone()),
        ]);

        let rep2 = atom.replace_multiple(&[
            Replacement::new(function!(AIND_SYMBOLS.aind, fa).to_pattern(), fa.clone()),
            Replacement::new(
                fa.clone().to_pattern(),
                function!(AIND_SYMBOLS.aind, fa).to_pattern(),
            ),
        ]);

        assert_eq!(rep, tgt, "{rep} not equal to {tgt}");
        assert_eq!(rep2, tgt, "{rep2} not equal to {tgt}");
    }

    #[test]
    fn concrete_indices_close_in_every_text_mode() {
        let index = function!(AIND_SYMBOLS.cind, Atom::num(1), Atom::num(2));

        assert_eq!(
            index
                .render()
                .with(&SpensoPrintSettings::typst_options())
                .to_string(),
            "[1,2]"
        );

        let mut compact = SpensoPrintSettings::compact().nice_symbolica();
        compact.style.color_builtin_symbols = false;
        assert_eq!(index.render().with(&compact).to_string(), "[1,2]");
    }

    #[test]
    fn concrete_indices_are_bracketed_numbers_in_mathml() {
        let mathml = |atom: &Atom| atom.render().with(&RenderOptions::mathml()).to_string();
        let cind = function!(AIND_SYMBOLS.cind, Atom::num(0), Atom::num(3));
        // Each coordinate is printed as an argument in its own row, which can
        // carry its path and be paged.
        let html = mathml(&cind);
        assert!(
            html.contains(
                "<mo>[</mo><mrow><mrow><mn>0</mn></mrow><mo>,</mo>\
                 <mrow><mn>3</mn></mrow></mrow><mo>]</mo>"
            ),
            "{html}"
        );
        let html = mathml(&function!(AIND_SYMBOLS.find, Atom::num(7)))
            .replace("<mrow>", "")
            .replace("</mrow>", "");
        assert!(html.contains("<mo>{</mo><mn>7</mn><mo>}</mo>"), "{html}");
        // Symbolic, negative, fractional, missing or extra coordinates keep their call.
        for (index, name) in [
            (
                function!(AIND_SYMBOLS.cind, Atom::var(symbol!("a"))),
                "cind",
            ),
            (function!(AIND_SYMBOLS.cind, Atom::num(-1)), "cind"),
            (
                function!(AIND_SYMBOLS.cind, Atom::num(1) / Atom::num(2)),
                "cind",
            ),
            (FunctionBuilder::new(AIND_SYMBOLS.cind).finish(), "cind"),
            (FunctionBuilder::new(AIND_SYMBOLS.find).finish(), "find"),
            (
                function!(AIND_SYMBOLS.find, Atom::num(1), Atom::num(2)),
                "find",
            ),
        ] {
            let html = mathml(&index);
            assert!(html.contains(name), "{html}");
            assert!(!html.contains("<mo>[</mo>"), "{html}");
            assert!(!html.contains("<mo>{</mo>"), "{html}");
        }
        // Text that is read back is unchanged.
        assert_eq!(cind.to_string(), "cind(0,3)");
    }

    #[test]
    fn concrete_indices_keep_their_calls_in_files() {
        let mode = SpensoPrintSettings::compact().print_mode();
        let file = RenderOptions::file().custom_print_mode(mode);
        for index in [
            function!(AIND_SYMBOLS.cind, Atom::num(1), Atom::num(2)),
            function!(AIND_SYMBOLS.find, Atom::num(3)),
            function!(AIND_SYMBOLS.dind, Atom::num(1)),
        ] {
            let printed = index.render().with(&file).to_string();
            assert_eq!(try_parse!(&printed).unwrap(), index, "{printed}");
        }
    }

    #[test]
    fn index_brackets_follow_the_color_policy() {
        let cind = function!(AIND_SYMBOLS.cind, Atom::num(1), Atom::num(2));
        let find = function!(AIND_SYMBOLS.find, Atom::num(3));
        let dind = function!(AIND_SYMBOLS.dind, Atom::num(1));
        let settings = SpensoPrintSettings::compact();
        for (index, plain, latex, opening) in [
            (cind, "[1,2]", "[1,2]", "\u{1b}[90m[\u{1b}[0m"),
            (find, "{3}", "{3}", "\u{1b}[90m{\u{1b}[0m"),
            (dind, "_1", "_{1}", "\u{1b}[90m_\u{1b}[0m"),
        ] {
            let printed = |options: &RenderOptions| index.render().with(options).to_string();
            let terminal = settings.nice_symbolica();
            assert!(terminal.style.color_builtin_symbols);
            assert_eq!(
                printed(&terminal.clone().color_mode(ColorMode::Never)),
                plain
            );
            let colored = printed(&terminal.color_mode(ColorMode::Always));
            assert!(colored.starts_with(opening), "{colored:?}");
            // Escape codes never enter another syntax, whatever the color mode.
            let latex_options = RenderOptions::latex()
                .custom_print_mode(settings.print_mode())
                .color_builtin_symbols(true)
                .color_mode(ColorMode::Always);
            assert_eq!(printed(&latex_options), latex);
        }
    }

    #[test]
    fn lower_indices_use_valid_native_typst_attachment() {
        let index = function!(AIND_SYMBOLS.dind, Atom::num(1));

        assert_eq!(
            index
                .render()
                .with(&SpensoPrintSettings::typst_options())
                .to_string(),
            "attach(nothing,b:1)"
        );

        let mut compact = SpensoPrintSettings::compact().nice_symbolica();
        compact.style.color_builtin_symbols = false;
        assert_eq!(index.render().with(&compact).to_string(), "_1");
    }

    #[test]
    fn numeric_indices_round_trip_without_narrowing() {
        for (index, written) in [
            (AbstractIndex::Normal(0), "0".to_owned()),
            (AbstractIndex::Normal(7), "7".to_owned()),
            (AbstractIndex::Normal(usize::MAX), usize::MAX.to_string()),
            (
                AbstractIndex::Dualize(usize::MAX),
                format!("-{}", usize::MAX),
            ),
            (AbstractIndex::from(isize::MIN), isize::MIN.to_string()),
            (AbstractIndex::from(i32::MIN), i32::MIN.to_string()),
            (AbstractIndex::Double(u16::MAX, 2), "65535/2".to_owned()),
            (AbstractIndex::Double(1, u16::MAX), "1/65535".to_owned()),
        ] {
            let atom = try_parse!(&written).unwrap();
            assert_eq!(index.to_atom(), atom, "serialization of {written}");
            assert_eq!(AbstractIndex::try_from(atom.as_view()).unwrap(), index);
        }
        assert_eq!(
            AbstractIndex::Added(usize::MAX).to_atom(),
            try_parse!(&usize::MAX.to_string()).unwrap()
        );
        if usize::BITS > 32 {
            let large = try_parse!("4294967303").unwrap();
            assert_ne!(
                AbstractIndex::try_from(large.as_view()).unwrap(),
                AbstractIndex::Normal(7)
            );
        }
    }

    #[test]
    fn numeric_indices_reject_unrepresentable_values() {
        let beyond_range = Atom::num(usize::MAX) + Atom::one();
        for atom in [
            beyond_range.clone(),
            -beyond_range,
            Atom::num((65_537, 2)),
            Atom::num((1, 65_536)),
            Atom::num((-1, 2)),
            Atom::one() + Atom::i(),
            Atom::num(usize::MAX) + Atom::i(),
        ] {
            assert!(
                AbstractIndex::try_from(atom.as_view()).is_err(),
                "accepted an inexact index: {atom}"
            );
        }
    }

    #[test]
    fn named_indices_preserve_identity_and_reject_malformed_calls() {
        let source = symbol!("index_test::source", tags = [SPENSO_TAG.index.clone()]);
        let sink = symbol!("index_test::sink", tags = [SPENSO_TAG.index.clone()]);
        let indices = [
            AbstractIndex::Named(source.into(), 7, 0),
            AbstractIndex::Named(sink.into(), 7, 0),
            AbstractIndex::Named(source.into(), 7, 1),
            AbstractIndex::Named(source.into(), usize::MAX, usize::MAX),
        ];
        assert_eq!(HashSet::from(indices).len(), indices.len());
        for index in indices {
            assert_eq!(
                AbstractIndex::try_from(index.to_atom().as_view()).unwrap(),
                index
            );
        }
        for atom in [
            function!(source),
            function!(source, -1),
            function!(source, (1, 2)),
            function!(source, 7, (1, 2)),
            function!(source, 7, -1),
            function!(source, 7, 0, 1),
            function!(symbol!("index_test::untagged"), 7, 0),
        ] {
            assert!(AbstractIndex::try_from(atom.as_view()).is_err());
        }
    }

    #[test]
    fn named_local_zero_has_one_canonical_argument() {
        let head = symbol!("index_test::local_zero", tags = [SPENSO_TAG.index.clone()]);
        let short = function!(head, 17);
        let long = function!(head, 17, 0);
        let index = AbstractIndex::Named(head.into(), 17, 0);
        assert_eq!(AbstractIndex::try_from(short.as_view()).unwrap(), index);
        assert_eq!(AbstractIndex::try_from(long.as_view()).unwrap(), index);
        assert_eq!(index.to_atom(), short);
        assert_eq!(index.to_string(), short.to_string());
    }

    #[test]
    fn open_index_atom_round_trips() {
        let index = AbstractIndex::Open { owner: 17, axis: 3 };
        let atom = index.to_atom();

        assert_eq!(AbstractIndex::try_from(atom.as_view()).unwrap(), index);
        assert_eq!(atom.to_plain_string(), "spenso::open_index(17,3)");

        let large = AbstractIndex::Open {
            owner: usize::MAX,
            axis: usize::MAX - 1,
        };
        assert_eq!(
            AbstractIndex::try_from(large.to_atom().as_view()).unwrap(),
            large
        );
    }

    #[test]
    fn open_indices_use_ordinary_value_semantics() {
        let first = AbstractIndex::Open { owner: 1, axis: 2 };
        let same = AbstractIndex::Open { owner: 1, axis: 2 };
        let other_axis = AbstractIndex::Open { owner: 1, axis: 3 };
        let other_owner = AbstractIndex::Open { owner: 2, axis: 2 };

        assert_eq!(first, same);
        assert_ne!(first, other_axis);
        assert_ne!(first, other_owner);
        assert_eq!(HashSet::from([first, same, other_axis]).len(), 2);
        assert_eq!(
            BTreeSet::from([other_owner, other_axis, first])
                .into_iter()
                .collect::<Vec<_>>(),
            vec![first, other_axis, other_owner]
        );
    }

    #[test]
    fn malformed_open_index_atom_is_rejected() {
        let atom = function!(AIND_SYMBOLS.openind, Atom::num(1));

        assert!(matches!(
            AbstractIndex::try_from(atom.as_view()),
            Err(AbstractIndexError::NotIndex(_))
        ));
    }

    #[test]
    fn wrapping_indices_preserves_open_axis_markers() {
        use crate::structure::{
            representation::{Euclidean, RepName},
            slot::IsAbstractSlot,
        };
        let rep = Euclidean {}.new_rep(2);
        let owner = AbstractIndex::fresh_open_owner();
        let open = rep
            .slot::<AbstractIndex, _>(AbstractIndex::Open { owner, axis: 1 })
            .to_atom();
        let explicit = rep
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(74801))
            .to_atom();
        let scope = symbol!("scope_tests::auto_axis_scope");
        let value = function!(
            crate::tensor_symbol!("scope_tests::mixed_axes"),
            &open,
            &explicit
        );
        let expected = function!(
            crate::tensor_symbol!("scope_tests::mixed_axes"),
            &open,
            rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(74801).scoped(scope))
                .to_atom()
        );
        let wrapped = AbstractIndex::wrap_expression(value.as_view(), scope, |_| true);
        assert_eq!(wrapped, expected);
        assert_eq!(
            AbstractIndex::wrap_expression(wrapped.as_view(), scope, |_| true),
            wrapped
        );
    }

    #[test]
    fn scoped_index_symbol_uses_initialized_bundle() {
        // Trigger the registered extension initializer before consulting its
        // public cached accessor. Symbolica's builtin-name set only covers its
        // own namespace, so query the registered extension symbol directly.
        let _ = symbolica::state::State::is_builtin("sin");
        let registered = Symbol::get_symbol(symbolica::wrap_symbol!("spenso::index_scope"))
            .expect("the extension initializer registers the scope symbol");
        let scope_symbol = AbstractIndex::scope_symbol();
        assert_eq!(scope_symbol, registered);
        assert_eq!(scope_symbol, AIND_SYMBOLS.scope);
        assert!(scope_symbol.has_tag(&SPENSO_TAG.index));
        let index = AbstractIndex::Normal(7).scoped(symbol!("scope_bundle_test"));
        let atom = index.to_atom();
        assert_eq!(atom.as_view().get_symbol(), Some(scope_symbol));
        assert_eq!(AbstractIndex::try_from(atom.as_view()).unwrap(), index);
    }

    #[test]
    fn scoped_indices_retain_identity_and_round_trip() {
        let hedge = symbol!("scope_tests::hedge", tags = [SPENSO_TAG.index.clone()]);
        let bra = symbol!("scope_tests::bra");
        let outer = symbol!("scope_tests::outer");
        for base in [
            AbstractIndex::Normal(3),
            AbstractIndex::from(symbol!("mu")),
            AbstractIndex::Named(hedge.into(), 7, 1),
            AbstractIndex::Open { owner: 2, axis: 1 },
        ] {
            let scoped = base.scoped(bra);
            assert_ne!(base, scoped);
            assert_eq!(scoped.scoped(bra), scoped);
            assert_ne!(scoped.scoped(outer), scoped);
            assert_ne!(scoped.scoped(outer), base.scoped(outer).scoped(bra));
            for value in [scoped, scoped.scoped(outer)] {
                assert_eq!(
                    AbstractIndex::try_from(value.to_atom().as_view()).unwrap(),
                    value
                );
                let json = serde_json::to_string(&value).unwrap();
                assert_eq!(serde_json::from_str::<AbstractIndex>(&json).unwrap(), value);
            }
        }
    }
}

#[cfg(feature = "symbolica")]
/// The coordinates of a concrete index call with `arity` arguments, or any positive
/// number of them. `None` keeps the native call: of non-integer or missing
/// coordinates, and of output that must be read back.
fn coordinates(
    index: AtomView<'_>,
    options: &RenderOptions,
    arity: Option<usize>,
) -> Option<Vec<usize>> {
    let AtomView::Fun(f) = index else {
        return None;
    };
    let nargs = f.get_nargs();
    if options.numbers.lossless_floats || nargs == 0 || arity.is_some_and(|n| n != nargs) {
        return None;
    }
    f.iter().map(|c| usize::try_from(c).ok()).collect()
}

#[cfg(feature = "symbolica")]
/// Concrete coordinates, delimited like the flat outputs. MathML keeps each
/// coordinate as an argument, so it retains its path and the list can be paged.
fn print_coordinates(
    index: AtomView<'_>,
    options: &RenderOptions,
    arity: Option<usize>,
    (open, close): (&str, &str),
) -> Option<PrintFragment> {
    let coordinates = coordinates(index, options, arity)?;
    if options.mode.is_mathml() {
        return Some(
            PrintFragment::fenced(open, PrintFragment::arguments(), close)
                .with_precedence(Precedence::Atom),
        );
    }
    SpensoPrintSettings::resolve(options)?;
    let list = coordinates
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    Some(PrintFragment::raw(format!(
        "{}{list}{}",
        SpensoPrintSettings::highlight(options, DarkGray, open),
        SpensoPrintSettings::highlight(options, DarkGray, close)
    )))
}

#[cfg(feature = "symbolica")]
impl AindSymbols {
    pub fn dual<'a, A: Into<AtomOrView<'a>>>(&self, arg: A) -> Atom {
        symbolica::function!(self.dind, arg.into().as_view())
    }
}
#[cfg(feature = "symbolica")]
crate::symbolica_init_lazy_static! {
pub static AIND_SYMBOLS, AIND_SYMBOLS_INNER: AindSymbols = || AindSymbols {
        cind: symbol!(
            super::concrete_index::CONCRETEIND,
            print = |a, ctx| print_coordinates(a, ctx.options(), None, ("[", "]"))
        ),
        find: symbol!(
            super::concrete_index::FLATIND,
            print = |a, ctx| print_coordinates(a, ctx.options(), Some(1), ("{", "}"))
        ),
        aind: symbol!(ABSTRACTIND),
        uind: symbol!(
            UPIND,
            norm = |view, out| {
                if let AtomView::Fun(f) = view
                    && f.get_nargs() == 1
                {
                    **out = f.iter().next().unwrap().to_owned();
                }
            },
            tag = SPENSO_TAG.upper,
            print = |_, ctx| {
                match ctx.options().custom_print_mode.get("typst") {
                    Some(PrintUserData::Integer(1)) => {
                        let body = r#"(..arg)={
let args = arg.pos().map(to-eq).join("")
(content: args,upper:true)
}"#;
                        Some(PrintFragment::raw(body))
                    }
                    _ => None,
                }
            }
        ),
        dind: symbol!(
            DOWNIND,
            norm = |view, out| {
                if let AtomView::Fun(dind1) = view
                    && dind1.get_nargs() == 1
                {
                    let arg = dind1.iter().next().unwrap();
                    if let AtomView::Fun(inarg) = arg {
                        if inarg.get_nargs() == 1 && inarg.get_symbol() == dind1.get_symbol() {
                            **out = inarg.iter().next().unwrap().to_owned();
                        } else if inarg.get_symbol().has_tag(&SPENSO_TAG.self_dual) {
                            **out = arg.to_owned();
                        }
                    }
                }
            },
            tag = SPENSO_TAG.lower,
            print = |a, ctx| {
                let opt = ctx.options();
                // Output that is read back keeps the call.
                if yields_to_scope(opt) || opt.numbers.lossless_floats {
                    return None;
                }
                if opt.mode.is_mathml() {
                    return mathml::render(a, opt, ctx.role(), &|_, _| None).map(PrintFragment::raw);
                }
                if matches!(
                    opt.custom_print_mode.get("typst"),
                    Some(PrintUserData::Integer(1))
                ) {
                    let body = r#"(..arg)={
let args = arg.pos().map(to-eq).join("")
(content: args,lower:true)
}"#;
                    Some(PrintFragment::raw(body))
                } else if let Some(resolved) = SpensoPrintSettings::resolve(opt) {
                    let AtomView::Fun(f) = a else {
                        return None;
                    };

                    let is_typst = resolved.backend == SpensoPrintBackend::Typst;
                    let is_latex = resolved.backend == SpensoPrintBackend::Latex;
                    let mut out = if is_typst {
                        "attach(nothing,b:".to_string()
                    } else {
                        SpensoPrintSettings::highlight(opt, DarkGray, "_")
                    };
                    if f.get_nargs() != 1 {
                        return None;
                    }
                    let arg = f.iter().next().unwrap();
                    if is_latex {
                        out.push('{');
                    }
                    out.push_str(&arg.render().with(opt).to_string());
                    if is_typst {
                        out.push(')');
                    } else if is_latex {
                        out.push('}');
                    }
                    Some(PrintFragment::raw(out))
                } else {
                    None
                }
            }
        ),
        openind: symbol!(OPENIND),
        scope: symbol!("spenso::index_scope", tags = [SPENSO_TAG.index.clone()]),
        selfdualind: symbol!(
            SELFDUALIND,
            norm = |view, out| {
                if let AtomView::Fun(f) = view
                    && f.get_nargs() == 1
                {
                    **out = f.iter().next().unwrap().to_owned();
                }
            }
        ),
};
}

static DUMMYCOUNTER: AtomicUsize = AtomicUsize::new(0);
static OPEN_OWNER: AtomicUsize = AtomicUsize::new(0);
/// A type that represents the name of an index in a tensor.
#[derive(
    Debug,
    Copy,
    Clone,
    Ord,
    PartialOrd,
    Eq,
    PartialEq,
    Hash,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
    // bincode_trait_derive::BorrowDecodeFromDecode,
)]
#[cfg_attr(
    feature = "symbolica",
    trait_decode(trait = symbolica::state::HasStateMap),
)]
pub enum AbstractIndex {
    Normal(usize),
    Dualize(usize),
    Double(u16, u16),
    Dummy(usize),
    Added(usize),
    #[cfg(feature = "symbolica")]
    Symbol(SerializableSymbol),
    /// An unresolved concrete storage port.
    ///
    /// `owner` separates tensor occurrences, while `axis` identifies a port within an
    /// occurrence. Network operations refresh owners before combining their graphs.
    Open {
        owner: usize,
        axis: usize,
    },
    /// A tagged index call with a natural owner and local index, preserving its head.
    /// Local zero is written as `head(owner)`; `head(owner, 0)` parses identically.
    #[cfg(feature = "symbolica")]
    Named(SerializableSymbol, usize, usize),
    /// An index in an independent copy of a tensor, retaining its original identity.
    #[cfg(feature = "symbolica")]
    Scoped(ScopedIndex),
}

impl AbsInd for AbstractIndex {}

impl AbstractIndex {
    /// Allocate an occurrence identity shared by symbolic and concrete open ports.
    pub fn fresh_open_owner() -> usize {
        OPEN_OWNER.fetch_add(1, Ordering::Relaxed)
    }

    /// Put this index in a named scope. Reapplying the outer scope is idempotent.
    #[cfg(feature = "symbolica")]
    pub fn scoped(self, scope: Symbol) -> Self {
        if let Self::Scoped(index) = self
            && index.scope() == scope
        {
            return self;
        }
        Self::Scoped(ScopedIndex::new(scope, self))
    }

    #[cfg(feature = "symbolica")]
    pub fn scope_symbol() -> Symbol {
        AIND_SYMBOLS.scope
    }

    /// Scope explicit tensor slots, leaving scalar function arguments opaque.
    #[cfg(feature = "symbolica")]
    pub fn wrap_expression(
        expression: AtomView<'_>,
        scope: Symbol,
        mut select: impl FnMut(&super::representation::LibrarySlot<Self>) -> bool,
    ) -> Atom {
        SlotMatcher::default().map_expression_indices(expression, |slot| {
            // AUTO markers identify unresolved axes, not explicit names.
            if matches!(slot.aind, Self::Open { .. }) || !select(slot) {
                None
            } else {
                Some(slot.aind.scoped(scope))
            }
        })
    }
}

impl DummyAind for AbstractIndex {
    fn new_dummy() -> Self {
        AbstractIndex::Dummy(DUMMYCOUNTER.fetch_add(1, Ordering::Relaxed))
    }

    fn new_dummy_at(i: usize) -> Self {
        AbstractIndex::Dummy(i)
    }

    fn is_dummy(&self) -> bool {
        matches!(self, AbstractIndex::Dummy(_))
    }
}

#[cfg(feature = "symbolica")]
impl From<Symbol> for AbstractIndex {
    fn from(value: Symbol) -> Self {
        AbstractIndex::Symbol(value.into())
    }
}
// impl PartialEq for AbstractIndex {
//     fn eq(&self, other: &Self) -> bool {
//         usize::from(*self) == usize::from(*other)
//     }
// }

impl std::ops::Add<AbstractIndex> for AbstractIndex {
    type Output = AbstractIndex;
    fn add(self, rhs: AbstractIndex) -> Self::Output {
        match (self, rhs) {
            (AbstractIndex::Double(..), _) | (_, AbstractIndex::Double(..)) => {
                panic!("cannot add double")
            }
            (AbstractIndex::Open { .. }, _) | (_, AbstractIndex::Open { .. }) => {
                panic!("cannot add open index")
            }
            #[cfg(feature = "symbolica")]
            (AbstractIndex::Named(..), _) | (_, AbstractIndex::Named(..)) => {
                panic!("cannot add named index")
            }
            #[cfg(feature = "symbolica")]
            (AbstractIndex::Scoped(..), _) | (_, AbstractIndex::Scoped(..)) => {
                panic!("cannot add scoped index")
            }
            (left, right) => AbstractIndex::Added(usize::from(left) + usize::from(right)),
        }
    }
}

impl AddAssign<AbstractIndex> for AbstractIndex {
    fn add_assign(&mut self, rhs: AbstractIndex) {
        *self = *self + rhs;
    }
}

impl std::fmt::Display for AbstractIndex {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            AbstractIndex::Normal(v) | AbstractIndex::Dualize(v) => {
                if f.sign_minus() {
                    write!(f, "{}", to_subscript(*v as isize))
                } else if f.sign_plus() {
                    write!(f, "{}", to_superscript(*v as isize))
                } else {
                    write!(f, "{}", v)
                }
            }
            AbstractIndex::Double(i, j) => {
                if f.sign_minus() {
                    write!(
                        f,
                        "{}.{}",
                        to_subscript(*i as isize),
                        to_subscript(*j as isize)
                    )
                } else if f.sign_plus() {
                    write!(
                        f,
                        "{}'{}",
                        to_superscript(*i as isize),
                        to_superscript(*j as isize)
                    )
                } else {
                    write!(f, "{}-{}", i, j)
                }
            }

            AbstractIndex::Dummy(v) => {
                if f.sign_minus() {
                    write!(f, "d{}", to_subscript(*v as isize))
                } else if f.sign_plus() {
                    write!(f, "d{}", to_superscript(*v as isize))
                } else {
                    write!(f, "d{}", v)
                }
            }
            AbstractIndex::Added(v) => {
                if f.sign_minus() {
                    write!(f, "(+){}", to_subscript(*v as isize))
                } else if f.sign_plus() {
                    write!(f, "(+){}", to_superscript(*v as isize))
                } else {
                    write!(f, "(+){}", v)
                }
            }
            #[cfg(feature = "symbolica")]
            AbstractIndex::Symbol(v) => {
                if f.sign_minus() {
                    write!(f, "_{}", v)
                } else if f.sign_plus() {
                    write!(f, "^{}", v)
                } else {
                    write!(f, "{}", v)
                }
            }
            #[cfg(feature = "symbolica")]
            AbstractIndex::Named(name, owner, 0) => write!(f, "{name}({owner})"),
            #[cfg(feature = "symbolica")]
            AbstractIndex::Named(name, owner, local) => write!(f, "{name}({owner},{local})"),
            #[cfg(feature = "symbolica")]
            AbstractIndex::Scoped(index) => write!(f, "{}({})", index.scope(), index.index()),
            AbstractIndex::Open { owner, axis } => write!(f, "open({owner},{axis})"),
        }
    }
}

impl From<usize> for AbstractIndex {
    fn from(value: usize) -> Self {
        AbstractIndex::Normal(value)
    }
}

/// The tagged symbol of generated dummy `counter`, normally `d_counter`.
///
/// Symbolica rejects a definition whose tags differ from an existing symbol of
/// the same name. Text parsed without the tag, such as a plainly printed
/// `spenso::d_3`, defines such a written symbol; it keeps its name and the
/// generated dummy takes the first free spelling `d_counter_k`, so it never
/// aliases a written index.
#[cfg(feature = "symbolica")]
fn dummy_symbol(counter: usize) -> Symbol {
    use std::cell::RefCell;
    thread_local! {
        static DUMMY_SYMBOL_CACHE: RefCell<ahash::AHashMap<usize, Symbol>> =
            RefCell::new(ahash::AHashMap::new());
    }
    if let Some(symbol) = DUMMY_SYMBOL_CACHE.with(|cache| cache.borrow().get(&counter).copied()) {
        return symbol;
    }
    let name = format!("d_{counter}");
    let symbol = iter::once(name.clone())
        .chain((1..).map(|k| format!("{name}_{k}")))
        .find_map(|spelling| try_symbol!(spelling.as_str(), tag = DUMMY_INDEX_TAG).ok())
        .expect("an unbounded sequence of spellings contains an undefined one");
    DUMMY_SYMBOL_CACHE.with(|cache| {
        cache.borrow_mut().insert(counter, symbol);
    });
    symbol
}

#[cfg(feature = "symbolica")]
fn generated_dummy_counter(symbol: Symbol) -> Option<usize> {
    if symbol.get_namespace() != symbolica::namespace!() || !symbol.has_tag(DUMMY_INDEX_TAG) {
        return None;
    }
    let suffix = symbol.get_stripped_name().strip_prefix("d_")?;
    let (counter, offset) = match suffix.split_once('_') {
        None => (suffix, 0usize),
        Some((head, step)) => {
            let offset = step.parse::<usize>().ok()?;
            if offset == 0 || offset.to_string() != step {
                return None;
            }
            (head, offset)
        }
    };
    let number = counter.parse::<usize>().ok()?;
    if number.to_string() != counter {
        return None;
    }
    let base = format!("d_{number}");
    for step in 0..offset {
        let earlier = if step == 0 {
            base.clone()
        } else {
            format!("{base}_{step}")
        };
        get_symbol!(earlier.as_str())?;
        if try_symbol!(earlier.as_str(), tag = DUMMY_INDEX_TAG).is_ok() {
            return None;
        }
    }
    (try_symbol!(symbol.get_stripped_name(), tag = DUMMY_INDEX_TAG) == Ok(symbol)).then_some(number)
}

#[cfg(feature = "symbolica")]
impl AbstractIndex {
    /// Whether converting this typed index to an atom can invoke a custom
    /// symbol normalization or evaluation callback.
    ///
    /// ```
    /// use spenso::network::tags::SPENSO_TAG;
    /// use spenso::structure::abstract_index::AbstractIndex;
    /// use symbolica::symbol;
    ///
    /// assert!(!AbstractIndex::Normal(1).has_normalization_callback());
    /// let head = symbol!(
    ///     "doc_callback_index",
    ///     tag = SPENSO_TAG.index.as_str(),
    ///     norm = |_, _| {}
    /// );
    /// let named = AbstractIndex::Named(head.into(), 0, 0);
    /// assert!(named.has_normalization_callback());
    /// ```
    #[must_use]
    pub fn has_normalization_callback(&self) -> bool {
        let mut current = *self;
        while let Self::Scoped(scoped) = current {
            current = scoped.index();
        }
        match current {
            Self::Named(head, ..) => {
                let symbol = Symbol::from(head);
                symbol.get_normalization_function().is_some()
                    || symbol.get_evaluation_info().is_some()
            }
            _ => false,
        }
    }
}

#[cfg(feature = "symbolica")]
impl From<AbstractIndex> for Atom {
    fn from(value: AbstractIndex) -> Self {
        match value {
            AbstractIndex::Double(i, j) => Atom::num((i as i64, j as i64)),
            AbstractIndex::Normal(v) => Atom::num(v),
            AbstractIndex::Dualize(v) => -Atom::num(v),
            AbstractIndex::Added(v) => Atom::num(v),
            AbstractIndex::Dummy(v) => Atom::var(dummy_symbol(v)),
            AbstractIndex::Symbol(v) => Atom::var(v.into()),
            AbstractIndex::Named(name, owner, 0) => {
                symbolica::function!(Symbol::from(name), Atom::num(owner))
            }
            AbstractIndex::Named(name, owner, local) => {
                symbolica::function!(Symbol::from(name), Atom::num(owner), Atom::num(local))
            }
            AbstractIndex::Scoped(index) => symbolica::function!(
                AbstractIndex::scope_symbol(),
                index.scope(),
                Atom::from(index.index())
            ),
            AbstractIndex::Open { owner, axis } => {
                symbolica::function!(AIND_SYMBOLS.openind, Atom::num(owner), Atom::num(axis))
            }
        }
    }
}
#[cfg(feature = "symbolica")]
impl From<AbstractIndex> for symbolica::atom::AtomOrView<'_> {
    fn from(value: AbstractIndex) -> Self {
        symbolica::atom::AtomOrView::Atom(Atom::from(value))
    }
}

#[cfg(feature = "symbolica")]
impl ParseableAind for AbstractIndex {
    type Error = AbstractIndexError;

    fn from_view(view: AtomView<'_>) -> std::result::Result<Self, Self::Error> {
        view.try_into()
    }

    fn to_atom(&self) -> Atom {
        (*self).into()
    }
}

impl From<AbstractIndex> for usize {
    fn from(value: AbstractIndex) -> Self {
        match value {
            AbstractIndex::Double(i, j) => i as usize * u16::MAX as usize + j as usize,
            AbstractIndex::Dualize(v) => v,
            AbstractIndex::Normal(v) => v,
            AbstractIndex::Added(v) => v,
            AbstractIndex::Dummy(v) => v,
            #[cfg(feature = "symbolica")]
            AbstractIndex::Symbol(v) => v.get_id() as usize,
            #[cfg(feature = "symbolica")]
            AbstractIndex::Named(..) => panic!("a named index has no numeric identity"),
            #[cfg(feature = "symbolica")]
            AbstractIndex::Scoped(..) => panic!("a scoped index has no numeric identity"),
            AbstractIndex::Open { axis, .. } => axis,
        }
    }
}

impl From<isize> for AbstractIndex {
    fn from(value: isize) -> Self {
        if value < 0 {
            AbstractIndex::Dualize(value.unsigned_abs())
        } else {
            AbstractIndex::Normal(value as usize)
        }
    }
}

impl From<i32> for AbstractIndex {
    fn from(value: i32) -> Self {
        if value < 0 {
            AbstractIndex::Dualize(value.unsigned_abs() as usize)
        } else {
            AbstractIndex::Normal(value as usize)
        }
    }
}

#[derive(Clone, Debug, Error, PartialEq, Eq, Hash)]
pub enum AbstractIndexError {
    #[error("Argument is not a natural number")]
    NotNatural,
    #[error("Argument  {0} is not a valid index")]
    NotIndex(String),
    #[error("parsing error")]
    ParsingError(String),
}

#[cfg(feature = "symbolica")]
impl AbstractIndex {
    /// Recognize named index syntax without formatting a rejected payload.
    ///
    /// ```
    /// use spenso::network::tags::SPENSO_TAG;
    /// use spenso::structure::abstract_index::AbstractIndex;
    /// use symbolica::{function, symbol};
    ///
    /// let tag = symbol!("named_source_index", tags = [SPENSO_TAG.index.clone()]);
    /// let named = function!(tag, 3);
    /// assert_eq!(
    ///     AbstractIndex::from_named_source(named.as_view()),
    ///     Some(AbstractIndex::Named(tag.into(), 3, 0)),
    /// );
    /// ```
    #[must_use]
    pub fn from_named_source(view: AtomView<'_>) -> Option<Self> {
        let AtomView::Fun(function) = view else {
            return None;
        };
        let head = function.get_symbol();
        if !head.has_tag(&SPENSO_TAG.index)
            || head == Self::scope_symbol()
            || head == AIND_SYMBOLS.openind
        {
            return None;
        }
        let mut args = function.iter();
        let owner = usize::try_from(args.next()?).ok()?;
        let local = args
            .next()
            .map(usize::try_from)
            .transpose()
            .ok()?
            .unwrap_or(0);
        args.next()
            .is_none()
            .then_some(Self::Named(head.into(), owner, local))
    }
}

#[cfg(feature = "symbolica")]
impl TryFrom<AtomView<'_>> for AbstractIndex {
    type Error = AbstractIndexError;

    fn try_from(view: AtomView<'_>) -> Result<Self, Self::Error> {
        match view {
            AtomView::Num(number) => {
                let invalid = || AbstractIndexError::NotIndex(view.to_string());
                match number.get_coeff_view() {
                    CoefficientView::Natural(n, 1, 0, _) => {
                        let magnitude = usize::try_from(n.unsigned_abs()).map_err(|_| invalid())?;
                        Ok(if n < 0 {
                            Self::Dualize(magnitude)
                        } else {
                            Self::Normal(magnitude)
                        })
                    }
                    CoefficientView::Natural(n, d, 0, _) => Ok(Self::Double(
                        u16::try_from(n).map_err(|_| invalid())?,
                        u16::try_from(d).map_err(|_| invalid())?,
                    )),
                    CoefficientView::Large(real, imaginary) if imaginary.is_zero() => {
                        let rational = real.to_rat();
                        if !rational.is_integer() {
                            return Err(invalid());
                        }
                        let magnitude =
                            usize::try_from(rational.numerator().abs()).map_err(|_| invalid())?;
                        Ok(if rational.numerator().is_negative() {
                            Self::Dualize(magnitude)
                        } else {
                            Self::Normal(magnitude)
                        })
                    }
                    _ => Err(AbstractIndexError::NotNatural),
                }
            }
            AtomView::Var(v) => {
                let symbol = v.get_symbol();
                // Only the generated symbol round-trips as Dummy. Users may
                // apply the display tag to arbitrary symbols in their namespace.
                if let Some(number) = generated_dummy_counter(symbol) {
                    return Ok(Self::Dummy(number));
                }
                Ok(Self::Symbol(symbol.into()))
            }
            AtomView::Fun(function) if function.get_symbol() == Self::scope_symbol() => {
                let args = function.iter().collect::<Vec<_>>();
                let [AtomView::Var(scope), index] = args.as_slice() else {
                    return Err(AbstractIndexError::NotIndex(view.to_string()));
                };
                Ok(Self::try_from(*index)?.scoped(scope.get_symbol()))
            }
            AtomView::Fun(function) if function.get_symbol() == AIND_SYMBOLS.openind => {
                let args = function.iter().collect::<Vec<_>>();
                let [owner, axis] = args.as_slice() else {
                    return Err(AbstractIndexError::NotIndex(view.to_string()));
                };
                Ok(AbstractIndex::Open {
                    owner: usize::try_from(*owner)
                        .map_err(|_| AbstractIndexError::NotIndex(view.to_string()))?,
                    axis: usize::try_from(*axis)
                        .map_err(|_| AbstractIndexError::NotIndex(view.to_string()))?,
                })
            }
            AtomView::Fun(function) if function.get_symbol().has_tag(&SPENSO_TAG.index) => {
                Self::from_named_source(view)
                    .ok_or_else(|| AbstractIndexError::NotIndex(view.to_string()))
            }
            _ => Err(AbstractIndexError::NotIndex(view.to_string())),
        }
    }
}

#[cfg(feature = "symbolica")]
impl TryFrom<std::string::String> for AbstractIndex {
    type Error = AbstractIndexError;

    fn try_from(value: std::string::String) -> Result<Self, Self::Error> {
        let atom = try_parse!(&value).map_err(AbstractIndexError::ParsingError)?;
        Self::try_from(atom.as_view())
    }
}

#[cfg(feature = "symbolica")]
impl TryFrom<&'_ str> for AbstractIndex {
    type Error = AbstractIndexError;

    fn try_from(value: &'_ str) -> Result<Self, Self::Error> {
        let atom = try_parse!(value).map_err(AbstractIndexError::ParsingError)?;
        Self::try_from(atom.as_view())
    }
}

#[cfg(all(test, feature = "symbolica"))]
mod dummy_collision_tests {
    use super::*;

    #[test]
    fn dummy_collision_spelling_round_trips_and_rejects_impostors() {
        let unallocated = 987_654_320usize;
        let early_impostor =
            try_symbol!(&format!("d_{unallocated}_99"), tag = DUMMY_INDEX_TAG).unwrap();
        assert_eq!(
            AbstractIndex::try_from(Atom::var(early_impostor).as_view()),
            Ok(AbstractIndex::Symbol(early_impostor.into()))
        );
        assert!(get_symbol!(&format!("d_{unallocated}")).is_none());

        let counter = 987_654_321usize;
        let untagged = symbol!(&format!("d_{counter}"));
        assert!(!untagged.has_tag(DUMMY_INDEX_TAG));

        let atom = Atom::from(AbstractIndex::Dummy(counter));
        assert_ne!(atom, Atom::var(untagged));
        assert_eq!(
            AbstractIndex::try_from(atom.as_view()),
            Ok(AbstractIndex::Dummy(counter))
        );

        let impostor = try_symbol!(&format!("d_{counter}_99"), tag = DUMMY_INDEX_TAG).unwrap();
        assert_eq!(
            AbstractIndex::try_from(Atom::var(impostor).as_view()),
            Ok(AbstractIndex::Symbol(impostor.into()))
        );

        let multi_tag_counter = 987_654_322usize;
        let multi_tagged = symbol!(
            &format!("d_{multi_tag_counter}"),
            tags = [DUMMY_INDEX_TAG, SPENSO_TAG.index.as_str()]
        );
        assert_eq!(
            AbstractIndex::try_from(Atom::var(multi_tagged).as_view()),
            Ok(AbstractIndex::Symbol(multi_tagged.into()))
        );
        let shifted = Atom::from(AbstractIndex::Dummy(multi_tag_counter));
        assert_ne!(shifted, Atom::var(multi_tagged));
        assert_eq!(
            AbstractIndex::try_from(shifted.as_view()),
            Ok(AbstractIndex::Dummy(multi_tag_counter))
        );
    }
}
