//! Canonical graph symbols shared with GammaLoop.
//!
//! Polarization heads and graph-owned index labels retain their meaning in MathML:
//! ```
//! use feynkit_graph::symbols;
//! use spenso::structure::representation::{Minkowski, RepName};
//! use symbolica::atom::AtomCore;
//! use symbolica::printer::{RenderExt, RenderOptions};
//! let index = symbols::hedge_index().call((3, 1));
//! let slot = Minkowski {}.new_rep(4).to_symbolic([index]);
//! for head in [symbols::epsilon(), symbols::epsilonbar()] {
//!     let expression = head.call((7, slot.clone()));
//!     let html = expression.render().with(&RenderOptions::mathml()).to_string();
//!     assert!(html.contains("<mmultiscripts>"));
//! }
//! ```
mod input;

pub use input::{ExpressionParseError, parse_expression, parse_expression_in_scope};

use feynkit_kinematics::symbols as kinematics_symbols;
use idenso::dirac::BmhvSpaces;
use linnet::half_edge::NodeIndex;
use linnet::half_edge::involution::EdgeIndex;
use spenso::network::tags;
use spenso::network::tags::SPENSO_TAG;
use spenso::shadowing::symbolica_utils::SpensoPrintSettings;
use spenso::structure::abstract_index::AIND_SYMBOLS;
use symbolica_notation::{DisplayText, IndexDisplay, Notation, TextOverrides};

use spenso::symbolica_init::SymbolicaInitLazy;
use spenso::utils;
use std::array;
use std::sync::LazyLock;
use symbolica::atom::{Atom, AtomView, Symbol};
use symbolica::printer::{
    Precedence, PrintContext, PrintFragment, PrintOutput, PrintUserData, RenderOptions,
};
use symbolica::symbol;

pub fn edge_index() -> Symbol {
    static SYMBOL: LazyLock<Symbol> = LazyLock::new(|| {
        let symbol = symbol!(
            "gammalooprs::edge",
            print = tags::tensor_print,
            tags = [SPENSO_TAG.index.clone()]
        );
        Notation {
            index_label: Some(IndexDisplay::symbol("e").expect("the canonical label is valid")),
            ..Notation::default()
        }
        .register(symbol)
        .expect("the canonical graph symbol has one notation");
        symbol
    });
    *SymbolicaInitLazy::new(&SYMBOL)
}

pub fn vertex_index() -> Symbol {
    static SYMBOL: LazyLock<Symbol> = LazyLock::new(|| {
        let symbol = symbol!(
            "gammalooprs::vertex",
            print = tags::tensor_print,
            tags = [SPENSO_TAG.index.clone()]
        );
        Notation {
            index_label: Some(IndexDisplay::symbol("v").expect("the canonical label is valid")),
            ..Notation::default()
        }
        .register(symbol)
        .expect("the canonical graph symbol has one notation");
        symbol
    });
    *SymbolicaInitLazy::new(&SYMBOL)
}

/// Half-edge-owned abstract indices `hedge(owner, local_index)`, or `hedge(owner)`
/// for local zero.
/// See the polarization example in [`crate::symbols`].
pub fn hedge_index() -> Symbol {
    static SYMBOL: LazyLock<Symbol> = LazyLock::new(|| {
        let symbol = symbol!(
            "gammalooprs::hedge",
            print = print_hedge,
            tags = [SPENSO_TAG.index.clone()]
        );
        Notation {
            index_label: Some(IndexDisplay::symbol("h").expect("the canonical label is valid")),
            ..Notation::default()
        }
        .register(symbol)
        .expect("the canonical graph symbol has one notation");
        symbol
    });
    *SymbolicaInitLazy::new(&SYMBOL)
}

/// Owner and local index of a half-edge index as raised or lowered digits, `³.¹`.
///
/// The digits are raised when Spenso places indices as subscripts, so that they read
/// as a script of the representation label they follow. MathML keeps the registered
/// `h` label of the tensor notation, and output without Spenso settings stays native.
fn print_hedge(atom: AtomView<'_>, context: PrintContext<'_>) -> Option<PrintOutput> {
    if context.mode().is_mathml() {
        return tags::tensor_print(atom, context);
    }
    hedge_print_override(atom, context.options())
}

/// The digits of [`print_hedge`], or `None` for calls without digits.
fn hedge_print_override(atom: AtomView<'_>, options: &RenderOptions) -> Option<PrintOutput> {
    let Some(PrintUserData::Integer(settings)) = options.custom_print_mode.get("spenso") else {
        return None;
    };
    let SpensoPrintSettings {
        index_subscripts, ..
    } = SpensoPrintSettings::from(*settings as usize);
    let AtomView::Fun(function) = atom else {
        return None;
    };
    if function.get_nargs() == 0 {
        return None;
    }
    let labels = function
        .iter()
        .map(|argument| {
            let label = isize::try_from(argument).ok()?;
            Some(if index_subscripts {
                utils::to_superscript(label)
            } else {
                utils::to_subscript(label)
            })
        })
        .collect::<Option<Vec<_>>>()?;
    // Digits and dots read the same in every flat syntax.
    Some(
        PrintFragment::raw(labels.join("."))
            .with_precedence(Precedence::Atom)
            .into(),
    )
}

/// Register the head of a rank-one graph tensor for its tensor notation.
///
/// Named heads are highlighted in the terminal, and the leading object label of the
/// tensor becomes their subscript, as in `u̅₁^(…)`.
fn register_rank_one_head(
    symbol: Symbol,
    head: IndexDisplay,
    plain: &str,
    latex: &str,
    typst: &str,
) -> Symbol {
    let text = |value: &str| Some(DisplayText::new(value).expect("the canonical head is valid"));
    Notation {
        head: Some(head),
        text: TextOverrides {
            plain: text(plain),
            latex: text(latex),
            typst: text(typst),
        },
        ..Notation::default()
    }
    .register(symbol)
    .expect("the canonical graph symbol has one notation");
    symbol
}

/// The head symbol `name`, or the display node `name` of the symbols `arguments`,
/// such as `overline(u)` or `accent(q, arrow)`.
fn head_display(name: &str, arguments: &[&str]) -> IndexDisplay {
    let symbol = |name: &str| IndexDisplay::symbol(name).expect("the canonical head is valid");
    if arguments.is_empty() {
        return symbol(name);
    }
    IndexDisplay::math(
        name,
        arguments.iter().map(|&argument| symbol(argument)).collect(),
    )
    .expect("the canonical head node is supported")
}

const CACHED_FRAGMENT_SCOPES: usize = 64;

/// Scope owning the private indices of the numerator of vertex `node`.
///
/// Vertex and edge numerators, the numerator prefactor and the projector are
/// written independently, so equal names of the contractions they close are
/// unrelated. A direct product already renames a later piece's pair apart;
/// claiming an owner additionally records which piece closes each
/// contraction, leaving its external interface unchanged:
///
/// ```
/// use feynkit_graph::symbols;
/// use feynkit_kinematics::symbols as kinematics_symbols;
/// use idenso::tensor::SymbolicTensor;
/// use linnet::half_edge::NodeIndex;
/// use linnet::half_edge::involution::EdgeIndex;
/// use spenso::structure::representation::{Minkowski, RepName};
/// use symbolica::atom::Atom;
/// use symbolica::function;
///
/// // Both pieces close a contraction on the same private name.
/// let slot = Minkowski {}.new_rep(4).to_symbolic([Atom::num(7)]);
/// let closed = SymbolicTensor::infer(
///     function!(kinematics_symbols::momentum(), 1, &slot)
///         * function!(kinematics_symbols::momentum(), 2, &slot),
/// )?;
/// assert!(closed.try_mul(&closed)?.is_scalar());
/// let vertex = closed.claim_private_indices(symbols::vertex_numerator_scope(NodeIndex(3)))?;
/// let edge = closed.claim_private_indices(symbols::edge_numerator_scope(EdgeIndex(3)))?;
/// assert!(vertex.try_mul(&edge)?.is_scalar());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn vertex_numerator_scope(node: NodeIndex) -> Symbol {
    static SYMBOLS: LazyLock<[Symbol; CACHED_FRAGMENT_SCOPES]> =
        LazyLock::new(|| array::from_fn(|id| symbol!(&format!("gammalooprs::vertex_{id}"))));
    SymbolicaInitLazy::new(&SYMBOLS)
        .get(node.0)
        .copied()
        .unwrap_or_else(|| symbol!(&format!("gammalooprs::vertex_{}", node.0)))
}

/// Scope owning the private indices of the numerator of edge `edge`.
/// See the example on [`vertex_numerator_scope`].
pub fn edge_numerator_scope(edge: EdgeIndex) -> Symbol {
    static SYMBOLS: LazyLock<[Symbol; CACHED_FRAGMENT_SCOPES]> =
        LazyLock::new(|| array::from_fn(|id| symbol!(&format!("gammalooprs::edge_{id}"))));
    SymbolicaInitLazy::new(&SYMBOLS)
        .get(edge.0)
        .copied()
        .unwrap_or_else(|| symbol!(&format!("gammalooprs::edge_{}", edge.0)))
}

/// Scope owning the private indices of the diagram-wide numerator prefactor.
/// See the example on [`vertex_numerator_scope`].
pub fn numerator_prefactor_scope() -> Symbol {
    static SYMBOL: LazyLock<Symbol> =
        LazyLock::new(|| symbol!("gammalooprs::global_prefactor_num"));
    *SymbolicaInitLazy::new(&SYMBOL)
}

/// Scope owning the private indices of the external-state projector.
/// See the example on [`vertex_numerator_scope`].
pub fn projector_scope() -> Symbol {
    static SYMBOL: LazyLock<Symbol> =
        LazyLock::new(|| symbol!("gammalooprs::global_prefactor_projector"));
    *SymbolicaInitLazy::new(&SYMBOL)
}

pub fn denominator() -> Symbol {
    static SYMBOL: LazyLock<Symbol> = LazyLock::new(|| {
        symbol!(
            "gammalooprs::denom"; Scalar;
            der = |_, arg, out| {
                if arg != 3 {
                    **out = Atom::Zero;
                } else {
                    **out = Atom::num(1);
                }
            }
        )
    });
    *SymbolicaInitLazy::new(&SYMBOL)
}

pub fn dimension() -> Symbol {
    static SYMBOL: LazyLock<Symbol> = LazyLock::new(|| symbol!("gammalooprs::dim"));
    *SymbolicaInitLazy::new(&SYMBOL)
}

/// The dimension `dim - 4` of the hatted subspace of [`lorentz_spaces`].
pub fn hat_dimension() -> Symbol {
    static SYMBOL: LazyLock<Symbol> = LazyLock::new(|| symbol!("gammalooprs::dim_hat"));
    *SymbolicaInitLazy::new(&SYMBOL)
}

/// The barred and hatted subspaces of the Lorentz [`dimension`] in the BMHV scheme.
///
/// Diagram numerators may have slots in them; see
/// [`FeynmanDiagram::refuse_split_indices`](crate::FeynmanDiagram::refuse_split_indices).
///
/// ```
/// use feynkit_graph::symbols;
/// use symbolica::atom::Atom;
/// use symbolica::parse;
///
/// let hatted = symbols::lorentz_spaces().hat_rep().to_symbolic([Atom::num(1)]);
/// assert_eq!(
///     hatted,
///     parse!("spenso::mink(spenso::slice(gammalooprs::dim,4,gammalooprs::dim_hat),1)")
/// );
/// ```
pub fn lorentz_spaces() -> BmhvSpaces {
    BmhvSpaces::new(dimension(), hat_dimension()).expect("two different symbols")
}

/// Spatial part `Q3(e, mink(4, μ)) = (0, q⃗_e)` of the edge momentum `Q(e, mink(4, μ))`.
///
/// `Q3` is a momentum carrier like `Q`: relabelling an expression between diagram frames
/// renumbers it and negates it on a reversed edge, and `Q3(leg, …)` in a supplied projector
/// names the external edge of that process leg. A concrete component normalizes to the edge
/// momentum's spatial component, `Q(e, cind(i))` for `i = 1, 2, 3`, and to zero for `i = 0`,
/// so components have one representation. In the mostly-minus metric a contraction
/// `Q3(e)·P` is `−q⃗_e·p⃗`.
///
/// ```
/// use feynkit_graph::symbols;
/// use feynkit_kinematics::symbols as kinematics_symbols;
/// use spenso::structure::abstract_index::AIND_SYMBOLS;
/// use symbolica::atom::{Atom, Symbol};
///
/// let component = |head: Symbol, i: i64| head.call((4, AIND_SYMBOLS.cind.call((i,))));
/// assert_eq!(component(symbols::spatial_momentum(), 0), Atom::Zero);
/// assert_eq!(
///     component(symbols::spatial_momentum(), 2),
///     component(kinematics_symbols::momentum(), 2),
/// );
/// ```
pub fn spatial_momentum() -> Symbol {
    static SYMBOL: LazyLock<Symbol> = LazyLock::new(|| {
        let symbol = symbol!(
            "gammalooprs::Q3",
            norm = |f, out| {
                if let AtomView::Fun(ff) = f
                    && ff.get_nargs() == 2
                {
                    let mut iter = ff.iter();
                    let eid = iter.next().unwrap();
                    let structure = iter.next().unwrap();
                    let component = if let AtomView::Fun(cind) = structure
                        && cind.get_symbol() == AIND_SYMBOLS.cind
                        && cind.get_nargs() == 1
                    {
                        cind.iter()
                            .next()
                            .and_then(|i| i64::try_from(i).ok())
                            .and_then(|i| usize::try_from(i).ok())
                    } else {
                        None
                    };
                    if i64::try_from(eid).is_ok_and(|eid| eid >= 0)
                        && let Some(i @ 0..=3) = component
                    {
                        if i == 0 {
                            **out = Atom::Zero;
                        } else {
                            let cind = AIND_SYMBOLS.cind.call_args([i as i64]);
                            **out = kinematics_symbols::momentum().call_args([eid, cind.as_view()])
                        }
                    }
                }
            },
            print =
                |atom, ctx| kinematics_symbols::labelled_tensor_print_without_open_ports(atom, ctx),
            tags = [SPENSO_TAG.rank1.clone(), SPENSO_TAG.tensor.clone()]
        );
        register_rank_one_head(
            symbol,
            head_display("accent", &["q", "arrow"]),
            "q\u{20d7}",
            r"\vec{q}",
            "arrow(q)",
        )
    });
    *SymbolicaInitLazy::new(&SYMBOL)
}

/// Incoming fermion spinor `u(e, bis(4, i))` of edge `e`, shown as `u₁^(i)`.
pub fn u() -> Symbol {
    static SYMBOL: LazyLock<Symbol> = LazyLock::new(|| {
        let symbol = symbol!(
            "gammalooprs::u",
            print =
                |atom, ctx| kinematics_symbols::labelled_tensor_print_without_open_ports(atom, ctx),
            tags = [SPENSO_TAG.rank1.clone(), SPENSO_TAG.tensor.clone()]
        );
        register_rank_one_head(symbol, head_display("u", &[]), "u", "u", "u")
    });
    *SymbolicaInitLazy::new(&SYMBOL)
}

/// Outgoing fermion spinor `ubar(e, bis(4, i))` of edge `e`, shown as `u̅₁^(i)`.
pub fn ubar() -> Symbol {
    static SYMBOL: LazyLock<Symbol> = LazyLock::new(|| {
        let symbol = symbol!(
            "gammalooprs::ubar",
            print =
                |atom, ctx| kinematics_symbols::labelled_tensor_print_without_open_ports(atom, ctx),
            tags = [SPENSO_TAG.rank1.clone(), SPENSO_TAG.tensor.clone()]
        );
        register_rank_one_head(
            symbol,
            head_display("overline", &["u"]),
            "u\u{305}",
            r"\bar{u}",
            "overline(u)",
        )
    });
    *SymbolicaInitLazy::new(&SYMBOL)
}

/// Outgoing antifermion spinor `v(e, bis(4, i))` of edge `e`, shown as `v₁^(i)`.
pub fn v() -> Symbol {
    static SYMBOL: LazyLock<Symbol> = LazyLock::new(|| {
        let symbol = symbol!(
            "gammalooprs::v",
            print =
                |atom, ctx| kinematics_symbols::labelled_tensor_print_without_open_ports(atom, ctx),
            tags = [SPENSO_TAG.rank1.clone(), SPENSO_TAG.tensor.clone()]
        );
        register_rank_one_head(symbol, head_display("v", &[]), "v", "v", "v")
    });
    *SymbolicaInitLazy::new(&SYMBOL)
}

/// Incoming antifermion spinor `vbar(e, bis(4, i))` of edge `e`, shown as `v̅₁^(i)`.
pub fn vbar() -> Symbol {
    static SYMBOL: LazyLock<Symbol> = LazyLock::new(|| {
        let symbol = symbol!(
            "gammalooprs::vbar",
            print =
                |atom, ctx| kinematics_symbols::labelled_tensor_print_without_open_ports(atom, ctx),
            tags = [SPENSO_TAG.rank1.clone(), SPENSO_TAG.tensor.clone()]
        );
        register_rank_one_head(
            symbol,
            head_display("overline", &["v"]),
            "v\u{305}",
            r"\bar{v}",
            "overline(v)",
        )
    });
    *SymbolicaInitLazy::new(&SYMBOL)
}

/// Rank-one polarization tensor with a physical momentum ID and Lorentz slot.
/// See the MathML example in [`crate::symbols`].
pub fn epsilon() -> Symbol {
    static SYMBOL: LazyLock<Symbol> = LazyLock::new(|| {
        let symbol = symbol!(
            "gammalooprs::ϵ",
            print =
                |atom, ctx| kinematics_symbols::labelled_tensor_print_without_open_ports(atom, ctx),
            tags = [SPENSO_TAG.rank1.clone(), SPENSO_TAG.tensor.clone()]
        );
        register_rank_one_head(symbol, head_display("ϵ", &[]), "ϵ", r"\epsilon", "ϵ")
    });
    *SymbolicaInitLazy::new(&SYMBOL)
}

/// Conjugate polarization tensor; the bar is presentation metadata on its head.
/// Source serialization retains the canonical symbol. See [`crate::symbols`].
pub fn epsilonbar() -> Symbol {
    static SYMBOL: LazyLock<Symbol> = LazyLock::new(|| {
        let symbol = symbol!(
            "gammalooprs::ϵbar",
            print =
                |atom, ctx| kinematics_symbols::labelled_tensor_print_without_open_ports(atom, ctx),
            tags = [SPENSO_TAG.rank1.clone(), SPENSO_TAG.tensor.clone()]
        );
        register_rank_one_head(
            symbol,
            head_display("overline", &["ϵ"]),
            "ϵ\u{305}",
            r"\bar{\epsilon}",
            "overline(epsilon.alt)",
        )
    });
    *SymbolicaInitLazy::new(&SYMBOL)
}

#[cfg(test)]
mod tests {
    use super::*;
    use idenso::dirac::AGS;
    use idenso::representations::Bispinor;
    use spenso::network::tags::mathml;
    use spenso::network::tags::structured;
    use spenso::network::tags::structured::StructuredPrintContext;
    use spenso::structure::representation::{Minkowski, RepName};
    use symbolica::atom::AtomCore;
    use symbolica::parse;
    use symbolica::printer::mathml::MathMlLimits;
    use symbolica::printer::{ColorMode, PrintMode, PrintRole, Render, RenderExt, RenderOptions};

    #[test]
    fn epsilonbar_canonical_roundtrip_preserves_bar_and_open_axis() {
        // Exercise the ordinary global initializer rather than registering a
        // test-only replacement for the production symbol.
        let original = parse!("gammalooprs::ϵbar(7,spenso::mink(4))");
        assert_eq!(original.as_view().get_symbol(), Some(epsilonbar()));
        let bytes = original.as_view().get_data().to_vec();
        let source = original.to_canonical_string();
        let reparsed = Atom::parse(&source, "gammalooprs", Default::default()).unwrap();
        assert_eq!(reparsed, original);
        assert_eq!(reparsed.to_canonical_string(), source);
        assert!(epsilonbar().has_tag(&SPENSO_TAG.rank1));
        assert!(epsilonbar().has_tag(&SPENSO_TAG.tensor));

        let options = RenderOptions::new()
            .mode(PrintMode::MathML)
            .hide_all_namespaces(true);
        let native = reparsed.render().with(&options).to_string();
        let html =
            mathml::render(reparsed.as_view(), &options, PrintRole::Root, &|_, _| None).unwrap();
        let exported =
            mathml::expression(reparsed.as_view(), &options, PrintRole::Root, &|_, _| None)
                .unwrap();
        for rendered in [&native, &html, &exported] {
            assert!(
                rendered.contains("<mover accent=\"true\"><mrow><mi>ϵ</mi></mrow><mo stretchy=\"true\">‾</mo></mover>"),
                "{rendered}"
            );
            assert!(rendered.contains("<mmultiscripts>"), "{rendered}");
            assert!(!rendered.contains("ϵbar"), "{rendered}");
        }
        for rendered in [&html, &exported] {
            assert!(
                rendered.contains("data-spenso-open-axis=\"0\""),
                "{rendered}"
            );
            assert!(rendered.contains("Unresolved axis 0"), "{rendered}");
        }
        assert!(
            Render::new(RenderOptions::typst())
                .with_print(tags::tensor_print)
                .format(&reparsed)
                .unwrap()
                .contains("overline(epsilon.alt)")
        );
        let latex =
            RenderOptions::latex().custom_print_mode(SpensoPrintSettings::typst().print_mode());
        assert!(
            reparsed
                .render()
                .with(&latex)
                .to_string()
                .contains(r"\bar{\epsilon}")
        );
        assert!(
            Render::new(latex)
                .with_print(tags::tensor_print)
                .format(&reparsed)
                .unwrap()
                .contains(r"\bar{\epsilon}")
        );
        assert_eq!(original.as_view().get_data(), bytes);
        assert_eq!(reparsed.as_view().get_data(), bytes);
        assert_eq!(reparsed.to_canonical_string(), source);
    }

    fn spenso_plain() -> RenderOptions {
        RenderOptions::new().custom_print_mode(SpensoPrintSettings::typst().print_mode())
    }

    fn spenso_mathml() -> RenderOptions {
        RenderOptions::new()
            .mode(PrintMode::MathML)
            .custom_print_mode(SpensoPrintSettings::typst().print_mode())
            .hide_all_namespaces(true)
    }

    fn spenso_latex() -> RenderOptions {
        RenderOptions::latex().custom_print_mode(SpensoPrintSettings::typst().print_mode())
    }

    fn spenso_typst() -> RenderOptions {
        RenderOptions::typst().custom_print_mode(SpensoPrintSettings::typst().print_mode())
    }

    /// Print as Python's `format_tensor`, `to_latex`, `to_typst` and `to_html` do.
    fn scoped(atom: &Atom, options: &RenderOptions) -> String {
        let context = StructuredPrintContext::default();
        let mut render =
            Render::new(structured::scoped_options(options)).with_print(|atom, print| {
                structured::structured_print(atom, print.options(), &context)
            });
        if options.mode.is_mathml() {
            render.mathml(atom, &MathMlLimits::new())
        } else {
            render.format(atom)
        }
        .expect("the expression is small")
    }

    #[test]
    fn scoped_printers_keep_labelled_heads_compact() {
        let spinor = Bispinor {}.new_rep(4).to_symbolic([]);
        let vector = Minkowski {}.new_rep(4).to_symbolic([]);
        let open = |head: Symbol, port: &Atom| head.call((4, port));
        for (atom, expected) in [
            (open(u(), &spinor), ["u₄", "u_{4}", "u_(4)"]),
            (open(v(), &spinor), ["v₄", "v_{4}", "v_(4)"]),
            (
                open(ubar(), &spinor),
                ["u\u{305}₄", r"\bar{u}_{4}", "overline(u)_(4)"],
            ),
            (
                open(vbar(), &spinor),
                ["v\u{305}₄", r"\bar{v}_{4}", "overline(v)_(4)"],
            ),
            (open(epsilon(), &vector), ["ϵ₄", r"\epsilon_{4}", "ϵ_(4)"]),
            (
                open(epsilonbar(), &vector),
                [
                    "ϵ\u{305}₄",
                    r"\bar{\epsilon}_{4}",
                    "overline(epsilon.alt)_(4)",
                ],
            ),
            (
                open(spatial_momentum(), &vector),
                ["q\u{20d7}₄", r"\vec{q}_{4}", "arrow(q)_(4)"],
            ),
            (
                ubar().call((1, 11)),
                [
                    "u\u{305}₁^(11)",
                    r"\bar{u}_{1}^{11}",
                    "overline(u)_(1)^(11)",
                ],
            ),
        ] {
            for (options, expected) in [spenso_plain(), spenso_latex(), spenso_typst()]
                .into_iter()
                .zip(expected)
            {
                assert_eq!(scoped(&atom, &options), expected);
                assert_eq!(atom.render().with(&options).to_string(), expected);
            }
            // Notebooks still describe the open port.
            let html = scoped(&atom, &spenso_mathml());
            assert!(html.contains("<mmultiscripts>"), "{html}");
        }
    }

    #[test]
    fn scoped_contractions_of_labelled_vectors_keep_their_shorthand() {
        let slot = Minkowski {}.new_rep(4).to_symbolic([]);
        let spatial = spatial_momentum().call((4, &slot));
        let momentum = kinematics_symbols::momentum().call((1, &slot));
        let dot = SPENSO_TAG.dot.call((&spatial, &momentum));
        let bispinor = |index: i64| Bispinor {}.new_rep(4).to_symbolic([Atom::num(index)]);
        for options in [spenso_plain(), spenso_latex(), spenso_typst()] {
            let printed = scoped(&dot, &options);
            assert_eq!(printed, dot.render().with(&options).to_string());
            assert!(!printed.contains("mink"), "{printed}");
        }
        assert_eq!(scoped(&dot, &spenso_plain()), "q\u{20d7}₄·q₁");
        let slash = AGS.gamma.call((bispinor(1), bispinor(2), &momentum));
        assert!(scoped(&slash, &spenso_latex()).starts_with(r"\cancel{q_{1}}"));
        assert!(scoped(&slash, &spenso_typst()).starts_with("cancel(q_(1))"));
    }

    #[test]
    fn scoped_half_edge_indices_keep_their_digits() {
        let hedge = hedge_index().call((3, 1));
        let lowered =
            RenderOptions::new().custom_print_mode(SpensoPrintSettings::compact().print_mode());
        for (options, expected) in [
            (spenso_plain(), "³.¹"),
            (spenso_latex(), "³.¹"),
            (spenso_typst(), "³.¹"),
            (lowered, "₃.₁"),
        ] {
            assert_eq!(scoped(&hedge, &options), expected);
            assert_eq!(hedge.render().with(&options).to_string(), expected);
        }
        let html = scoped(&hedge, &spenso_mathml());
        assert!(html.contains("<mi>h</mi>"), "{html}");
        assert!(!html.contains('³'), "{html}");
        let polarization = epsilon().call((7, Minkowski {}.new_rep(4).to_symbolic([hedge])));
        assert_eq!(scoped(&polarization, &spenso_plain()), "ϵ₇^(³.¹)");
    }

    #[test]
    fn spinor_labels_stay_compact_in_every_mode() {
        let spinor = ubar().call((1, 11));
        let raised = spenso_plain().num_exp_as_superscript(true);
        assert_eq!(spinor.render().with(&raised).to_string(), "u\u{305}₁^(11)");
        assert_eq!(
            (spinor.clone() * Atom::var(symbol!("graph_test::a")))
                .render()
                .with(&raised)
                .to_string(),
            "a*u\u{305}₁^(11)"
        );
        assert_eq!(
            spinor.clone().pow(2).render().with(&raised).to_string(),
            "(u\u{305}₁^(11))²"
        );
        let latex =
            RenderOptions::latex().custom_print_mode(SpensoPrintSettings::typst().print_mode());
        assert_eq!(
            spinor.render().with(&latex).to_string(),
            r"\bar{u}_{1}^{11}"
        );
        assert_eq!(spinor.render().typst().to_string(), "overline(u)_(1)^(11)");
        let compact =
            RenderOptions::new().custom_print_mode(SpensoPrintSettings::compact().print_mode());
        assert_eq!(spinor.render().with(&compact).to_string(), "u\u{305}₁(11)");
        // Native output stays reparsable.
        assert_eq!(
            spinor.render().file().to_string(),
            "gammalooprs::ubar(1,11)"
        );
        assert_eq!(spinor.to_string(), "ubar(1,11)");
        for head in [u(), ubar(), v(), vbar(), epsilon(), epsilonbar()] {
            let mathml = head
                .call((1, 11))
                .render()
                .with(&spenso_mathml())
                .to_string();
            assert!(mathml.contains("<mmultiscripts>"), "{mathml}");
            assert!(!mathml.contains('₁'), "{mathml}");
        }
    }

    #[test]
    fn spinor_heads_hide_open_ports_and_respect_colors() {
        let open = parse!("gammalooprs::v(2,spenso::bis(4))");
        assert_eq!(open.render().with(&spenso_plain()).to_string(), "v₂");
        assert_eq!(open.render().typst().to_string(), "v_(2)");
        let with_dim = RenderOptions::new().custom_print_mode(
            SpensoPrintSettings {
                with_dim: true,
                ..SpensoPrintSettings::typst()
            }
            .print_mode(),
        );
        assert!(open.render().with(&with_dim).to_string().contains("bis"));
        let mathml = open.render().with(&spenso_mathml()).to_string();
        assert!(mathml.contains("data-spenso-open-axis=\"0\""), "{mathml}");
        let colored = |color_mode| {
            spenso_plain()
                .color_builtin_symbols(true)
                .color_mode(color_mode)
        };
        assert_eq!(
            open.render().with(&colored(ColorMode::Always)).to_string(),
            "\u{1b}[0;38;5;5mv₂\u{1b}[0m"
        );
        assert_eq!(
            open.render().with(&colored(ColorMode::Never)).to_string(),
            "v₂"
        );
    }

    #[test]
    fn spatial_momenta_compose_with_tensor_notation() {
        let slot = Minkowski {}.new_rep(4).to_symbolic([]);
        let open = spatial_momentum().call((4, &slot));
        assert_eq!(
            open.render().with(&spenso_plain()).to_string(),
            "q\u{20d7}₄"
        );
        let indexed =
            spatial_momentum().call((4, Minkowski {}.new_rep(4).to_symbolic([Atom::num(1)])));
        assert_eq!(
            indexed
                .clone()
                .pow(2)
                .render()
                .with(&spenso_plain())
                .to_string(),
            "(q\u{20d7}₄^(𝜇))^2"
        );
        let dot = SPENSO_TAG
            .dot
            .call((open.clone(), spatial_momentum().call((5, &slot))));
        assert_eq!(
            dot.render().with(&spenso_plain()).to_string(),
            "q\u{20d7}₄·q\u{20d7}₅"
        );
        let latex =
            RenderOptions::latex().custom_print_mode(SpensoPrintSettings::typst().print_mode());
        assert_eq!(
            dot.render().with(&latex).to_string(),
            r"\vec{q}_{4}\cdot \vec{q}_{5}"
        );
        assert_eq!(
            dot.render().file().to_string(),
            "spenso::dot(gammalooprs::Q3(4,spenso::mink(4)),gammalooprs::Q3(5,spenso::mink(4)))"
        );
        for expression in [open, indexed] {
            let mathml = expression.render().with(&spenso_mathml()).to_string();
            assert!(mathml.contains("<mo stretchy=\"true\">→</mo>"), "{mathml}");
            assert!(!mathml.contains('₄'), "{mathml}");
        }
    }

    #[test]
    fn graph_indices_keep_their_labels() {
        let edge = edge_index().call((7, 0));
        assert_eq!(edge.render().with(&spenso_plain()).to_string(), "e₇.₀");
        assert_eq!(edge.render().file().to_string(), "gammalooprs::edge(7,0)");
        assert_eq!(
            vertex_index()
                .call(3)
                .render()
                .with(&spenso_plain())
                .to_string(),
            "v₃"
        );
        let hedge = hedge_index().call((3, 1));
        // Spenso places indices as subscripts, so the half-edge digits are raised.
        assert_eq!(hedge.render().with(&spenso_plain()).to_string(), "³.¹");
        let lowered =
            RenderOptions::new().custom_print_mode(SpensoPrintSettings::compact().print_mode());
        assert_eq!(hedge.render().with(&lowered).to_string(), "₃.₁");
        assert_eq!(hedge.to_string(), "hedge(3,1)");
        let mathml = hedge.render().with(&spenso_mathml()).to_string();
        assert!(mathml.contains("<msub><mi>h</mi>"), "{mathml}");
        let polarization = epsilon().call((7, Minkowski {}.new_rep(4).to_symbolic([hedge])));
        assert_eq!(
            polarization.render().with(&spenso_plain()).to_string(),
            "ϵ₇^(³.¹)"
        );
    }
}
