//! Canonical rank-one momentum heads shared by symbolic kinematics and diagrams.
//!
//! `Q` names a momentum family; graph callers assign its object labels to edges.
//! `K` and `P` name independent loop and external momentum coordinates.
//! The Rust owner does not change their serialized `gammalooprs` namespace.
//!
//! ```
//! use feynkit_kinematics::symbols;
//! use symbolica::atom::AtomCore;
//! use symbolica::printer::RenderExt;
//! for (head, label) in [
//!     (symbols::momentum(), "q"),
//!     (symbols::loop_momentum(), "k"),
//!     (symbols::external_momentum(), "p"),
//! ] {
//!     assert_eq!(
//!         head.call(27).render().typst().to_string(),
//!         format!("{label}_(27)"),
//!     );
//! }
//! ```
mod notation;

pub use notation::{labelled_tensor_print, labelled_tensor_print_without_open_ports};

use spenso::network::tags::{COMPONENT_LABELS_SUBSCRIPT_TAG, SPENSO_TAG};
use spenso::structure::representation::{Minkowski, RepName};
use spenso::symbolica_init;
use spenso::symbolica_init::SymbolicaInitLazy;
use std::sync::LazyLock;
use symbolica::atom::{Atom, Symbol};
use symbolica::{initialize, symbol};
use symbolica_notation::{IndexDisplay, Notation};

// Register before parsing can claim bare names. Preserve the initializer-aware
// lazy accessors and initialize the Lorentz representation before tensor heads.
initialize!(|| symbolica_init::in_symbolica_initializer(|| {
    let _ = Minkowski {}.to_symbolic([Atom::Zero]);
    momentum();
    loop_momentum();
    external_momentum();
}));

/// Generic momentum family; graph callers supply edge labels.
/// See the construction and presentation example in [`crate::symbols`].
pub fn momentum() -> Symbol {
    static SYMBOL: LazyLock<Symbol> = LazyLock::new(|| {
        let symbol = symbol!(
            "gammalooprs::Q",
            print = labelled_tensor_print,
            tags = [
                SPENSO_TAG.rank1.clone(),
                SPENSO_TAG.tensor.clone(),
                COMPONENT_LABELS_SUBSCRIPT_TAG.to_owned()
            ]
        );
        Notation {
            head: Some(IndexDisplay::symbol("q").expect("the canonical label is valid")),
            ..Notation::default()
        }
        .register(symbol)
        .expect("the canonical graph symbol has one notation");
        symbol
    });
    *SymbolicaInitLazy::new(&SYMBOL)
}

/// Independent loop-momentum coordinates.
/// See the construction and presentation example in [`crate::symbols`].
pub fn loop_momentum() -> Symbol {
    static SYMBOL: LazyLock<Symbol> = LazyLock::new(|| {
        let symbol = symbol!(
            "gammalooprs::K",
            print = labelled_tensor_print,
            tags = [
                SPENSO_TAG.rank1.clone(),
                SPENSO_TAG.tensor.clone(),
                COMPONENT_LABELS_SUBSCRIPT_TAG.to_owned()
            ]
        );
        Notation {
            head: Some(IndexDisplay::symbol("k").expect("the canonical label is valid")),
            ..Notation::default()
        }
        .register(symbol)
        .expect("the canonical graph symbol has one notation");
        symbol
    });
    *SymbolicaInitLazy::new(&SYMBOL)
}

/// Independent external-momentum coordinates.
/// See the construction and presentation example in [`crate::symbols`].
pub fn external_momentum() -> Symbol {
    static SYMBOL: LazyLock<Symbol> = LazyLock::new(|| {
        let symbol = symbol!(
            "gammalooprs::P",
            print = labelled_tensor_print,
            tags = [
                SPENSO_TAG.rank1.clone(),
                SPENSO_TAG.tensor.clone(),
                COMPONENT_LABELS_SUBSCRIPT_TAG.to_owned()
            ]
        );
        Notation {
            head: Some(IndexDisplay::symbol("p").expect("the canonical label is valid")),
            ..Notation::default()
        }
        .register(symbol)
        .expect("the canonical graph symbol has one notation");
        symbol
    });
    *SymbolicaInitLazy::new(&SYMBOL)
}

#[cfg(test)]
mod tests {
    use super::*;
    use spenso::shadowing::symbolica_utils::SpensoPrintSettings;
    use spenso::structure::abstract_index::AIND_SYMBOLS;
    use symbolica::atom::AtomCore;
    use symbolica::atom::{FunctionBuilder, SymbolBuilder};
    use symbolica::printer::{ColorMode, PrintMode, Render, RenderExt, RenderOptions};
    use symbolica::wrap_symbol;

    #[test]
    fn momentum_identity_survives_parse_and_canonical_roundtrip() {
        // Parse first: the ordinary initializer must claim the tagged heads,
        // even when a caller has not used any of the owning constructors yet.
        for (name, constructor, label) in [
            ("Q", momentum as fn() -> Symbol, "q"),
            ("K", loop_momentum as fn() -> Symbol, "k"),
            ("P", external_momentum as fn() -> Symbol, "p"),
        ] {
            let expression = Atom::parse(
                format!("gammalooprs::{name}(27,spenso::cind(0))"),
                "gammalooprs",
                Default::default(),
            )
            .unwrap();
            let head = constructor();
            assert_eq!(expression.as_view().get_symbol(), Some(head));
            assert_eq!(constructor(), head);
            assert_eq!(head.get_namespace(), "gammalooprs");
            assert_eq!(head.get_stripped_name(), name);
            assert!(head.get_attributes().is_empty());
            assert_eq!(head.get_tags().len(), 3);
            assert!(head.has_tag(&SPENSO_TAG.rank1));
            assert!(head.has_tag(&SPENSO_TAG.tensor));
            assert!(head.has_tag(COMPONENT_LABELS_SUBSCRIPT_TAG));
            let canonical = expression.to_canonical_string();
            let reparsed = Atom::parse(&canonical, "gammalooprs", Default::default()).unwrap();
            assert_eq!(reparsed, expression);
            assert_eq!(reparsed.to_canonical_string(), canonical);
            let bytes = expression.as_view().get_data().to_vec();
            let mathml = expression
                .render()
                .with(&RenderOptions::new().mode(PrintMode::MathML))
                .to_string();
            assert!(mathml.contains(&format!(">{label}</mi>")), "{mathml}");
            assert_eq!(expression.as_view().get_data(), bytes);
        }
    }

    #[test]
    fn momentum_components_keep_object_indices() {
        for (head, label) in [
            (momentum(), "q"),
            (loop_momentum(), "k"),
            (external_momentum(), "p"),
        ] {
            assert_eq!(
                head.call(27).render().typst().to_string(),
                format!("{label}_(27)")
            );
            let component = head.call_args([Atom::num(27), AIND_SYMBOLS.cind.call(0)]);
            assert_eq!(
                component.render().typst().to_string(),
                format!("{label}_(27)^(0)")
            );
            let plain =
                RenderOptions::new().custom_print_mode(SpensoPrintSettings::typst().print_mode());
            assert_eq!(
                component.render().with(&plain).to_string(),
                format!("{label}₂₇^(0)")
            );
            // A numeric index is not mistaken for a power.
            let raised = plain.clone().num_exp_as_superscript(true);
            assert_eq!(
                component.render().with(&raised).to_string(),
                format!("{label}₂₇^(0)")
            );
            let numbered = head.call((6, 16));
            assert_eq!(
                numbered.render().with(&raised).to_string(),
                format!("{label}₆^(16)")
            );
            let latex =
                RenderOptions::latex().custom_print_mode(SpensoPrintSettings::typst().print_mode());
            assert_eq!(
                component.render().with(&latex).to_string(),
                format!("{label}_{{27}}^{{0}}")
            );
            assert_eq!(
                component.pow(2).render().typst().to_string(),
                format!("({label}_(27)^(0))^2")
            );
            assert_eq!(
                (Atom::var(symbol!("kinematics_test::a")) * &numbered)
                    .render()
                    .with(&plain)
                    .to_string(),
                format!("a*{label}₆^(16)")
            );
            // Native output stays reparsable.
            let name = head.get_stripped_name();
            assert_eq!(
                numbered.render().file().to_string(),
                format!("gammalooprs::{name}(6,16)")
            );
            assert_eq!(numbered.to_string(), format!("{name}(6,16)"));
            let mathml = numbered
                .render()
                .with(
                    &RenderOptions::new()
                        .mode(PrintMode::MathML)
                        .custom_print_mode(SpensoPrintSettings::typst().print_mode()),
                )
                .to_string();
            assert!(mathml.starts_with('<'), "{mathml}");
            assert!(mathml.contains(&format!("<mi>{label}</mi>")), "{mathml}");
            assert!(!mathml.contains('₆'), "{mathml}");
        }
    }

    #[test]
    fn momentum_heads_are_highlighted_only_with_colors() {
        let component = momentum().call_args([Atom::num(27), AIND_SYMBOLS.cind.call(0)]);
        let colored = |color_mode| {
            RenderOptions::new()
                .custom_print_mode(SpensoPrintSettings::typst().print_mode())
                .color_builtin_symbols(true)
                .color_mode(color_mode)
        };
        let printed = component
            .render()
            .with(&colored(ColorMode::Always))
            .to_string();
        assert!(
            printed.starts_with("\u{1b}[0;38;5;5mq₂₇\u{1b}[0m^"),
            "{printed}"
        );
        assert_eq!(
            component
                .render()
                .with(&colored(ColorMode::Never))
                .to_string(),
            "q₂₇^(0)"
        );
    }

    #[test]
    fn calls_without_a_label_keep_their_native_spelling() {
        let spatial = SymbolBuilder::new(wrap_symbol!("gammalooprs::Q3"))
            .with_tags([&SPENSO_TAG.tensor, &SPENSO_TAG.rank1])
            .with_print_output(labelled_tensor_print_without_open_ports)
            .build()
            .expect("a new symbol");
        for (head, name) in [(momentum(), "Q"), (spatial, "Q3")] {
            let empty = FunctionBuilder::new(head).finish();
            for options in [
                RenderOptions::new(),
                RenderOptions::latex(),
                RenderOptions::typst(),
                RenderOptions::mathml(),
            ] {
                let options = options
                    .custom_print_mode(SpensoPrintSettings::typst().print_mode())
                    .hide_all_namespaces(true);
                for callback in [
                    labelled_tensor_print,
                    labelled_tensor_print_without_open_ports,
                ] {
                    let mut declined = false;
                    let printed = Render::new(options.clone())
                        .with_print(|atom, context| {
                            let output = callback(atom, context);
                            declined = output.is_none();
                            output
                        })
                        .format(&empty)
                        .unwrap();
                    assert!(declined, "{printed}");
                }
                let printed = empty.render().with(&options).to_string();
                assert!(printed.contains(name), "{printed}");
            }
            assert_eq!(empty.to_string(), format!("{name}()"));
        }
    }

    #[test]
    fn momentum_dot_products_compose() {
        let slot = Minkowski {}.new_rep(4).to_symbolic([]);
        let dot = SPENSO_TAG.dot.call((
            momentum().call((1, &slot)),
            loop_momentum().call((2, &slot)),
        ));
        let plain =
            RenderOptions::new().custom_print_mode(SpensoPrintSettings::typst().print_mode());
        assert_eq!(dot.render().with(&plain).to_string(), "q₁·k₂");
        assert_eq!(
            dot.render().file().to_string(),
            "spenso::dot(gammalooprs::Q(1,spenso::mink(4)),gammalooprs::K(2,spenso::mink(4)))"
        );
    }
}
