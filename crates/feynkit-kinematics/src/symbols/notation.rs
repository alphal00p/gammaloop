//! Tensor notation of rank-one heads whose first argument labels an object.
use spenso::network::tags;
use spenso::network::tags::SPENSO_TAG;
use spenso::shadowing::symbolica_utils::{SpensoPrintBackend, SpensoPrintSettings};
use spenso::structure::abstract_index::AIND_SYMBOLS;
use spenso::utils;
use symbolica::atom::AtomView;
use symbolica::printer::{
    ArgumentSeparator, Precedence, PrintContext, PrintFragment, PrintOutput, RenderOptions,
};

/// How a labelled head shows a representation without an index, such as `mink(4)`.
#[derive(Clone, Copy, PartialEq, Eq)]
enum OpenPorts {
    /// Use the tensor notation of the open port.
    Shown,
    /// Omit the port unless Spenso shows dimensions.
    Hidden,
}

/// Tensor notation of a head `h(label, …)`, keeping labels and plain components compact.
///
/// The first argument names the object, as the edge of a momentum `Q(e, …)`, and becomes
/// the subscript of the head. Two forms that the tensor notation would spell differently
/// keep the compact notation of GammaLoop:
///
/// - remaining arguments that are plain numbers, as in `Q(6, 16)`, form a superscript;
/// - in plain text, a concrete component such as `Q(27, cind(0))` reads `q₂₇^(0)`, or
///   `q₂₇[0]` with array components, and `Q(27, cind())` reads `q₂₇`.
///
/// Integer superscripts keep their parentheses with
/// [`RenderOptions::num_exp_as_superscript`]. Every other call, and every MathML output,
/// uses [`tags::tensor_print`]. Plain text and LaTeX need Spenso presentation
/// settings, as for every tensor; without them the call keeps its native spelling, as
/// does a call without any argument, `Q()`.
///
/// Scoped tensor printers, such as `format_tensor` in Python, use
/// [`scoped_options`](spenso::network::tags::structured::scoped_options). They keep the
/// compact notation, and describe every other call with their own index labels and
/// argument order.
///
/// # Examples
///
/// ```
/// use feynkit_kinematics::symbols;
/// use spenso::shadowing::symbolica_utils::SpensoPrintSettings;
/// use spenso::structure::abstract_index::AIND_SYMBOLS;
/// use symbolica::atom::{Atom, AtomCore};
/// use symbolica::printer::{RenderExt, RenderOptions};
///
/// let plain = RenderOptions::new()
///     .custom_print_mode(SpensoPrintSettings::typst().print_mode())
///     .num_exp_as_superscript(true);
/// let momentum = symbols::momentum();
/// let component = momentum.call_args([Atom::num(27), AIND_SYMBOLS.cind.call(0)]);
/// assert_eq!(component.render().with(&plain).to_string(), "q₂₇^(0)");
/// let numbered = momentum.call_args([Atom::num(6), Atom::num(16)]);
/// assert_eq!(numbered.render().with(&plain).to_string(), "q₆^(16)");
/// assert_eq!(numbered.render().typst().to_string(), "q_(6)^(16)");
/// // Ordinary output keeps the reparsable call.
/// assert_eq!(numbered.render().file().to_string(), "gammalooprs::Q(6,16)");
/// ```
pub fn labelled_tensor_print(atom: AtomView<'_>, context: PrintContext<'_>) -> Option<PrintOutput> {
    labelled_print(atom, context, OpenPorts::Shown)
}

/// Like [`labelled_tensor_print`], and an open port such as `mink(4)` is omitted
/// unless Spenso shows dimensions, so a spinor `u(1, bis(4))` reads `u₁`.
///
/// # Examples
///
/// ```
/// use feynkit_kinematics::symbols;
/// use spenso::network::tags::SPENSO_TAG;
/// use spenso::shadowing::symbolica_utils::SpensoPrintSettings;
/// use spenso::structure::representation::{Minkowski, RepName};
/// use symbolica::atom::{AtomCore, SymbolBuilder};
/// use symbolica::printer::{RenderExt, RenderOptions};
/// use symbolica::wrap_symbol;
/// use symbolica_notation::{IndexDisplay, Notation};
///
/// let head = SymbolBuilder::new(wrap_symbol!("labelled_doc::w"))
///     .with_tags([&SPENSO_TAG.rank1, &SPENSO_TAG.tensor])
///     .with_print_output(symbols::labelled_tensor_print_without_open_ports)
///     .build()
///     .expect("a new symbol");
/// Notation { head: Some(IndexDisplay::symbol("w")?), ..Notation::default() }.register(head)?;
/// let open = head.call((3, Minkowski {}.new_rep(4).to_symbolic([])));
/// let plain = RenderOptions::new()
///     .custom_print_mode(SpensoPrintSettings::typst().print_mode());
/// assert_eq!(open.render().with(&plain).to_string(), "w₃");
/// assert_eq!(open.render().typst().to_string(), "w_(3)");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn labelled_tensor_print_without_open_ports(
    atom: AtomView<'_>,
    context: PrintContext<'_>,
) -> Option<PrintOutput> {
    labelled_print(atom, context, OpenPorts::Hidden)
}

fn labelled_print(
    atom: AtomView<'_>,
    context: PrintContext<'_>,
    open_ports: OpenPorts,
) -> Option<PrintOutput> {
    // Without its label the call names no object, so it keeps its native spelling.
    if matches!(atom, AtomView::Fun(function) if function.get_nargs() == 0) {
        return None;
    }
    labelled_print_override(atom, context.options(), open_ports)
        .map(PrintOutput::from)
        .or_else(|| tags::tensor_print(atom, context))
}

/// The compact layout, or `None` for the tensor notation.
fn labelled_print_override(
    atom: AtomView<'_>,
    options: &RenderOptions,
    open_ports: OpenPorts,
) -> Option<PrintFragment> {
    let settings = SpensoPrintSettings::resolve(options)?;
    let AtomView::Fun(function) = atom else {
        return None;
    };
    // Without its label the call names no object, so it keeps the tensor notation.
    if function.get_nargs() == 0 {
        return None;
    }
    let label = isize::try_from(function.get(0))
        .ok()
        .filter(|label| *label >= 0)?;
    let head = tags::tensor_head_print(function.get_symbol(), settings.backend)?;
    let plain = settings.backend == SpensoPrintBackend::Plain;
    let mut shown = Vec::new();
    let mut component = None;
    let mut hidden = false;
    for position in 1..function.get_nargs() {
        let argument = function.get(position);
        match argument {
            AtomView::Num(_) => shown.push(position),
            AtomView::Fun(call)
                if open_ports == OpenPorts::Hidden
                    && !settings.presentation.with_dim
                    && call.get_nargs() == 1
                    && call.get_symbol().has_tag(&SPENSO_TAG.representation) =>
            {
                hidden = true;
            }
            AtomView::Fun(call)
                if plain
                    && function.get_nargs() == 2
                    && call.get_symbol() == AIND_SYMBOLS.cind
                    && call.iter().all(|value| usize::try_from(value).is_ok()) =>
            {
                component = Some(match call.get_nargs() {
                    // A component without coordinates names the whole object.
                    0 => Component::Whole,
                    _ if settings.presentation.array_components => {
                        Component::Array(PrintFragment::at(position, PrintFragment::args(0..)))
                    }
                    1 => Component::Upper(PrintFragment::at(
                        position,
                        tags::index_argument(0, options),
                    )),
                    _ => Component::Upper(PrintFragment::at(position, PrintFragment::args(0..))),
                });
            }
            _ => return None,
        }
    }
    let head = if plain {
        let head = PrintFragment::text(format!("{head}{}", utils::to_subscript(label)));
        Head::Labelled(head.with_precedence(Precedence::Atom).as_head())
    } else {
        Head::Unlabelled(PrintFragment::raw(head).with_precedence(Precedence::Atom))
    };
    let upper = match (component, &shown[..]) {
        (Some(Component::Upper(component)), _) => Some(component),
        (Some(Component::Whole), _) => None,
        // Coordinates index the object as an array, `q₂₇[0]`.
        (Some(Component::Array(coordinates)), _) => {
            return Some(
                PrintFragment::sequence([
                    head.labelled(),
                    PrintFragment::fenced("[", coordinates, "]"),
                ])
                .with_precedence(Precedence::Atom),
            );
        }
        // A bare label is tensor notation already.
        (None, []) if !hidden => return None,
        (None, []) => None,
        (None, [position]) => Some(tags::index_argument(*position, options)),
        (None, [first, .., last]) if last - first + 1 == shown.len() => {
            let separator = if settings.presentation.commas {
                ArgumentSeparator::Comma
            } else {
                ArgumentSeparator::Space
            };
            Some(PrintFragment::join(*first..=*last, separator))
        }
        // A hidden port between the shown arguments.
        (None, _) => return None,
    };
    Some(match upper {
        None => head.labelled(),
        Some(upper) if !settings.presentation.symbol_scripts => {
            PrintFragment::sequence([head.labelled(), PrintFragment::fenced("(", upper, ")")])
                .with_precedence(Precedence::Atom)
        }
        Some(upper) => match head {
            Head::Labelled(head) => head.superscript(upper),
            // Align the label and the superscript in one column.
            Head::Unlabelled(head) => head.scripts(PrintFragment::arg(0), upper),
        },
    })
}

/// A concrete component `cind(…)` of a labelled head in plain text.
enum Component {
    /// No coordinates, `cind()`: the bare labelled head.
    Whole,
    /// Coordinates as a superscript, `q₂₇^(0)`.
    Upper(PrintFragment),
    /// Coordinates as array indices, `q₂₇[0]`, with `array_components`.
    Array(PrintFragment),
}

/// A head that already shows its label, or one that takes it as a subscript.
enum Head {
    Labelled(PrintFragment),
    Unlabelled(PrintFragment),
}

impl Head {
    fn labelled(self) -> PrintFragment {
        match self {
            Self::Labelled(head) => head,
            Self::Unlabelled(head) => head.subscript(PrintFragment::arg(0)),
        }
    }
}

#[cfg(test)]
mod tests {
    use spenso::network::tags::SPENSO_TAG;
    use spenso::network::tags::structured;
    use spenso::network::tags::structured::StructuredPrintContext;
    use spenso::shadowing::symbolica_utils::SpensoPrintSettings;
    use spenso::structure::abstract_index::AIND_SYMBOLS;
    use spenso::structure::representation::{Minkowski, RepName};
    use symbolica::atom::{Atom, AtomView, FunctionBuilder, Symbol};
    use symbolica::printer::{ColorMode, PrintFragment, Render, RenderExt, RenderOptions};
    use symbolica::symbol;
    use symbolica_notation::{IndexDisplay, Notation};

    use crate::symbols::{external_momentum, loop_momentum, momentum};

    /// Print as Python's `format_tensor`, `to_latex` and `to_typst` do, with the labels
    /// and the argument order of `context`.
    fn scoped(
        atom: &Atom,
        options: &RenderOptions,
        context: &StructuredPrintContext<'_>,
    ) -> String {
        Render::new(structured::scoped_options(options))
            .with_print(|atom, print| structured::structured_print(atom, print.options(), context))
            .format(atom)
            .expect("a printable atom")
    }

    fn plain(settings: SpensoPrintSettings) -> RenderOptions {
        RenderOptions::new()
            .custom_print_mode(settings.print_mode())
            .color_mode(ColorMode::Never)
    }

    #[test]
    fn array_components_follow_the_shared_component_notation() {
        let component = momentum().call_args([Atom::num(27), AIND_SYMBOLS.cind.call(0)]);
        let compact = component
            .render()
            .with(&plain(SpensoPrintSettings::typst()))
            .to_string();
        assert_eq!(compact, "q₂₇^(0)");
        let array = plain(SpensoPrintSettings {
            array_components: true,
            ..SpensoPrintSettings::typst()
        });
        assert_eq!(component.render().with(&array).to_string(), "q₂₇[0]");
        let pair = momentum().call_args([Atom::num(27), AIND_SYMBOLS.cind.call((0, 2))]);
        assert_eq!(pair.render().with(&array).to_string(), "q₂₇[0,2]");
    }

    #[test]
    fn scoped_printers_keep_compact_components() {
        let compact = plain(SpensoPrintSettings::typst());
        let array = plain(SpensoPrintSettings {
            array_components: true,
            ..SpensoPrintSettings::typst()
        });
        let context = StructuredPrintContext::default();
        for (head, label) in [
            (momentum(), "q"),
            (loop_momentum(), "k"),
            (external_momentum(), "p"),
        ] {
            let component = head.call_args([Atom::num(27), AIND_SYMBOLS.cind.call(0)]);
            let numbered = head.call((6, 16));
            for (atom, options, expected) in [
                (&component, &compact, format!("{label}₂₇^(0)")),
                (&component, &array, format!("{label}₂₇[0]")),
                (&numbered, &compact, format!("{label}₆^(16)")),
            ] {
                assert_eq!(scoped(atom, options, &context), expected);
                assert_eq!(atom.render().with(options).to_string(), expected);
            }
            assert_eq!(
                scoped(&component, &RenderOptions::typst(), &context),
                format!("{label}_(27)^(0)")
            );
        }
    }

    #[test]
    fn scoped_dot_products_of_momenta_keep_their_shorthand() {
        let slot = Minkowski {}.new_rep(4).to_symbolic([]);
        let dot = SPENSO_TAG.dot.call((
            momentum().call((1, &slot)),
            loop_momentum().call((2, &slot)),
        ));
        let settings = SpensoPrintSettings::typst();
        let latex = RenderOptions::latex().custom_print_mode(settings.print_mode());
        for (options, expected) in [
            (plain(settings), "q₁·k₂"),
            (latex, r"q_{1}\cdot k_{2}"),
            (RenderOptions::typst(), "q_(1) dot k_(2)"),
        ] {
            let context = StructuredPrintContext::default();
            assert_eq!(scoped(&dot, &options, &context), expected);
            assert_eq!(dot.render().with(&options).to_string(), expected);
        }
    }

    #[test]
    fn scoped_printers_apply_index_labels_and_argument_order() {
        let mu = symbol!("kinematics_notation_test::mu");
        let nu = symbol!("kinematics_notation_test::nu");
        let slot = |index: Symbol| Minkowski {}.new_rep(4).to_symbolic([Atom::var(index)]);
        let options = plain(SpensoPrintSettings::typst());
        let alias = |_: Symbol, index: AtomView<'_>| {
            (index == Atom::var(mu).as_view()).then(|| PrintFragment::text("α"))
        };
        let context = StructuredPrintContext {
            index_resolver: Some(&alias),
            ..StructuredPrintContext::default()
        };
        let indexed = momentum().call((27, slot(mu)));
        assert_eq!(scoped(&indexed, &options, &context), "q₂₇^(α)");
        let ordered = StructuredPrintContext {
            argument_order: Some(&[0, 2, 1]),
            ..context
        };
        let pair = momentum().call((27, slot(mu), slot(nu)));
        assert_eq!(scoped(&pair, &options, &context), "q₂₇^(α,nu)");
        assert_eq!(scoped(&pair, &options, &ordered), "q₂₇^(nu,α)");
    }

    #[test]
    fn a_component_without_coordinates_has_no_empty_script() {
        let empty = momentum().call_args([Atom::num(27), AIND_SYMBOLS.cind.call(())]);
        let printed = empty
            .render()
            .with(&plain(SpensoPrintSettings::typst()))
            .to_string();
        assert_eq!(printed, "q₂₇");
    }

    #[test]
    fn scoped_printers_keep_calls_without_a_label() {
        let spatial = symbol!(
            "kinematics_notation_test::Q3",
            print = super::labelled_tensor_print_without_open_ports,
            tags = [&SPENSO_TAG.rank1, &SPENSO_TAG.tensor]
        );
        Notation {
            head: Some(IndexDisplay::symbol("r").expect("a valid label")),
            ..Notation::default()
        }
        .register(spatial)
        .expect("a new head has one notation");
        let context = StructuredPrintContext::default();
        for (head, name, label) in [(momentum(), "Q", "q"), (spatial, "Q3", "r")] {
            let empty = FunctionBuilder::new(head).finish();
            for (options, expected) in [
                (plain(SpensoPrintSettings::typst()), label.to_owned()),
                (RenderOptions::typst(), label.to_owned()),
                (RenderOptions::latex(), format!(r"{name}\!\left(\right)")),
                (
                    RenderOptions::mathml(),
                    format!("<mrow><mi>{label}</mi></mrow>"),
                ),
            ] {
                let options = options.hide_all_namespaces(true);
                assert_eq!(scoped(&empty, &options, &context), expected);
            }
        }
    }
}
