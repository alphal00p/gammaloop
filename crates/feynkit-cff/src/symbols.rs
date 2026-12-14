//! Canonical GammaLoop energy symbols, also used by standalone FeynKit.

use feynkit_kinematics::symbols as kinematics_symbols;
use std::sync::LazyLock;

use spenso::network::tags::HeadSource;
use spenso::shadowing::symbolica_utils::SpensoPrintSettings;
use spenso::structure::abstract_index::AIND_SYMBOLS;
use spenso::symbolica_init::SymbolicaInitLazy;
use spenso::utils;
use symbolica::atom::{Atom, AtomView, Symbol};
use symbolica::printer::{
    MathStyle, Precedence, PrintFragment, PrintMode, PrintOutput, RenderOptions,
};
use symbolica::{function, symbol};
use symbolica_notation::Notation;

use crate::EdgeId;

/// The head of the on-shell energy in the flat syntaxes, before the edge subscript.
const ON_SHELL_HEAD: HeadSource<'static> = HeadSource {
    plain: "Eᵒˢ",
    latex: r"E^{\mathrm{os}}",
    typst: "E^(\"os\")",
    mathml: "<msup><mi>E</mi><mtext>os</mtext></msup>",
};

/// The head of the energy of one edge, in each syntax.
const ENERGY_HEAD: HeadSource<'static> = HeadSource {
    plain: "E",
    latex: "E",
    typst: "E",
    mathml: "<mi>E</mi>",
};
/// The head of the placeholder of an energy surface.
const ENERGY_SURFACE_HEAD: HeadSource<'static> = HeadSource {
    plain: "η",
    latex: r"\eta",
    typst: "η",
    mathml: "<mi>η</mi>",
};
/// The head of the placeholder of an H-surface.
const H_SURFACE_HEAD: HeadSource<'static> = HeadSource {
    plain: "H",
    latex: "H",
    typst: "H",
    mathml: "<mi>H</mi>",
};

/// The notation of the on-shell energy `OSE(e)` of one edge.
///
/// Typst, LaTeX and MathML show `E^os_e`, and Symbolica groups it inside powers and
/// products. Plain text shows integer edges with Unicode scripts, `Eᵒˢ₃`, only with
/// Spenso presentation settings. Output that must round-trip, SymPy, Mathematica,
/// every other call, and output without those settings keep the canonical call.
fn print_on_shell(atom: AtomView<'_>, options: &RenderOptions) -> Option<PrintOutput> {
    let AtomView::Fun(function) = atom else {
        return None;
    };
    if function.get_nargs() != 1 || options.numbers.lossless_floats {
        return None;
    }
    let edge = PrintFragment::arg(0);
    let layout = match options.mode {
        PrintMode::Symbolica => {
            return print_subscripted(atom, options, &ON_SHELL_HEAD);
        }
        PrintMode::MathML => {
            PrintFragment::text("E").scripts(edge, PrintFragment::styled("os", MathStyle::Upright))
        }
        // The head is raised already, so a power must enclose the whole symbol.
        PrintMode::Typst | PrintMode::Latex => ON_SHELL_HEAD
            .fragment(options)
            .subscript(edge)
            .with_precedence(Precedence::Power),
        // Executable syntaxes such as SymPy and Mathematica, and any future mode,
        // keep the native, reparsable call.
        _ => return None,
    };
    Some(layout.into())
}

/// The notation of a head with one integer label, such as the energy `E(e)` of
/// one edge or the surfaces `η(i)` and `H(i)`.
///
/// Typst, LaTeX and MathML show the label as a subscript. Plain text does so with
/// Unicode subscripts, only with Spenso presentation settings. Output that must
/// round-trip and the executable syntaxes keep the canonical call.
fn print_subscripted(
    atom: AtomView<'_>,
    options: &RenderOptions,
    head: &HeadSource<'_>,
) -> Option<PrintOutput> {
    let AtomView::Fun(function) = atom else {
        return None;
    };
    if function.get_nargs() != 1 || options.numbers.lossless_floats {
        return None;
    }
    let layout = match options.mode {
        PrintMode::Symbolica => {
            SpensoPrintSettings::resolve(options)?;
            let label = isize::try_from(function.get(0)).ok()?;
            PrintFragment::text(format!("{}{}", head.plain, utils::to_subscript(label)))
                .with_precedence(Precedence::Atom)
        }
        PrintMode::Typst | PrintMode::Latex | PrintMode::MathML => {
            head.fragment(options).subscript(PrintFragment::arg(0))
        }
        // SymPy, Mathematica and any future mode keep the native, reparsable call.
        _ => return None,
    };
    Some(layout.into())
}

static ON_SHELL: LazyLock<Symbol> = LazyLock::new(|| {
    let symbol = symbol!(
        "gammalooprs::OSE"; Scalar;
        print = |a, ctx| print_on_shell(a, ctx.options()),
        der = |_, arg, out| {
            if arg == 1 { **out = Atom::num(1); }
        }
    );
    Notation {
        custom_print: true,
        ..Notation::default()
    }
    .register(symbol)
    .expect("the canonical energy symbol has one notation");
    symbol
});
static ENERGY: LazyLock<Symbol> = LazyLock::new(|| {
    let symbol = symbol!(
        "gammalooprs::E",
        print = |a, ctx| print_subscripted(a, ctx.options(), &ENERGY_HEAD)
    );
    Notation {
        custom_print: true,
        ..Notation::default()
    }
    .register(symbol)
    .expect("the canonical energy symbol has one notation");
    symbol
});
static ENERGY_SURFACE: LazyLock<Symbol> = LazyLock::new(|| {
    let symbol = symbol!(
        "η",
        print = |a, ctx| print_subscripted(a, ctx.options(), &ENERGY_SURFACE_HEAD)
    );
    Notation {
        custom_print: true,
        ..Notation::default()
    }
    .register(symbol)
    .expect("the canonical surface symbol has one notation");
    symbol
});
static H_SURFACE: LazyLock<Symbol> = LazyLock::new(|| {
    let symbol = symbol!(
        "H",
        print = |a, ctx| print_subscripted(a, ctx.options(), &H_SURFACE_HEAD)
    );
    Notation {
        custom_print: true,
        ..Notation::default()
    }
    .register(symbol)
    .expect("the canonical surface symbol has one notation");
    symbol
});

pub fn on_shell() -> Symbol {
    *SymbolicaInitLazy::new(&ON_SHELL)
}
pub fn energy() -> Symbol {
    *SymbolicaInitLazy::new(&ENERGY)
}
/// Head of the placeholder `η(i)` of the energy surface with index `i`.
pub(crate) fn energy_surface() -> Symbol {
    *SymbolicaInitLazy::new(&ENERGY_SURFACE)
}
/// Head of the placeholder `H(i)` of the H-surface with index `i`.
pub(crate) fn h_surface() -> Symbol {
    *SymbolicaInitLazy::new(&H_SURFACE)
}
pub fn on_shell_atom(edge: EdgeId) -> Atom {
    function!(on_shell(), edge.index() as i64)
}
pub fn energy_atom(edge: EdgeId) -> Atom {
    function!(energy(), edge.index() as i64)
}
pub fn external_energy_atom(edge: EdgeId) -> Atom {
    function!(
        kinematics_symbols::momentum(),
        edge.index() as i64,
        function!(AIND_SYMBOLS.cind, 0)
    )
}

// Register attributes before an expression parser can create bare energy heads.
symbolica::initialize!(|| spenso::symbolica_init::in_symbolica_initializer(|| {
    on_shell();
    energy();
    energy_surface();
    h_surface();
}));

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnergySurfaceId, HSurfaceId, SurfaceId};
    use symbolica::atom::AtomCore;
    use symbolica::printer::{ColorMode, RenderExt};

    fn spenso_plain() -> RenderOptions {
        RenderOptions::new().custom_print_mode(SpensoPrintSettings::typst().print_mode())
    }

    #[test]
    fn energy_notation_preserves_identity_and_handles_powers() {
        let energy = on_shell_atom(EdgeId(3));
        let canonical = energy.to_canonical_string();
        assert_eq!(energy, symbolica::parse!("gammalooprs::OSE(3)"));
        assert!(canonical.ends_with("::OSE(3)"));
        assert!(Notation::has_custom_print(on_shell()).unwrap());
        assert_eq!(energy.render().typst().to_string(), "E^(\"os\")_(3)");
        assert_eq!(energy.render().latex().to_string(), r"E^{\mathrm{os}}_{3}");
        let squared = energy.clone().pow(2);
        assert_eq!(squared.render().typst().to_string(), "(E^(\"os\")_(3))^2");
        assert_eq!(
            squared.render().latex().to_string(),
            r"(E^{\mathrm{os}}_{3})^{2}"
        );
        assert_eq!(squared.render().with(&spenso_plain()).to_string(), "Eᵒˢ₃^2");
        assert_eq!(
            energy.clone().pow(-1).render().typst().to_string(),
            "frac(1,E^(\"os\")_(3))"
        );
        let scaled = energy.clone() * Atom::var(symbol!("energy_test::a"));
        assert_eq!(scaled.render().with(&spenso_plain()).to_string(), "a*Eᵒˢ₃");
        assert_eq!(energy.to_canonical_string(), canonical);
        // Native text stays the reparsable call.
        assert_eq!(energy.to_string(), "OSE(3)");
        assert_eq!(energy.render().file().to_string(), "gammalooprs::OSE(3)");
        let mathml = energy
            .render()
            .with(
                &RenderOptions::new()
                    .mode(PrintMode::MathML)
                    .custom_print_mode(SpensoPrintSettings::typst().print_mode()),
            )
            .to_string();
        assert!(mathml.contains("<msubsup><mi>E</mi>"), "{mathml}");
        // Unsupported arities keep their ordinary spelling instead of panicking
        // or silently discarding an argument.
        for malformed in [on_shell().call(()), on_shell().call((3, 4))] {
            for options in [
                RenderOptions::typst(),
                RenderOptions::latex(),
                spenso_plain(),
            ] {
                assert!(
                    malformed
                        .render()
                        .with(&options)
                        .to_string()
                        .contains("OSE"),
                    "{malformed}"
                );
            }
        }
    }

    #[test]
    fn off_shell_energy_composes_with_arithmetic() {
        let energy = energy_atom(EdgeId(3));
        assert_eq!(energy.render().with(&spenso_plain()).to_string(), "E₃");
        assert_eq!(energy.render().typst().to_string(), "E_(3)");
        assert_eq!(energy.render().latex().to_string(), "E_{3}");
        assert_eq!(
            energy.clone().pow(2).render().latex().to_string(),
            "E_{3}^{2}"
        );
        let raised = spenso_plain().num_exp_as_superscript(true);
        assert_eq!(
            energy.clone().pow(2).render().with(&raised).to_string(),
            "E₃²"
        );
        assert_eq!(
            energy
                .clone()
                .pow(-1)
                .render()
                .with(&spenso_plain())
                .to_string(),
            "1/E₃"
        );
        assert_eq!(energy.to_string(), "E(3)");
        assert_eq!(energy.render().file().to_string(), "gammalooprs::E(3)");
    }

    #[test]
    fn surface_placeholders_show_their_index_as_a_subscript() {
        for (surface, head, latex, typst, mathml, plain) in [
            (
                Atom::from(EnergySurfaceId(12)),
                "η",
                r"\eta_{12}",
                "η_(12)",
                "<mi>η</mi>",
                "η₁₂",
            ),
            (
                Atom::from(SurfaceId::H(HSurfaceId(12))),
                "H",
                "H_{12}",
                "H_(12)",
                "<mi>H</mi>",
                "H₁₂",
            ),
        ] {
            let native = format!("{head}(12)");
            // The identity is that of the call without any notation.
            let parsed = symbolica::parse!(&native);
            assert_eq!(surface, parsed);
            assert_eq!(surface.render().latex().to_string(), latex);
            assert_eq!(surface.render().typst().to_string(), typst);
            let rendered = surface.render().mathml().to_string();
            assert!(rendered.contains("<msub>"), "{rendered}");
            assert!(rendered.contains(mathml), "{rendered}");
            assert!(rendered.contains("<mn>12</mn>"), "{rendered}");
            assert!(!rendered.contains("<mo>(</mo>"), "{rendered}");
            assert_eq!(surface.render().with(&spenso_plain()).to_string(), plain);
            // The notation adds no terminal colors of its own.
            let colorless = spenso_plain().color_mode(ColorMode::Never);
            assert_eq!(surface.render().with(&colorless).to_string(), plain);
            assert_eq!(surface.to_string(), native);
            // CFF expressions contain inverse surfaces.
            let inverse = surface.clone().pow(-1);
            assert_eq!(
                inverse.render().latex().to_string(),
                format!(r"\frac{{1}}{{{latex}}}")
            );

            for options in [
                RenderOptions::file(),
                RenderOptions::file().custom_print_mode(SpensoPrintSettings::typst().print_mode()),
            ] {
                let file = inverse.render().with(&options).to_string();
                assert_eq!(file, format!("1/feynkit_cff::{native}"));
                assert_eq!(symbolica::parse!(&file), inverse);
            }
            for lossless in [RenderOptions::latex(), RenderOptions::typst()] {
                let options = lossless.lossless_floats(true);
                let printed = surface.render().with(&options).to_string();
                assert!(!printed.contains('_'), "{printed}");
            }
        }
        // A malformed call keeps its head and every argument visible.
        for (symbol, head) in [(energy_surface(), "η"), (h_surface(), "H")] {
            assert!(Notation::has_custom_print(symbol).unwrap());
            for (malformed, arguments) in [
                (symbol.call(()), &[][..]),
                (symbol.call((3, 4)), &["3", "4"][..]),
            ] {
                for options in [
                    RenderOptions::typst(),
                    RenderOptions::latex(),
                    RenderOptions::mathml(),
                    spenso_plain(),
                ] {
                    let printed = malformed.render().with(&options).to_string();
                    let shows_head = printed.contains(head) || printed.contains(r"\eta");
                    assert!(shows_head, "{printed}");
                    for argument in arguments {
                        assert!(printed.contains(argument), "{printed}");
                    }
                    assert!(!printed.contains('_'), "{printed}");
                    assert!(!printed.contains("<msub>"), "{printed}");
                }
            }
        }
    }

    #[test]
    fn executable_syntaxes_keep_native_energy_calls() {
        for (atom, head) in [
            (Atom::from(EnergySurfaceId(3)), "η"),
            (Atom::from(HSurfaceId(3)), "H"),
            (on_shell_atom(EdgeId(3)), "OSE"),
            (energy_atom(EdgeId(3)), "E"),
        ] {
            for base in [RenderOptions::sympy(), RenderOptions::mathematica()] {
                let mode = base.mode;
                let with_spenso = base
                    .clone()
                    .custom_print_mode(SpensoPrintSettings::typst().print_mode());
                for options in [base, with_spenso] {
                    let printed = atom.render().with(&options).to_string();
                    let call = if mode.is_mathematica() {
                        format!("{head}[3]")
                    } else {
                        format!("{head}(3)")
                    };
                    assert!(printed.ends_with(&call), "{mode:?}: {printed}");
                }
            }
        }
    }
}
