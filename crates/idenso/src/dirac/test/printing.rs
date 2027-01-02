//! Exact notation of the Dirac matrices in every output syntax.
use spenso::network::tags::SPENSO_TAG;
use spenso::shadowing::symbolica_utils::SpensoPrintSettings;
use spenso::structure::representation::{Minkowski, RepName};
use symbolica::atom::{Atom, AtomCore};
use symbolica::function;
use symbolica::printer::{ColorMode, RenderExt, RenderOptions};
use symbolica::{symbol, try_parse};

use crate::dirac::AGS;
use crate::representations::Bispinor;
use crate::test_support::test_initialize;

fn print_modes() -> [(&'static str, RenderOptions); 9] {
    let with_key = |options: RenderOptions| {
        options.custom_print_mode(SpensoPrintSettings::typst().print_mode())
    };
    [
        ("default", RenderOptions::new()),
        ("file", RenderOptions::file()),
        ("file+key", with_key(RenderOptions::file())),
        ("plain", with_key(RenderOptions::new())),
        (
            "terminal",
            SpensoPrintSettings::compact()
                .nice_symbolica()
                .color_mode(ColorMode::Always),
        ),
        ("latex", with_key(RenderOptions::latex())),
        ("latex-native", RenderOptions::latex()),
        ("typst", RenderOptions::typst()),
        ("mathml", RenderOptions::mathml()),
    ]
}

fn dirac_cases() -> Vec<(&'static str, Atom)> {
    let bis = |i: i64| Bispinor {}.to_symbolic([Atom::num(4), Atom::num(i)]);
    let mu = Minkowski {}.to_symbolic([Atom::num(4), Atom::var(symbol!("mu"))]);
    let chain_in = || Atom::var(SPENSO_TAG.chain_in);
    let chain_out = || Atom::var(SPENSO_TAG.chain_out);
    let gamma = function!(AGS.gamma, bis(1), bis(2), &mu);
    let gamma5 = function!(AGS.gamma5, bis(1), bis(2));
    let projp = function!(AGS.projp, bis(1), bis(2));
    vec![
        ("gamma", gamma.clone()),
        ("gamma0", function!(AGS.gamma0, bis(1), bis(2))),
        ("gamma5", gamma5.clone()),
        ("projp", projp.clone()),
        ("projm", function!(AGS.projm, bis(1), bis(2))),
        ("gamma^2", gamma.pow(Atom::num(2))),
        ("gamma5^2", gamma5.pow(Atom::num(2))),
        (
            "a*projp+x",
            Atom::var(symbol!("a")) * projp + Atom::var(symbol!("x")),
        ),
        ("chain", function!(AGS.gamma, chain_in(), chain_out(), &mu)),
        (
            "transposed",
            function!(AGS.gamma, chain_out(), chain_in(), &mu),
        ),
    ]
}

/// `(case, mode, output)` for every case and mode, in that order.
const EXPECTED: &[(&str, &str, &str)] = &[
    ("gamma", "default", "gamma(bis(4,1),bis(4,2),mink(4,mu))"),
    (
        "gamma",
        "file",
        "spenso::gamma(spenso::bis(4,1),spenso::bis(4,2),spenso::mink(4,idenso::mu))",
    ),
    (
        "gamma",
        "file+key",
        "spenso::gamma(b_(a),b_(b),α_(idenso::mu))",
    ),
    ("gamma", "plain", "γ^(mu)_(a,b)"),
    (
        "gamma",
        "terminal",
        "\u{1b}[0;38;5;5mγ\u{1b}[0m^\u{1b}[0;38;5;25m(\u{1b}[0mmu\u{1b}[0;38;5;25m)\u{1b}[0m_\u{1b}[0;38;5;25m(\u{1b}[0ma,b\u{1b}[0;38;5;25m)\u{1b}[0m",
    ),
    ("gamma", "latex", "\\gamma^{mu}{}_{a\\,b}"),
    (
        "gamma",
        "latex-native",
        "gamma\\!\\left(bis\\!\\left(4,1\\right),bis\\!\\left(4,2\\right),mink\\!\\left(4,mu\\right)\\right)",
    ),
    ("gamma", "typst", "γ^(\"mu\")\"\"_(a thin b)"),
    (
        "gamma",
        "mathml",
        "<mrow><mmultiscripts><mrow><mi>γ</mi></mrow><none/><mrow data-symbolica-path=\"2\"><mi>mu</mi></mrow><mrow data-symbolica-path=\"0\"><mrow data-symbolica-path=\"0/1\"><mi>a</mi></mrow></mrow><none/><mrow data-symbolica-path=\"1\"><mrow data-symbolica-path=\"1/1\"><mi>b</mi></mrow></mrow><none/></mmultiscripts></mrow>",
    ),
    ("gamma0", "default", "gamma0(bis(4,1),bis(4,2))"),
    (
        "gamma0",
        "file",
        "spenso::gamma0(spenso::bis(4,1),spenso::bis(4,2))",
    ),
    ("gamma0", "file+key", "spenso::gamma0(b_(a),b_(b))"),
    ("gamma0", "plain", "γ⁰_(a,b)"),
    (
        "gamma0",
        "terminal",
        "\u{1b}[0;38;5;5mγ⁰\u{1b}[0m_\u{1b}[0;38;5;25m(\u{1b}[0ma,b\u{1b}[0;38;5;25m)\u{1b}[0m",
    ),
    ("gamma0", "latex", "{\\gamma_{0}}_{a\\,b}"),
    (
        "gamma0",
        "latex-native",
        "gamma0\\!\\left(bis\\!\\left(4,1\\right),bis\\!\\left(4,2\\right)\\right)",
    ),
    ("gamma0", "typst", "class(\"normal\",γ_0)_(a thin b)"),
    (
        "gamma0",
        "mathml",
        "<mrow><mmultiscripts><mrow><mrow><mo stretchy=\"false\">(</mo></mrow><mrow><msub><mi>γ</mi><mn>0</mn></msub></mrow><mrow><mo stretchy=\"false\">)</mo></mrow></mrow><mrow data-symbolica-path=\"0\"><mrow data-symbolica-path=\"0/1\"><mi>a</mi></mrow></mrow><none/><mrow data-symbolica-path=\"1\"><mrow data-symbolica-path=\"1/1\"><mi>b</mi></mrow></mrow><none/></mmultiscripts></mrow>",
    ),
    ("gamma5", "default", "gamma5(bis(4,1),bis(4,2))"),
    (
        "gamma5",
        "file",
        "spenso::gamma5(spenso::bis(4,1),spenso::bis(4,2))",
    ),
    ("gamma5", "file+key", "spenso::gamma5(b_(a),b_(b))"),
    ("gamma5", "plain", "γ⁵_(a,b)"),
    (
        "gamma5",
        "terminal",
        "\u{1b}[0;38;5;5mγ⁵\u{1b}[0m_\u{1b}[0;38;5;25m(\u{1b}[0ma,b\u{1b}[0;38;5;25m)\u{1b}[0m",
    ),
    ("gamma5", "latex", "{\\gamma_{5}}_{a\\,b}"),
    (
        "gamma5",
        "latex-native",
        "gamma5\\!\\left(bis\\!\\left(4,1\\right),bis\\!\\left(4,2\\right)\\right)",
    ),
    ("gamma5", "typst", "class(\"normal\",γ_5)_(a thin b)"),
    (
        "gamma5",
        "mathml",
        "<mrow><mmultiscripts><mrow><mrow><mo stretchy=\"false\">(</mo></mrow><mrow><msub><mi>γ</mi><mn>5</mn></msub></mrow><mrow><mo stretchy=\"false\">)</mo></mrow></mrow><mrow data-symbolica-path=\"0\"><mrow data-symbolica-path=\"0/1\"><mi>a</mi></mrow></mrow><none/><mrow data-symbolica-path=\"1\"><mrow data-symbolica-path=\"1/1\"><mi>b</mi></mrow></mrow><none/></mmultiscripts></mrow>",
    ),
    ("projp", "default", "projp(bis(4,1),bis(4,2))"),
    (
        "projp",
        "file",
        "spenso::projp(spenso::bis(4,1),spenso::bis(4,2))",
    ),
    ("projp", "file+key", "spenso::projp(b_(a),b_(b))"),
    ("projp", "plain", "ℙₚ_(a,b)"),
    (
        "projp",
        "terminal",
        "\u{1b}[0;38;5;5mℙₚ\u{1b}[0m_\u{1b}[0;38;5;25m(\u{1b}[0ma,b\u{1b}[0;38;5;25m)\u{1b}[0m",
    ),
    ("projp", "latex", "{\\mathbb{P}_{+}}_{a\\,b}"),
    (
        "projp",
        "latex-native",
        "projp\\!\\left(bis\\!\\left(4,1\\right),bis\\!\\left(4,2\\right)\\right)",
    ),
    ("projp", "typst", "class(\"normal\",ℙ_p)_(a thin b)"),
    (
        "projp",
        "mathml",
        "<mrow><mmultiscripts><mrow><msup><mi>ℙ</mi><mo>+</mo></msup></mrow><mrow data-symbolica-path=\"0\"><mrow data-symbolica-path=\"0/1\"><mi>a</mi></mrow></mrow><none/><mrow data-symbolica-path=\"1\"><mrow data-symbolica-path=\"1/1\"><mi>b</mi></mrow></mrow><none/></mmultiscripts></mrow>",
    ),
    ("projm", "default", "projm(bis(4,1),bis(4,2))"),
    (
        "projm",
        "file",
        "spenso::projm(spenso::bis(4,1),spenso::bis(4,2))",
    ),
    ("projm", "file+key", "spenso::projm(b_(a),b_(b))"),
    ("projm", "plain", "ℙₘ_(a,b)"),
    (
        "projm",
        "terminal",
        "\u{1b}[0;38;5;5mℙₘ\u{1b}[0m_\u{1b}[0;38;5;25m(\u{1b}[0ma,b\u{1b}[0;38;5;25m)\u{1b}[0m",
    ),
    ("projm", "latex", "{\\mathbb{P}_{-}}_{a\\,b}"),
    (
        "projm",
        "latex-native",
        "projm\\!\\left(bis\\!\\left(4,1\\right),bis\\!\\left(4,2\\right)\\right)",
    ),
    ("projm", "typst", "class(\"normal\",ℙ_m)_(a thin b)"),
    (
        "projm",
        "mathml",
        "<mrow><mmultiscripts><mrow><msup><mi>ℙ</mi><mo>−</mo></msup></mrow><mrow data-symbolica-path=\"0\"><mrow data-symbolica-path=\"0/1\"><mi>a</mi></mrow></mrow><none/><mrow data-symbolica-path=\"1\"><mrow data-symbolica-path=\"1/1\"><mi>b</mi></mrow></mrow><none/></mmultiscripts></mrow>",
    ),
    (
        "gamma^2",
        "default",
        "gamma(bis(4,1),bis(4,2),mink(4,mu))^2",
    ),
    (
        "gamma^2",
        "file",
        "spenso::gamma(spenso::bis(4,1),spenso::bis(4,2),spenso::mink(4,idenso::mu))^2",
    ),
    (
        "gamma^2",
        "file+key",
        "spenso::gamma(b_(a),b_(b),α_(idenso::mu))^2",
    ),
    ("gamma^2", "plain", "(γ^(mu)_(a,b))^2"),
    (
        "gamma^2",
        "terminal",
        "\u{1b}[0;38;5;25m(\u{1b}[0m\u{1b}[0;38;5;5mγ\u{1b}[0m^\u{1b}[0;38;5;25m(\u{1b}[0mmu\u{1b}[0;38;5;25m)\u{1b}[0m_\u{1b}[0;38;5;25m(\u{1b}[0ma,b\u{1b}[0;38;5;25m)\u{1b}[0m\u{1b}[0;38;5;25m)\u{1b}[0m²",
    ),
    ("gamma^2", "latex", "(\\gamma^{mu}{}_{a\\,b})^{2}"),
    (
        "gamma^2",
        "latex-native",
        "gamma\\!\\left(bis\\!\\left(4,1\\right),bis\\!\\left(4,2\\right),mink\\!\\left(4,mu\\right)\\right)^{2}",
    ),
    ("gamma^2", "typst", "(γ^(\"mu\")\"\"_(a thin b))^2"),
    (
        "gamma^2",
        "mathml",
        "<msup><mrow data-symbolica-path=\"0\"><mrow><mrow><mo>(</mo><mmultiscripts><mrow><mi>γ</mi></mrow><none/><mrow data-symbolica-path=\"0/2\"><mi>mu</mi></mrow><mrow data-symbolica-path=\"0/0\"><mrow data-symbolica-path=\"0/0/1\"><mi>a</mi></mrow></mrow><none/><mrow data-symbolica-path=\"0/1\"><mrow data-symbolica-path=\"0/1/1\"><mi>b</mi></mrow></mrow><none/></mmultiscripts><mo>)</mo></mrow></mrow></mrow><mrow><mn>2</mn></mrow></msup>",
    ),
    ("gamma5^2", "default", "gamma5(bis(4,1),bis(4,2))^2"),
    (
        "gamma5^2",
        "file",
        "spenso::gamma5(spenso::bis(4,1),spenso::bis(4,2))^2",
    ),
    ("gamma5^2", "file+key", "spenso::gamma5(b_(a),b_(b))^2"),
    ("gamma5^2", "plain", "γ⁵_(a,b)^2"),
    (
        "gamma5^2",
        "terminal",
        "\u{1b}[0;38;5;5mγ⁵\u{1b}[0m_\u{1b}[0;38;5;25m(\u{1b}[0ma,b\u{1b}[0;38;5;25m)\u{1b}[0m²",
    ),
    ("gamma5^2", "latex", "{\\gamma_{5}}_{a\\,b}^{2}"),
    (
        "gamma5^2",
        "latex-native",
        "gamma5\\!\\left(bis\\!\\left(4,1\\right),bis\\!\\left(4,2\\right)\\right)^{2}",
    ),
    ("gamma5^2", "typst", "class(\"normal\",γ_5)_(a thin b)^2"),
    (
        "gamma5^2",
        "mathml",
        "<msup><mrow data-symbolica-path=\"0\"><mrow><mmultiscripts><mrow><mrow><mo stretchy=\"false\">(</mo></mrow><mrow><msub><mi>γ</mi><mn>5</mn></msub></mrow><mrow><mo stretchy=\"false\">)</mo></mrow></mrow><mrow data-symbolica-path=\"0/0\"><mrow data-symbolica-path=\"0/0/1\"><mi>a</mi></mrow></mrow><none/><mrow data-symbolica-path=\"0/1\"><mrow data-symbolica-path=\"0/1/1\"><mi>b</mi></mrow></mrow><none/></mmultiscripts></mrow></mrow><mrow><mn>2</mn></mrow></msup>",
    ),
    ("a*projp+x", "default", "a*projp(bis(4,1),bis(4,2))+x"),
    (
        "a*projp+x",
        "file",
        "idenso::a*spenso::projp(spenso::bis(4,1),spenso::bis(4,2))+idenso::x",
    ),
    (
        "a*projp+x",
        "file+key",
        "idenso::a*spenso::projp(b_(a),b_(b))+idenso::x",
    ),
    ("a*projp+x", "plain", "a*ℙₚ_(a,b)+x"),
    (
        "a*projp+x",
        "terminal",
        "a·\u{1b}[0;38;5;5mℙₚ\u{1b}[0m_\u{1b}[0;38;5;25m(\u{1b}[0ma,b\u{1b}[0;38;5;25m)\u{1b}[0m\n\u{1b}[0;38;5;3m+\u{1b}[0mx",
    ),
    ("a*projp+x", "latex", "a {\\mathbb{P}_{+}}_{a\\,b}+x"),
    (
        "a*projp+x",
        "latex-native",
        "a projp\\!\\left(bis\\!\\left(4,1\\right),bis\\!\\left(4,2\\right)\\right)+x",
    ),
    ("a*projp+x", "typst", "a class(\"normal\",ℙ_p)_(a thin b)+x"),
    (
        "a*projp+x",
        "mathml",
        "<mrow style=\"display:inline-flex;flex-wrap:wrap;align-items:baseline;max-width:var(--symbolica-wrap-width,min(650px,80vw));row-gap:.5em\"><mrow data-symbolica-term=\"\" style=\"flex:0 0 auto\"><mrow data-symbolica-path=\"0\"><mrow><mrow><mi>a</mi><mo>&#x2062;</mo><mspace width=\"0.167em\"/><mrow data-symbolica-path=\"0/1\"><mrow><mmultiscripts><mrow><msup><mi>ℙ</mi><mo>+</mo></msup></mrow><mrow data-symbolica-path=\"0/1/0\"><mrow data-symbolica-path=\"0/1/0/1\"><mi>a</mi></mrow></mrow><none/><mrow data-symbolica-path=\"0/1/1\"><mrow data-symbolica-path=\"0/1/1/1\"><mi>b</mi></mrow></mrow><none/></mmultiscripts></mrow></mrow></mrow></mrow></mrow></mrow><mrow data-symbolica-term=\"\" style=\"flex:0 0 auto\"><mo form=\"infix\">+</mo><mi>x</mi></mrow></mrow>",
    ),
    ("chain", "default", "gamma(in,out,mink(4,mu))"),
    (
        "chain",
        "file",
        "spenso::gamma(spenso::in,spenso::out,spenso::mink(4,idenso::mu))",
    ),
    (
        "chain",
        "file+key",
        "spenso::gamma(spenso::in,spenso::out,α_(idenso::mu))",
    ),
    ("chain", "plain", "γ^(mu)"),
    (
        "chain",
        "terminal",
        "\u{1b}[0;38;5;5mγ\u{1b}[0m^\u{1b}[0;38;5;25m(\u{1b}[0mmu\u{1b}[0;38;5;25m)\u{1b}[0m",
    ),
    ("chain", "latex", "\\gamma^{mu}"),
    (
        "chain",
        "latex-native",
        "gamma\\!\\left(in,out,mink\\!\\left(4,mu\\right)\\right)",
    ),
    ("chain", "typst", "γ^(\"mu\")"),
    (
        "chain",
        "mathml",
        "<mrow><mmultiscripts><mrow><mi>γ</mi></mrow><none/><mrow data-symbolica-path=\"2\"><mi>mu</mi></mrow></mmultiscripts></mrow>",
    ),
    ("transposed", "default", "gamma(out,in,mink(4,mu))"),
    (
        "transposed",
        "file",
        "spenso::gamma(spenso::out,spenso::in,spenso::mink(4,idenso::mu))",
    ),
    (
        "transposed",
        "file+key",
        "spenso::gamma(spenso::out,spenso::in,α_(idenso::mu))",
    ),
    ("transposed", "plain", "(γ^(mu))^(T)"),
    (
        "transposed",
        "terminal",
        "\u{1b}[0;38;5;25m(\u{1b}[0m\u{1b}[0;38;5;5mγ\u{1b}[0m^\u{1b}[0;38;5;25m(\u{1b}[0mmu\u{1b}[0;38;5;25m)\u{1b}[0m\u{1b}[0;38;5;25m)\u{1b}[0m^\u{1b}[0;38;5;25m(\u{1b}[0mT\u{1b}[0;38;5;25m)\u{1b}[0m",
    ),
    ("transposed", "latex", "{\\gamma^{mu}}^{\\mathrm{T}}"),
    (
        "transposed",
        "latex-native",
        "gamma\\!\\left(out,in,mink\\!\\left(4,mu\\right)\\right)",
    ),
    (
        "transposed",
        "typst",
        "class(\"normal\",γ^(\"mu\"))^(upright(T))",
    ),
    (
        "transposed",
        "mathml",
        "<mrow><msup><mrow><mrow><mo stretchy=\"false\">(</mo></mrow><mmultiscripts><mrow><mi>γ</mi></mrow><none/><mrow data-symbolica-path=\"2\"><mi>mu</mi></mrow></mmultiscripts><mrow><mo stretchy=\"false\">)</mo></mrow></mrow><mi mathvariant=\"normal\">T</mi></msup></mrow>",
    ),
];

#[test]
fn dirac_matrices_print_exactly_in_every_mode() {
    test_initialize();
    let mut expected = EXPECTED.iter();
    for (case, atom) in dirac_cases() {
        for (mode, options) in print_modes() {
            let Some(&(expected_case, expected_mode, output)) = expected.next() else {
                panic!("no expectation for {case} in {mode}");
            };
            assert_eq!((expected_case, expected_mode), (case, mode));
            assert_eq!(
                atom.render().with(&options).to_string(),
                output,
                "{case} in {mode}"
            );
        }
    }
    assert!(expected.next().is_none());
}

#[test]
fn dirac_matrices_stay_parseable_without_spenso_settings() {
    test_initialize();
    for (case, atom) in dirac_cases() {
        let written = atom.render().file().to_string();
        assert_eq!(try_parse!(&written).unwrap(), atom, "{case}: {written}");
    }
}
