//! Exact notation of the color tensors and scalar invariants in every output syntax.
use spenso::shadowing::symbolica_utils::SpensoPrintSettings;
use spenso::structure::abstract_index::AIND_SYMBOLS;
use spenso::structure::representation::RepName;
use symbolica::atom::{Atom, AtomCore};
use symbolica::function;
use symbolica::printer::{ColorMode, RenderExt, RenderOptions};
use symbolica::{symbol, try_parse};

use crate::color::CS;
use crate::representations::{ColorAdjoint, ColorFundamental};
use crate::test_support::test_initialize;

fn with_settings(settings: SpensoPrintSettings, options: RenderOptions) -> RenderOptions {
    options.custom_print_mode(settings.print_mode())
}

/// Explicit invariants with representation dimensions.
fn explicit(settings: SpensoPrintSettings) -> SpensoPrintSettings {
    SpensoPrintSettings {
        explicit_invariants: true,
        with_dim: true,
        ..settings
    }
}

fn print_modes() -> [(&'static str, RenderOptions); 14] {
    let typst = SpensoPrintSettings::typst();
    let compact = SpensoPrintSettings::compact();
    [
        ("default", RenderOptions::new()),
        ("file", RenderOptions::file()),
        ("plain", with_settings(typst, RenderOptions::new())),
        (
            "plain-compact",
            with_settings(compact, RenderOptions::new()),
        ),
        (
            "plain-dim",
            with_settings(explicit(typst), RenderOptions::new()),
        ),
        (
            "compact-dim",
            with_settings(explicit(compact), RenderOptions::new()),
        ),
        (
            "terminal",
            compact.nice_symbolica().color_mode(ColorMode::Always),
        ),
        (
            "terminal-never",
            compact.nice_symbolica().color_mode(ColorMode::Never),
        ),
        ("latex", with_settings(typst, RenderOptions::latex())),
        (
            "latex-dim",
            with_settings(explicit(typst), RenderOptions::latex()),
        ),
        ("latex-native", RenderOptions::latex()),
        ("typst", RenderOptions::typst()),
        ("mathml", RenderOptions::mathml()),
        (
            "mathml-dim",
            with_settings(explicit(compact), RenderOptions::mathml()),
        ),
    ]
}

fn color_cases() -> Vec<(&'static str, Atom)> {
    let cof = |i: i64| ColorFundamental {}.to_symbolic([Atom::num(3), Atom::num(i)]);
    let coad = |i: i64| ColorAdjoint {}.to_symbolic([Atom::num(8), Atom::num(i)]);
    let fundamental = ColorFundamental {}.to_symbolic([Atom::num(3)]);
    let adjoint = ColorAdjoint {}.to_symbolic([Atom::num(8)]);
    let x = Atom::var(symbol!("x"));
    let t = function!(CS.t, coad(1), cof(2), function!(AIND_SYMBOLS.dind, cof(3)));
    let quartic = CS.cas(4, &fundamental);
    vec![
        ("t", t.clone()),
        ("t-chain", CS.chain_t(coad(1))),
        ("f", CS.structure_f(coad(1), coad(2), coad(3))),
        ("t^2", t.clone().pow(Atom::num(2))),
        ("a*t+x", Atom::var(symbol!("a")) * &t + &x),
        ("cas(2,F)", CS.cas(2, &fundamental)),
        ("cas(2,F)^2", CS.cas(2, &fundamental).pow(Atom::num(2))),
        ("cas(2,A)", CS.cas(2, &adjoint)),
        ("idx(2,F)", CS.idx(2, &fundamental)),
        ("cas(12,F)", CS.cas(12, &fundamental)),
        ("cas(4,F)^2", quartic.clone().pow(Atom::num(2))),
        ("x*cas(4,F)", quartic * &x),
        (
            "cas(2,dind(F))",
            CS.cas(2, function!(AIND_SYMBOLS.dind, &fundamental)),
        ),
        ("gram(4,F,A)", CS.gram(4, &fundamental, &adjoint)),
        ("Nc", Atom::var(CS.nc)),
        ("Nc^2", Atom::var(CS.nc).pow(Atom::num(2))),
        (
            "cas(3,cof(Nc))",
            CS.cas(3, ColorFundamental {}.to_symbolic([Atom::var(CS.nc)])),
        ),
    ]
}

/// `(case, mode, output)` for every case and mode, in that order.
const EXPECTED: &[(&str, &str, &str)] = &[
    ("t", "default", "t(coad(8,1),cof(3,2),dind(cof(3,3)))"),
    (
        "t",
        "file",
        "spenso::t(spenso::coad(8,1),spenso::cof(3,2),spenso::dind(spenso::cof(3,3)))",
    ),
    ("t", "plain", "t^(a,j)_(k)"),
    ("t", "plain-compact", "t^(a,j)_(k)"),
    (
        "t",
        "plain-dim",
        "t^(a^(coad_(8)),j^(cof_(3)))_(k^(cof_(3)))",
    ),
    (
        "t",
        "compact-dim",
        "t^(a^(coad_(8)),j^(cof_(3)))_(k^(cof_(3)))",
    ),
    (
        "t",
        "terminal",
        "\u{1b}[0;38;5;5mt\u{1b}[0m^\u{1b}[0;38;5;25m(\u{1b}[0ma,j\u{1b}[0;38;5;25m)\u{1b}[0m_\u{1b}[0;38;5;25m(\u{1b}[0mk\u{1b}[0;38;5;25m)\u{1b}[0m",
    ),
    ("t", "terminal-never", "t^(a,j)_(k)"),
    ("t", "latex", "t^{a\\,j}{}_{k}"),
    (
        "t",
        "latex-dim",
        "t^{a^{coad_{8}}\\,j^{cof_{3}}}{}_{k^{cof_{3}}}",
    ),
    (
        "t",
        "latex-native",
        "t\\!\\left(coad\\!\\left(8,1\\right),cof\\!\\left(3,2\\right),dind\\!\\left(cof\\!\\left(3,3\\right)\\right)\\right)",
    ),
    ("t", "typst", "t^(a thin j)\"\"_(k)"),
    (
        "t",
        "mathml",
        "<mrow><mmultiscripts><mi>t</mi><none/><mrow data-symbolica-path=\"0\"><mrow data-symbolica-path=\"0/1\"><mi>a</mi></mrow></mrow><none/><mrow data-symbolica-path=\"1\"><mrow data-symbolica-path=\"1/1\"><mi>j</mi></mrow></mrow><mrow data-symbolica-path=\"2\"><mrow data-symbolica-path=\"2/0\"><mrow data-symbolica-path=\"2/0/1\"><mi>k</mi></mrow></mrow></mrow><none/></mmultiscripts></mrow>",
    ),
    (
        "t",
        "mathml-dim",
        "<mrow><mmultiscripts><mi>t</mi><none/><mrow data-symbolica-path=\"0\"><msup><mrow data-symbolica-path=\"0/1\"><mi>a</mi></mrow><msub><mi>coad</mi><mrow><mn>8</mn></mrow></msub></msup></mrow><none/><mrow data-symbolica-path=\"1\"><msup><mrow data-symbolica-path=\"1/1\"><mi>j</mi></mrow><msub><mi>cof</mi><mrow><mn>3</mn></mrow></msub></msup></mrow><mrow data-symbolica-path=\"2\"><mrow data-symbolica-path=\"2/0\"><msup><mrow data-symbolica-path=\"2/0/1\"><mi>k</mi></mrow><msub><mi>cof</mi><mrow><mn>3</mn></mrow></msub></msup></mrow></mrow><none/></mmultiscripts></mrow>",
    ),
    ("t-chain", "default", "t(coad(8,1),in,out)"),
    (
        "t-chain",
        "file",
        "spenso::t(spenso::coad(8,1),spenso::in,spenso::out)",
    ),
    ("t-chain", "plain", "t^(a)"),
    ("t-chain", "plain-compact", "t^(a)"),
    ("t-chain", "plain-dim", "t^(a^(coad_(8)))"),
    ("t-chain", "compact-dim", "t^(a^(coad_(8)))"),
    (
        "t-chain",
        "terminal",
        "\u{1b}[0;38;5;5mt\u{1b}[0m^\u{1b}[0;38;5;25m(\u{1b}[0ma\u{1b}[0;38;5;25m)\u{1b}[0m",
    ),
    ("t-chain", "terminal-never", "t^(a)"),
    ("t-chain", "latex", "t^{a}"),
    ("t-chain", "latex-dim", "t^{a^{coad_{8}}}"),
    (
        "t-chain",
        "latex-native",
        "t\\!\\left(coad\\!\\left(8,1\\right),in,out\\right)",
    ),
    ("t-chain", "typst", "t^(a)"),
    (
        "t-chain",
        "mathml",
        "<mrow><mmultiscripts><mi>t</mi><none/><mrow data-symbolica-path=\"0\"><mrow data-symbolica-path=\"0/1\"><mi>a</mi></mrow></mrow></mmultiscripts></mrow>",
    ),
    (
        "t-chain",
        "mathml-dim",
        "<mrow><mmultiscripts><mi>t</mi><none/><mrow data-symbolica-path=\"0\"><msup><mrow data-symbolica-path=\"0/1\"><mi>a</mi></mrow><msub><mi>coad</mi><mrow><mn>8</mn></mrow></msub></msup></mrow></mmultiscripts></mrow>",
    ),
    ("f", "default", "f(coad(8,1),coad(8,2),coad(8,3))"),
    (
        "f",
        "file",
        "spenso::f(spenso::coad(8,1),spenso::coad(8,2),spenso::coad(8,3))",
    ),
    ("f", "plain", "f^(a,b,c)"),
    ("f", "plain-compact", "f^(a,b,c)"),
    (
        "f",
        "plain-dim",
        "f^(a^(coad_(8)),b^(coad_(8)),c^(coad_(8)))",
    ),
    (
        "f",
        "compact-dim",
        "f^(a^(coad_(8)),b^(coad_(8)),c^(coad_(8)))",
    ),
    (
        "f",
        "terminal",
        "\u{1b}[0;38;5;5mf\u{1b}[0m^\u{1b}[0;38;5;25m(\u{1b}[0ma,b,c\u{1b}[0;38;5;25m)\u{1b}[0m",
    ),
    ("f", "terminal-never", "f^(a,b,c)"),
    ("f", "latex", "f^{a\\,b\\,c}"),
    (
        "f",
        "latex-dim",
        "f^{a^{coad_{8}}\\,b^{coad_{8}}\\,c^{coad_{8}}}",
    ),
    (
        "f",
        "latex-native",
        "f\\!\\left(coad\\!\\left(8,1\\right),coad\\!\\left(8,2\\right),coad\\!\\left(8,3\\right)\\right)",
    ),
    ("f", "typst", "f^(a thin b thin c)"),
    (
        "f",
        "mathml",
        "<mrow><mmultiscripts><mi>f</mi><none/><mrow data-symbolica-path=\"0\"><mrow data-symbolica-path=\"0/1\"><mi>a</mi></mrow></mrow><none/><mrow data-symbolica-path=\"1\"><mrow data-symbolica-path=\"1/1\"><mi>b</mi></mrow></mrow><none/><mrow data-symbolica-path=\"2\"><mrow data-symbolica-path=\"2/1\"><mi>c</mi></mrow></mrow></mmultiscripts></mrow>",
    ),
    (
        "f",
        "mathml-dim",
        "<mrow><mmultiscripts><mi>f</mi><none/><mrow data-symbolica-path=\"0\"><msup><mrow data-symbolica-path=\"0/1\"><mi>a</mi></mrow><msub><mi>coad</mi><mrow><mn>8</mn></mrow></msub></msup></mrow><none/><mrow data-symbolica-path=\"1\"><msup><mrow data-symbolica-path=\"1/1\"><mi>b</mi></mrow><msub><mi>coad</mi><mrow><mn>8</mn></mrow></msub></msup></mrow><none/><mrow data-symbolica-path=\"2\"><msup><mrow data-symbolica-path=\"2/1\"><mi>c</mi></mrow><msub><mi>coad</mi><mrow><mn>8</mn></mrow></msub></msup></mrow></mmultiscripts></mrow>",
    ),
    ("t^2", "default", "t(coad(8,1),cof(3,2),dind(cof(3,3)))^2"),
    (
        "t^2",
        "file",
        "spenso::t(spenso::coad(8,1),spenso::cof(3,2),spenso::dind(spenso::cof(3,3)))^2",
    ),
    ("t^2", "plain", "(t^(a,j)_(k))^2"),
    ("t^2", "plain-compact", "(t^(a,j)_(k))^2"),
    (
        "t^2",
        "plain-dim",
        "(t^(a^(coad_(8)),j^(cof_(3)))_(k^(cof_(3))))^2",
    ),
    (
        "t^2",
        "compact-dim",
        "(t^(a^(coad_(8)),j^(cof_(3)))_(k^(cof_(3))))^2",
    ),
    (
        "t^2",
        "terminal",
        "\u{1b}[0;38;5;25m(\u{1b}[0m\u{1b}[0;38;5;5mt\u{1b}[0m^\u{1b}[0;38;5;25m(\u{1b}[0ma,j\u{1b}[0;38;5;25m)\u{1b}[0m_\u{1b}[0;38;5;25m(\u{1b}[0mk\u{1b}[0;38;5;25m)\u{1b}[0m\u{1b}[0;38;5;25m)\u{1b}[0m²",
    ),
    ("t^2", "terminal-never", "(t^(a,j)_(k))²"),
    ("t^2", "latex", "(t^{a\\,j}{}_{k})^{2}"),
    (
        "t^2",
        "latex-dim",
        "(t^{a^{coad_{8}}\\,j^{cof_{3}}}{}_{k^{cof_{3}}})^{2}",
    ),
    (
        "t^2",
        "latex-native",
        "t\\!\\left(coad\\!\\left(8,1\\right),cof\\!\\left(3,2\\right),dind\\!\\left(cof\\!\\left(3,3\\right)\\right)\\right)^{2}",
    ),
    ("t^2", "typst", "(t^(a thin j)\"\"_(k))^2"),
    (
        "t^2",
        "mathml",
        "<msup><mrow data-symbolica-path=\"0\"><mrow><mrow><mo>(</mo><mmultiscripts><mi>t</mi><none/><mrow data-symbolica-path=\"0/0\"><mrow data-symbolica-path=\"0/0/1\"><mi>a</mi></mrow></mrow><none/><mrow data-symbolica-path=\"0/1\"><mrow data-symbolica-path=\"0/1/1\"><mi>j</mi></mrow></mrow><mrow data-symbolica-path=\"0/2\"><mrow data-symbolica-path=\"0/2/0\"><mrow data-symbolica-path=\"0/2/0/1\"><mi>k</mi></mrow></mrow></mrow><none/></mmultiscripts><mo>)</mo></mrow></mrow></mrow><mrow><mn>2</mn></mrow></msup>",
    ),
    (
        "t^2",
        "mathml-dim",
        "<msup><mrow data-symbolica-path=\"0\"><mrow><mrow><mo>(</mo><mmultiscripts><mi>t</mi><none/><mrow data-symbolica-path=\"0/0\"><msup><mrow data-symbolica-path=\"0/0/1\"><mi>a</mi></mrow><msub><mi>coad</mi><mrow><mn>8</mn></mrow></msub></msup></mrow><none/><mrow data-symbolica-path=\"0/1\"><msup><mrow data-symbolica-path=\"0/1/1\"><mi>j</mi></mrow><msub><mi>cof</mi><mrow><mn>3</mn></mrow></msub></msup></mrow><mrow data-symbolica-path=\"0/2\"><mrow data-symbolica-path=\"0/2/0\"><msup><mrow data-symbolica-path=\"0/2/0/1\"><mi>k</mi></mrow><msub><mi>cof</mi><mrow><mn>3</mn></mrow></msub></msup></mrow></mrow><none/></mmultiscripts><mo>)</mo></mrow></mrow></mrow><mrow><mn>2</mn></mrow></msup>",
    ),
    (
        "a*t+x",
        "default",
        "a*t(coad(8,1),cof(3,2),dind(cof(3,3)))+x",
    ),
    (
        "a*t+x",
        "file",
        "idenso::a*spenso::t(spenso::coad(8,1),spenso::cof(3,2),spenso::dind(spenso::cof(3,3)))+idenso::x",
    ),
    ("a*t+x", "plain", "a*t^(a,j)_(k)+x"),
    ("a*t+x", "plain-compact", "a*t^(a,j)_(k)+x"),
    (
        "a*t+x",
        "plain-dim",
        "a*t^(a^(coad_(8)),j^(cof_(3)))_(k^(cof_(3)))+x",
    ),
    (
        "a*t+x",
        "compact-dim",
        "a*t^(a^(coad_(8)),j^(cof_(3)))_(k^(cof_(3)))+x",
    ),
    (
        "a*t+x",
        "terminal",
        "a·\u{1b}[0;38;5;5mt\u{1b}[0m^\u{1b}[0;38;5;25m(\u{1b}[0ma,j\u{1b}[0;38;5;25m)\u{1b}[0m_\u{1b}[0;38;5;25m(\u{1b}[0mk\u{1b}[0;38;5;25m)\u{1b}[0m\n\u{1b}[0;38;5;3m+\u{1b}[0mx",
    ),
    ("a*t+x", "terminal-never", "a·t^(a,j)_(k)\n+x"),
    ("a*t+x", "latex", "a t^{a\\,j}{}_{k}+x"),
    (
        "a*t+x",
        "latex-dim",
        "a t^{a^{coad_{8}}\\,j^{cof_{3}}}{}_{k^{cof_{3}}}+x",
    ),
    (
        "a*t+x",
        "latex-native",
        "a t\\!\\left(coad\\!\\left(8,1\\right),cof\\!\\left(3,2\\right),dind\\!\\left(cof\\!\\left(3,3\\right)\\right)\\right)+x",
    ),
    ("a*t+x", "typst", "a t^(a thin j)\"\"_(k)+x"),
    (
        "a*t+x",
        "mathml",
        "<mrow style=\"display:inline-flex;flex-wrap:wrap;align-items:baseline;max-width:var(--symbolica-wrap-width,min(650px,80vw));row-gap:.5em\"><mrow data-symbolica-term=\"\" style=\"flex:0 0 auto\"><mrow data-symbolica-path=\"0\"><mrow><mrow><mi>a</mi><mo>&#x2062;</mo><mspace width=\"0.167em\"/><mrow data-symbolica-path=\"0/1\"><mrow><mmultiscripts><mi>t</mi><none/><mrow data-symbolica-path=\"0/1/0\"><mrow data-symbolica-path=\"0/1/0/1\"><mi>a</mi></mrow></mrow><none/><mrow data-symbolica-path=\"0/1/1\"><mrow data-symbolica-path=\"0/1/1/1\"><mi>j</mi></mrow></mrow><mrow data-symbolica-path=\"0/1/2\"><mrow data-symbolica-path=\"0/1/2/0\"><mrow data-symbolica-path=\"0/1/2/0/1\"><mi>k</mi></mrow></mrow></mrow><none/></mmultiscripts></mrow></mrow></mrow></mrow></mrow></mrow><mrow data-symbolica-term=\"\" style=\"flex:0 0 auto\"><mo form=\"infix\">+</mo><mi>x</mi></mrow></mrow>",
    ),
    (
        "a*t+x",
        "mathml-dim",
        "<mrow style=\"display:inline-flex;flex-wrap:wrap;align-items:baseline;max-width:var(--symbolica-wrap-width,min(650px,80vw));row-gap:.5em\"><mrow data-symbolica-term=\"\" style=\"flex:0 0 auto\"><mrow data-symbolica-path=\"0\"><mrow><mrow><mi>a</mi><mo>&#x2062;</mo><mspace width=\"0.167em\"/><mrow data-symbolica-path=\"0/1\"><mrow><mmultiscripts><mi>t</mi><none/><mrow data-symbolica-path=\"0/1/0\"><msup><mrow data-symbolica-path=\"0/1/0/1\"><mi>a</mi></mrow><msub><mi>coad</mi><mrow><mn>8</mn></mrow></msub></msup></mrow><none/><mrow data-symbolica-path=\"0/1/1\"><msup><mrow data-symbolica-path=\"0/1/1/1\"><mi>j</mi></mrow><msub><mi>cof</mi><mrow><mn>3</mn></mrow></msub></msup></mrow><mrow data-symbolica-path=\"0/1/2\"><mrow data-symbolica-path=\"0/1/2/0\"><msup><mrow data-symbolica-path=\"0/1/2/0/1\"><mi>k</mi></mrow><msub><mi>cof</mi><mrow><mn>3</mn></mrow></msub></msup></mrow></mrow><none/></mmultiscripts></mrow></mrow></mrow></mrow></mrow></mrow><mrow data-symbolica-term=\"\" style=\"flex:0 0 auto\"><mo form=\"infix\">+</mo><mi>x</mi></mrow></mrow>",
    ),
    ("cas(2,F)", "default", "cas(2,cof(3))"),
    ("cas(2,F)", "file", "spenso::cas(2,spenso::cof(3))"),
    ("cas(2,F)", "plain", "C_F"),
    ("cas(2,F)", "plain-compact", "CF"),
    ("cas(2,F)", "plain-dim", "C_(2)(F_(3))"),
    ("cas(2,F)", "compact-dim", "cas(2,F[3])"),
    ("cas(2,F)", "terminal", "\u{1b}[0;38;5;5mCF\u{1b}[0m"),
    ("cas(2,F)", "terminal-never", "CF"),
    ("cas(2,F)", "latex", "C_F"),
    ("cas(2,F)", "latex-dim", "C_{2}(F_{3})"),
    (
        "cas(2,F)",
        "latex-native",
        "cas\\!\\left(2,cof\\!\\left(3\\right)\\right)",
    ),
    ("cas(2,F)", "typst", "C_F"),
    (
        "cas(2,F)",
        "mathml",
        "<mrow><mrow><msub><mi>C</mi><mi>F</mi></msub></mrow></mrow>",
    ),
    (
        "cas(2,F)",
        "mathml-dim",
        "<mrow><mrow><mrow><mi mathvariant=\"normal\">cas</mi></mrow><mrow><mo>\u{2061}</mo></mrow><mrow><mo>(</mo><mrow><mrow><mn>2</mn></mrow><mrow><mo>,</mo></mrow><mrow data-symbolica-path=\"1\"><mrow><mi>F</mi><mrow><mo>[</mo><mrow><mn>3</mn></mrow><mo>]</mo></mrow></mrow></mrow></mrow><mo>)</mo></mrow></mrow></mrow>",
    ),
    ("cas(2,F)^2", "default", "cas(2,cof(3))^2"),
    ("cas(2,F)^2", "file", "spenso::cas(2,spenso::cof(3))^2"),
    ("cas(2,F)^2", "plain", "C_F^2"),
    ("cas(2,F)^2", "plain-compact", "CF^2"),
    ("cas(2,F)^2", "plain-dim", "(C_(2)(F_(3)))^2"),
    ("cas(2,F)^2", "compact-dim", "(cas(2,F[3]))^2"),
    ("cas(2,F)^2", "terminal", "\u{1b}[0;38;5;5mCF\u{1b}[0m²"),
    ("cas(2,F)^2", "terminal-never", "CF²"),
    ("cas(2,F)^2", "latex", "C_F^{2}"),
    ("cas(2,F)^2", "latex-dim", "(C_{2}(F_{3}))^{2}"),
    (
        "cas(2,F)^2",
        "latex-native",
        "cas\\!\\left(2,cof\\!\\left(3\\right)\\right)^{2}",
    ),
    ("cas(2,F)^2", "typst", "C_F^2"),
    (
        "cas(2,F)^2",
        "mathml",
        "<msup><mrow data-symbolica-path=\"0\"><mrow><mrow><msub><mi>C</mi><mi>F</mi></msub></mrow></mrow></mrow><mrow><mn>2</mn></mrow></msup>",
    ),
    (
        "cas(2,F)^2",
        "mathml-dim",
        "<msup><mrow data-symbolica-path=\"0\"><mrow><mrow><mo>(</mo><mrow><mrow><mi mathvariant=\"normal\">cas</mi></mrow><mrow><mo>\u{2061}</mo></mrow><mrow><mo>(</mo><mrow><mrow><mn>2</mn></mrow><mrow><mo>,</mo></mrow><mrow data-symbolica-path=\"0/1\"><mrow><mi>F</mi><mrow><mo>[</mo><mrow><mn>3</mn></mrow><mo>]</mo></mrow></mrow></mrow></mrow><mo>)</mo></mrow></mrow><mo>)</mo></mrow></mrow></mrow><mrow><mn>2</mn></mrow></msup>",
    ),
    ("cas(2,A)", "default", "cas(2,coad(8))"),
    ("cas(2,A)", "file", "spenso::cas(2,spenso::coad(8))"),
    ("cas(2,A)", "plain", "C_A"),
    ("cas(2,A)", "plain-compact", "CA"),
    ("cas(2,A)", "plain-dim", "C_(2)(A_(8))"),
    ("cas(2,A)", "compact-dim", "cas(2,A[8])"),
    ("cas(2,A)", "terminal", "\u{1b}[0;38;5;5mCA\u{1b}[0m"),
    ("cas(2,A)", "terminal-never", "CA"),
    ("cas(2,A)", "latex", "C_A"),
    ("cas(2,A)", "latex-dim", "C_{2}(A_{8})"),
    (
        "cas(2,A)",
        "latex-native",
        "cas\\!\\left(2,coad\\!\\left(8\\right)\\right)",
    ),
    ("cas(2,A)", "typst", "C_A"),
    (
        "cas(2,A)",
        "mathml",
        "<mrow><mrow><msub><mi>C</mi><mi>A</mi></msub></mrow></mrow>",
    ),
    (
        "cas(2,A)",
        "mathml-dim",
        "<mrow><mrow><mrow><mi mathvariant=\"normal\">cas</mi></mrow><mrow><mo>\u{2061}</mo></mrow><mrow><mo>(</mo><mrow><mrow><mn>2</mn></mrow><mrow><mo>,</mo></mrow><mrow data-symbolica-path=\"1\"><mrow><mi>A</mi><mrow><mo>[</mo><mrow><mn>8</mn></mrow><mo>]</mo></mrow></mrow></mrow></mrow><mo>)</mo></mrow></mrow></mrow>",
    ),
    ("idx(2,F)", "default", "idx(2,cof(3))"),
    ("idx(2,F)", "file", "spenso::idx(2,spenso::cof(3))"),
    ("idx(2,F)", "plain", "T_R"),
    ("idx(2,F)", "plain-compact", "TR"),
    ("idx(2,F)", "plain-dim", "I_(2)(F_(3))"),
    ("idx(2,F)", "compact-dim", "idx(2,F[3])"),
    ("idx(2,F)", "terminal", "\u{1b}[0;38;5;5mTR\u{1b}[0m"),
    ("idx(2,F)", "terminal-never", "TR"),
    ("idx(2,F)", "latex", "T_R"),
    ("idx(2,F)", "latex-dim", "I_{2}(F_{3})"),
    (
        "idx(2,F)",
        "latex-native",
        "idx\\!\\left(2,cof\\!\\left(3\\right)\\right)",
    ),
    ("idx(2,F)", "typst", "T_R"),
    (
        "idx(2,F)",
        "mathml",
        "<mrow><mrow><msub><mi>T</mi><mi>R</mi></msub></mrow></mrow>",
    ),
    (
        "idx(2,F)",
        "mathml-dim",
        "<mrow><mrow><mrow><mi mathvariant=\"normal\">idx</mi></mrow><mrow><mo>\u{2061}</mo></mrow><mrow><mo>(</mo><mrow><mrow><mn>2</mn></mrow><mrow><mo>,</mo></mrow><mrow data-symbolica-path=\"1\"><mrow><mi>F</mi><mrow><mo>[</mo><mrow><mn>3</mn></mrow><mo>]</mo></mrow></mrow></mrow></mrow><mo>)</mo></mrow></mrow></mrow>",
    ),
    ("cas(12,F)", "default", "cas(12,cof(3))"),
    ("cas(12,F)", "file", "spenso::cas(12,spenso::cof(3))"),
    ("cas(12,F)", "plain", "C_(12)(F)"),
    ("cas(12,F)", "plain-compact", "cas(12,F)"),
    ("cas(12,F)", "plain-dim", "C_(12)(F_(3))"),
    ("cas(12,F)", "compact-dim", "cas(12,F[3])"),
    (
        "cas(12,F)",
        "terminal",
        "\u{1b}[0;38;5;5mcas\u{1b}[0m\u{1b}[0;38;5;25m(\u{1b}[0m12,F\u{1b}[0;38;5;25m)\u{1b}[0m",
    ),
    ("cas(12,F)", "terminal-never", "cas(12,F)"),
    ("cas(12,F)", "latex", "C_{12}(F)"),
    ("cas(12,F)", "latex-dim", "C_{12}(F_{3})"),
    (
        "cas(12,F)",
        "latex-native",
        "cas\\!\\left(12,cof\\!\\left(3\\right)\\right)",
    ),
    ("cas(12,F)", "typst", "C_(12)(F)"),
    (
        "cas(12,F)",
        "mathml",
        "<mrow><mrow><msub><mi>C</mi><mrow><mn>12</mn></mrow></msub><mrow><mo>\u{2061}</mo></mrow><mrow><mo>(</mo><mrow><mrow data-symbolica-path=\"1\"><mi>F</mi></mrow></mrow><mo>)</mo></mrow></mrow></mrow>",
    ),
    (
        "cas(12,F)",
        "mathml-dim",
        "<mrow><mrow><mrow><mi mathvariant=\"normal\">cas</mi></mrow><mrow><mo>\u{2061}</mo></mrow><mrow><mo>(</mo><mrow><mrow><mn>12</mn></mrow><mrow><mo>,</mo></mrow><mrow data-symbolica-path=\"1\"><mrow><mi>F</mi><mrow><mo>[</mo><mrow><mn>3</mn></mrow><mo>]</mo></mrow></mrow></mrow></mrow><mo>)</mo></mrow></mrow></mrow>",
    ),
    ("cas(4,F)^2", "default", "cas(4,cof(3))^2"),
    ("cas(4,F)^2", "file", "spenso::cas(4,spenso::cof(3))^2"),
    ("cas(4,F)^2", "plain", "(C_(4)(F))^2"),
    ("cas(4,F)^2", "plain-compact", "(cas(4,F))^2"),
    ("cas(4,F)^2", "plain-dim", "(C_(4)(F_(3)))^2"),
    ("cas(4,F)^2", "compact-dim", "(cas(4,F[3]))^2"),
    (
        "cas(4,F)^2",
        "terminal",
        "\u{1b}[0;38;5;25m(\u{1b}[0m\u{1b}[0;38;5;5mcas\u{1b}[0m\u{1b}[0;38;5;25m(\u{1b}[0m4,F\u{1b}[0;38;5;25m)\u{1b}[0m\u{1b}[0;38;5;25m)\u{1b}[0m²",
    ),
    ("cas(4,F)^2", "terminal-never", "(cas(4,F))²"),
    ("cas(4,F)^2", "latex", "(C_{4}(F))^{2}"),
    ("cas(4,F)^2", "latex-dim", "(C_{4}(F_{3}))^{2}"),
    (
        "cas(4,F)^2",
        "latex-native",
        "cas\\!\\left(4,cof\\!\\left(3\\right)\\right)^{2}",
    ),
    ("cas(4,F)^2", "typst", "(C_(4)(F))^2"),
    (
        "cas(4,F)^2",
        "mathml",
        "<msup><mrow data-symbolica-path=\"0\"><mrow><mrow><mo>(</mo><mrow><msub><mi>C</mi><mrow><mn>4</mn></mrow></msub><mrow><mo>\u{2061}</mo></mrow><mrow><mo>(</mo><mrow><mrow data-symbolica-path=\"0/1\"><mi>F</mi></mrow></mrow><mo>)</mo></mrow></mrow><mo>)</mo></mrow></mrow></mrow><mrow><mn>2</mn></mrow></msup>",
    ),
    (
        "cas(4,F)^2",
        "mathml-dim",
        "<msup><mrow data-symbolica-path=\"0\"><mrow><mrow><mo>(</mo><mrow><mrow><mi mathvariant=\"normal\">cas</mi></mrow><mrow><mo>\u{2061}</mo></mrow><mrow><mo>(</mo><mrow><mrow><mn>4</mn></mrow><mrow><mo>,</mo></mrow><mrow data-symbolica-path=\"0/1\"><mrow><mi>F</mi><mrow><mo>[</mo><mrow><mn>3</mn></mrow><mo>]</mo></mrow></mrow></mrow></mrow><mo>)</mo></mrow></mrow><mo>)</mo></mrow></mrow></mrow><mrow><mn>2</mn></mrow></msup>",
    ),
    ("x*cas(4,F)", "default", "x*cas(4,cof(3))"),
    (
        "x*cas(4,F)",
        "file",
        "idenso::x*spenso::cas(4,spenso::cof(3))",
    ),
    ("x*cas(4,F)", "plain", "x*C_(4)(F)"),
    ("x*cas(4,F)", "plain-compact", "x*cas(4,F)"),
    ("x*cas(4,F)", "plain-dim", "x*C_(4)(F_(3))"),
    ("x*cas(4,F)", "compact-dim", "x*cas(4,F[3])"),
    (
        "x*cas(4,F)",
        "terminal",
        "x·\u{1b}[0;38;5;5mcas\u{1b}[0m\u{1b}[0;38;5;25m(\u{1b}[0m4,F\u{1b}[0;38;5;25m)\u{1b}[0m",
    ),
    ("x*cas(4,F)", "terminal-never", "x·cas(4,F)"),
    ("x*cas(4,F)", "latex", "x C_{4}(F)"),
    ("x*cas(4,F)", "latex-dim", "x C_{4}(F_{3})"),
    (
        "x*cas(4,F)",
        "latex-native",
        "x cas\\!\\left(4,cof\\!\\left(3\\right)\\right)",
    ),
    ("x*cas(4,F)", "typst", "x C_(4)(F)"),
    (
        "x*cas(4,F)",
        "mathml",
        "<mrow><mtable data-symbolica-product=\"\" data-symbolica-row-gap=\"0.5em\" columnalign=\"left\" rowspacing=\"0\"><mtr><mtd style=\"padding:0\"><mrow><mrow data-symbolica-factor=\"\"><mi>x</mi></mrow><mrow data-symbolica-factor=\"\"><mo>&#x2062;</mo><mspace width=\"0.167em\"/><mrow data-symbolica-path=\"1\"><mrow><mrow><msub><mi>C</mi><mrow><mn>4</mn></mrow></msub><mrow><mo>\u{2061}</mo></mrow><mrow><mo>(</mo><mrow><mrow data-symbolica-path=\"1/1\"><mi>F</mi></mrow></mrow><mo>)</mo></mrow></mrow></mrow></mrow></mrow></mrow></mtd></mtr></mtable></mrow>",
    ),
    (
        "x*cas(4,F)",
        "mathml-dim",
        "<mrow><mtable data-symbolica-product=\"\" data-symbolica-row-gap=\"0.5em\" columnalign=\"left\" rowspacing=\"0\"><mtr><mtd style=\"padding:0\"><mrow><mrow data-symbolica-factor=\"\"><mi>x</mi></mrow><mrow data-symbolica-factor=\"\"><mo>&#x2062;</mo><mspace width=\"0.167em\"/><mrow data-symbolica-path=\"1\"><mrow><mrow><mrow><mi mathvariant=\"normal\">cas</mi></mrow><mrow><mo>\u{2061}</mo></mrow><mrow><mo>(</mo><mrow><mrow><mn>4</mn></mrow><mrow><mo>,</mo></mrow><mrow data-symbolica-path=\"1/1\"><mrow><mi>F</mi><mrow><mo>[</mo><mrow><mn>3</mn></mrow><mo>]</mo></mrow></mrow></mrow></mrow><mo>)</mo></mrow></mrow></mrow></mrow></mrow></mrow></mtd></mtr></mtable></mrow>",
    ),
    ("cas(2,dind(F))", "default", "cas(2,dind(cof(3)))"),
    (
        "cas(2,dind(F))",
        "file",
        "spenso::cas(2,spenso::dind(spenso::cof(3)))",
    ),
    ("cas(2,dind(F))", "plain", "C_(2)(bar(F))"),
    ("cas(2,dind(F))", "plain-compact", "cas(2,bar(F))"),
    ("cas(2,dind(F))", "plain-dim", "C_(2)(bar(F)_(3))"),
    ("cas(2,dind(F))", "compact-dim", "cas(2,bar(F)[3])"),
    (
        "cas(2,dind(F))",
        "terminal",
        "\u{1b}[0;38;5;5mcas\u{1b}[0m\u{1b}[0;38;5;25m(\u{1b}[0m2,bar(F)\u{1b}[0;38;5;25m)\u{1b}[0m",
    ),
    ("cas(2,dind(F))", "terminal-never", "cas(2,bar(F))"),
    ("cas(2,dind(F))", "latex", "C_{2}(\\bar{F})"),
    ("cas(2,dind(F))", "latex-dim", "C_{2}(\\bar{F}_{3})"),
    (
        "cas(2,dind(F))",
        "latex-native",
        "cas\\!\\left(2,dind\\!\\left(cof\\!\\left(3\\right)\\right)\\right)",
    ),
    ("cas(2,dind(F))", "typst", "C_(2)(macron(F))"),
    (
        "cas(2,dind(F))",
        "mathml",
        "<mrow><mrow><msub><mi>C</mi><mrow><mn>2</mn></mrow></msub><mrow><mo>\u{2061}</mo></mrow><mrow><mo>(</mo><mrow><mrow data-symbolica-path=\"1\"><mrow data-symbolica-path=\"1/0\"><mover accent=\"true\"><mrow><mi>F</mi></mrow><mo stretchy=\"false\">‾</mo></mover></mrow></mrow></mrow><mo>)</mo></mrow></mrow></mrow>",
    ),
    (
        "cas(2,dind(F))",
        "mathml-dim",
        "<mrow><mrow><mrow><mi mathvariant=\"normal\">cas</mi></mrow><mrow><mo>\u{2061}</mo></mrow><mrow><mo>(</mo><mrow><mrow><mn>2</mn></mrow><mrow><mo>,</mo></mrow><mrow data-symbolica-path=\"1\"><mrow data-symbolica-path=\"1/0\"><mrow><mover accent=\"true\"><mrow><mi>F</mi></mrow><mo stretchy=\"false\">‾</mo></mover><mrow><mo>[</mo><mrow><mn>3</mn></mrow><mo>]</mo></mrow></mrow></mrow></mrow></mrow><mo>)</mo></mrow></mrow></mrow>",
    ),
    ("gram(4,F,A)", "default", "gram(4,cof(3),coad(8))"),
    (
        "gram(4,F,A)",
        "file",
        "spenso::gram(4,spenso::cof(3),spenso::coad(8))",
    ),
    ("gram(4,F,A)", "plain", "G_(4)(F,A)"),
    ("gram(4,F,A)", "plain-compact", "gram(4,F,A)"),
    ("gram(4,F,A)", "plain-dim", "G_(4)(F_(3),A_(8))"),
    ("gram(4,F,A)", "compact-dim", "gram(4,F[3],A[8])"),
    (
        "gram(4,F,A)",
        "terminal",
        "\u{1b}[0;38;5;5mgram\u{1b}[0m\u{1b}[0;38;5;25m(\u{1b}[0m4,F,A\u{1b}[0;38;5;25m)\u{1b}[0m",
    ),
    ("gram(4,F,A)", "terminal-never", "gram(4,F,A)"),
    ("gram(4,F,A)", "latex", "G_{4}(F,A)"),
    ("gram(4,F,A)", "latex-dim", "G_{4}(F_{3},A_{8})"),
    (
        "gram(4,F,A)",
        "latex-native",
        "gram\\!\\left(4,cof\\!\\left(3\\right),coad\\!\\left(8\\right)\\right)",
    ),
    ("gram(4,F,A)", "typst", "G_(4)(F,A)"),
    (
        "gram(4,F,A)",
        "mathml",
        "<mrow><mrow><msub><mi>G</mi><mrow><mn>4</mn></mrow></msub><mrow><mo>\u{2061}</mo></mrow><mrow><mo>(</mo><mrow><mrow data-symbolica-path=\"1\"><mi>F</mi></mrow><mrow><mo>,</mo></mrow><mrow data-symbolica-path=\"2\"><mi>A</mi></mrow></mrow><mo>)</mo></mrow></mrow></mrow>",
    ),
    (
        "gram(4,F,A)",
        "mathml-dim",
        "<mrow><mrow><mrow><mi mathvariant=\"normal\">gram</mi></mrow><mrow><mo>\u{2061}</mo></mrow><mrow><mo>(</mo><mrow><mrow><mn>4</mn></mrow><mrow><mo>,</mo></mrow><mrow data-symbolica-path=\"1\"><mrow><mi>F</mi><mrow><mo>[</mo><mrow><mn>3</mn></mrow><mo>]</mo></mrow></mrow></mrow><mrow><mo>,</mo></mrow><mrow data-symbolica-path=\"2\"><mrow><mi>A</mi><mrow><mo>[</mo><mrow><mn>8</mn></mrow><mo>]</mo></mrow></mrow></mrow></mrow><mo>)</mo></mrow></mrow></mrow>",
    ),
    ("Nc", "default", "Nc"),
    ("Nc", "file", "spenso::Nc"),
    ("Nc", "plain", "N_c"),
    ("Nc", "plain-compact", "Nc"),
    ("Nc", "plain-dim", "N_c"),
    ("Nc", "compact-dim", "Nc"),
    ("Nc", "terminal", "\u{1b}[0;38;5;5mNc\u{1b}[0m"),
    ("Nc", "terminal-never", "Nc"),
    ("Nc", "latex", "N_c"),
    ("Nc", "latex-dim", "N_c"),
    ("Nc", "latex-native", "Nc"),
    ("Nc", "typst", "N_c"),
    (
        "Nc",
        "mathml",
        "<mrow><mrow><msub><mi>N</mi><mi>c</mi></msub></mrow></mrow>",
    ),
    (
        "Nc",
        "mathml-dim",
        "<mrow><mrow><mi mathvariant=\"normal\">Nc</mi></mrow></mrow>",
    ),
    ("Nc^2", "default", "Nc^2"),
    ("Nc^2", "file", "spenso::Nc^2"),
    ("Nc^2", "plain", "N_c^2"),
    ("Nc^2", "plain-compact", "Nc^2"),
    ("Nc^2", "plain-dim", "N_c^2"),
    ("Nc^2", "compact-dim", "Nc^2"),
    ("Nc^2", "terminal", "\u{1b}[0;38;5;5mNc\u{1b}[0m²"),
    ("Nc^2", "terminal-never", "Nc²"),
    ("Nc^2", "latex", "N_c^{2}"),
    ("Nc^2", "latex-dim", "N_c^{2}"),
    ("Nc^2", "latex-native", "Nc^{2}"),
    ("Nc^2", "typst", "N_c^2"),
    (
        "Nc^2",
        "mathml",
        "<msup><mrow data-symbolica-path=\"0\"><mrow><mrow><msub><mi>N</mi><mi>c</mi></msub></mrow></mrow></mrow><mrow><mn>2</mn></mrow></msup>",
    ),
    (
        "Nc^2",
        "mathml-dim",
        "<msup><mrow data-symbolica-path=\"0\"><mrow><mrow><mi mathvariant=\"normal\">Nc</mi></mrow></mrow></mrow><mrow><mn>2</mn></mrow></msup>",
    ),
    ("cas(3,cof(Nc))", "default", "cas(3,cof(Nc))"),
    (
        "cas(3,cof(Nc))",
        "file",
        "spenso::cas(3,spenso::cof(spenso::Nc))",
    ),
    ("cas(3,cof(Nc))", "plain", "C_(3)(F)"),
    ("cas(3,cof(Nc))", "plain-compact", "cas(3,F)"),
    ("cas(3,cof(Nc))", "plain-dim", "C_(3)(F_(N_c))"),
    ("cas(3,cof(Nc))", "compact-dim", "cas(3,F[Nc])"),
    (
        "cas(3,cof(Nc))",
        "terminal",
        "\u{1b}[0;38;5;5mcas\u{1b}[0m\u{1b}[0;38;5;25m(\u{1b}[0m3,F\u{1b}[0;38;5;25m)\u{1b}[0m",
    ),
    ("cas(3,cof(Nc))", "terminal-never", "cas(3,F)"),
    ("cas(3,cof(Nc))", "latex", "C_{3}(F)"),
    ("cas(3,cof(Nc))", "latex-dim", "C_{3}(F_{N_c})"),
    (
        "cas(3,cof(Nc))",
        "latex-native",
        "cas\\!\\left(3,cof\\!\\left(Nc\\right)\\right)",
    ),
    ("cas(3,cof(Nc))", "typst", "C_(3)(F)"),
    (
        "cas(3,cof(Nc))",
        "mathml",
        "<mrow><mrow><msub><mi>C</mi><mrow><mn>3</mn></mrow></msub><mrow><mo>\u{2061}</mo></mrow><mrow><mo>(</mo><mrow><mrow data-symbolica-path=\"1\"><mi>F</mi></mrow></mrow><mo>)</mo></mrow></mrow></mrow>",
    ),
    (
        "cas(3,cof(Nc))",
        "mathml-dim",
        "<mrow><mrow><mrow><mi mathvariant=\"normal\">cas</mi></mrow><mrow><mo>\u{2061}</mo></mrow><mrow><mo>(</mo><mrow><mrow><mn>3</mn></mrow><mrow><mo>,</mo></mrow><mrow data-symbolica-path=\"1\"><mrow><mi>F</mi><mrow><mo>[</mo><mrow data-symbolica-path=\"1/0\"><mrow><mrow><mi mathvariant=\"normal\">Nc</mi></mrow></mrow></mrow><mo>]</mo></mrow></mrow></mrow></mrow><mo>)</mo></mrow></mrow></mrow>",
    ),
];

#[test]
fn color_tensors_and_invariants_print_exactly_in_every_mode() {
    test_initialize();
    let mut expected = EXPECTED.iter();
    for (case, atom) in color_cases() {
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
fn color_tensors_and_invariants_stay_parseable_without_spenso_settings() {
    test_initialize();
    for (case, atom) in color_cases() {
        let written = atom.render().file().to_string();
        assert_eq!(try_parse!(&written).unwrap(), atom, "{case}: {written}");
    }
}
