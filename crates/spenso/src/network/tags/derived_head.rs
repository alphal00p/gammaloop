//! MathML for a tensor head that a notation names only in LaTeX or Typst.
//!
//! A registration such as `{"typst": "macron(J)", "latex": r"\bar{J}"}` describes the
//! flat outputs alone. MathML then shows the same head when its source is simple and
//! unambiguous: a letter or Greek letter, possibly bold, accented, or with one
//! subscript. Any other source, including the escaped literal of a portable payload,
//! is left to the stripped symbol name.
use symbolica_notation::{MathMlSubset, TextOverrides};

/// Deepest nesting of accents and subscripts that is translated.
const MAX_DEPTH: usize = 4;

/// Greek letters as LaTeX commands, Typst names and characters.
const GREEK: &[(&str, &str, char)] = &[
    ("alpha", "alpha", 'α'),
    ("beta", "beta", 'β'),
    ("gamma", "gamma", 'γ'),
    ("delta", "delta", 'δ'),
    ("epsilon", "epsilon.alt", 'ϵ'),
    ("varepsilon", "epsilon", 'ε'),
    ("zeta", "zeta", 'ζ'),
    ("eta", "eta", 'η'),
    ("theta", "theta", 'θ'),
    ("vartheta", "theta.alt", 'ϑ'),
    ("iota", "iota", 'ι'),
    ("kappa", "kappa", 'κ'),
    ("lambda", "lambda", 'λ'),
    ("mu", "mu", 'μ'),
    ("nu", "nu", 'ν'),
    ("xi", "xi", 'ξ'),
    ("pi", "pi", 'π'),
    ("rho", "rho", 'ρ'),
    ("sigma", "sigma", 'σ'),
    ("tau", "tau", 'τ'),
    ("upsilon", "upsilon", 'υ'),
    ("phi", "phi.alt", 'ϕ'),
    ("varphi", "phi", 'φ'),
    ("chi", "chi", 'χ'),
    ("psi", "psi", 'ψ'),
    ("omega", "omega", 'ω'),
    ("Gamma", "Gamma", 'Γ'),
    ("Delta", "Delta", 'Δ'),
    ("Theta", "Theta", 'Θ'),
    ("Lambda", "Lambda", 'Λ'),
    ("Xi", "Xi", 'Ξ'),
    ("Pi", "Pi", 'Π'),
    ("Sigma", "Sigma", 'Σ'),
    ("Upsilon", "Upsilon", 'Υ'),
    ("Phi", "Phi", 'Φ'),
    ("Psi", "Psi", 'Ψ'),
    ("Omega", "Omega", 'Ω'),
];

/// The MathML head of LaTeX source, or else of Typst source. `None` is a notation
/// without either, or with source that is not a simple head.
pub(super) fn mathml(text: &TextOverrides) -> Option<String> {
    let latex = text.latex.as_ref().map(|text| text.to_latex_source());
    let typst = text.typst.as_ref().map(|text| text.to_typst_source());
    latex
        .and_then(|source| translate(&source, Syntax::Latex))
        .or_else(|| typst.and_then(|source| translate(&source, Syntax::Typst)))
}

/// Validated MathML of one complete head.
fn translate(source: &str, syntax: Syntax) -> Option<String> {
    let mut parser = Parser {
        rest: source.trim(),
        syntax,
    };
    let head = parser.head(0)?;
    if !parser.rest.trim_start().is_empty() {
        return None;
    }
    MathMlSubset::parse(&head.mathml())
        .ok()
        .map(|head| head.to_mathml())
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Syntax {
    Latex,
    Typst,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Accent {
    /// A fixed-width macron: `\bar` or `macron`.
    Bar,
    /// A line over the whole base: `\overline` or `overline`.
    Overline,
    Arrow,
    Hat,
    Tilde,
    Dot,
    DoubleDot,
}

impl Accent {
    fn of(name: &str, syntax: Syntax) -> Option<Self> {
        Some(match (syntax, name) {
            (Syntax::Latex, "bar") | (Syntax::Typst, "macron") => Self::Bar,
            (_, "overline") => Self::Overline,
            (Syntax::Latex, "vec" | "overrightarrow") | (Syntax::Typst, "arrow") => Self::Arrow,
            (_, "hat") => Self::Hat,
            (_, "tilde") => Self::Tilde,
            (_, "dot") => Self::Dot,
            (Syntax::Latex, "ddot") | (Syntax::Typst, "dot.double") => Self::DoubleDot,
            _ => return None,
        })
    }

    /// The mark and whether it stretches over its base.
    fn mark(self) -> (char, bool) {
        match self {
            Self::Bar => ('‾', false),
            Self::Overline => ('‾', true),
            Self::Arrow => ('→', true),
            Self::Hat => ('^', false),
            Self::Tilde => ('~', false),
            Self::Dot => ('˙', false),
            Self::DoubleDot => ('¨', false),
        }
    }
}

#[derive(Debug, PartialEq, Eq)]
enum Node {
    Identifier { name: char, bold: bool },
    Number(String),
    Accent { base: Box<Node>, accent: Accent },
    Subscript { base: Box<Node>, script: Box<Node> },
}

impl Node {
    fn mathml(&self) -> String {
        match self {
            Self::Identifier { name, bold: false } => format!("<mi>{name}</mi>"),
            Self::Identifier { name, bold: true } => {
                format!("<mi mathvariant=\"bold\">{name}</mi>")
            }
            Self::Number(digits) => format!("<mn>{digits}</mn>"),
            Self::Accent { base, accent } => {
                let (mark, stretchy) = accent.mark();
                format!(
                    "<mover accent=\"true\">{}<mo stretchy=\"{stretchy}\">{mark}</mo></mover>",
                    base.mathml()
                )
            }
            Self::Subscript { base, script } => {
                format!("<msub>{}{}</msub>", base.mathml(), script.mathml())
            }
        }
    }
}

struct Parser<'a> {
    rest: &'a str,
    syntax: Syntax,
}

impl<'a> Parser<'a> {
    /// A term with at most one subscript.
    fn head(&mut self, depth: usize) -> Option<Node> {
        if depth > MAX_DEPTH {
            return None;
        }
        let base = self.term(depth)?;
        if !self.eat('_') {
            return Some(base);
        }
        let script = self.script(depth + 1)?;
        Some(Node::Subscript {
            base: Box::new(base),
            script: Box::new(script),
        })
    }

    /// A subscript: a number, or a head that is grouped unless it is a single token.
    fn script(&mut self, depth: usize) -> Option<Node> {
        let (open, close) = self.group_delimiters();
        if self.eat(open) {
            let script = self.number().or_else(|| self.head(depth))?;
            return self.eat(close).then_some(script);
        }
        match self.syntax {
            // LaTeX attaches a single digit without braces, so `X_12` is `X_1 2`.
            Syntax::Latex => self.digit().or_else(|| self.term(depth)),
            Syntax::Typst => self.number().or_else(|| self.term(depth)),
        }
    }

    /// An identifier, a Greek letter, or one accented or bold head.
    fn term(&mut self, depth: usize) -> Option<Node> {
        if depth > MAX_DEPTH {
            return None;
        }
        let name = match self.syntax {
            Syntax::Latex => {
                if self.eat('\\') {
                    self.word(|c| c.is_ascii_alphabetic())?
                } else {
                    return self.letter();
                }
            }
            Syntax::Typst => self.word(|c| c.is_ascii_alphabetic() || c == '.')?,
        };
        if self.syntax == Syntax::Typst && name.len() == 1 {
            // A lone `.` is punctuation, not an identifier.
            let name = name.chars().next().filter(char::is_ascii_alphabetic)?;
            return Some(Node::Identifier { name, bold: false });
        }
        if let Some(name) = greek(name, self.syntax) {
            return Some(Node::Identifier { name, bold: false });
        }
        let bold = matches!(
            (self.syntax, name),
            (Syntax::Latex, "mathbf" | "boldsymbol" | "bm") | (Syntax::Typst, "bold")
        );
        let accent = Accent::of(name, self.syntax);
        if !bold && accent.is_none() {
            return None;
        }
        let (open, close) = self.group_delimiters();
        if !self.eat(open) {
            return None;
        }
        let body = self.head(depth + 1)?;
        if !self.eat(close) {
            return None;
        }
        match (accent, body) {
            (Some(accent), body) => Some(Node::Accent {
                base: Box::new(body),
                accent,
            }),
            (None, Node::Identifier { name, .. }) => Some(Node::Identifier { name, bold: true }),
            // Bold of anything but a letter has no single MathML variant.
            (None, _) => None,
        }
    }

    fn group_delimiters(&self) -> (char, char) {
        match self.syntax {
            Syntax::Latex => ('{', '}'),
            Syntax::Typst => ('(', ')'),
        }
    }

    fn letter(&mut self) -> Option<Node> {
        let name = self.rest.chars().next().filter(char::is_ascii_alphabetic)?;
        self.rest = &self.rest[1..];
        Some(Node::Identifier { name, bold: false })
    }

    fn digit(&mut self) -> Option<Node> {
        let digit = self.rest.chars().next().filter(char::is_ascii_digit)?;
        self.rest = &self.rest[1..];
        Some(Node::Number(digit.to_string()))
    }

    fn number(&mut self) -> Option<Node> {
        let digits = self.word(|c| c.is_ascii_digit())?;
        Some(Node::Number(digits.to_owned()))
    }

    /// A nonempty run of ASCII characters.
    fn word(&mut self, accept: impl Fn(char) -> bool) -> Option<&'a str> {
        let end = self.rest.find(|c| !accept(c)).unwrap_or(self.rest.len());
        if end == 0 {
            return None;
        }
        let (word, rest) = self.rest.split_at(end);
        self.rest = rest;
        Some(word)
    }

    fn eat(&mut self, expected: char) -> bool {
        match self.rest.strip_prefix(expected) {
            Some(rest) => {
                self.rest = rest;
                true
            }
            None => false,
        }
    }
}

fn greek(name: &str, syntax: Syntax) -> Option<char> {
    GREEK
        .iter()
        .find(|(latex, typst, _)| match syntax {
            Syntax::Latex => *latex == name,
            Syntax::Typst => *typst == name,
        })
        .map(|(_, _, letter)| *letter)
}

#[cfg(test)]
mod tests {
    use super::*;
    use symbolica_notation::DisplayText;

    fn overrides(latex: Option<&str>, typst: Option<&str>) -> TextOverrides {
        let text = |source: &str| DisplayText::new(source).unwrap();
        TextOverrides {
            plain: None,
            latex: latex.map(text),
            typst: typst.map(text),
        }
    }

    #[test]
    fn simple_heads_translate_from_either_syntax() {
        let bar = "<mover accent=\"true\"><mi>J</mi><mo stretchy=\"false\">‾</mo></mover>";
        let arrow = "<mover accent=\"true\"><mi>v</mi><mo stretchy=\"true\">→</mo></mover>";
        let bold = "<mi mathvariant=\"bold\">v</mi>";
        for (latex, typst, expected) in [
            (r"\bar{J}", "macron(J)", bar),
            (
                r"\overline{J}",
                "overline(J)",
                "<mover accent=\"true\"><mi>J</mi><mo stretchy=\"true\">‾</mo></mover>",
            ),
            (r"\vec{v}", "arrow(v)", arrow),
            (r"\mathbf{v}", "bold(v)", bold),
            (
                r"\hat{k}",
                "hat(k)",
                "<mover accent=\"true\"><mi>k</mi><mo stretchy=\"false\">^</mo></mover>",
            ),
            (
                r"\tilde{q}",
                "tilde(q)",
                "<mover accent=\"true\"><mi>q</mi><mo stretchy=\"false\">~</mo></mover>",
            ),
            (r"\gamma", "gamma", "<mi>γ</mi>"),
            (r"\mu", "mu", "<mi>μ</mi>"),
            (r"\epsilon", "epsilon.alt", "<mi>ϵ</mi>"),
            (r"\varphi", "phi", "<mi>φ</mi>"),
            (r"\Gamma", "Gamma", "<mi>Γ</mi>"),
            ("X_1", "X_1", "<msub><mi>X</mi><mn>1</mn></msub>"),
            ("X_{12}", "X_12", "<msub><mi>X</mi><mn>12</mn></msub>"),
            (r"p_{\mu}", "p_mu", "<msub><mi>p</mi><mi>μ</mi></msub>"),
            (
                r"\bar{\psi}_{2}",
                "macron(psi)_(2)",
                "<msub><mover accent=\"true\"><mi>ψ</mi><mo stretchy=\"false\">‾</mo></mover><mn>2</mn></msub>",
            ),
            (
                r"\vec{\mathbf{e}}",
                "arrow(bold(e))",
                "<mover accent=\"true\"><mi mathvariant=\"bold\">e</mi><mo stretchy=\"true\">→</mo></mover>",
            ),
        ] {
            let normalized = MathMlSubset::parse(expected).unwrap().to_mathml();
            for text in [overrides(Some(latex), None), overrides(None, Some(typst))] {
                assert_eq!(
                    mathml(&text).as_deref(),
                    Some(normalized.as_str()),
                    "{text:?}"
                );
            }
        }
    }

    #[test]
    fn complex_or_unknown_sources_keep_the_symbol_name() {
        for latex in [
            r"\frac{1}{2}",
            r"\operatorname{tr}",
            "ab",
            "X_12",
            r"\bar{J",
            r"\mathbf{\bar{v}}",
            r"\text{Jbar}",
            "J'",
            "",
        ] {
            assert_eq!(mathml(&overrides(Some(latex), None)), None, "{latex}");
        }
        for typst in [
            "Jbar",
            "\"Jbar\"",
            "upright(\"J\")",
            "frac(1, 2)",
            "macron(J",
            "arrow(v) + 1",
            "bold(macron(v))",
            ".",
            "hat(.)",
            "bold(.)",
            "X_.",
        ] {
            assert_eq!(mathml(&overrides(None, Some(typst))), None, "{typst}");
        }
        // A portable literal is text, never source.
        let literal = TextOverrides {
            typst: Some(DisplayText::literal("arrow(v)").unwrap()),
            ..TextOverrides::default()
        };
        assert_eq!(mathml(&literal), None);
    }

    #[test]
    fn latex_takes_precedence_and_typst_fills_in() {
        let text = overrides(Some(r"\operatorname{J}"), Some("hat(J)"));
        assert!(mathml(&text).unwrap().contains("^"));
        let text = overrides(Some(r"\hat{J}"), Some("tilde(J)"));
        assert!(mathml(&text).unwrap().contains("^"));
    }

    #[test]
    fn overline_stretches_and_bar_keeps_its_width() {
        let stretchy = |text: TextOverrides| {
            let mathml = mathml(&text).unwrap();
            assert!(mathml.contains('‾'), "{mathml}");
            mathml.contains("stretchy=\"true\"")
        };
        assert!(stretchy(overrides(Some(r"\overline{J_a}"), None)));
        assert!(stretchy(overrides(None, Some("overline(J_a)"))));
        assert!(!stretchy(overrides(Some(r"\bar{J}"), None)));
        assert!(!stretchy(overrides(None, Some("macron(J)"))));
    }

    #[test]
    fn nesting_is_bounded() {
        let deep = format!("{}v{}", r"\bar{".repeat(16), "}".repeat(16));
        assert_eq!(mathml(&overrides(Some(&deep), None)), None);
    }
}
