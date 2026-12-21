//! Presentation labels derived from the short LaTeX names of UFO models.
use std::iter::Peekable;
use std::str::Chars;

use symbolica_notation::{MathMl, MathMlSubset};

/// Nested groups, accents and scripts accepted in one label.
const MAX_DEPTH: usize = 8;
/// Longest label source worth interpreting, in bytes.
const MAX_SOURCE: usize = 256;

/// The MathML and Typst forms of one UFO `texname`, such as `\alpha _{\text{EW}}`.
///
/// UFO models only declare LaTeX names. This covers the notation that such names use:
/// Greek letters, upright and bold text, accents, primes and scripts. Many models repeat
/// plain particle names instead, so `phi` also names its letter, a final sign as in
/// `mu-` is a charge, and a final `~` as in `d~` marks an antiparticle. Every other
/// construct is rejected as a whole, so a caller can keep its plain spelling instead
/// of showing a partially translated label.
pub(super) struct TexLabel {
    pub(super) mathml: MathMlSubset,
    pub(super) typst: String,
}

impl TexLabel {
    /// Translate a LaTeX name, or return `None` if it is empty or not fully understood.
    pub(super) fn parse(source: &str) -> Option<Self> {
        if source.len() > MAX_SOURCE {
            return None;
        }
        let mut parser = Parser {
            chars: source.chars().peekable(),
            depth: 0,
        };
        let items = parser.row(None)?;
        if items.is_empty() {
            return None;
        }
        let label = Node::Row(items);
        let mut mathml = String::new();
        label.write_mathml(&mut mathml);
        Some(Self {
            // The subset validates the generated markup and bounds its size.
            mathml: MathMlSubset::parse(&mathml).ok()?,
            typst: label.typst(),
        })
    }

    /// Translate the LaTeX name of the parameter `name`.
    ///
    /// UFO models declare LaTeX names only. One that repeats the parameter's name adds
    /// no notation, so the symbol keeps its ordinary spelling.
    pub(super) fn for_parameter(name: &str, texname: Option<&str>) -> Option<Self> {
        texname
            .filter(|texname| *texname != name)
            .and_then(Self::parse)
    }
}

enum Node {
    /// Juxtaposed parts, including an explicit `{…}` group.
    Row(Vec<Self>),
    /// Letters in the default style of a variable.
    Letters(String),
    Number(String),
    Upright(String),
    Bold(String),
    Operator(char),
    Accent(&'static Accent, Box<Self>),
    Scripts {
        base: Box<Self>,
        lower: Option<Box<Self>>,
        upper: Option<Box<Self>>,
    },
}

/// A decoration with its MathML operator and its Typst function.
struct Accent {
    command: &'static str,
    mark: char,
    stretchy: bool,
    typst: &'static str,
}

const ACCENTS: [Accent; 9] = [
    // U+203E sits at the same height as a combining macron in math fonts.
    Accent::new("bar", '\u{203e}', false, "macron"),
    Accent::new("overline", '\u{203e}', true, "overline"),
    Accent::new("tilde", '˜', false, "tilde"),
    Accent::new("widetilde", '˜', true, "tilde"),
    Accent::new("hat", 'ˆ', false, "hat"),
    Accent::new("widehat", 'ˆ', true, "hat"),
    Accent::new("vec", '→', false, "arrow"),
    Accent::new("dot", '˙', false, "dot"),
    Accent::new("ddot", '¨', false, "dot.double"),
];

impl Accent {
    const fn new(command: &'static str, mark: char, stretchy: bool, typst: &'static str) -> Self {
        Self {
            command,
            mark,
            stretchy,
            typst,
        }
    }
}

impl Node {
    fn write_mathml(&self, output: &mut String) {
        match self {
            Self::Row(items) if items.len() == 1 => items[0].write_mathml(output),
            Self::Row(items) => {
                output.push_str("<mrow>");
                for item in items {
                    item.write_mathml(output);
                }
                output.push_str("</mrow>");
            }
            Self::Letters(text) => output.push_str(&format!("<mi>{}</mi>", MathMl::escape(text))),
            Self::Number(text) => output.push_str(&format!("<mn>{text}</mn>")),
            // A single letter is italic unless its variant says otherwise, while a
            // longer identifier is already upright.
            Self::Upright(text) if text.chars().nth(1).is_none() => output.push_str(&format!(
                "<mi mathvariant=\"normal\">{}</mi>",
                MathMl::escape(text)
            )),
            Self::Upright(text) if text.chars().all(char::is_alphanumeric) => {
                output.push_str(&format!("<mi>{}</mi>", MathMl::escape(text)));
            }
            Self::Upright(text) => {
                output.push_str(&format!("<mtext>{}</mtext>", MathMl::escape(text)));
            }
            // MathML Core only honours the normal variant, so bold letters are
            // spelled with the mathematical alphabet.
            Self::Bold(text) => output.push_str(&format!(
                "<mi mathvariant=\"normal\">{}</mi>",
                text.chars().map(Self::bold).collect::<String>()
            )),
            Self::Operator(operator) => {
                let shown = match operator {
                    '-' => '−',
                    '*' => '∗',
                    other => *other,
                };
                output.push_str(&format!("<mo>{shown}</mo>"));
            }
            Self::Accent(accent, body) => {
                output.push_str("<mover accent=\"true\">");
                body.write_mathml(output);
                output.push_str(&format!(
                    "<mo stretchy=\"{}\">{}</mo></mover>",
                    accent.stretchy, accent.mark
                ));
            }
            Self::Scripts { base, lower, upper } => {
                let tag = match (lower, upper) {
                    (Some(_), Some(_)) => "msubsup",
                    (None, _) => "msup",
                    (_, None) => "msub",
                };
                output.push_str(&format!("<{tag}>"));
                base.write_mathml(output);
                for script in [lower, upper].into_iter().flatten() {
                    script.write_mathml(output);
                }
                output.push_str(&format!("</{tag}>"));
            }
        }
    }

    fn bold(letter: char) -> char {
        let (first, bold) = match letter {
            'A'..='Z' => ('A', '𝐀'),
            'a'..='z' => ('a', '𝐚'),
            '0'..='9' => ('0', '𝟎'),
            _ => return letter,
        };
        char::from_u32(bold as u32 + letter as u32 - first as u32).unwrap_or(letter)
    }

    fn typst(&self) -> String {
        match self {
            Self::Row(items) => items.iter().map(Self::typst).collect::<Vec<_>>().join(" "),
            Self::Letters(text) if text.chars().nth(1).is_none() => text.clone(),
            Self::Number(text) => text.clone(),
            Self::Letters(text) | Self::Upright(text) => format!("{text:?}"),
            Self::Bold(text) => format!("bold({text:?})"),
            // Syntax characters are escaped, so a label cannot close a surrounding call.
            Self::Operator(operator @ (',' | '(' | ')' | '/' | '*')) => format!("\\{operator}"),
            Self::Operator(operator) => operator.to_string(),
            Self::Accent(accent, body) => format!("{}({})", accent.typst, body.typst()),
            Self::Scripts { base, lower, upper } => {
                let body = base.typst();
                // Typst has no invisible group, so a composite base needs `attach`.
                let (mut output, separators, close) = if base.is_composite() {
                    (format!("attach({body}"), [", b: ", ", t: "], ")")
                } else {
                    (body, ["_(", "^("], "")
                };
                for (script, separator) in [lower, upper].into_iter().zip(separators) {
                    if let Some(script) = script {
                        output.push_str(separator);
                        output.push_str(&script.typst());
                        if close.is_empty() {
                            output.push(')');
                        }
                    }
                }
                output + close
            }
        }
    }

    fn is_composite(&self) -> bool {
        match self {
            Self::Row(items) if items.len() == 1 => items[0].is_composite(),
            Self::Row(_) | Self::Scripts { .. } => true,
            _ => false,
        }
    }
}

struct Parser<'a> {
    chars: Peekable<Chars<'a>>,
    depth: usize,
}

impl Parser<'_> {
    /// Parse up to `close`, or up to the end of the source.
    fn row(&mut self, close: Option<char>) -> Option<Vec<Node>> {
        let mut items = Vec::new();
        loop {
            self.skip_spaces();
            let Some(&next) = self.chars.peek() else {
                return close.is_none().then_some(items);
            };
            if Some(next) == close {
                self.chars.next();
                return Some(items);
            }
            match next {
                '_' | '^' => {
                    self.chars.next();
                    let script = self.argument()?;
                    let base = items.pop()?;
                    items.push(Self::attach(base, next, script)?);
                }
                '\'' => {
                    let mut primes = String::new();
                    while self.chars.next_if_eq(&'\'').is_some() {
                        primes.push('′');
                    }
                    let base = items.pop()?;
                    let primes = Node::Row(primes.chars().map(Node::Operator).collect());
                    items.push(Self::attach(base, '^', primes)?);
                }
                '+' | '-' | '~' => {
                    self.chars.next();
                    self.skip_spaces();
                    // Without an operand on its right, the sign belongs to its base.
                    let is_last = self.chars.peek().copied() == close;
                    let base = items.pop_if(|base| is_last && !matches!(base, Node::Operator(_)));
                    items.push(match base {
                        Some(base) if next == '~' => Node::Accent(&ACCENTS[0], Box::new(base)),
                        Some(base) => Self::attach(base, '^', Node::Operator(next))?,
                        None if next == '~' => return None,
                        None => Node::Operator(next),
                    });
                }
                _ => items.push(self.atom()?),
            }
        }
    }

    /// Add one script, rejecting a second script in the same place as LaTeX does.
    fn attach(base: Node, position: char, script: Node) -> Option<Node> {
        let (base, mut lower, mut upper) = match base {
            Node::Operator(_) => return None,
            Node::Scripts { base, lower, upper } => (base, lower, upper),
            base => (Box::new(base), None, None),
        };
        let slot = if position == '_' {
            &mut lower
        } else {
            &mut upper
        };
        if slot.replace(Box::new(script)).is_some() {
            return None;
        }
        Some(Node::Scripts { base, lower, upper })
    }

    /// The argument of a script or an accent: one character, command or group.
    fn argument(&mut self) -> Option<Node> {
        self.skip_spaces();
        match *self.chars.peek()? {
            letter if letter.is_alphabetic() => {
                self.chars.next();
                Some(Node::Letters(letter.to_string()))
            }
            digit if digit.is_ascii_digit() => {
                self.chars.next();
                Some(Node::Number(digit.to_string()))
            }
            _ => self.atom(),
        }
    }

    fn atom(&mut self) -> Option<Node> {
        if self.depth == MAX_DEPTH {
            return None;
        }
        self.depth += 1;
        let node = match *self.chars.peek()? {
            letter if letter.is_alphabetic() => {
                let name = self.take_while(char::is_alphabetic);
                Some(Node::Letters(match Self::letter(&name) {
                    Some(letter) => letter.to_string(),
                    None => name,
                }))
            }
            digit if digit.is_ascii_digit() => self.number().map(Node::Number),
            '{' => {
                self.chars.next();
                // An empty group has no visible base, argument or operand.
                self.row(Some('}'))
                    .filter(|items| !items.is_empty())
                    .map(Node::Row)
            }
            '\\' => {
                self.chars.next();
                self.command()
            }
            operator @ ('+' | '-' | '=' | ',' | '(' | ')' | '/' | '*') => {
                self.chars.next();
                Some(Node::Operator(operator))
            }
            _ => None,
        };
        self.depth -= 1;
        node
    }

    fn command(&mut self) -> Option<Node> {
        let name = self.take_while(|letter| letter.is_ascii_alphabetic());
        if let Some(letter) = Self::letter(&name) {
            return Some(Node::Letters(letter.to_string()));
        }
        if let Some(accent) = ACCENTS.iter().find(|accent| accent.command == name) {
            return Some(Node::Accent(accent, Box::new(self.argument()?)));
        }
        match name.as_str() {
            "text" | "textrm" => self.text(|c| !c.is_control()).map(Node::Upright),
            "mathrm" | "operatorname" => self.text(char::is_alphanumeric).map(Node::Upright),
            "mathbf" | "textbf" => self
                .text(|letter| letter.is_ascii_alphanumeric())
                .map(Node::Bold),
            "sin" | "cos" | "tan" | "cot" | "sec" | "csc" | "ln" | "log" | "exp" => {
                Some(Node::Upright(name))
            }
            "pm" => Some(Node::Operator('±')),
            "mp" => Some(Node::Operator('∓')),
            "prime" => Some(Node::Operator('′')),
            "dagger" => Some(Node::Operator('†')),
            "ast" => Some(Node::Operator('*')),
            _ => None,
        }
    }

    /// A decimal number, whose point needs digits on both sides.
    fn number(&mut self) -> Option<String> {
        let mut number = self.take_while(|digit| digit.is_ascii_digit());
        if self.chars.next_if_eq(&'.').is_some() {
            let fraction = self.take_while(|digit| digit.is_ascii_digit());
            if fraction.is_empty() {
                return None;
            }
            number.push('.');
            number.push_str(&fraction);
        }
        Some(number)
    }

    /// Literal text in braces whose characters are all accepted.
    fn text(&mut self, accept: impl Fn(char) -> bool) -> Option<String> {
        self.skip_spaces();
        self.chars.next_if_eq(&'{')?;
        let text = self.take_while(|c| !matches!(c, '{' | '}' | '\\' | '$') && accept(c));
        self.chars.next_if_eq(&'}')?;
        (!text.trim().is_empty()).then_some(text)
    }

    /// Letters named by a command, in the variants that Symbolica and Typst use for
    /// `\phi` and `\epsilon`.
    fn letter(name: &str) -> Option<char> {
        Some(match name {
            "alpha" => 'α',
            "beta" => 'β',
            "gamma" => 'γ',
            "delta" => 'δ',
            "epsilon" | "varepsilon" => 'ε',
            "zeta" => 'ζ',
            "eta" => 'η',
            "theta" => 'θ',
            "vartheta" => 'ϑ',
            "iota" => 'ι',
            "kappa" => 'κ',
            "lambda" => 'λ',
            "mu" => 'μ',
            "nu" => 'ν',
            "xi" => 'ξ',
            "pi" => 'π',
            "rho" => 'ρ',
            "sigma" => 'σ',
            "tau" => 'τ',
            "upsilon" => 'υ',
            "phi" | "varphi" => 'φ',
            "chi" => 'χ',
            "psi" => 'ψ',
            "omega" => 'ω',
            "Gamma" => 'Γ',
            "Delta" => 'Δ',
            "Theta" => 'Θ',
            "Lambda" => 'Λ',
            "Xi" => 'Ξ',
            "Pi" => 'Π',
            "Sigma" => 'Σ',
            "Upsilon" => 'Υ',
            "Phi" => 'Φ',
            "Psi" => 'Ψ',
            "Omega" => 'Ω',
            "ell" => 'ℓ',
            "hbar" => 'ℏ',
            _ => return None,
        })
    }

    fn skip_spaces(&mut self) {
        while self.chars.next_if(|c| c.is_whitespace()).is_some() {}
    }

    fn take_while(&mut self, accept: impl Fn(char) -> bool) -> String {
        let mut taken = String::new();
        while let Some(next) = self.chars.next_if(|&c| accept(c)) {
            taken.push(next);
        }
        taken
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const BAR: &str = "<mo stretchy=\"false\">\u{203e}</mo>";

    fn label(source: &str) -> (String, String) {
        let label = TexLabel::parse(source).unwrap_or_else(|| panic!("{source} is supported"));
        let mathml = label.mathml.to_mathml();
        let inner = mathml
            .strip_prefix("<mrow>")
            .and_then(|mathml| mathml.strip_suffix("</mrow>"))
            .unwrap()
            .to_owned();
        (inner, label.typst)
    }

    #[test]
    fn translates_the_names_of_ufo_parameters() {
        for (source, mathml, typst) in [
            ("0", "<mn>0</mn>", "0"),
            ("0.25", "<mn>0.25</mn>", "0.25"),
            ("e", "<mi>e</mi>", "e"),
            (r"\lambda", "<mi>λ</mi>", "λ"),
            ("m_1", "<msub><mi>m</mi><mn>1</mn></msub>", "m_(1)"),
            ("w_2", "<msub><mi>w</mi><mn>2</mn></msub>", "w_(2)"),
            ("G_f", "<msub><mi>G</mi><mi>f</mi></msub>", "G_(f)"),
            ("M_Z", "<msub><mi>M</mi><mi>Z</mi></msub>", "M_(Z)"),
            (r"\alpha _s", "<msub><mi>α</mi><mi>s</mi></msub>", "α_(s)"),
            (
                r"\alpha _{\text{EW}}",
                "<msub><mi>α</mi><mi>EW</mi></msub>",
                "α_(\"EW\")",
            ),
            (
                r"\Gamma_{\tau}",
                "<msub><mi>Γ</mi><mi>τ</mi></msub>",
                "Γ_(τ)",
            ),
            (
                r"\sin^2\theta_W",
                "<mrow><msup><mi>sin</mi><mn>2</mn></msup><msub><mi>θ</mi><mi>W</mi></msub></mrow>",
                "\"sin\"^(2) θ_(W)",
            ),
            (
                r"\mathrm{x} ^ { -1 }",
                "<msup><mi mathvariant=\"normal\">x</mi><mrow><mo>−</mo><mn>1</mn></mrow></msup>",
                "\"x\"^(- 1)",
            ),
            (
                r"\text{minus_muW}",
                "<mtext>minus_muW</mtext>",
                "\"minus_muW\"",
            ),
            (
                r"\mathbf{p1}",
                "<mi mathvariant=\"normal\">𝐩𝟏</mi>",
                "bold(\"p1\")",
            ),
            (
                "M'_Z",
                "<msubsup><mi>M</mi><mi>Z</mi><mo>′</mo></msubsup>",
                "M_(Z)^(′)",
            ),
        ] {
            assert_eq!(
                label(source),
                (mathml.to_owned(), typst.to_owned()),
                "{source}"
            );
        }
    }

    #[test]
    fn accents_decorate_their_argument_only() {
        assert_eq!(
            label(r"\bar{y}_t"),
            (
                format!("<msub><mover accent=\"true\"><mi>y</mi>{BAR}</mover><mi>t</mi></msub>"),
                "macron(y)_(t)".to_owned()
            )
        );
        assert_eq!(
            label(r"{\bar{\tilde{W}}^+}"),
            (
                format!(
                    "<msup><mover accent=\"true\"><mover accent=\"true\"><mi>W</mi>\
                     <mo stretchy=\"false\">˜</mo></mover>{BAR}</mover><mo>+</mo></msup>"
                ),
                "macron(tilde(W))^(+)".to_owned()
            )
        );
        assert_eq!(label(r"{W^+}_L").1, "attach(W^(+), b: L)");
        assert_eq!(label(r"\hat\mu").1, "hat(μ)");
    }

    #[test]
    fn plain_particle_names_show_letters_charges_and_antiparticles() {
        let bar = |body: &str| format!("<mover accent=\"true\">{body}{BAR}</mover>");
        let power = |body: &str, sign| format!("<msup>{body}<mo>{sign}</mo></msup>");
        for (source, mathml, typst) in [
            ("phi", "<mi>φ</mi>".to_owned(), "φ"),
            ("e-", power("<mi>e</mi>", '−'), "e^(-)"),
            ("mu-", power("<mi>μ</mi>", '−'), "μ^(-)"),
            ("{W+}", power("<mi>W</mi>", '+'), "W^(+)"),
            ("d~", bar("<mi>d</mi>"), "macron(d)"),
            ("ghG~", bar("<mi>ghG</mi>"), "macron(\"ghG\")"),
        ] {
            assert_eq!(label(source), (mathml, typst.to_owned()), "{source}");
        }
        // A sign between operands stays an operator.
        assert_eq!(label("a-b").1, "a - b");
    }

    #[test]
    fn rejects_unsupported_sources_as_a_whole() {
        for source in [
            "",
            "  ",
            "{}",
            "{ }",
            "x_{}",
            r"\bar{}",
            "{}_",
            "{}_a",
            "{}-",
            "{}~",
            ".",
            "1.",
            ".5",
            "1..2",
            "1.2.3",
            "0...",
            "_s",
            "x_",
            "x_a_b",
            "x^a'",
            "{x",
            "x}",
            r"\frac{1}{2}",
            r"\alpha\,\beta",
            r"\text{a\b}",
            r"\mathrm{a_b}",
            r"\text{}",
            "<mi>x</mi>",
            "x & y",
            "x~y",
            "~",
            "#x",
            "\\",
            "$x$",
        ] {
            assert!(TexLabel::parse(source).is_none(), "{source}");
        }
        assert!(TexLabel::parse(&"{".repeat(MAX_SOURCE)).is_none());
        assert!(TexLabel::parse(&"x".repeat(MAX_SOURCE + 1)).is_none());
        // Text is escaped, and cannot leave the string of a Typst label.
        assert_eq!(
            label(r#"\text{a<"b}"#),
            (
                "<mtext>a&lt;&quot;b</mtext>".to_owned(),
                r#""a<\"b""#.to_owned()
            )
        );
        assert_eq!(label("f(a,b)").1, r"f \( a \, b \)");
    }
}
