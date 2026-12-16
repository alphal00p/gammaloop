//! A small, total TeX-to-MathML translator for UFO particle `texname`s.
//!
//! It covers the math-mode subset UFO models use for particle names: braced
//! groups, Greek and symbol macros, accents (`\bar`, `\overline`, `\tilde`,
//! `\hat`, ...), font switches and `_`/`^`/prime scripts. Every text node is
//! HTML/XML-escaped, so arbitrary model text cannot inject markup. Malformed
//! input (unbalanced braces, missing script arguments, excessive nesting)
//! returns `None` so callers can fall back to the plain particle name.

use super::escape_html;

/// Deeper nesting than any real particle label; bounds recursion on hostile input.
const MAX_DEPTH: usize = 16;
/// Bound total label length so hostile inputs cannot amplify allocations.
const MAX_INPUT_CHARS: usize = 256;

/// Translate a math-mode TeX fragment into one MathML element (no `<math>` root).
pub(crate) fn tex_to_mathml(source: &str) -> Option<String> {
    let chars: Vec<char> = source.chars().take(MAX_INPUT_CHARS + 1).collect();
    if chars.len() > MAX_INPUT_CHARS {
        return None;
    }
    let mut parser = Parser { chars, pos: 0 };
    let nodes = parser.sequence(0)?;
    (parser.pos == parser.chars.len() && !nodes.is_empty()).then(|| row(nodes))
}

/// Text that is not TeX, such as a particle name, as one MathML token.
pub(crate) fn text_mathml(text: &str) -> String {
    if text.chars().count() == 1 {
        format!("<mi>{}</mi>", escape_html(text))
    } else {
        format!("<mtext>{}</mtext>", escape_html(text))
    }
}

fn row(mut nodes: Vec<String>) -> String {
    match nodes.len() {
        0 => "<mrow></mrow>".into(),
        1 => nodes.pop().expect("one node"),
        _ => format!("<mrow>{}</mrow>", nodes.concat()),
    }
}

fn mo(text: &str) -> String {
    format!("<mo>{}</mo>", escape_html(text))
}

fn greek(name: &str) -> Option<char> {
    Some(match name {
        "alpha" => 'α',
        "beta" => 'β',
        "gamma" => 'γ',
        "delta" => 'δ',
        "epsilon" => 'ϵ',
        "varepsilon" => 'ε',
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
        "omicron" => 'ο',
        "pi" => 'π',
        "varpi" => 'ϖ',
        "rho" => 'ρ',
        "varrho" => 'ϱ',
        "sigma" => 'σ',
        "varsigma" => 'ς',
        "tau" => 'τ',
        "upsilon" => 'υ',
        "phi" => 'ϕ',
        "varphi" => 'φ',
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
        _ => return None,
    })
}

fn symbol(name: &str) -> Option<String> {
    let (text, operator) = match name {
        "pm" => ("±", true),
        "mp" => ("∓", true),
        "prime" => ("′", true),
        "ast" => ("∗", true),
        "star" => ("⋆", true),
        "dagger" => ("†", true),
        "ddagger" => ("‡", true),
        "cdot" => ("⋅", true),
        "times" => ("×", true),
        "to" | "rightarrow" => ("→", true),
        "ell" => ("ℓ", false),
        "hbar" => ("ℏ", false),
        "partial" => ("∂", false),
        "infty" => ("∞", false),
        "emptyset" | "varnothing" => ("∅", false),
        _ => return None,
    };
    Some(if operator {
        mo(text)
    } else {
        format!("<mi>{text}</mi>")
    })
}

/// Over-accent marks; overline-like marks stretch over their base.
fn accent(name: &str) -> Option<(&'static str, bool)> {
    Some(match name {
        "bar" | "overline" => ("\u{af}", true),
        "tilde" | "widetilde" => ("\u{2dc}", false),
        "hat" | "widehat" => ("\u{2c6}", false),
        "check" => ("\u{2c7}", false),
        "breve" => ("\u{2d8}", false),
        "dot" => ("\u{2d9}", false),
        "ddot" => ("\u{a8}", false),
        "vec" => ("\u{2192}", false),
        _ => return None,
    })
}

struct Parser {
    chars: Vec<char>,
    pos: usize,
}

impl Parser {
    fn peek(&self) -> Option<char> {
        self.chars.get(self.pos).copied()
    }

    fn skip_space(&mut self) {
        while self.peek().is_some_and(char::is_whitespace) {
            self.pos += 1;
        }
    }

    /// Scripted atoms up to a closing brace or the end of input.
    fn sequence(&mut self, depth: usize) -> Option<Vec<String>> {
        if depth > MAX_DEPTH {
            return None;
        }
        let mut nodes = Vec::new();
        loop {
            self.skip_space();
            match self.peek() {
                None | Some('}') => return Some(nodes),
                Some(_) => {
                    let start = self.pos;
                    if let Some(node) = self.scripted(depth)? {
                        nodes.push(node);
                    }
                    if self.pos == start {
                        return None;
                    }
                }
            }
        }
    }

    /// A base followed by any `_`, `^` and prime scripts.
    fn scripted(&mut self, depth: usize) -> Option<Option<String>> {
        if depth > MAX_DEPTH {
            return None;
        }
        let base = self.base(depth)?;
        let (mut sub, mut sup, mut primes) = (None, None, 0);
        loop {
            self.skip_space();
            match self.peek() {
                Some('_') => {
                    if sub.is_some() {
                        return None;
                    }
                    self.pos += 1;
                    sub = Some(self.argument(depth + 1)?);
                }
                Some('^') => {
                    if sup.is_some() {
                        return None;
                    }
                    self.pos += 1;
                    sup = Some(self.argument(depth + 1)?);
                }
                Some('\'') => {
                    self.pos += 1;
                    primes += 1;
                }
                _ => break,
            }
        }
        if primes > 0 {
            let mut marks = vec![mo("′"); primes];
            marks.extend(sup);
            sup = Some(row(marks));
        }
        if sub.is_none() && sup.is_none() {
            return Some((!base.is_empty()).then_some(base));
        }
        let base = if base.is_empty() {
            "<mrow></mrow>".into()
        } else {
            base
        };
        Some(Some(match (sub, sup) {
            (Some(sub), Some(sup)) => format!("<msubsup>{base}{sub}{sup}</msubsup>"),
            (Some(sub), None) => format!("<msub>{base}{sub}</msub>"),
            (None, Some(sup)) => format!("<msup>{base}{sup}</msup>"),
            (None, None) => unreachable!("handled above"),
        }))
    }

    /// A braced group, or the next single token, as a script or macro argument.
    fn argument(&mut self, depth: usize) -> Option<String> {
        if depth > MAX_DEPTH {
            return None;
        }
        self.skip_space();
        match self.peek()? {
            '{' => self.group(depth + 1),
            '}' | '_' | '^' => None,
            '\\' => {
                let node = self.base(depth + 1)?;
                Some(if node.is_empty() {
                    "<mrow></mrow>".into()
                } else {
                    node
                })
            }
            character => {
                self.pos += 1;
                Some(self.token(character, false))
            }
        }
    }

    fn group(&mut self, depth: usize) -> Option<String> {
        if depth > MAX_DEPTH {
            return None;
        }
        debug_assert_eq!(self.peek(), Some('{'));
        self.pos += 1;
        let nodes = self.sequence(depth)?;
        (self.peek() == Some('}')).then(|| {
            self.pos += 1;
            row(nodes)
        })
    }

    /// One unscripted atom; empty for spacing or a script with no base.
    fn base(&mut self, depth: usize) -> Option<String> {
        if depth > MAX_DEPTH {
            return None;
        }
        self.skip_space();
        let character = self.peek()?;
        match character {
            '{' => self.group(depth + 1),
            '\\' => self.command(depth),
            '_' | '^' | '\'' => Some(String::new()),
            '}' => None,
            _ => {
                self.pos += 1;
                Some(self.token(character, true))
            }
        }
    }

    /// A single character; `runs` joins consecutive digits or letters.
    fn token(&mut self, character: char, runs: bool) -> String {
        if character.is_ascii_digit() {
            let mut number = String::from(character);
            while runs && self.peek().is_some_and(|c| c.is_ascii_digit() || c == '.') {
                number.push(self.chars[self.pos]);
                self.pos += 1;
            }
            return format!("<mn>{}</mn>", escape_html(&number));
        }
        if character.is_alphabetic() {
            let mut word = String::from(character);
            while runs && self.peek().is_some_and(char::is_alphabetic) {
                word.push(self.chars[self.pos]);
                self.pos += 1;
            }
            return format!("<mi>{}</mi>", escape_html(&word));
        }
        match character {
            '-' => mo("\u{2212}"),
            '*' => mo("∗"),
            // `$` delimiters and `~` ties carry no glyph in math mode.
            '$' | '~' => String::new(),
            _ => mo(&character.to_string()),
        }
    }

    fn command(&mut self, depth: usize) -> Option<String> {
        if depth > MAX_DEPTH {
            return None;
        }
        debug_assert_eq!(self.peek(), Some('\\'));
        self.pos += 1;
        let start = self.pos;
        while self.peek().is_some_and(|c| c.is_ascii_alphabetic()) {
            self.pos += 1;
        }
        if self.pos == start {
            // Control symbols: spacing or an escaped literal character.
            let character = self.peek()?;
            self.pos += 1;
            return Some(match character {
                ',' | ';' | ':' | '!' | ' ' | '\\' => String::new(),
                _ => self.token(character, false),
            });
        }
        let name: String = self.chars[start..self.pos].iter().collect();
        if let Some(letter) = greek(&name) {
            return Some(if letter.is_uppercase() {
                format!("<mi mathvariant=\"normal\">{letter}</mi>")
            } else {
                format!("<mi>{letter}</mi>")
            });
        }
        if let Some(node) = symbol(&name) {
            return Some(node);
        }
        if let Some((mark, stretchy)) = accent(&name) {
            let base = self.argument(depth + 1)?;
            let stretchy = if stretchy { " stretchy=\"true\"" } else { "" };
            return Some(format!(
                "<mover accent=\"true\">{base}<mo{stretchy}>{mark}</mo></mover>"
            ));
        }
        match name.as_str() {
            "quad" | "qquad" | "left" | "right" | "big" | "Big" | "rm" | "it" | "bf"
            | "displaystyle" | "textstyle" => Some(String::new()),
            "mathrm" | "textrm" | "text" | "mbox" | "mathbf" | "mathit" | "mathsf"
            | "operatorname" | "textnormal" => self.font(&name, depth),
            _ => Some(format!("<mi>{}</mi>", escape_html(&name))),
        }
    }

    /// Plain braced text keeps its font; anything richer is parsed as math.
    fn font(&mut self, name: &str, depth: usize) -> Option<String> {
        if depth > MAX_DEPTH {
            return None;
        }
        self.skip_space();
        if self.peek() == Some('{') {
            let close = self.chars[self.pos + 1..]
                .iter()
                .position(|&c| c == '}')
                .map(|offset| self.pos + 1 + offset)?;
            let text: String = self.chars[self.pos + 1..close].iter().collect();
            if !text.contains(['\\', '{', '^', '_']) && !text.trim().is_empty() {
                self.pos = close + 1;
                let text = escape_html(text.trim());
                return Some(match name {
                    "text" | "textrm" | "mbox" | "textnormal" => format!("<mtext>{text}</mtext>"),
                    "mathbf" => format!("<mi mathvariant=\"bold\">{text}</mi>"),
                    "mathit" => format!("<mi mathvariant=\"italic\">{text}</mi>"),
                    "mathsf" => format!("<mi mathvariant=\"sans-serif\">{text}</mi>"),
                    _ => format!("<mi mathvariant=\"normal\">{text}</mi>"),
                });
            }
        }
        self.argument(depth + 1)
    }
}
