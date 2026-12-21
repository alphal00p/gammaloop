//! Conversion of validated index labels into Symbolica's structured templates.
use crate::IndexDisplay;
use symbolica::printer::{
    Accent, Associativity, InfixOperator, MathStyle, Precedence, PrintFragment,
};

// A label is one part of a tensor template, which Symbolica limits to 1024 nodes
// and 32 levels in total. Stay well below both so a tensor can embed labels.
const MAX_FRAGMENT_NODES: usize = 64;
const MAX_FRAGMENT_DEPTH: usize = 16;
const MAX_SOURCE_NODES: usize = 64;
const MAX_SOURCE_BYTES: usize = 1024;

impl IndexDisplay {
    /// Build a structured template for this label, shared by every print mode.
    ///
    /// All text is literal: Symbolica escapes it for the selected output, and no
    /// label ever becomes [`PrintFragment::Raw`] source. `None` declines a node
    /// without a structured equivalent (matrices, cases, vectors and braces),
    /// malformed arguments, or a label too large to embed in a tensor template
    /// (64 nodes, 16 levels or 1024 source bytes). Callers may then retain
    /// the index's ordinary symbolic label.
    ///
    /// Greek names and letters are italic [`PrintFragment::Styled`] identifiers,
    /// since Symbolica translates only styled Greek into LaTeX commands.
    /// Unstyled Greek would put a bare Unicode letter into LaTeX source. Plain
    /// text and MathML consequently use the mathematical italic letter.
    /// Other names remain unstyled, following each target's identifier style.
    ///
    /// A run of names and numbers binds like one identifier, so a label such as
    /// `μ1` needs no parentheses beside other indices. Any other juxtaposition,
    /// and every sequence used as an operand or as the base of a script, is
    /// grouped. Within a juxtaposition, a sum, relation, list, quotient or negative
    /// number is grouped too, so `x` beside `a+b` reads `x(a+b)`, and a fraction beside
    /// `z` reads `(x/y)z`. An operator that is itself a member of the sequence stays
    /// literal, as in `a=b`. A sequence of one label is that label. LaTeX ignores
    /// spaces inside upright text, as it does in any math identifier.
    ///
    /// # Examples
    ///
    /// ```
    /// use std::error::Error;
    /// use symbolica::prelude::*;
    /// use symbolica_notation::IndexDisplay;
    ///
    /// let label = IndexDisplay::symbol("mu")?.with_bottom(IndexDisplay::Number(1));
    /// let layout = label.to_print_fragment().ok_or("unsupported label")?;
    /// let index = Atom::var(symbol!("notation_doc::fragment_index", print = layout));
    /// assert_eq!(index.render().latex().to_string(), r"\mathit{\mu}_{1}");
    /// assert_eq!(index.render().typst().to_string(), "italic(μ)_(1)");
    /// # Ok::<(), Box<dyn Error>>(())
    /// ```
    pub fn to_print_fragment(&self) -> Option<PrintFragment> {
        let (mut nodes, mut bytes) = (MAX_SOURCE_NODES, MAX_SOURCE_BYTES);
        if !self.mathml_fits(0, &mut nodes, &mut bytes) {
            return None;
        }
        self.fragment()
            .filter(|fragment| Self::fragment_fits(fragment, 1, &mut { MAX_FRAGMENT_NODES }))
    }

    fn fragment(&self) -> Option<PrintFragment> {
        Some(match self {
            Self::Symbol(name) => Self::identifier(name),
            Self::Text(value) => PrintFragment::styled(value, MathStyle::Upright),
            Self::Number(number) if *number < 0 => {
                Self::prefix("−", PrintFragment::text(number.unsigned_abs().to_string()))
            }
            Self::Number(number) => PrintFragment::text(number.to_string()),
            Self::Sequence(items) => match &items[..] {
                [item] => item.fragment()?,
                _ => {
                    let run = Self::juxtaposed(items)?;
                    if matches!(&run, PrintFragment::Sequence(parts) if parts.iter().all(Self::is_name))
                    {
                        run.with_precedence(Precedence::Atom)
                    } else {
                        run
                    }
                }
            },
            Self::List(items) => Self::comma_separated(items)?,
            Self::Math { head, arguments } => Self::math_fragment(head, arguments)?,
            Self::Attach { base, top, bottom } => {
                Self::attached(base, top.as_deref(), bottom.as_deref())?
            }
        })
    }

    /// The label as an operand or script base, where a juxtaposition is grouped.
    fn operand_fragment(&self) -> Option<PrintFragment> {
        match self {
            Self::Sequence(items) if items.len() > 1 => Self::juxtaposed(items),
            Self::Sequence(items) if items.len() == 1 => items[0].operand_fragment(),
            _ => self.fragment(),
        }
    }

    /// Whether a fragment reads as one unit beside its neighbours. Symbolica
    /// groups the base of a script itself.
    fn is_delimited(fragment: &PrintFragment) -> bool {
        matches!(
            fragment,
            PrintFragment::Text(_)
                | PrintFragment::Styled(..)
                | PrintFragment::Fenced(..)
                | PrintFragment::Accent(..)
                | PrintFragment::Root(..)
                | PrintFragment::Subscript(..)
                | PrintFragment::Superscript(..)
                | PrintFragment::Scripts(..)
                | PrintFragment::WithPrecedence(Precedence::Atom, _)
        )
    }

    /// Whether a fragment can continue an identifier. Operators may also be
    /// spelled as text, so only letters, digits and primes are names.
    fn is_name(fragment: &PrintFragment) -> bool {
        match fragment {
            PrintFragment::Text(text) | PrintFragment::Styled(text, _) => text
                .chars()
                .all(|c| c.is_alphanumeric() || matches!(c, '\'' | '′' | '″' | '_')),
            _ => Self::is_delimited(fragment),
        }
    }

    fn identifier(name: &str) -> PrintFragment {
        let name = Self::greek_capital(name).unwrap_or_else(|| Self::mathml_symbol(name));
        if name.chars().any(|c| matches!(c, 'Α'..='Ω' | 'α'..='ω')) {
            PrintFragment::styled(name, MathStyle::Italic)
        } else {
            PrintFragment::text(name)
        }
    }

    fn greek_capital(name: &str) -> Option<&'static str> {
        Some(match name {
            "Alpha" => "Α",
            "Beta" => "Β",
            "Gamma" => "Γ",
            "Delta" => "Δ",
            "Epsilon" => "Ε",
            "Zeta" => "Ζ",
            "Eta" => "Η",
            "Theta" => "Θ",
            "Iota" => "Ι",
            "Kappa" => "Κ",
            "Lambda" => "Λ",
            "Mu" => "Μ",
            "Nu" => "Ν",
            "Xi" => "Ξ",
            "Omicron" => "Ο",
            "Pi" => "Π",
            "Rho" => "Ρ",
            "Sigma" => "Σ",
            "Tau" => "Τ",
            "Upsilon" => "Υ",
            "Phi" => "Φ",
            "Chi" => "Χ",
            "Psi" => "Ψ",
            "Omega" => "Ω",
            _ => return None,
        })
    }

    fn juxtaposed(items: &[Self]) -> Option<PrintFragment> {
        items
            .iter()
            .map(|item| {
                let part = item.fragment()?;
                Some(if items.len() > 1 {
                    Self::beside_factors(part)
                } else {
                    part
                })
            })
            .collect::<Option<Vec<_>>>()
            .map(PrintFragment::sequence)
    }

    /// Separate a weaker operand from the factors written next to it.
    fn beside_factors(part: PrintFragment) -> PrintFragment {
        if Self::binds_weakly(&part) {
            // An explicit group is one name, but this one only separates the
            // operand from its neighbours within a product.
            PrintFragment::fenced("(", part, ")").with_precedence(Precedence::Product)
        } else {
            part
        }
    }

    /// Whether a fragment binds more weakly than the juxtaposition of its neighbours.
    fn binds_weakly(fragment: &PrintFragment) -> bool {
        match fragment {
            // Plain text spells a fraction as `x/y`, so `x/yz` would move a factor
            // into the denominator. Every output uses the same grouping.
            PrintFragment::Fraction(..) => true,
            PrintFragment::Infix(operator, ..) => operator.precedence < Precedence::Product,
            PrintFragment::WithPrecedence(precedence, _) => *precedence < Precedence::Product,
            // A nested sequence may spell its operators, outside of any parentheses.
            PrintFragment::Sequence(parts) => {
                let mut depth = 0_usize;
                parts.iter().any(|part| match part {
                    PrintFragment::Text(text) | PrintFragment::Styled(text, _) => {
                        match text.trim() {
                            "(" | "[" | "{" => depth += 1,
                            ")" | "]" | "}" => depth = depth.saturating_sub(1),
                            operator => return depth == 0 && Self::is_weak_operator(operator),
                        }
                        false
                    }
                    part => depth == 0 && Self::binds_weakly(part),
                })
            }
            _ => false,
        }
    }

    /// Whether literal text is an additive operator, a quotient, a relation, a set
    /// operation, an arrow or a separator.
    fn is_weak_operator(text: &str) -> bool {
        const ASCII: &[&str] = &[
            "+", "-", "/", "=", "<", ">", "==", "!=", "<=", ">=", ":=", "->", ",", ";", ":", "|",
        ];
        const UNICODE: &str = "−±∓⊕⊖∪∩∖∧∨÷∕⁄\
            ≠≤≥≦≧≪≫≲≳≺≻≼≽∝∼≁∽≃≄≅≆≇≈≉≊≍≐≔≕≙≜≝≟≡≢\
            ∈∉∊∋∌∍⊂⊃⊄⊅⊆⊇⊈⊉⊊⊋⊏⊐⊑⊒∣∤∥∦⊢⊣⊨\
            ←→↔↦⇐⇒⇔⟵⟶⟷⟸⟹⟺⟼";
        let mut characters = text.chars();
        match (characters.next(), characters.next()) {
            (Some(operator), None) if !operator.is_ascii() => UNICODE.contains(operator),
            _ => ASCII.contains(&text),
        }
    }

    fn comma_separated(items: &[Self]) -> Option<PrintFragment> {
        let comma = InfixOperator::new(",", Precedence::Lowest, Associativity::Both);
        match items {
            [] => Some(PrintFragment::text("")),
            _ => Self::joined(items.iter().map(Self::operand_fragment), &comma),
        }
    }

    /// Join operands from left to right. Each is grouped by Symbolica when it
    /// binds more weakly than the operator.
    fn joined(
        mut operands: impl Iterator<Item = Option<PrintFragment>>,
        operator: &InfixOperator,
    ) -> Option<PrintFragment> {
        let first = operands.next()??;
        operands.try_fold(first, |left, right| {
            Some(PrintFragment::infix_between(left, operator.clone(), right?))
        })
    }

    /// An operator before its operand. The empty left operand keeps the symbol a
    /// mode-specific operator and gives the operand its usual grouping.
    fn prefix(symbol: &str, operand: PrintFragment) -> PrintFragment {
        PrintFragment::infix_between(
            PrintFragment::text(""),
            InfixOperator::new(symbol, Precedence::Sum, Associativity::NonAssociative),
            operand,
        )
    }

    fn attached(base: &Self, top: Option<&Self>, bottom: Option<&Self>) -> Option<PrintFragment> {
        let script = |label: Option<&Self>| label.map(Self::fragment);
        Some(match (script(bottom), script(top)) {
            (None, None) => base.fragment()?,
            (Some(bottom), None) => base.operand_fragment()?.subscript(bottom?),
            (None, Some(top)) => base.operand_fragment()?.superscript(top?),
            (Some(bottom), Some(top)) => base.operand_fragment()?.scripts(bottom?, top?),
        })
    }

    fn accent(name: &str) -> Option<Accent> {
        Some(match name {
            "macron" | "bar" | "¯" | "‾" | "\u{304}" | "\u{305}" => Accent::Bar,
            "hat" | "circumflex" | "^" | "ˆ" | "\u{302}" => Accent::Hat,
            "tilde" | "~" | "˜" | "\u{303}" => Accent::Tilde,
            "arrow" | "arrow.r" | "vec" | "→" | "\u{20d7}" => Accent::Vec,
            "dot" | "˙" | "\u{307}" => Accent::Dot,
            "ddot" | "dot.double" | "¨" | "\u{308}" => Accent::DDot,
            _ => return None,
        })
    }

    fn math_fragment(head: &str, arguments: &[Self]) -> Option<PrintFragment> {
        let infix = |symbol, precedence, associativity| {
            let operator = InfixOperator::new(symbol, precedence, associativity);
            Self::joined(arguments.iter().map(Self::operand_fragment), &operator)
        };
        Some(match (head, arguments) {
            ("arg", _) => Self::comma_separated(arguments)?,
            ("add", _) => infix("+", Precedence::Sum, Associativity::Both)?,
            ("sub", _) => infix("−", Precedence::Sum, Associativity::Left)?,
            ("times", _) => infix("×", Precedence::Product, Associativity::Left)?,
            ("dot", _) => infix("·", Precedence::Product, Associativity::Left)?,
            // Without a visible operator, the operands are written side by side.
            ("mul", _) => Self::joined(
                arguments
                    .iter()
                    .map(|factor| Some(Self::beside_factors(factor.operand_fragment()?))),
                &InfixOperator::new(" ", Precedence::Product, Associativity::Left),
            )?,
            ("plus", [body]) => Self::prefix("+", body.operand_fragment()?),
            ("neg", [body]) => Self::prefix("−", body.operand_fragment()?),
            ("factorial", [body]) => PrintFragment::infix_between(
                body.operand_fragment()?,
                InfixOperator::new("!", Precedence::Power, Associativity::NonAssociative),
                PrintFragment::text(""),
            ),
            ("()" | "group" | "lr", [body]) => PrintFragment::fenced("(", body.fragment()?, ")"),
            ("pow", [base, top]) => Self::attached(base, Some(top), None)?,
            ("frac", [numerator, denominator]) => {
                PrintFragment::fraction(numerator.fragment()?, denominator.fragment()?)
            }
            ("root", [radicand]) => PrintFragment::root(radicand.fragment()?, None),
            ("root", [degree, radicand]) => {
                PrintFragment::root(radicand.fragment()?, Some(degree.fragment()?))
            }
            ("call" | "op-call", [function, arguments @ ..]) => {
                let function = function.fragment()?;
                let function = if Self::is_delimited(&function) {
                    function
                } else {
                    PrintFragment::fenced("(", function, ")")
                };
                PrintFragment::sequence([
                    function,
                    PrintFragment::fenced("(", Self::comma_separated(arguments)?, ")"),
                ])
                .with_precedence(Precedence::Atom)
            }
            ("op", [name]) => PrintFragment::styled(name.literal_text()?, MathStyle::Upright),
            ("accent", [body, accent]) => body
                .fragment()?
                .accent(Self::accent(accent.literal_text()?)?),
            ("underline", [body]) => body.fragment()?.underline(),
            ("overline", [body]) => body.fragment()?.overline(),
            ("cancel", [body]) => body.fragment()?.cancel(),
            // The spacing class and stretching have no structured equivalent
            // and do not change the content of the label.
            ("class", [class, body]) => {
                class.literal_text()?;
                body.fragment()?
            }
            ("mid" | "stretch" | "scripts" | "limits", [body]) => body.fragment()?,
            _ => return None,
        })
    }

    /// Bound the template, counting nodes and levels as Symbolica does.
    /// Variants that [`Self::fragment`] never emits are refused.
    fn fragment_fits(fragment: &PrintFragment, depth: usize, nodes: &mut usize) -> bool {
        if depth > MAX_FRAGMENT_DEPTH || *nodes == 0 {
            return false;
        }
        *nodes -= 1;
        let mut fits = |part: &PrintFragment| Self::fragment_fits(part, depth + 1, nodes);
        match fragment {
            PrintFragment::Text(_) | PrintFragment::Styled(..) => true,
            PrintFragment::WithPrecedence(_, body)
            | PrintFragment::Fenced(_, body, _)
            | PrintFragment::Accent(_, body)
            | PrintFragment::Root(body, None) => fits(body),
            PrintFragment::Sequence(parts) => parts.iter().all(fits),
            PrintFragment::Infix(_, left, right)
            | PrintFragment::Fraction(left, right)
            | PrintFragment::Root(left, Some(right))
            | PrintFragment::Subscript(left, right)
            | PrintFragment::Superscript(left, right) => fits(left) && fits(right),
            PrintFragment::Scripts(base, lower, upper) => fits(base) && fits(lower) && fits(upper),
            _ => false,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use PrintFragment as P;
    use symbolica::prelude::*;

    fn name(value: &str) -> IndexDisplay {
        IndexDisplay::symbol(value).unwrap()
    }

    fn math<const N: usize>(head: &str, arguments: [IndexDisplay; N]) -> IndexDisplay {
        IndexDisplay::math(head, arguments.to_vec()).unwrap()
    }

    /// Render `label` as the whole notation of a symbol, inside `context`.
    fn printed(symbol: &str, label: &IndexDisplay, context: fn(Atom) -> Atom) -> [String; 4] {
        let layout = label.to_print_fragment().unwrap();
        let symbol = symbol!(format!("print_fragment_tests::{symbol}"), print = layout);
        let atom = context(Atom::var(symbol));
        [
            RenderOptions::new(),
            RenderOptions::latex(),
            RenderOptions::typst(),
            RenderOptions::mathml(),
        ]
        .map(|options| atom.render().with(&options).to_string())
    }

    /// Check plain, LaTeX and Typst output and the body of the MathML row.
    #[track_caller]
    fn assert_prints(symbol: &str, label: &IndexDisplay, flat: [&str; 3], mathml: &str) {
        let [plain, latex, typst, html] = printed(symbol, label, |atom| atom);
        assert_eq!([plain.as_str(), &latex, &typst], flat);
        assert_eq!(html, format!("<mrow>{mathml}</mrow>"));
    }

    #[test]
    fn greek_names_and_letters_use_commands_only_available_to_styled_text() {
        let cases = [
            ("mu", ["𝜇", r"\mathit{\mu}", "italic(μ)"], "𝜇"),
            ("μ", ["𝜇", r"\mathit{\mu}", "italic(μ)"], "𝜇"),
            ("omega", ["𝜔", r"\mathit{\omega}", "italic(ω)"], "𝜔"),
            ("Gamma", ["𝛤", r"\mathit{\Gamma}", "italic(Γ)"], "𝛤"),
            ("Omega", ["𝛺", r"\mathit{\Omega}", "italic(Ω)"], "𝛺"),
        ];
        for (spelling, flat, glyph) in cases {
            assert_prints(
                &format!("greek_{spelling}"),
                &name(spelling),
                flat,
                &format!("<mi mathvariant=\"normal\">{glyph}</mi>"),
            );
        }
        // Unstyled Greek would leave a bare Unicode letter in LaTeX source.
        let unstyled = symbol!("print_fragment_tests::unstyled", print = "μ");
        assert_eq!(Atom::var(unstyled).render().latex().to_string(), "μ");
    }

    #[test]
    fn literal_text_is_escaped_in_every_mode() {
        assert_prints(
            "escaped_symbol",
            &name("a_b$<&"),
            ["a_b$<&", r"a\_b\$<\&", r#""a_b$<&""#],
            "<mi>a_b$&lt;&amp;</mi>",
        );
        assert_prints(
            "escaped_text",
            &IndexDisplay::text("<mo>_").unwrap(),
            ["<mo>_", r"\mathrm{<mo>\_}", r#"upright("<mo>_")"#],
            "<mi mathvariant=\"normal\">&lt;mo&gt;_</mi>",
        );
    }

    /// Print `T` with `label` as the index beside `j`.
    fn beside_an_index(symbol: &str, label: &IndexDisplay) -> [String; 4] {
        let tensor = PrintFragment::text("T")
            .indices([label.to_print_fragment().unwrap(), PrintFragment::text("j")].map(P::upper))
            .unwrap();
        let tensor = symbol!(format!("print_fragment_tests::{symbol}"), print = tensor);
        [
            RenderOptions::new(),
            RenderOptions::latex(),
            RenderOptions::typst(),
            RenderOptions::mathml(),
        ]
        .map(|options| Atom::var(tensor).render().with(&options).to_string())
    }

    #[test]
    fn sequences_bind_like_their_contents() {
        let sum = || math("add", [name("a"), name("b")]);
        let sequence = IndexDisplay::Sequence;
        let label = sequence(vec![name("mu"), IndexDisplay::Number(1)]);
        for (position, (label, latex, grouped)) in [
            (label.clone(), r"T^{\mathit{\mu}1\,j}", false),
            (sum(), r"T^{(a+b)\,j}", true),
            // One label keeps its own binding strength, however deeply nested.
            (sequence(vec![sum()]), r"T^{(a+b)\,j}", true),
            (sequence(vec![sequence(vec![sum()])]), r"T^{(a+b)\,j}", true),
            (sequence(vec![name("mu")]), r"T^{\mathit{\mu}\,j}", false),
            // A sum or a spelled operator is not part of an identifier.
            (sequence(vec![name("x"), sum()]), r"T^{(x(a+b))\,j}", true),
            (sequence(vec![sum(), name("x")]), r"T^{((a+b)x)\,j}", true),
            (
                sequence(vec![name("a"), name("="), name("b")]),
                r"T^{(a=b)\,j}",
                true,
            ),
            (
                sequence(vec![name("x").with_bottom(name("a")), name("y′")]),
                r"T^{x_{a}y′\,j}",
                false,
            ),
        ]
        .into_iter()
        .enumerate()
        {
            let [_, source, typst, html] = beside_an_index(&format!("run_{position}"), &label);
            assert_eq!(source, latex);
            assert_eq!(typst.contains("^(("), grouped, "{typst}");
            assert_eq!(html.contains("<mo>(</mo>"), grouped, "{html}");
        }
        assert_prints(
            "sequence_base",
            &label.with_top(IndexDisplay::Number(2)),
            ["(𝜇1)^(2)", r"(\mathit{\mu}1)^{2}", "(italic(μ) 1)^(2)"],
            "<msup><mrow><mo>(</mo><mrow><mi mathvariant=\"normal\">𝜇</mi><mi>1</mi></mrow>\
             <mo>)</mo></mrow><mi>2</mi></msup>",
        );
    }

    /// The text between the tags of a MathML fragment.
    fn visible(html: &str) -> String {
        html.split('<')
            .filter_map(|part| part.split_once('>'))
            .map(|(_, text)| text)
            .collect()
    }

    #[test]
    fn juxtaposition_keeps_the_grouping_of_weaker_operands() {
        let (a, b, x) = (|| name("a"), || name("b"), || name("x"));
        let sum = || math("add", [a(), b()]);
        let sequence = IndexDisplay::Sequence;
        let spelled = || vec![a(), name("="), b()];
        // Plain text and the text of the MathML, then LaTeX and Typst.
        let cases = [
            (vec![x(), sum()], ["x(a+b)", "x(a+b)", "x(a+b)"]),
            (vec![sum(), x()], ["(a+b)x", "(a+b)x", "(a+b)x"]),
            (vec![a(), b()], ["ab", "ab", "a b"]),
            (vec![x(), IndexDisplay::Number(2)], ["x2", "x2", "x 2"]),
            (
                vec![math("sub", [a(), b()]), x()],
                ["(a−b)x", "(a-b)x", "(a−b)x"],
            ),
            (
                vec![x(), math("neg", [a()])],
                ["x(−a)", "x(-a)", "x(\"\"−a)"],
            ),
            (
                vec![x(), IndexDisplay::Number(-3)],
                ["x(−3)", "x(-3)", "x(\"\"−3)"],
            ),
            (
                vec![x(), IndexDisplay::List(vec![a(), b()])],
                ["x(a,b)", "x(a,b)", "x(a\",\"b)"],
            ),
            // A spelled operator is literal, but a nested run is one operand.
            (spelled(), ["a=b", "a=b", "a \"=\" b"]),
            (
                vec![x(), sequence(spelled())],
                ["x(a=b)", "x(a=b)", "x(a \"=\" b)"],
            ),
            (vec![x(), sequence(vec![a(), b()])], ["xab", "xab", "x a b"]),
            (
                vec![x(), math("times", [a(), b()])],
                ["xa×b", r"xa\times b", "x a×b"],
            ),
            (
                vec![x(), math("group", [sum()])],
                ["x(a+b)", "x(a+b)", "x(a+b)"],
            ),
        ];
        for (position, (items, flat)) in cases.into_iter().enumerate() {
            let symbol = format!("juxtaposed_{position}");
            let [plain, latex, typst, html] = printed(&symbol, &sequence(items), |atom| atom);
            assert_eq!([plain.as_str(), &latex, &typst], flat);
            assert_eq!(visible(&html), flat[0], "{html}");
        }
        // Every other relation separates its operands in the same way.
        for (position, relation) in "∈∉∝∼≃≈≡⊂⊆⊃⊇≠≤≥/→".chars().enumerate()
        {
            let relation = relation.to_string();
            let nested = sequence(vec![a(), name(&relation), b()]);
            let [plain, latex, typst, html] = printed(
                &format!("relation_{position}"),
                &sequence(vec![x(), nested]),
                |atom| atom,
            );
            assert_eq!(plain, format!("x(a{relation}b)"));
            for source in [latex, typst, visible(&html)] {
                let (before, rest) = source.split_once('(').unwrap();
                assert_eq!(before.trim(), "x", "{source}");
                assert!(rest.starts_with('a') && rest.ends_with("b)"), "{source}");
            }
        }
        // An explicit group is one name, while an implied one remains a product.
        let grouped = sequence(vec![x(), math("group", [sum()])]);
        let [_, latex, ..] = beside_an_index("explicit_group", &grouped);
        assert_eq!(latex, r"T^{x(a+b)\,j}");
    }

    #[test]
    fn juxtaposed_fractions_do_not_absorb_their_neighbours() {
        let (x, y, z) = (|| name("x"), || name("y"), || name("z"));
        let fraction = || math("frac", [x(), y()]);
        let sequence = IndexDisplay::Sequence;
        let mathml = "<mfrac><mi>x</mi><mi>y</mi></mfrac>";
        let fenced = format!("<mrow><mo>(</mo>{mathml}<mo>)</mo></mrow>");
        let cases = [
            (
                sequence(vec![fraction(), z()]),
                ["(x/y)z", r"(\frac{x}{y})z", "(frac(x,y))z"],
                true,
            ),
            (
                sequence(vec![z(), fraction()]),
                ["z(x/y)", r"z(\frac{x}{y})", "z(frac(x,y))"],
                true,
            ),
            // A nested run keeps the fraction apart from the outer neighbour.
            (
                sequence(vec![sequence(vec![z(), fraction()]), x()]),
                ["z(x/y)x", r"z(\frac{x}{y})x", "z(frac(x,y)) x"],
                true,
            ),
            (
                math("mul", [fraction(), z()]),
                ["(x/y) z", r"(\frac{x}{y}) z", r#"(frac(x,y))" "z"#],
                true,
            ),
            // Nothing follows a fraction on its own.
            (
                sequence(vec![fraction()]),
                ["x/y", r"\frac{x}{y}", "frac(x,y)"],
                false,
            ),
        ];
        for (position, (label, flat, grouped)) in cases.into_iter().enumerate() {
            let [plain, latex, typst, html] =
                printed(&format!("fraction_{position}"), &label, |atom| atom);
            assert_eq!([plain.as_str(), &latex, &typst], flat);
            assert!(html.contains(mathml), "{html}");
            assert_eq!(html.contains(&fenced), grouped, "{html}");
        }
    }

    #[test]
    fn scripts_and_numbers_keep_their_structure() {
        assert_prints(
            "both_scripts",
            &name("x")
                .with_bottom(IndexDisplay::Number(12))
                .with_top(name("y")),
            ["x_(12)^(y)", "x_{12}^{y}", r#"x_("12")^(y)"#],
            "<msubsup><mi>x</mi><mi>12</mi><mi>y</mi></msubsup>",
        );
        let negative = math("pow", [IndexDisplay::Number(-3), IndexDisplay::Number(2)]);
        let [plain, latex, ..] = printed("negative_base", &negative, |atom| atom);
        assert_eq!([plain.as_str(), &latex], ["(−3)^(2)", "(-3)^{2}"]);
    }

    #[test]
    fn mathematical_nodes_have_structured_renderings() {
        let (x, y) = (|| name("x"), || name("y"));
        let sum = || math("add", [name("a"), name("b")]);
        let cases = [
            (sum(), "a+b", "a+b"),
            (math("sub", [x(), sum(), y()]), "x−(a+b)−y", "x-(a+b)-y"),
            (math("neg", [sum()]), "−(a+b)", "-(a+b)"),
            (math("plus", [x()]), "+x", "+x"),
            (math("times", [sum(), y()]), "(a+b)×y", r"(a+b)\times y"),
            (math("dot", [x(), y()]), "x·y", r"x\cdot y"),
            (math("mul", [sum(), y()]), "(a+b) y", "(a+b) y"),
            (math("factorial", [sum()]), "(a+b)!", "(a+b)!"),
            (math("group", [sum()]), "(a+b)", "(a+b)"),
            (math("pow", [sum(), y()]), "(a+b)^(y)", "(a+b)^{y}"),
            (math("frac", [x(), y()]), "x/y", r"\frac{x}{y}"),
            (math("root", [x()]), "sqrt(x)", r"\sqrt{x}"),
            (math("root", [y(), x()]), "root(y,x)", r"\sqrt[y]{x}"),
            (math("call", [name("f"), x(), y()]), "f(x,y)", "f(x,y)"),
            (math("op-call", [name("f")]), "f()", "f()"),
            (math("call", [sum(), x()]), "(a+b)(x)", "(a+b)(x)"),
            (
                math("call", [IndexDisplay::Sequence(vec![sum()]), x()]),
                "(a+b)(x)",
                "(a+b)(x)",
            ),
            (
                math("call", [math("frac", [x(), y()]), x()]),
                "(x/y)(x)",
                r"(\frac{x}{y})(x)",
            ),
            (
                math("call", [name("f").with_top(name("a")), x()]),
                "f^(a)(x)",
                "f^{a}(x)",
            ),
            (math("arg", [x(), y()]), "x,y", "x,y"),
            (IndexDisplay::List(vec![x(), y()]), "x,y", "x,y"),
            (math("op", [name("max")]), "max", r"\mathrm{max}"),
            (math("accent", [x(), name("⃗")]), "vec(x)", r"\vec{x}"),
            (math("accent", [x(), name("macron")]), "bar(x)", r"\bar{x}"),
            (math("underline", [x()]), "underline(x)", r"\underline{x}"),
            (math("overline", [x()]), "overline(x)", r"\overline{x}"),
            (math("cancel", [x()]), "cancel(x)", r"\cancel{x}"),
            (math("class", [name("normal"), x()]), "x", "x"),
            (math("limits", [x().with_top(y())]), "x^(y)", "x^{y}"),
            (math("stretch", [name("mu")]), "𝜇", r"\mathit{\mu}"),
        ];
        for (position, (label, plain, latex)) in cases.iter().enumerate() {
            let output = printed(&format!("math_{position}"), label, |atom| atom);
            assert_eq!([output[0].as_str(), &output[1]], [*plain, *latex]);
            assert!(!output[2].contains("print_fragment_tests"), "{output:?}");
            assert!(!output[3].contains("print_fragment_tests"), "{output:?}");
        }
    }

    #[test]
    fn unsupported_and_malformed_nodes_decline() {
        let x = || name("x");
        for head in ["mat", "cases", "vec", "underbrace", "overshell"] {
            assert_eq!(math(head, [x()]).to_print_fragment(), None, "{head}");
        }
        for label in [
            math("frac", [x()]),
            math("add", []),
            math("accent", [x(), name("unknown")]),
            math("op", [IndexDisplay::Number(1)]),
            // An unsupported node must not disappear from an enclosing label.
            x().with_top(math("mat", [x()])),
            IndexDisplay::Math {
                head: "<script>".into(),
                arguments: vec![x()],
            },
            IndexDisplay::Symbol("\u{0}".into()),
        ] {
            assert_eq!(label.to_print_fragment(), None, "{label:?}");
        }
    }

    #[test]
    fn label_size_leaves_room_in_an_enclosing_template() {
        let wide = |count| IndexDisplay::Sequence(vec![IndexDisplay::Number(1); count]);
        assert!(wide(32).to_print_fragment().is_some());
        assert_eq!(wide(64).to_print_fragment(), None);
        let mut deep = name("x");
        for _ in 0..8 {
            deep = math("cancel", [deep]);
        }
        let deepest = deep.to_print_fragment().unwrap();
        // Several labels within the bounds fit together in one checked template.
        assert!(
            PrintFragment::text("T")
                .indices([deepest, wide(32).to_print_fragment().unwrap()].map(P::lower))
                .is_ok()
        );
        for _ in 0..8 {
            deep = math("cancel", [deep]);
        }
        assert_eq!(deep.to_print_fragment(), None);
        assert_eq!(
            IndexDisplay::Text("x".repeat(1025)).to_print_fragment(),
            None
        );
    }
}
