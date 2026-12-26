//! The network grammar, read by our own parser, never by Symbolica.
//!
//! A network is a polynomial expression over `+ - * / ^` and parentheses whose
//! atoms are decimal integers, the imaginary unit `i`, parameter names,
//! declared tensors `Head(a1, .., an)` and the built-in `delta[<space>](a, b)`;
//! an argument is `leg(k)`, `leg(k, n)` or `sum(n)` (`k, n >= 1`). The reader
//! expands it EXACTLY into a sum of terms `coef x (parameter monomial) x
//! (factors in written order)`: `/` only by a non-zero constant of `Q(i)`,
//! `^` only a non-negative integer power of a constant or of a monomial of
//! parameters. Terms with the same monomial and the same factors in the same
//! order are merged (first occurrence kept), zero terms dropped; nothing else
//! (no commutation, no relabelling: that is the canonical form's,
//! [`super::canon`]). Anything outside the grammar is refused by name.
//!
//! The canonical print [`Network::to_text`] reads back to the same value of
//! [`Network`] (print -> parse is the identity).

use std::collections::BTreeMap;
use std::fmt;

use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;

use super::{Qi, Refusal, RefusalKind};

/// Names that the grammar reserves: never a declared name.
pub const RESERVED_NAMES: &[&str] = &["i", "I", "leg", "sum", "delta", "lab"];

/// Whether `name` is a name of the grammar: `[A-Za-z_][A-Za-z0-9_.]*`
/// (dotted names allowed, as fragment 1's `G.A`), not reserved.
pub fn is_valid_name(name: &str) -> bool {
    let mut chars = name.chars();
    let Some(first) = chars.next() else {
        return false;
    };
    (first.is_ascii_alphabetic() || first == '_')
        && chars.all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '.')
        && !RESERVED_NAMES.contains(&name)
}

/// The head of a factor.
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Head {
    /// A declared tensor.
    Tensor(String),
    /// The built-in `delta[<space>](a, b)`: `a` a slot of the space, `b` one
    /// of its dual.
    Delta(String),
}

/// An argument of a factor.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Arg {
    /// `leg(k)` (`nth: None`) or `leg(k, n)`: leg `k`'s slot (the `n`-th of
    /// them) in the space the tensor slot names; one-based.
    Leg {
        /// The leg, one-based.
        leg: u32,
        /// The ordinal among the leg's slots of that space, one-based.
        nth: Option<u32>,
    },
    /// `sum(n)`: a label summed inside the product.
    Sum(u32),
}

/// One factor: a declared tensor or the built-in delta with its arguments.
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Factor {
    /// The head.
    pub head: Head,
    /// The arguments in slot order.
    pub args: Vec<Arg>,
}

/// A monomial of named parameters: name -> power (`>= 1`).
pub type Monomial = BTreeMap<String, u32>;

/// One term: `coef x params x factors` (factors in written order).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Term {
    /// The exact coefficient.
    pub coef: Qi,
    /// The parameter monomial (insertion rows).
    pub params: Monomial,
    /// The factors in written order.
    pub factors: Vec<Factor>,
}

/// A network: a sum of terms (no zero term, no two terms with the same
/// monomial and factors).
#[derive(Clone, Debug, PartialEq, Eq, Hash, Default)]
pub struct Network {
    /// The terms in written order.
    pub terms: Vec<Term>,
}

impl fmt::Display for Arg {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Arg::Leg { leg, nth: None } => write!(f, "leg({leg})"),
            Arg::Leg { leg, nth: Some(n) } => write!(f, "leg({leg},{n})"),
            Arg::Sum(n) => write!(f, "sum({n})"),
        }
    }
}

impl fmt::Display for Factor {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.head {
            Head::Tensor(name) => write!(f, "{name}(")?,
            Head::Delta(space) => write!(f, "delta[{space}](")?,
        }
        for (k, a) in self.args.iter().enumerate() {
            if k > 0 {
                f.write_str(",")?;
            }
            write!(f, "{a}")?;
        }
        f.write_str(")")
    }
}

impl Term {
    fn body(&self) -> String {
        let mut parts: Vec<String> = self
            .params
            .iter()
            .map(|(p, k)| {
                if *k == 1 {
                    p.clone()
                } else {
                    format!("{p}^{k}")
                }
            })
            .collect();
        parts.extend(self.factors.iter().map(|f| f.to_string()));
        parts.join("*")
    }

    fn leading_text(coef: &Qi, body: &str) -> String {
        if body.is_empty() {
            coef.to_text()
        } else if coef.is_one() {
            body.to_owned()
        } else if coef.neg().is_one() {
            format!("-{body}")
        } else {
            format!("{}*{body}", coef.to_text())
        }
    }
}

impl Network {
    /// The canonical print (terms joined by ` + ` / ` - `; `0` for no term).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::index_model::Network;
    ///
    /// let n = Network::parse("2*delta[W.A](leg(1),leg(2))*delta[W.A](leg(3),leg(4)) - delta[W.A](leg(1),leg(3))*delta[W.A](leg(2),leg(4))").unwrap();
    /// assert_eq!(Network::parse(&n.to_text()).unwrap(), n);
    /// assert_eq!(Network::parse("c1^2*(TW(leg(1),sum(1),sum(2))*TW(leg(2),sum(2),sum(1)))").unwrap().to_text(),
    ///            "c1^2*TW(leg(1),sum(1),sum(2))*TW(leg(2),sum(2),sum(1))");
    /// ```
    pub fn to_text(&self) -> String {
        let mut out = String::new();
        for (k, t) in self.terms.iter().enumerate() {
            let body = t.body();
            if k == 0 {
                out.push_str(&Term::leading_text(&t.coef, &body));
                continue;
            }
            let negative = if t.coef.im.is_zero() {
                t.coef.re.is_negative()
            } else {
                t.coef.re.is_zero() && t.coef.im.is_negative()
            };
            if negative {
                out.push_str(" - ");
                out.push_str(&Term::leading_text(&t.coef.neg(), &body));
            } else {
                out.push_str(" + ");
                out.push_str(&Term::leading_text(&t.coef, &body));
            }
        }
        if out.is_empty() {
            out.push('0');
        }
        out
    }

    /// Reads a network of the grammar; refuses anything outside it by name.
    pub fn parse(text: &str) -> Result<Self, Refusal> {
        let ast = Parser::new(text).parse_all()?;
        let terms = expand(&ast, text)?;
        Ok(Network {
            terms: normalise(terms),
        })
    }

    /// Whether the network has no term.
    pub fn is_empty(&self) -> bool {
        self.terms.is_empty()
    }
}

impl fmt::Display for Network {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.to_text())
    }
}

/// Merges terms with equal monomial and factors (first occurrence kept) and
/// drops zero terms.
pub(crate) fn normalise(terms: Vec<Term>) -> Vec<Term> {
    let mut out: Vec<Term> = Vec::with_capacity(terms.len());
    let mut index: std::collections::HashMap<(Monomial, Vec<Factor>), usize> =
        std::collections::HashMap::new();
    for t in terms {
        let key = (t.params.clone(), t.factors.clone());
        match index.get(&key) {
            Some(&k) => out[k].coef = out[k].coef.add(&t.coef),
            None => {
                index.insert(key, out.len());
                out.push(t);
            }
        }
    }
    out.retain(|t| !t.coef.is_zero());
    out
}

/// Reads a constant of the grammar (numbers, `i`, `+ - * / ^`, parentheses).
pub(crate) fn parse_constant(text: &str) -> Result<Qi, Refusal> {
    let ast = Parser::new(text).parse_all()?;
    let terms = expand(&ast, text)?;
    constant_of(&terms).ok_or_else(|| {
        Refusal::new(
            RefusalKind::NetworkSyntax,
            format!("{text:?}: not a constant of Q(i)"),
        )
    })
}

fn constant_of(terms: &[Term]) -> Option<Qi> {
    let mut c = Qi::zero();
    for t in terms {
        if !t.params.is_empty() || !t.factors.is_empty() {
            return None;
        }
        c = c.add(&t.coef);
    }
    Some(c)
}

#[derive(Clone, Debug)]
enum Ast {
    Num(Integer),
    I,
    Name(String),
    Factor(Factor),
    Neg(Box<Ast>),
    Add(Box<Ast>, Box<Ast>),
    Sub(Box<Ast>, Box<Ast>),
    Mul(Box<Ast>, Box<Ast>),
    Div(Box<Ast>, Box<Ast>),
    Pow(Box<Ast>, u32),
}

struct Parser<'a> {
    text: &'a str,
    chars: Vec<char>,
    pos: usize,
}

impl<'a> Parser<'a> {
    fn new(text: &'a str) -> Self {
        Self {
            text,
            chars: text.chars().collect(),
            pos: 0,
        }
    }

    fn refuse(&self, kind: RefusalKind, what: &str) -> Refusal {
        Refusal::new(
            kind,
            format!("{:?} at character {}: {what}", self.text, self.pos),
        )
    }

    fn skip_ws(&mut self) {
        while self
            .chars
            .get(self.pos)
            .is_some_and(|c| matches!(c, ' ' | '\t' | '\n' | '\r'))
        {
            self.pos += 1;
        }
    }

    fn peek(&mut self) -> Option<char> {
        self.skip_ws();
        self.chars.get(self.pos).copied()
    }

    fn expect(&mut self, c: char) -> Result<(), Refusal> {
        if self.peek() == Some(c) {
            self.pos += 1;
            Ok(())
        } else {
            Err(self.refuse(RefusalKind::NetworkSyntax, &format!("expected '{c}'")))
        }
    }

    fn parse_all(mut self) -> Result<Ast, Refusal> {
        if self.peek().is_none() {
            return Err(self.refuse(RefusalKind::NetworkSyntax, "empty expression"));
        }
        let e = self.expr()?;
        if self.peek().is_some() {
            return Err(self.refuse(RefusalKind::NetworkSyntax, "trailing input"));
        }
        Ok(e)
    }

    fn expr(&mut self) -> Result<Ast, Refusal> {
        let mut left = self.term()?;
        loop {
            match self.peek() {
                Some('+') => {
                    self.pos += 1;
                    let right = self.term()?;
                    left = Ast::Add(Box::new(left), Box::new(right));
                }
                Some('-') => {
                    self.pos += 1;
                    let right = self.term()?;
                    left = Ast::Sub(Box::new(left), Box::new(right));
                }
                _ => return Ok(left),
            }
        }
    }

    fn term(&mut self) -> Result<Ast, Refusal> {
        let mut left = self.unary()?;
        loop {
            match self.peek() {
                Some('*') => {
                    self.pos += 1;
                    let right = self.unary()?;
                    left = Ast::Mul(Box::new(left), Box::new(right));
                }
                Some('/') => {
                    self.pos += 1;
                    let right = self.unary()?;
                    left = Ast::Div(Box::new(left), Box::new(right));
                }
                _ => return Ok(left),
            }
        }
    }

    fn unary(&mut self) -> Result<Ast, Refusal> {
        match self.peek() {
            Some('-') => {
                self.pos += 1;
                Ok(Ast::Neg(Box::new(self.unary()?)))
            }
            Some('+') => {
                self.pos += 1;
                self.unary()
            }
            _ => self.power(),
        }
    }

    fn power(&mut self) -> Result<Ast, Refusal> {
        let base = self.atom()?;
        if self.peek() == Some('^') {
            self.pos += 1;
            let parenthesised = self.peek() == Some('(');
            if parenthesised {
                self.pos += 1;
            }
            if !self.peek().is_some_and(|c| c.is_ascii_digit()) {
                return Err(self.refuse(
                    RefusalKind::NetworkPower,
                    "an exponent is a non-negative integer literal",
                ));
            }
            let e = self.integer()?;
            if parenthesised {
                self.expect(')')?;
            }
            let e = e
                .to_i64()
                .and_then(|e| u32::try_from(e).ok())
                .ok_or_else(|| self.refuse(RefusalKind::NetworkPower, "exponent out of range"))?;
            if self.peek() == Some('^') {
                return Err(self.refuse(RefusalKind::NetworkPower, "a power of a power"));
            }
            return Ok(Ast::Pow(Box::new(base), e));
        }
        Ok(base)
    }

    fn integer(&mut self) -> Result<Integer, Refusal> {
        self.skip_ws();
        let start = self.pos;
        while self.chars.get(self.pos).is_some_and(|c| c.is_ascii_digit()) {
            self.pos += 1;
        }
        if start == self.pos {
            return Err(self.refuse(RefusalKind::NetworkSyntax, "expected an integer"));
        }
        if self
            .chars
            .get(self.pos)
            .is_some_and(|c| c.is_ascii_alphabetic() || *c == '.' || *c == '_')
        {
            return Err(self.refuse(
                RefusalKind::NetworkSyntax,
                "a number is a decimal integer (no decimal point, exponent or suffix)",
            ));
        }
        let digits: String = self.chars[start..self.pos].iter().collect();
        digits
            .parse::<Integer>()
            .map_err(|_| self.refuse(RefusalKind::NetworkSyntax, "bad integer"))
    }

    fn small(&mut self) -> Result<u32, Refusal> {
        let n = self.integer()?;
        match n.to_i64().and_then(|n| u32::try_from(n).ok()) {
            Some(n) if n >= 1 => Ok(n),
            _ => Err(self.refuse(
                RefusalKind::NetworkArgument,
                "a leg, ordinal or summed label is an integer >= 1",
            )),
        }
    }

    fn name(&mut self) -> String {
        self.skip_ws();
        let start = self.pos;
        while self
            .chars
            .get(self.pos)
            .is_some_and(|c| c.is_ascii_alphanumeric() || *c == '_' || *c == '.')
        {
            self.pos += 1;
        }
        self.chars[start..self.pos].iter().collect()
    }

    fn atom(&mut self) -> Result<Ast, Refusal> {
        let Some(c) = self.peek() else {
            return Err(self.refuse(RefusalKind::NetworkSyntax, "unexpected end"));
        };
        match c {
            '(' => {
                self.pos += 1;
                let e = self.expr()?;
                self.expect(')')?;
                Ok(e)
            }
            '0'..='9' => Ok(Ast::Num(self.integer()?)),
            c if c.is_ascii_alphabetic() || c == '_' => {
                let name = self.name();
                match name.as_str() {
                    "i" => {
                        if self.peek() == Some('(') {
                            return Err(self.refuse(
                                RefusalKind::NetworkReservedHead,
                                "`i` is the imaginary unit, not a head",
                            ));
                        }
                        Ok(Ast::I)
                    }
                    "I" => Err(self.refuse(
                        RefusalKind::ImaginaryUnitToken,
                        "the imaginary unit is written `i` only",
                    )),
                    "delta" => {
                        if self.peek() != Some('[') {
                            return Err(self.refuse(
                                RefusalKind::NetworkReservedHead,
                                "`delta` is written delta[<space>](a, b)",
                            ));
                        }
                        self.pos += 1;
                        let space = self.name();
                        if !is_valid_name(&space) {
                            return Err(self.refuse(
                                RefusalKind::NetworkSyntax,
                                "the space of a delta is a name",
                            ));
                        }
                        self.expect(']')?;
                        let args = self.call_args()?;
                        Ok(Ast::Factor(Factor {
                            head: Head::Delta(space),
                            args,
                        }))
                    }
                    "leg" | "sum" | "lab" => Err(self.refuse(
                        RefusalKind::NetworkReservedHead,
                        &format!("`{name}` stands only as an argument of a factor"),
                    )),
                    _ => {
                        if !is_valid_name(&name) {
                            return Err(self.refuse(RefusalKind::NetworkSyntax, "bad name"));
                        }
                        if self.peek() == Some('(') {
                            let args = self.call_args()?;
                            Ok(Ast::Factor(Factor {
                                head: Head::Tensor(name),
                                args,
                            }))
                        } else {
                            Ok(Ast::Name(name))
                        }
                    }
                }
            }
            '\u{1D456}' => Err(self.refuse(
                RefusalKind::ImaginaryUnitToken,
                "the imaginary unit is written `i` only",
            )),
            _ => Err(self.refuse(
                RefusalKind::NetworkSyntax,
                &format!("unexpected character {c:?}"),
            )),
        }
    }

    fn call_args(&mut self) -> Result<Vec<Arg>, Refusal> {
        self.expect('(')?;
        let mut args = Vec::new();
        if self.peek() == Some(')') {
            self.pos += 1;
            return Ok(args);
        }
        loop {
            let name = self.name();
            let arg = match name.as_str() {
                "leg" => {
                    self.expect('(')?;
                    let leg = self.small()?;
                    let nth = if self.peek() == Some(',') {
                        self.pos += 1;
                        Some(self.small()?)
                    } else {
                        None
                    };
                    self.expect(')')?;
                    Arg::Leg { leg, nth }
                }
                "sum" => {
                    self.expect('(')?;
                    let n = self.small()?;
                    self.expect(')')?;
                    Arg::Sum(n)
                }
                _ => {
                    return Err(self.refuse(
                        RefusalKind::NetworkArgument,
                        "an argument is leg(k), leg(k, n) or sum(n)",
                    ));
                }
            };
            args.push(arg);
            match self.peek() {
                Some(',') => self.pos += 1,
                Some(')') => {
                    self.pos += 1;
                    return Ok(args);
                }
                _ => return Err(self.refuse(RefusalKind::NetworkSyntax, "expected ',' or ')'")),
            }
        }
    }
}

fn constant_term(c: Qi) -> Term {
    Term {
        coef: c,
        params: Monomial::new(),
        factors: Vec::new(),
    }
}

fn expand(ast: &Ast, text: &str) -> Result<Vec<Term>, Refusal> {
    Ok(match ast {
        Ast::Num(n) => vec![constant_term(Qi::real(Rational::from(n.clone())))],
        Ast::I => vec![constant_term(Qi::i())],
        Ast::Name(p) => vec![Term {
            coef: Qi::one(),
            params: Monomial::from([(p.clone(), 1)]),
            factors: Vec::new(),
        }],
        Ast::Factor(f) => vec![Term {
            coef: Qi::one(),
            params: Monomial::new(),
            factors: vec![f.clone()],
        }],
        Ast::Neg(a) => expand(a, text)?
            .into_iter()
            .map(|mut t| {
                t.coef = t.coef.neg();
                t
            })
            .collect(),
        Ast::Add(a, b) => {
            let mut v = expand(a, text)?;
            v.extend(expand(b, text)?);
            v
        }
        Ast::Sub(a, b) => {
            let mut v = expand(a, text)?;
            v.extend(expand(b, text)?.into_iter().map(|mut t| {
                t.coef = t.coef.neg();
                t
            }));
            v
        }
        Ast::Mul(a, b) => {
            let (x, y) = (expand(a, text)?, expand(b, text)?);
            let mut v = Vec::with_capacity(x.len() * y.len());
            for s in &x {
                for t in &y {
                    let mut params = s.params.clone();
                    for (p, k) in &t.params {
                        *params.entry(p.clone()).or_insert(0) += k;
                    }
                    let mut factors = s.factors.clone();
                    factors.extend(t.factors.iter().cloned());
                    v.push(Term {
                        coef: s.coef.mul(&t.coef),
                        params,
                        factors,
                    });
                }
            }
            v
        }
        Ast::Div(a, b) => {
            let d = expand(b, text)?;
            let Some(c) = constant_of(&d) else {
                return Err(Refusal::new(
                    RefusalKind::NetworkDivision,
                    format!("{text:?}: a divisor is a constant of Q(i)"),
                ));
            };
            let Some(inv) = c.inv() else {
                return Err(Refusal::new(
                    RefusalKind::NetworkZeroDenominator,
                    format!("{text:?}: zero denominator"),
                ));
            };
            expand(a, text)?
                .into_iter()
                .map(|mut t| {
                    t.coef = t.coef.mul(&inv);
                    t
                })
                .collect()
        }
        Ast::Pow(a, e) => {
            let x = expand(a, text)?;
            if let Some(c) = constant_of(&x) {
                vec![constant_term(c.pow(*e))]
            } else if *e == 0 {
                // a parameter written to the power 0 stands in the row without counting: refused
                // (fail closed)
                return Err(Refusal::new(
                    RefusalKind::NetworkPower,
                    format!("{text:?}: a parameter to the power 0"),
                ));
            } else if x.len() == 1 && x[0].factors.is_empty() {
                let t = &x[0];
                vec![Term {
                    coef: t.coef.pow(*e),
                    params: t.params.iter().map(|(p, k)| (p.clone(), k * e)).collect(),
                    factors: Vec::new(),
                }]
            } else {
                return Err(Refusal::new(
                    RefusalKind::NetworkPower,
                    format!(
                        "{text:?}: a power is of a constant or of a monomial of parameters (never of a tensor, a delta or a sum)"
                    ),
                ));
            }
        }
    })
}
