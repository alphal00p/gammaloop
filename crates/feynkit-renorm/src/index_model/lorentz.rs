//! Format 2's Lorentz-Dirac structures, read by our own parser for the two levels of check and the momentum degree.
//!
//! A structure is an expression over `+ - * / ^` and parentheses of numbers
//! and calls. Heads: [`super::LORENTZ_SCHEMA_HEADS`] at the level `schema`
//! (format 2's lowered heads, `C` with two arguments a declared reserved head),
//! [`super::LORENTZ_RUNNABLE_HEADS`] at the level `run`. Index arguments:
//! `idx(shift, leg)`, `dummy(n)` or a non-zero integer, wrapped at most once
//! in `Bar(..)` or `Hat(..)` and only at a Lorentz position
//! (`feynkit_model::IndexSpace`). Anything else is refused by name.
//!
//! # The Levi-Civita vertex at the level `run`
//!
//! `Epsilon` (the file's tensor, `Epsilon = file_sign() eps` with `eps^{0123} = +1`,
//! `feynkit_model::levi_civita`) is runnable in ONE qualified form only, checked on every product term of the
//! expanded structure as written ([`check_levi_civita`]): at most one `Epsilon` per term, as a factor (never in a
//! denominator, an exponent or under a power of a call that is not an integer literal from 1 to 4: a zero power
//! would hide its base); each of its four indices `Bar(idx(1, leg))` with `leg` a vector leg (spin 3) of the rule,
//! or `Bar(dummy(n))` (`n >= 1`), no label twice in the tensor; an open label of the tensor occurs nowhere else in
//! the term; a dummy of the tensor occurs exactly once more in the term, and there in a barred slot
//! (`P(Bar(dummy(n)), k)`, a barred metric, ...), so the contraction is four-dimensional and its metric `(+,-,-,-)`
//! carries no further sign. Beside the tensor the term holds only calls EVERY reader of the vertex takes (the
//! generator's four-dimensional and split lowering, `model_values`, `rules_min`, `dirac_basis`): `P(index, leg)`
//! with a leg of the rule, `Metric` between two indices written alike, `Gamma`, `Gamma5`, `ProjM`, `ProjP` and
//! `Identity`, every open index slot 1 of a leg that has it (Lorentz on a vector, spinor on a fermion leg, by the
//! spins of the rule's particles). The generator lowers that form to a `mink(4)` tensor (`file_sign() /
//! idenso_factor()` times Idenso's) and the engine evaluates it; the value tests of the lowering and of the readers
//! are in this crate's and the generator's tests. Every other form (a hatted or full index, a bare integer, two
//! tensors in one term, `IdentityL`, `PSlash`, `P` without its leg, a mixed metric, ...) is refused by name
//! (`not_runnable_epsilon`) with the condition it fails.

use super::{LORENTZ_RUNNABLE_HEADS, LORENTZ_SCHEMA_HEADS, Refusal, RefusalKind};

/// The head of the file's Levi-Civita tensor in a Lorentz structure.
const LEVI_CIVITA_HEAD: &str = "Epsilon";

/// The level of a check.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum LorentzLevel {
    /// `validate`: format 2's grammar.
    Schema,
    /// `admit_for_run`: the closed list the BMHV engine evaluates.
    Run,
}

#[derive(Clone, Debug, PartialEq)]
enum L {
    Num(String),
    Name(String),
    Call(String, Vec<L>),
    Neg(Box<L>),
    Add(Box<L>, Box<L>),
    Sub(Box<L>, Box<L>),
    Mul(Box<L>, Box<L>),
    Div(Box<L>, Box<L>),
    Pow(Box<L>, Box<L>),
}

struct P<'a> {
    text: &'a str,
    c: Vec<char>,
    i: usize,
}

impl P<'_> {
    fn err(&self, what: &str) -> Refusal {
        Refusal::new(
            RefusalKind::LorentzSyntax,
            format!("{:?} at character {}: {what}", self.text, self.i),
        )
    }
    fn peek(&mut self) -> Option<char> {
        while self.c.get(self.i).is_some_and(|c| c.is_whitespace()) {
            self.i += 1;
        }
        self.c.get(self.i).copied()
    }
    fn expr(&mut self) -> Result<L, Refusal> {
        let mut l = self.term()?;
        loop {
            match self.peek() {
                Some('+') => {
                    self.i += 1;
                    l = L::Add(Box::new(l), Box::new(self.term()?));
                }
                Some('-') => {
                    self.i += 1;
                    l = L::Sub(Box::new(l), Box::new(self.term()?));
                }
                _ => return Ok(l),
            }
        }
    }
    fn term(&mut self) -> Result<L, Refusal> {
        let mut l = self.unary()?;
        loop {
            match self.peek() {
                Some('*') => {
                    self.i += 1;
                    l = L::Mul(Box::new(l), Box::new(self.unary()?));
                }
                Some('/') => {
                    self.i += 1;
                    l = L::Div(Box::new(l), Box::new(self.unary()?));
                }
                _ => return Ok(l),
            }
        }
    }
    fn unary(&mut self) -> Result<L, Refusal> {
        match self.peek() {
            Some('-') => {
                self.i += 1;
                Ok(L::Neg(Box::new(self.unary()?)))
            }
            Some('+') => {
                self.i += 1;
                self.unary()
            }
            _ => {
                let base = self.atom()?;
                if self.peek() == Some('^') {
                    self.i += 1;
                    let e = self.unary()?;
                    return Ok(L::Pow(Box::new(base), Box::new(e)));
                }
                Ok(base)
            }
        }
    }
    fn atom(&mut self) -> Result<L, Refusal> {
        match self.peek() {
            Some('(') => {
                self.i += 1;
                let e = self.expr()?;
                if self.peek() != Some(')') {
                    return Err(self.err("expected ')'"));
                }
                self.i += 1;
                Ok(e)
            }
            Some(c) if c.is_ascii_digit() => {
                let s = self.i;
                while self
                    .c
                    .get(self.i)
                    .is_some_and(|c| c.is_ascii_digit() || *c == '.')
                {
                    self.i += 1;
                }
                Ok(L::Num(self.c[s..self.i].iter().collect()))
            }
            Some(c) if c.is_ascii_alphabetic() || c == '_' => {
                let s = self.i;
                while self
                    .c
                    .get(self.i)
                    .is_some_and(|c| c.is_ascii_alphanumeric() || *c == '_')
                {
                    self.i += 1;
                }
                let name: String = self.c[s..self.i].iter().collect();
                if self.peek() == Some('(') {
                    self.i += 1;
                    let mut args = Vec::new();
                    if self.peek() == Some(')') {
                        self.i += 1;
                        return Ok(L::Call(name, args));
                    }
                    loop {
                        args.push(self.expr()?);
                        match self.peek() {
                            Some(',') => self.i += 1,
                            Some(')') => {
                                self.i += 1;
                                return Ok(L::Call(name, args));
                            }
                            _ => return Err(self.err("expected ',' or ')'")),
                        }
                    }
                }
                Ok(L::Name(name))
            }
            Some(c) => Err(self.err(&format!("unexpected character {c:?}"))),
            None => Err(self.err("unexpected end")),
        }
    }
}

fn parse(text: &str) -> Result<L, Refusal> {
    let mut p = P {
        text,
        c: text.chars().collect(),
        i: 0,
    };
    let e = p.expr()?;
    if p.peek().is_some() {
        return Err(p.err("trailing input"));
    }
    Ok(e)
}

#[derive(Clone, Copy, PartialEq)]
enum Pos {
    Lorentz,
    Spinor,
    Leg,
}

fn positions(head: &str, n: usize) -> Vec<Pos> {
    use Pos::*;
    match head {
        "Metric" | "IdentityL" => vec![Lorentz, Lorentz],
        "Identity" | "Gamma5" | "ProjM" | "ProjP" | "C" => vec![Spinor, Spinor],
        "Gamma" => vec![Lorentz, Spinor, Spinor],
        "Sigma" => vec![Lorentz, Lorentz, Spinor, Spinor],
        "PSlash" => vec![Spinor, Spinor, Leg],
        LEVI_CIVITA_HEAD => vec![Lorentz; 4],
        "P" if n == 1 => vec![Lorentz],
        "P" => vec![Lorentz, Leg],
        _ => Vec::new(),
    }
}

fn int_literal(x: &L) -> bool {
    match x {
        L::Num(s) => s.bytes().all(|b| b.is_ascii_digit()),
        L::Neg(a) => matches!(&**a, L::Num(s) if s.bytes().all(|b| b.is_ascii_digit())),
        _ => false,
    }
}

fn check_index(x: &L, pos: Pos, level: LorentzLevel, ctx: &str) -> Result<(), Refusal> {
    let bad = |what: &str| Refusal::new(RefusalKind::LorentzIndex, format!("{ctx}: {what}"));
    match pos {
        Pos::Leg => {
            if !matches!(x, L::Num(s) if s.bytes().all(|b| b.is_ascii_digit())) {
                return Err(bad("a momentum leg is a positive integer"));
            }
            Ok(())
        }
        Pos::Lorentz | Pos::Spinor => {
            let inner = match x {
                L::Call(h, a) if (h == "Bar" || h == "Hat") => {
                    if pos == Pos::Spinor {
                        return Err(bad("Bar/Hat stands only at a Lorentz position"));
                    }
                    if a.len() != 1 {
                        return Err(bad("Bar/Hat takes one index"));
                    }
                    &a[0]
                }
                other => other,
            };
            match inner {
                L::Call(h, a) if h == "idx" => {
                    if a.len() == 2 && a.iter().all(int_literal) {
                        Ok(())
                    } else {
                        Err(bad("idx(shift, leg) takes two integers"))
                    }
                }
                L::Call(h, a) if h == "dummy" => {
                    if a.len() == 1 && int_literal(&a[0]) {
                        Ok(())
                    } else {
                        Err(bad("dummy(n) takes one integer"))
                    }
                }
                x if int_literal(x) && !matches!(x, L::Num(s) if s.bytes().all(|b| b == b'0')) => {
                    // the schema admits format 2's bare integer index; a run refuses it
                    if level == LorentzLevel::Run {
                        return Err(Refusal::new(
                            RefusalKind::NotRunnableIndex,
                            format!(
                                "{ctx}: not runnable: bare integer Lorentz indices are not exercised by any model of this project; write idx / dummy"
                            ),
                        ));
                    }
                    Ok(())
                }
                _ => Err(bad(
                    "an index is idx(shift, leg), dummy(n) or a non-zero integer",
                )),
            }
        }
    }
}

fn walk(x: &L, level: LorentzLevel, ctx: &str) -> Result<(), Refusal> {
    match x {
        L::Num(_) => Ok(()),
        L::Name(n) => Err(Refusal::new(
            match level {
                LorentzLevel::Schema => RefusalKind::LorentzHead,
                LorentzLevel::Run => RefusalKind::NotRunnableHead,
            },
            format!(
                "{ctx}: bare symbol {n:?} (a Lorentz structure holds numbers and the listed heads only)"
            ),
        )),
        L::Neg(a) => walk(a, level, ctx),
        L::Add(a, b) | L::Sub(a, b) | L::Mul(a, b) | L::Div(a, b) | L::Pow(a, b) => {
            walk(a, level, ctx)?;
            walk(b, level, ctx)
        }
        L::Call(head, args) => {
            let schema = LORENTZ_SCHEMA_HEADS.iter().find(|(h, _)| h == head);
            let Some((_, arities)) = schema else {
                return Err(Refusal::new(
                    match level {
                        LorentzLevel::Schema => RefusalKind::LorentzHead,
                        LorentzLevel::Run => RefusalKind::NotRunnableHead,
                    },
                    format!(
                        "{ctx}: head {head:?} is outside format 2's lowered Lorentz-Dirac heads (list derived at {})",
                        super::LORENTZ_LIST_COMMIT
                    ),
                ));
            };
            if !arities.contains(&args.len()) {
                return Err(Refusal::new(
                    RefusalKind::LorentzArity,
                    format!(
                        "{ctx}: {head} with {} arguments (expected {arities:?})",
                        args.len()
                    ),
                ));
            }
            for (a, pos) in args.iter().zip(positions(head, args.len())) {
                check_index(a, pos, level, &format!("{ctx}: {head}"))?;
            }
            if level == LorentzLevel::Run {
                if head == "C" {
                    return Err(Refusal::new(
                        RefusalKind::NotRunnableC,
                        format!("{ctx}: not runnable: fermion flow and `C` are not implemented"),
                    ));
                }
                // `Epsilon` is in the runnable list; its qualified form is checked on the whole
                // structure, term by term ([`check_structure`], [`check_levi_civita`])
                if !LORENTZ_RUNNABLE_HEADS.iter().any(|(h, _)| h == head) {
                    return Err(Refusal::new(
                        RefusalKind::NotRunnableHead,
                        format!(
                            "{ctx}: not runnable: head {head:?} is outside the closed list the BMHV engine evaluates (derived at {})",
                            super::LORENTZ_LIST_COMMIT
                        ),
                    ));
                }
            }
            Ok(())
        }
    }
}

/// The most product terms the Levi-Civita rule expands one structure into; more are refused by name.
const MAX_LEVI_CIVITA_TERMS: usize = 4096;

/// The refusal of a Levi-Civita vertex outside the qualified form, with the condition it fails.
fn not_runnable_epsilon(ctx: &str, why: impl std::fmt::Display) -> Refusal {
    Refusal::new(
        RefusalKind::NotRunnableEpsilon,
        format!(
            "{ctx}: not runnable: {why} (a run admits a Levi-Civita vertex only as one Epsilon per product term with four barred indices, each dummy contracted once with a barred slot, beside calls every reader of the vertex takes)"
        ),
    )
}

/// Whether `x` holds a call of `head` at any depth.
fn holds_head(x: &L, head: &str) -> bool {
    match x {
        L::Num(_) | L::Name(_) => false,
        L::Call(h, a) => h == head || a.iter().any(|b| holds_head(b, head)),
        L::Neg(a) => holds_head(a, head),
        L::Add(a, b) | L::Sub(a, b) | L::Mul(a, b) | L::Div(a, b) | L::Pow(a, b) => {
            holds_head(a, head) || holds_head(b, head)
        }
    }
}

/// Whether `x` holds a call at any depth.
fn holds_call(x: &L) -> bool {
    match x {
        L::Num(_) | L::Name(_) => false,
        L::Call(..) => true,
        L::Neg(a) => holds_call(a),
        L::Add(a, b) | L::Sub(a, b) | L::Mul(a, b) | L::Div(a, b) | L::Pow(a, b) => {
            holds_call(a) || holds_call(b)
        }
    }
}

/// The value of an integer literal (`n` or `-n`).
fn int_value(x: &L) -> Option<i64> {
    match x {
        L::Num(s) if s.bytes().all(|b| b.is_ascii_digit()) => s.parse().ok(),
        L::Neg(a) => int_value(a).and_then(i64::checked_neg),
        _ => None,
    }
}

/// The products of every term of `a` with every term of `b`.
fn multiply<'a>(a: &[Vec<&'a L>], b: &[Vec<&'a L>], ctx: &str) -> Result<Vec<Vec<&'a L>>, Refusal> {
    if a.len().saturating_mul(b.len()) > MAX_LEVI_CIVITA_TERMS {
        return Err(not_runnable_epsilon(
            ctx,
            format!("more than {MAX_LEVI_CIVITA_TERMS} product terms"),
        ));
    }
    Ok(a.iter()
        .flat_map(|x| b.iter().map(move |y| x.iter().chain(y).copied().collect()))
        .collect())
}

/// The product terms of a structure, each the list of its calls (numbers dropped): a sum is split, a product
/// multiplied out, a power of a call with an integer literal exponent from 1 to 4 multiplied out. A call in a
/// denominator or in an exponent, or under another power, is refused: the qualified form of a Levi-Civita vertex is
/// a polynomial in its calls. A zero power of a call is refused too: it would drop a base no reader of the vertex
/// is asked about (format 2's parser reads it as 1), so a form the run refuses could hide under it.
fn product_terms<'a>(x: &'a L, ctx: &str) -> Result<Vec<Vec<&'a L>>, Refusal> {
    Ok(match x {
        L::Num(_) | L::Name(_) => vec![Vec::new()],
        L::Call(..) => vec![vec![x]],
        L::Neg(a) => product_terms(a, ctx)?,
        L::Add(a, b) | L::Sub(a, b) => {
            let mut terms = product_terms(a, ctx)?;
            terms.extend(product_terms(b, ctx)?);
            if terms.len() > MAX_LEVI_CIVITA_TERMS {
                return Err(not_runnable_epsilon(
                    ctx,
                    format!("more than {MAX_LEVI_CIVITA_TERMS} product terms"),
                ));
            }
            terms
        }
        L::Mul(a, b) => multiply(&product_terms(a, ctx)?, &product_terms(b, ctx)?, ctx)?,
        L::Div(a, b) => {
            if holds_call(b) {
                return Err(not_runnable_epsilon(ctx, "a call in a denominator"));
            }
            product_terms(a, ctx)?
        }
        L::Pow(a, e) => {
            if holds_call(e) {
                return Err(not_runnable_epsilon(ctx, "a call in an exponent"));
            }
            if !holds_call(a) {
                return Ok(vec![Vec::new()]);
            }
            let k = int_value(e)
                .and_then(|k| usize::try_from(k).ok())
                .filter(|k| (1..=4).contains(k))
                .ok_or_else(|| {
                    not_runnable_epsilon(
                        ctx,
                        "a power of a call whose exponent is not an integer literal from 1 to 4",
                    )
                })?;
            let base = product_terms(a, ctx)?;
            let mut out = vec![Vec::new()];
            for _ in 0..k {
                out = multiply(&out, &base, ctx)?;
            }
            out
        }
    })
}

/// How an index is written: unwrapped (full), `Bar(..)` or `Hat(..)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Wrap {
    Full,
    Bar,
    Hat,
}

/// A label as written: `idx` or `dummy` with its integer operands.
type Label = (&'static str, Vec<i64>);

/// The label of `idx(..)` / `dummy(..)` with integer literal operands.
fn label_of(x: &L) -> Option<Label> {
    let L::Call(head, args) = x else {
        return None;
    };
    let kind = match head.as_str() {
        "idx" => "idx",
        "dummy" => "dummy",
        _ => return None,
    };
    let operands = args.iter().map(int_value).collect::<Option<Vec<_>>>()?;
    Some((kind, operands))
}

/// An index argument as written: its wrapper and its label.
fn index_of(x: &L) -> Option<(Wrap, Label)> {
    match x {
        L::Call(w, inner) if (w == "Bar" || w == "Hat") && inner.len() == 1 => {
            let wrap = if w == "Bar" { Wrap::Bar } else { Wrap::Hat };
            label_of(&inner[0]).map(|l| (wrap, l))
        }
        other => label_of(other).map(|l| (Wrap::Full, l)),
    }
}

/// The text of a label.
fn label_text((kind, operands): &Label) -> String {
    let operands: Vec<String> = operands.iter().map(i64::to_string).collect();
    format!("{kind}({})", operands.join(","))
}

/// The text of an index as written.
fn index_text(wrap: Wrap, label: &Label) -> String {
    match wrap {
        Wrap::Full => label_text(label),
        Wrap::Bar => format!("Bar({})", label_text(label)),
        Wrap::Hat => format!("Hat({})", label_text(label)),
    }
}

/// The spin (format 2's `2s + 1`) of leg `leg` of a rule whose particles have `spins`, when it is a leg of the rule.
fn spin_of(spins: &[i64], leg: i64) -> Option<i64> {
    usize::try_from(leg)
        .ok()
        .and_then(|k| k.checked_sub(1))
        .and_then(|k| spins.get(k))
        .copied()
}

/// Why an open index `label` (`idx(shift, leg)`; `None` for a dummy, or when it fits) written at `pos` does not
/// fit the rule: it is slot 1 (`shift` 1) of a leg of the rule that has such a slot, a Lorentz index on a vector leg
/// (spin 3) and a spinor index on a fermion leg (spin 2). With `spins` unknown only the slot and `leg >= 1` are
/// checked. Every reader of a Levi-Civita vertex reads an open index this way (`model_values` takes slot 1 of the
/// leg's polarisation; `rules_min` and `dirac_basis` refuse another slot).
fn open_slot_misfit(label: &Label, pos: Pos, spins: Option<&[i64]>) -> Option<String> {
    let ("idx", [shift, leg]) = (label.0, label.1.as_slice()) else {
        return None;
    };
    let text = label_text(label);
    if *shift != 1 {
        return Some(format!("{text} is not slot 1 of its leg"));
    }
    let (want, what) = match pos {
        Pos::Lorentz => (3, "a vector (spin 3)"),
        Pos::Spinor => (2, "a fermion (spin 2)"),
        Pos::Leg => return None,
    };
    match (spins, spins.and_then(|s| spin_of(s, *leg))) {
        (None, _) if *leg >= 1 => None,
        (None, _) => Some(format!("{text} is on leg {leg}, not a leg of the rule")),
        (Some(s), None) => Some(format!(
            "{text} is on leg {leg}, not a leg in 1..={}",
            s.len()
        )),
        (Some(_), Some(spin)) if spin != want => Some(format!(
            "{text} is on leg {leg}, of spin {spin}: not {what}"
        )),
        (Some(_), Some(_)) => None,
    }
}

/// The qualified form of index `k` (from 1) of the tensor: `Bar(idx(1, leg))` with `leg` a vector leg of the rule
/// ([`open_slot_misfit`]; `leg >= 1` when the rule is unknown) or `Bar(dummy(n))` with `n >= 1`; else why not.
fn qualified_index(x: &L, k: usize, spins: Option<&[i64]>) -> Result<Label, String> {
    let form = || format!("index {k} of Epsilon is not Bar(idx(1, leg)) or Bar(dummy(n >= 1))");
    let Some((Wrap::Bar, label)) = index_of(x) else {
        return Err(form());
    };
    let fits = match (label.0, label.1.as_slice()) {
        ("idx", [_, _]) => match open_slot_misfit(&label, Pos::Lorentz, spins) {
            Some(why) => Err(format!("index {k} of Epsilon: {why}")),
            None => Ok(()),
        },
        ("dummy", [n]) if *n >= 1 => Ok(()),
        _ => Err(form()),
    };
    fits.map(|()| label)
}

/// The heads every reader of a Levi-Civita vertex takes beside the tensor in its product term (the generator's
/// four-dimensional and split lowering, `model_values`, `rules_min`, `dirac_basis`).
const LEVI_CIVITA_PARTNERS: [&str; 7] = [
    "P", "Metric", "Gamma", "Gamma5", "ProjM", "ProjP", "Identity",
];

/// One call beside the tensor in a product term with `Epsilon`: a head of [`LEVI_CIVITA_PARTNERS`]; `P` with its leg,
/// a leg of the rule; a metric between two indices written alike (both barred, both hatted or both full); every open
/// index fitting the rule ([`open_slot_misfit`]).
fn partner_call(head: &str, args: &[L], ctx: &str, spins: Option<&[i64]>) -> Result<(), Refusal> {
    if !LEVI_CIVITA_PARTNERS.contains(&head) {
        return Err(not_runnable_epsilon(
            ctx,
            format!(
                "{head} in a product term with Epsilon (beside the tensor every reader of the vertex takes only {})",
                LEVI_CIVITA_PARTNERS.join(", ")
            ),
        ));
    }
    if head == "P" {
        let Some(leg) = args.get(1) else {
            return Err(not_runnable_epsilon(
                ctx,
                "P without its leg in a product term with Epsilon (P(index, leg) names the momentum)",
            ));
        };
        let fits = int_value(leg).is_some_and(|k| {
            k >= 1 && spins.is_none_or(|s| usize::try_from(k).is_ok_and(|k| k <= s.len()))
        });
        if !fits {
            let leg = match leg {
                L::Num(s) => s.clone(),
                _ => "(not an integer)".to_owned(),
            };
            let bound =
                spins.map_or_else(|| "1 or more".to_owned(), |s| format!("in 1..={}", s.len()));
            return Err(not_runnable_epsilon(
                ctx,
                format!("P of leg {leg} (a momentum's leg is a leg of the rule, {bound})"),
            ));
        }
    }
    if head == "Metric"
        && let (Some((wa, la)), Some((wb, lb))) = (
            args.first().and_then(index_of),
            args.get(1).and_then(index_of),
        )
        && wa != wb
    {
        return Err(not_runnable_epsilon(
            ctx,
            format!(
                "a metric between {} and {} (two spaces: the split lowering takes a metric of one space only)",
                index_text(wa, &la),
                index_text(wb, &lb)
            ),
        ));
    }
    for (a, pos) in args.iter().zip(positions(head, args.len())) {
        if let Some((_, label)) = index_of(a)
            && let Some(why) = open_slot_misfit(&label, pos, spins)
        {
            return Err(not_runnable_epsilon(ctx, format!("{head}: {why}")));
        }
    }
    Ok(())
}

/// The Levi-Civita rule on every product term of `ast` ([`product_terms`]); `spins`, when known, are the spins of the
/// rule's legs (their number bounds the legs). Returns whether `ast` holds `Epsilon`.
fn levi_civita_terms(ast: &L, ctx: &str, spins: Option<&[i64]>) -> Result<bool, Refusal> {
    if !holds_head(ast, LEVI_CIVITA_HEAD) {
        return Ok(false);
    }
    for term in product_terms(ast, ctx)? {
        let mut tensors = Vec::new();
        for call in &term {
            let L::Call(head, args) = call else {
                continue;
            };
            if head == LEVI_CIVITA_HEAD {
                tensors.push(args.as_slice());
            } else if args.iter().any(|a| holds_head(a, LEVI_CIVITA_HEAD)) {
                return Err(not_runnable_epsilon(
                    ctx,
                    format!("Epsilon inside an argument of {head}"),
                ));
            }
        }
        let args = match tensors.as_slice() {
            [] => continue,
            [args] => *args,
            more => {
                return Err(not_runnable_epsilon(
                    ctx,
                    format!("{} Levi-Civita tensors in one product term", more.len()),
                ));
            }
        };
        if args.len() != 4 {
            return Err(Refusal::new(
                RefusalKind::LorentzArity,
                format!(
                    "{ctx}: Epsilon with {} arguments (expected [4])",
                    args.len()
                ),
            ));
        }
        let mut labels: Vec<Label> = Vec::with_capacity(4);
        for (k, a) in args.iter().enumerate() {
            let label =
                qualified_index(a, k + 1, spins).map_err(|why| not_runnable_epsilon(ctx, why))?;
            if labels.contains(&label) {
                return Err(not_runnable_epsilon(
                    ctx,
                    format!("index {} of Epsilon repeats {}", k + 1, label_text(&label)),
                ));
            }
            labels.push(label);
        }
        // every index form written in the term, each call's arguments in order
        let written: Vec<(Wrap, Label)> = term
            .iter()
            .filter_map(|call| match call {
                L::Call(_, args) => Some(args.iter().filter_map(index_of)),
                _ => None,
            })
            .flatten()
            .collect();
        for label in &labels {
            let at: Vec<Wrap> = written
                .iter()
                .filter(|(_, l)| l == label)
                .map(|(w, _)| *w)
                .collect();
            let fits = if label.0 == "idx" {
                at.len() == 1
            } else {
                at.len() == 2 && at.iter().all(|w| *w == Wrap::Bar)
            };
            if !fits {
                return Err(not_runnable_epsilon(
                    ctx,
                    if label.0 == "idx" {
                        format!(
                            "the open index {} of Epsilon occurs {} times in its product term",
                            label_text(label),
                            at.len()
                        )
                    } else {
                        format!(
                            "the dummy {} of Epsilon is written {:?} in its product term (exactly one other barred slot expected)",
                            label_text(label),
                            at
                        )
                    },
                ));
            }
        }
        // the calls beside the tensor: each one every reader of the vertex takes
        for call in &term {
            if let L::Call(head, args) = call
                && head != LEVI_CIVITA_HEAD
            {
                partner_call(head, args, ctx, spins)?;
            }
        }
    }
    Ok(true)
}

/// The run rule of the Levi-Civita vertex alone, for a structure read with legs of `spins` (format 2's `2s + 1` of a
/// rule's particles in order, or the `spins` of a declaration no rule uses; `None`: the legs are unknown): the
/// structure is parsed and, when it holds `Epsilon`, checked at the level `run` and term by term in the qualified form
/// (the module's documentation). Returns whether it holds `Epsilon`; a structure without the head is not checked
/// further (it keeps the path it has).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::index_model::lorentz::check_levi_civita;
///
/// let (three, four_vectors, ghosts) = (&[3, 3, 3][..], &[3, 3, 3, 3][..], &[3, -1, -1, 3][..]);
/// let file = "P(Bar(dummy(5)),4)*Epsilon(Bar(idx(1,3)),Bar(idx(1,2)),Bar(dummy(5)),Bar(idx(1,1)))";
/// assert_eq!(check_levi_civita(file, "L", Some(four_vectors)), Ok(true));
/// assert_eq!(check_levi_civita("Metric(idx(1,1),idx(1,2))", "L", Some(&[3, 3])), Ok(false));
/// // an open index of leg 4 on a three-leg rule, a hatted index, a dummy contracted with a full slot, two tensors
/// let four = "Epsilon(Bar(idx(1,2)),Bar(idx(1,4)),Bar(idx(1,1)),Bar(idx(1,3)))";
/// assert_eq!(check_levi_civita(four, "L", Some(four_vectors)), Ok(true));
/// assert_eq!(check_levi_civita(four, "L", Some(three)).unwrap_err().name(), "not_runnable_epsilon");
/// let hat = file.replacen("Bar(idx(1,1))", "Hat(idx(1,1))", 1);
/// assert_eq!(check_levi_civita(&hat, "L", Some(four_vectors)).unwrap_err().name(), "not_runnable_epsilon");
/// let full = file.replacen("P(Bar(dummy(5)),4)", "P(dummy(5),4)", 1);
/// assert_eq!(check_levi_civita(&full, "L", Some(four_vectors)).unwrap_err().name(), "not_runnable_epsilon");
/// let two = format!("({file})^2");
/// assert_eq!(check_levi_civita(&two, "L", Some(four_vectors)).unwrap_err().name(), "not_runnable_epsilon");
/// // what every reader takes: an open index of a ghost leg, a momentum of leg 0, a hatted copy under a zero power
/// let ghost = check_levi_civita(file, "L", Some(ghosts)).unwrap_err();
/// assert!(ghost.context.contains("index 1 of Epsilon: idx(1,3) is on leg 3, of spin -1: not a vector"));
/// let zero = file.replacen("P(Bar(dummy(5)),4)", "P(Bar(dummy(5)),0)", 1);
/// assert!(check_levi_civita(&zero, "L", Some(four_vectors)).unwrap_err().context.contains("P of leg 0"));
/// let hidden = format!("({four})*({})^0", four.replacen("Bar(idx(1,4))", "Hat(idx(1,4))", 1));
/// assert!(check_levi_civita(&hidden, "L", Some(four_vectors)).unwrap_err().context.contains("from 1 to 4"));
/// ```
pub fn check_levi_civita(text: &str, ctx: &str, spins: Option<&[i64]>) -> Result<bool, Refusal> {
    if !text.contains(LEVI_CIVITA_HEAD) {
        return Ok(false);
    }
    let ast = parse(text).map_err(|r| Refusal::new(r.kind, format!("{ctx}: {}", r.context)))?;
    if !holds_head(&ast, LEVI_CIVITA_HEAD) {
        return Ok(false);
    }
    walk(&ast, LorentzLevel::Run, ctx)?;
    levi_civita_terms(&ast, ctx, spins)
}

/// Checks one structure at `level`; `ctx` names it in the refusal. At the level `run` a structure that holds
/// `Epsilon` must have the qualified form of the module's documentation (without the legs of a rule: the callers that
/// know the rule add their number and spins, [`check_levi_civita`]).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::index_model::lorentz::{LorentzLevel, check_structure};
///
/// let c = "C(idx(1,1),idx(1,2))*ProjM(idx(1,2),idx(1,3))";
/// assert!(check_structure(c, LorentzLevel::Schema, "L").is_ok());
/// assert_eq!(check_structure(c, LorentzLevel::Run, "L").unwrap_err().name(), "not_runnable_c");
/// assert!(check_structure("Metric(Bar(idx(1,1)),idx(1,2))*P(idx(1,3),1)", LorentzLevel::Run, "L").is_ok());
/// let eps = "P(Bar(dummy(7)),3)*Epsilon(Bar(idx(1,2)),Bar(dummy(7)),Bar(idx(1,1)),Bar(idx(1,3)))";
/// assert!(check_structure(eps, LorentzLevel::Run, "L").is_ok());
/// let full = "Epsilon(idx(1,1),Bar(idx(1,2)),Bar(idx(1,3)),Bar(idx(1,4)))";
/// assert!(check_structure(full, LorentzLevel::Schema, "L").is_ok());
/// assert_eq!(check_structure(full, LorentzLevel::Run, "L").unwrap_err().name(), "not_runnable_epsilon");
/// ```
pub fn check_structure(text: &str, level: LorentzLevel, ctx: &str) -> Result<(), Refusal> {
    let ast = parse(text).map_err(|r| Refusal::new(r.kind, format!("{ctx}: {}", r.context)))?;
    walk(&ast, level, ctx)?;
    if level == LorentzLevel::Run {
        levi_civita_terms(&ast, ctx, None)?;
    }
    Ok(())
}

fn degree(x: &L, ctx: &str) -> Result<u32, Refusal> {
    Ok(match x {
        L::Num(_) | L::Name(_) => 0,
        L::Call(h, _) => u32::from(h == "P" || h == "PSlash"),
        L::Neg(a) => degree(a, ctx)?,
        L::Add(a, b) | L::Sub(a, b) => {
            let (da, db) = (degree(a, ctx)?, degree(b, ctx)?);
            if da != db {
                return Err(Refusal::new(
                    RefusalKind::MomentumHomogeneity,
                    format!("{ctx}: a sum of terms of momentum degree {da} and {db}"),
                ));
            }
            da
        }
        L::Mul(a, b) => degree(a, ctx)? + degree(b, ctx)?,
        L::Div(a, b) => {
            if degree(b, ctx)? != 0 {
                return Err(Refusal::new(
                    RefusalKind::MomentumHomogeneity,
                    format!("{ctx}: a momentum in a denominator"),
                ));
            }
            degree(a, ctx)?
        }
        L::Pow(a, e) => {
            let da = degree(a, ctx)?;
            if da == 0 {
                0
            } else {
                match &**e {
                    L::Num(s) if s.bytes().all(|b| b.is_ascii_digit()) => {
                        da * s.parse::<u32>().map_err(|_| {
                            Refusal::new(
                                RefusalKind::MomentumHomogeneity,
                                format!("{ctx}: bad power"),
                            )
                        })?
                    }
                    _ => {
                        return Err(Refusal::new(
                            RefusalKind::MomentumHomogeneity,
                            format!(
                                "{ctx}: a momentum to a power that is not a non-negative integer"
                            ),
                        ));
                    }
                }
            }
        }
    })
}

/// The momentum degree of a structure as the block counts it (`P`, `PSlash` 1; a sum or difference only of terms of
/// equal degree; a power multiplies; any other head 0).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::index_model::lorentz::momentum_degree;
///
/// assert_eq!(momentum_degree("Metric(idx(1,1),idx(1,2))*P(idx(1,3),1)-Metric(idx(1,1),idx(1,2))*P(idx(1,3),2)", "L").unwrap(), 1);
/// assert_eq!(momentum_degree("Metric(idx(1,1),idx(1,2))+P(idx(1,1),1)*P(idx(1,2),1)", "L").unwrap_err().name(), "momentum_homogeneity");
/// ```
pub fn momentum_degree(text: &str, ctx: &str) -> Result<u32, Refusal> {
    let ast = parse(text).map_err(|r| Refusal::new(r.kind, format!("{ctx}: {}", r.context)))?;
    degree(&ast, ctx)
}
