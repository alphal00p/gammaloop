//! Two insertion-model files compared rule by rule and by value.
//!
//! Record sets of order `L` are read only with the order loop's own
//! insertion model of that order ([`crate::order_loop::records_of_own_model`]).
//! A set made with ANOTHER model file is admitted only when the two files are
//! the same model by value, which this module decides:
//!
//! * the particle tables and the parameter tables must be equal (as data);
//! * the vertex rules are grouped by (operator, particles in leg order): the
//!   split of one vertex into several rules is free, the leg order is not (a
//!   permuted leg order is another group and is refused);
//! * per group: loop order, role and Grassmann order must be equal, and the
//!   vertex `sum_ij color_i lorentz_j coupling_ij` must be equal by value:
//!   every Lorentz and colour product is brought to a canonical form
//!   (momentum conservation `P(mu, n) = -sum_{k<n} P(mu, k)` on the last leg,
//!   `ProjP = (1 + Gamma5) / 2` and `ProjM = (1 - Gamma5) / 2` (the UFO
//!   convention of both writers), every metric contracted, every
//!   `D`-dimensional index split into its barred and hatted parts, the dummy
//!   labels renamed canonically (every permutation tried, the least text
//!   kept), `Metric` symmetric, `f` totally antisymmetric) and the couplings
//!   of equal canonical forms are summed and compared as values (Symbolica,
//!   expanded): their coupling orders (a factor `ord_<NAME>^k` per order)
//!   included. A coupling with a Laurent block is compared by its BLOCK (the
//!   value the record reader substitutes), term by term (`sum_k term_k
//!   eps^k`), and a block that disagrees with the coupling's `expression` by
//!   value is refused, with the rules that use it.
//!
//! LABELS AND OPAQUE HEADS: `dummy(n)` and `idx(n,m)` take POSITIVE integer-literal arguments only (any other is
//! refused `NotInClosedList` naming the label, as by the closed list); the argument of an opaque BMHV head
//! (`bmhv::bar`, `bmhv::hat`) is a label (any other is refused `NotInClosedList` naming the head); a metric
//! contraction carries its label into the argument of an opaque head, as the projector expansion does; a traced dummy
//! an opaque head carries is refused `DanglingDummy`.
//!
//! THE RENAMED LABELS: the canonical form renames exactly two kinds of label, `dummy(n)` and the bare negative integer
//! `-n` (the colour dummies, and any in a Lorentz head's slot). ONE predicate (`is_renamed`) chooses what is renamed
//! AND what is counted: a renamed label that occurs ONCE in a term's Lorentz factors, or once in its colour factors
//! (each kind of text counted alone, so a Lorentz `-n` never pairs with a colour `-n`), after the contraction, is
//! refused `DanglingDummy`, never renamed.
//!
//! A NAME REPEATED within a kind (two particles, parameters, Lorentz structures or couplings of one file with the same
//! name; a vertex rule twice as before) is REFUSED by name before anything is read
//! ([`crate::closed_list::repeated_names`], in the admission), never merged. An internal parameter named like a head
//! its texts use (`sqrt` in `sqrt(x)`) is refused `ReservedSpelling`, never substituted into the head
//! ([`substitute_internals`]).
//!
//! A set made with a SUPERSET model (groups the loop's model does not have)
//! is admitted only by [`admit_records_model`], under the superset rule's three
//! conditions: (i) every rule of the loop's model present and equal by value,
//! (ii) no record of the set uses an extra rule, checked record by record from
//! the vertices of its graph (a record that does not show its rules is
//! refused), (iii) the extra groups named, with their counts and both sha256,
//! in the admission record ([`ModelAdmission`]).
//!
//! Every group that one file has and the other lacks, and every group that
//! differs, is named in the refusal (operator, particles, rule names and the
//! first differing canonical term with both values). Nothing is assumed
//! equal: a term this module cannot bring to its form (more than eight dummy
//! labels, an unreadable structure) is a refusal.

use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write as _,
};

use sha2::{Digest, Sha256};
use symbolica::atom::{Atom, AtomCore};

use crate::{
    closed_list::{
        ReaderRefusal, ReaderRefusalKind, RecordKind, missing_field, required_member, required_text,
    },
    remainders::BstarError,
};

type Result<T> = std::result::Result<T, BstarError>;

/// What this module cannot read is a TYPED refusal ([`ReaderRefusalKind::Unreadable`]), its text unchanged.
fn input(msg: impl Into<String>) -> BstarError {
    BstarError::Refused(ReaderRefusal::unreadable(msg))
}

/// The texts of a vertex rule's list `member` (`color_structures`, `lorentz_structures`): an entry that is null, not a
/// string or `""` is refused by name ([`ReaderRefusalKind::MissingField`]); a missing list is an empty one (a rule's
/// couplings then name a structure that is not there, refused where it is read).
fn rule_texts<'a>(rule: &'a serde_json::Value, member: &str, place: &str) -> Result<Vec<&'a str>> {
    // The list itself is REQUIRED (the loader's `VertexRuleDefinition::color_structures` and `lorentz_structures`,
    // feynkit-model model.rs:246-247, no default): missing or not a list is refused by name (it read as no
    // structures)
    rule[member]
        .as_array()
        .ok_or_else(|| BstarError::Refused(missing_field(place, member, "missing or not a list")))?
        .iter()
        .map(|c| required_text(c, member, place).map_err(BstarError::Refused))
        .collect()
}

/// A refusal of `kind` naming `name`, with its text.
fn refused(
    kind: ReaderRefusalKind,
    name: impl Into<String>,
    text: impl Into<String>,
) -> BstarError {
    BstarError::Refused(ReaderRefusal::new(kind, name, text))
}

/// The typed refusal an error of this module carries (any other error is [`ReaderRefusalKind::Unreadable`], its text
/// unchanged: never a verdict).
fn reader_refusal(e: BstarError) -> ReaderRefusal {
    match e {
        BstarError::Refused(r) => r,
        other => ReaderRefusal::unreadable(other.to_string()),
    }
}

/// The largest number of dummy labels of one term this module canonicalises
/// (every permutation is tried); a term with more is refused.
pub const MAX_DUMMIES: usize = 8;

/// The record of an admission by value: both files, what was compared.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ModelEquivalence {
    /// sha256 of the loop's own model file.
    pub own_sha256: String,
    /// sha256 of the model file of the records.
    pub records_sha256: String,
    /// The two files are the same bytes.
    pub identical: bool,
    /// Vertex rules of the loop's file.
    pub rules_own: usize,
    /// Vertex rules of the records' file.
    pub rules_records: usize,
    /// Groups (operator, particles in leg order) compared by value.
    pub groups: usize,
    /// Canonical terms compared by value.
    pub terms: usize,
    /// Per operator: (rules in the loop's file, rules in the records' file,
    /// groups compared).
    pub by_operator: BTreeMap<String, (usize, usize, usize)>,
    /// Groups whose canonical texts differ and whose exact vertex values are
    /// equal ([`crate::model_values::compare_keys`]): admitted as equal.
    pub equal_by_vertex_value: usize,
    /// Of those, the groups whose coupling orders (the orders both files use) differ, with the order
    /// names: recorded, not a refusal by themselves (coupling orders are not values); the generation's
    /// selection does not read them, but FeynKit matches rules by them when it repairs CP-conjugate
    /// interactions, so a gate with such groups also compares the generated graphs
    /// (`crate::generation_equivalence::compare_generation`).
    pub orders_differ: Vec<String>,
    /// The records' model's rules of the groups of [`ModelEquivalence::orders_differ`].
    pub orders_differ_rules: Vec<String>,
    /// [`crate::closed_list::PI_STATEMENT`] verbatim when either file reads a named indeterminate.
    pub statement: Option<String>,
}

impl ModelEquivalence {
    /// The record as JSON (for run reports).
    pub fn to_json(&self) -> serde_json::Value {
        serde_json::json!({
            "own_sha256": self.own_sha256,
            "records_sha256": self.records_sha256,
            "identical": self.identical,
            "rules_own": self.rules_own,
            "rules_records": self.rules_records,
            "groups": self.groups,
            "terms": self.terms,
            "by_operator": self.by_operator,
            "groups_equal_by_vertex_value_texts_differ": self.equal_by_vertex_value,
            "of_those_coupling_orders_differ": self.orders_differ,
            "rules_whose_coupling_orders_differ": self.orders_differ_rules,
            "statement": self.statement,
        })
    }
}

fn sha256_hex(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .fold(String::new(), |mut s, b| {
            let _ = write!(s, "{b:02x}");
            s
        })
}

// ---------------------------------------------------------------- structures

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum Node {
    Leaf(String),
    Call(String, Vec<Node>),
}

impl std::fmt::Display for Node {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Node::Leaf(s) => f.write_str(s),
            Node::Call(h, a) => {
                write!(f, "{h}(")?;
                for (i, x) in a.iter().enumerate() {
                    if i > 0 {
                        f.write_str(",")?;
                    }
                    write!(f, "{x}")?;
                }
                f.write_str(")")
            }
        }
    }
}

/// A product of calls (`A(x)*B(y,z)*1`) into its factors (`1` dropped).
fn parse_product(text: &str) -> Result<Vec<Node>> {
    let s: Vec<char> = text.chars().filter(|c| !c.is_whitespace()).collect();
    let mut pos = 0;
    fn node(s: &[char], pos: &mut usize, text: &str) -> Result<Node> {
        let start = *pos;
        if *pos < s.len() && s[*pos] == '-' {
            *pos += 1;
        }
        while *pos < s.len() && (s[*pos].is_ascii_alphanumeric() || s[*pos] == '_') {
            *pos += 1;
        }
        // a qualified head `ns::name` (`bmhv::bar`, admitted by the closed list), carried OPAQUE: an
        // unknown factor, no identity applied to it
        while *pos + 2 < s.len()
            && s[*pos] == ':'
            && s[*pos + 1] == ':'
            && (s[*pos + 2].is_ascii_alphabetic() || s[*pos + 2] == '_')
        {
            *pos += 2;
            while *pos < s.len() && (s[*pos].is_ascii_alphanumeric() || s[*pos] == '_') {
                *pos += 1;
            }
        }
        if *pos == start {
            return Err(input(format!(
                "model file: cannot read the structure {text:?}"
            )));
        }
        let tok: String = s[start..*pos].iter().collect();
        if *pos < s.len() && s[*pos] == '(' {
            *pos += 1;
            let mut args = Vec::new();
            loop {
                args.push(node(s, pos, text)?);
                match s.get(*pos) {
                    Some(',') => *pos += 1,
                    Some(')') => {
                        *pos += 1;
                        break;
                    }
                    _ => {
                        return Err(input(format!(
                            "model file: cannot read the structure {text:?}"
                        )));
                    }
                }
            }
            Ok(Node::Call(tok, args))
        } else {
            Ok(Node::Leaf(tok))
        }
    }
    let mut out = Vec::new();
    while pos < s.len() {
        let n = node(&s, &mut pos, text)?;
        check_labels(&n, text)?;
        if n != Node::Leaf("1".into()) {
            out.push(n);
        }
        if pos < s.len() {
            if s[pos] != '*' {
                return Err(input(format!(
                    "model file: cannot read the structure {text:?}"
                )));
            }
            pos += 1;
        }
    }
    Ok(out)
}

/// Every label (`dummy`, `idx`, [`crate::closed_list::LABEL_HEADS`]) of `n` has POSITIVE integer-literal arguments
/// only (the census shape); any other argument is refused by name ([`crate::closed_list::label_refusal`]), so a
/// library caller that does not pass the closed list meets the same refusal. The argument of an opaque head is a label
/// ([`crate::closed_list::opaque_refusal`]).
fn check_labels(n: &Node, text: &str) -> Result<()> {
    if let Node::Call(h, a) = n {
        if crate::closed_list::LABEL_HEADS.contains(&h.as_str()) {
            if !a
                .iter()
                .all(|x| matches!(x, Node::Leaf(l) if crate::closed_list::is_label_integer(l)))
            {
                let args: Vec<String> = a.iter().map(ToString::to_string).collect();
                return Err(BstarError::Refused(crate::closed_list::label_refusal(
                    h,
                    &args.join(","),
                    text,
                )));
            }
        } else {
            if is_opaque(n)
                && !a.iter().all(|x| {
                    matches!(x, Node::Call(l, _) if crate::closed_list::LABEL_HEADS.contains(&l.as_str()))
                })
            {
                let args: Vec<String> = a.iter().map(ToString::to_string).collect();
                return Err(BstarError::Refused(crate::closed_list::opaque_refusal(
                    h,
                    &args.join(","),
                    text,
                )));
            }
            for x in a {
                check_labels(x, text)?;
            }
        }
    }
    Ok(())
}

/// A Lorentz structure as its terms: a structure is a sum of products, each
/// with an optional exact number (`(-1)*A`, `(1/2)*1𝑖*A`); per term the
/// number as coupling text and the factors.
fn structure_terms(text: &str) -> Result<Vec<(Vec<String>, Vec<Node>)>> {
    let mut out = Vec::new();
    for term in crate::rules_min::lorentz::split_top(text, '+') {
        let mut mult = Vec::new();
        let mut rest = Vec::new();
        for f in crate::rules_min::lorentz::split_top(&term, '*') {
            let f = f.trim();
            // An empty factor or term ("", "A+", "A**B") is not the identity "1"
            if f.is_empty() {
                return Err(input(format!(
                    "model file: an empty factor in the structure {text:?} (never read as 1)"
                )));
            }
            // A leading minus is a SIGN, a (-1) in the term's number, the rest read as the factor (`-1*X` read the
            // coefficient -1 as a dummy, refused DanglingDummy "-1"; `-X` read a head "-X", NotComparedByValue)
            let f = match f.strip_prefix('-') {
                Some(r) => {
                    mult.push("(-1)".to_owned());
                    r.trim()
                }
                None => f,
            };
            if f.is_empty() {
                return Err(input(format!(
                    "model file: a lone minus in the structure {text:?}"
                )));
            }
            if f.starts_with('(')
                || f.starts_with(|c: char| c.is_ascii_digit())
                || f.starts_with('𝑖')
            {
                if f != "1" {
                    mult.push(coupling_text(f));
                }
            } else {
                rest.push(f.to_owned());
            }
        }
        let product = if rest.is_empty() {
            "1".to_owned()
        } else {
            rest.join("*")
        };
        out.push((mult, parse_product(&product)?));
    }
    Ok(out)
}

/// The Lorentz slots of the heads that carry Lorentz indices.
fn lorentz_slots(head: &str) -> &'static [usize] {
    match head {
        "P" | "Gamma" => &[0],
        "Metric" => &[0, 1],
        _ => &[],
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Proj {
    Full,
    Bar,
    Hat,
}

fn unwrap_proj(n: &Node) -> (Proj, Node) {
    if let Node::Call(h, a) = n
        && a.len() == 1
    {
        if h == "Bar" {
            return (Proj::Bar, a[0].clone());
        }
        if h == "Hat" {
            return (Proj::Hat, a[0].clone());
        }
    }
    (Proj::Full, n.clone())
}

fn wrap_proj(p: Proj, l: Node) -> Node {
    match p {
        Proj::Full => l,
        Proj::Bar => Node::Call("Bar".into(), vec![l]),
        Proj::Hat => Node::Call("Hat".into(), vec![l]),
    }
}

/// The projection of two projections in sequence (`None`: zero).
fn compose(a: Proj, b: Proj) -> Option<Proj> {
    match (a, b) {
        (Proj::Full, x) | (x, Proj::Full) => Some(x),
        (x, y) if x == y => Some(x),
        _ => None,
    }
}

/// A Lorentz dummy: `dummy(n)` with ONE integer-literal argument (never any call named `dummy`).
fn is_dummy(n: &Node) -> bool {
    matches!(n, Node::Call(h, a) if h == "dummy"
        && a.len() == 1
        && matches!(&a[0], Node::Leaf(x) if crate::closed_list::is_label_integer(x)))
}

/// An OPAQUE head of a Lorentz structure ([`crate::closed_list::RULED_HEADS`]: `bmhv::bar`, `bmhv::hat`): no slot,
/// no identity; its argument is a label.
fn is_opaque(n: &Node) -> bool {
    matches!(n, Node::Call(h, _) if crate::closed_list::RULED_HEADS
        .iter()
        .any(|(k, r, _)| *k == crate::closed_list::Kind::Lorentz && r == h))
}

/// Whether `x` occurs in `n` (`n` itself included).
fn occurs(n: &Node, x: &Node) -> bool {
    n == x || matches!(n, Node::Call(_, a) if a.iter().any(|y| occurs(y, x)))
}

/// A label the canonical form RENAMES, exactly two kinds: `dummy(n)` ([`is_dummy`]) and the bare negative integer
/// `-n` ([`is_colour_dummy`]). [`count_dummies`] and [`collect_dummies`] both use it: what is renamed is counted.
fn is_renamed(n: &Node) -> bool {
    is_dummy(n) || is_colour_dummy(n)
}

/// Every renamed label of `n` ([`is_renamed`]) with its number of occurrences.
fn count_dummies(n: &Node, out: &mut BTreeMap<Node, usize>) {
    if is_renamed(n) {
        *out.entry(n.clone()).or_default() += 1;
        return;
    }
    if let Node::Call(_, a) = n {
        for x in a {
            count_dummies(x, out);
        }
    }
}

fn is_colour_dummy(n: &Node) -> bool {
    matches!(n, Node::Leaf(s) if s.starts_with('-') && s.len() > 1 && s[1..].chars().all(|c| c.is_ascii_digit()))
}

/// One term: a multiplier (factors of an expression) times a product.
#[derive(Clone, Debug)]
struct Term {
    mult: Vec<String>,
    factors: Vec<Node>,
}

/// Momentum conservation on the last leg `n`.
fn momentum_conservation(t: Term, n: usize) -> Vec<Term> {
    let last = Node::Leaf(n.to_string());
    let mut out = vec![Term {
        mult: t.mult.clone(),
        factors: Vec::new(),
    }];
    for f in t.factors {
        match &f {
            Node::Call(h, a) if h == "P" && a.len() == 2 && a[1] == last && n > 1 => {
                let mut next = Vec::new();
                for o in &out {
                    for k in 1..n {
                        let mut m = o.mult.clone();
                        m.push("(-1)".into());
                        let mut fs = o.factors.clone();
                        fs.push(Node::Call(
                            "P".into(),
                            vec![a[0].clone(), Node::Leaf(k.to_string())],
                        ));
                        next.push(Term {
                            mult: m,
                            factors: fs,
                        });
                    }
                }
                out = next;
            }
            _ => {
                for o in &mut out {
                    o.factors.push(f.clone());
                }
            }
        }
    }
    out
}

fn substitute(n: &Node, old: &Node, new: &Node) -> Node {
    if n == old {
        return new.clone();
    }
    match n {
        Node::Call(h, a) if h != "dummy" && h != "idx" => Node::Call(
            h.clone(),
            a.iter().map(|x| substitute(x, old, new)).collect(),
        ),
        _ => n.clone(),
    }
}

/// `ProjP(a, b) = (1(a, b) + Gamma5(a, b)) / 2`, `ProjM(a, b) = (1(a, b) -
/// Gamma5(a, b)) / 2`; the spinor identity is contracted into the chain.
fn expand_projectors(t: Term) -> Vec<Term> {
    let mut todo = vec![t];
    let mut out = Vec::new();
    while let Some(t) = todo.pop() {
        let Some(k) = t.factors.iter().position(
            |f| matches!(f, Node::Call(h, a) if (h == "ProjP" || h == "ProjM") && a.len() == 2),
        ) else {
            out.push(t);
            continue;
        };
        let Node::Call(h, a) = t.factors[k].clone() else {
            unreachable!()
        };
        let mut rest = t.factors.clone();
        rest.remove(k);
        let (x, y) = (a[0].clone(), a[1].clone());
        let one: Vec<Node> = if is_dummy(&x) {
            rest.iter().map(|f| substitute(f, &x, &y)).collect()
        } else if is_dummy(&y) {
            rest.iter().map(|f| substitute(f, &y, &x)).collect()
        } else {
            let mut r = rest.clone();
            r.push(Node::Call("SpinorOne".into(), vec![x.clone(), y.clone()]));
            r
        };
        let mut m1 = t.mult.clone();
        m1.push("(1/2)".into());
        todo.push(Term {
            mult: m1,
            factors: one,
        });
        let mut m2 = t.mult.clone();
        m2.push(if h == "ProjP" { "(1/2)" } else { "(-1/2)" }.into());
        let mut g5 = rest;
        g5.push(Node::Call("Gamma5".into(), vec![x, y]));
        todo.push(Term {
            mult: m2,
            factors: g5,
        });
    }
    out
}

/// Every metric contracted with its partner index (zero: `None`). The label is carried into every opaque head's
/// argument too ([`is_opaque`]; the substitution of `expand_projectors`), so `bmhv::bar(dummy(k))` follows its index;
/// the one case it cannot be carried, a TRACED dummy (`Metric(d,d)`) that an opaque head carries, is refused
/// [`crate::closed_list::DANGLING_DUMMY`].
///
/// # Errors
///
/// [`crate::closed_list::DANGLING_DUMMY`]: a traced dummy carried by an opaque head.
fn contract(mut t: Term) -> Result<Option<Term>> {
    'outer: loop {
        for i in 0..t.factors.len() {
            let Node::Call(h, a) = &t.factors[i] else {
                continue;
            };
            if h != "Metric" || a.len() != 2 {
                continue;
            }
            let (pa, la) = unwrap_proj(&a[0]);
            let (pb, lb) = unwrap_proj(&a[1]);
            for ((pd, ld), (pe, le)) in [((pa, &la), (pb, &lb)), ((pb, &lb), (pa, &la))] {
                if !is_dummy(ld) {
                    continue;
                }
                let Some(pm) = compose(pd, pe) else {
                    return Ok(None);
                };
                if ld == le {
                    // A traced dummy has no label to carry into an opaque head: refused by name
                    if let Some(f) = t
                        .factors
                        .iter()
                        .enumerate()
                        .find(|(k, f)| *k != i && is_opaque(f) && occurs(f, ld))
                        .map(|(_, f)| f.to_string())
                    {
                        return Err(refused(
                            ReaderRefusalKind::DanglingDummy,
                            ld.to_string(),
                            format!(
                                "{}: the traced dummy {ld} is carried by the opaque head {f}; the contraction has no label to carry into it (refused, never renamed)",
                                crate::closed_list::DANGLING_DUMMY
                            ),
                        ));
                    }
                    // The dimension of the trace is a symbol this reader makes up: in the readers' reserved
                    // namespace (its old plain spelling `dim` met a declared parameter `dim`)
                    let dim = crate::closed_list::RESERVED_TRACE;
                    t.mult.push(match pm {
                        Proj::Full => dim.to_owned(),
                        Proj::Bar => "4".to_owned(),
                        Proj::Hat => format!("({dim}-4)"),
                    });
                    t.factors.remove(i);
                    continue 'outer;
                }
                for j in 0..t.factors.len() {
                    if j == i {
                        continue;
                    }
                    let Node::Call(g, b) = &t.factors[j] else {
                        continue;
                    };
                    let mut args = b.clone();
                    let mut hit = false;
                    for &q in lorentz_slots(g) {
                        let Some(arg) = args.get(q) else { continue };
                        let (pz, lz) = unwrap_proj(arg);
                        if &lz == ld {
                            let Some(c) = compose(pm, pz) else {
                                return Ok(None);
                            };
                            args[q] = wrap_proj(c, le.clone());
                            hit = true;
                        }
                    }
                    if hit {
                        t.factors[j] = Node::Call(g.clone(), args);
                        // The label carried into every opaque head's argument, as `expand_projectors` substitutes
                        // it (the pair: a bar on the other contracted index read EQUAL)
                        for (k, f) in t.factors.iter_mut().enumerate() {
                            if k != i && k != j && is_opaque(f) {
                                *f = substitute(f, ld, le);
                            }
                        }
                        t.factors.remove(i);
                        continue 'outer;
                    }
                }
            }
        }
        break;
    }
    Ok(Some(t))
}

/// Lorentz labels of the term with the projection of every occurrence.
fn lorentz_labels(fs: &[Node]) -> Vec<(Node, Proj)> {
    let mut out = Vec::new();
    for f in fs {
        if let Node::Call(h, a) = f {
            for &q in lorentz_slots(h) {
                if let Some(x) = a.get(q) {
                    let (p, l) = unwrap_proj(x);
                    out.push((l, p));
                }
            }
        }
    }
    out
}

fn set_projection(fs: &[Node], label: &Node, p: Proj) -> Vec<Node> {
    fs.iter()
        .map(|f| match f {
            Node::Call(h, a) => {
                let mut a = a.clone();
                for &q in lorentz_slots(h) {
                    if let Some(x) = a.get(q) {
                        let (_, l) = unwrap_proj(x);
                        if &l == label {
                            a[q] = wrap_proj(p, l);
                        }
                    }
                }
                Node::Call(h.clone(), a)
            }
            other => other.clone(),
        })
        .collect()
}

/// Every `D`-dimensional label split into its barred and hatted parts; a pair
/// of one label with two different projections (or a metric between a barred
/// and a hatted index) is zero. Labels in their composed projection.
fn split_full(t: Term) -> Vec<Term> {
    // first: the two occurrences of a dummy in their composed projection
    let mut fs = t.factors.clone();
    let mut by: BTreeMap<Node, Vec<Proj>> = BTreeMap::new();
    for (l, p) in lorentz_labels(&fs) {
        by.entry(l).or_default().push(p);
    }
    for (l, ps) in &by {
        let mut c = Proj::Full;
        for p in ps {
            match compose(c, *p) {
                Some(x) => c = x,
                None => return Vec::new(),
            }
        }
        fs = set_projection(&fs, l, c);
    }
    let full: Vec<Node> = by
        .keys()
        .filter(|l| {
            lorentz_labels(&fs)
                .iter()
                .any(|(m, p)| m == *l && *p == Proj::Full)
        })
        .cloned()
        .collect();
    let mut outs = vec![fs];
    for l in &full {
        outs = outs
            .into_iter()
            .flat_map(|f| {
                [
                    set_projection(&f, l, Proj::Bar),
                    set_projection(&f, l, Proj::Hat),
                ]
            })
            .collect();
    }
    outs.into_iter()
        .filter(|f| {
            f.iter().all(|x| match x {
                Node::Call(h, a) if h == "Metric" && a.len() == 2 => {
                    unwrap_proj(&a[0]).0 == unwrap_proj(&a[1]).0
                }
                _ => true,
            })
        })
        .map(|f| Term {
            mult: t.mult.clone(),
            factors: f,
        })
        .collect()
}

fn collect_dummies(n: &Node, out: &mut BTreeSet<Node>) {
    if is_renamed(n) {
        out.insert(n.clone());
        return;
    }
    if let Node::Call(_, a) = n {
        for x in a {
            collect_dummies(x, out);
        }
    }
}

fn rename(n: &Node, map: &BTreeMap<Node, Node>) -> Node {
    if let Some(m) = map.get(n) {
        return m.clone();
    }
    match n {
        Node::Call(h, a) => Node::Call(h.clone(), a.iter().map(|x| rename(x, map)).collect()),
        other => other.clone(),
    }
}

/// `Metric` symmetric, `f` totally antisymmetric: (sign, factor).
fn normal_factor(f: Node) -> (i32, Node) {
    match f {
        Node::Call(h, mut a) if h == "Metric" && a.len() == 2 => {
            a.sort_by_key(ToString::to_string);
            (1, Node::Call(h, a))
        }
        Node::Call(h, a) if h == "f" && a.len() == 3 => {
            let mut idx = [0usize, 1, 2];
            idx.sort_by_key(|&i| a[i].to_string());
            let mut sign = 1;
            let mut p = idx;
            for i in 0..3 {
                while p[i] != i {
                    let j = p[i];
                    p.swap(i, j);
                    sign = -sign;
                }
            }
            if a[idx[0]] == a[idx[1]] || a[idx[1]] == a[idx[2]] {
                return (0, Node::Call(h, a));
            }
            (
                sign,
                Node::Call(h, idx.iter().map(|&i| a[i].clone()).collect()),
            )
        }
        other => (1, other),
    }
}

fn permutations(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    for p in permutations(n - 1) {
        for k in 0..=p.len() {
            let mut q = p.clone();
            q.insert(k, n - 1);
            out.push(q);
        }
    }
    out
}

/// A refusal raised inside the vertex-value fallback ([`crate::model_values::compare_keys`] on the groups whose texts
/// differ, named `groups`) comes out typed. A refusal of a named kind keeps its kind and name; one that says only
/// that the groups could not be read or sampled (`Unreadable`, `EmptyDomain`, `UnvisitedGroup`, or
/// `NotComparedByValue`) becomes [`ReaderRefusalKind::NotComparedByValue`] naming the groups. The text is kept, with
/// the fallback's prefix.
fn fallback_refusal(e: ReaderRefusal, groups: &str) -> ReaderRefusal {
    let e = match e.kind {
        ReaderRefusalKind::Unreadable
        | ReaderRefusalKind::EmptyDomain
        | ReaderRefusalKind::UnvisitedGroup
        | ReaderRefusalKind::NotComparedByValue => ReaderRefusal {
            kind: ReaderRefusalKind::NotComparedByValue,
            name: groups.to_owned(),
            text: e.text,
        },
        _ => e,
    };
    e.context("the groups whose texts differ could not be compared by vertex value")
}

/// [`crate::closed_list::DANGLING_DUMMY`] when a renamed label ([`is_renamed`]) occurs ONCE in `fs`, the factors of
/// ONE kind of text (`kind`) of a term.
fn once_check(fs: &[Node], kind: &str) -> Result<()> {
    let mut count = BTreeMap::new();
    for f in fs {
        count_dummies(f, &mut count);
    }
    if let Some((d, _)) = count.iter().find(|(_, n)| **n == 1) {
        return Err(refused(
            ReaderRefusalKind::DanglingDummy,
            d.to_string(),
            format!(
                "{}: the dummy {d} occurs once in the {kind} factors {} of a term after the metric contraction (refused, never renamed)",
                crate::closed_list::DANGLING_DUMMY,
                fs.iter()
                    .map(ToString::to_string)
                    .collect::<Vec<_>>()
                    .join("*")
            ),
        ));
    }
    Ok(())
}

/// The canonical text of a product, its `colour` factors times its `lorentz` factors, and its sign (sign 0: the term
/// vanishes).
///
/// # Errors
///
/// [`crate::closed_list::DANGLING_DUMMY`] when a renamed label occurs ONCE in the Lorentz factors or once in the
/// colour factors, each counted alone ([`once_check`], after the contraction): it is never renamed as if it were a
/// pair. The cap [`MAX_DUMMIES`].
fn canonical(colour: &[Node], lorentz: &[Node]) -> Result<(String, i32)> {
    once_check(colour, "colour")?;
    once_check(lorentz, "Lorentz")?;
    let all: Vec<Node> = colour.iter().chain(lorentz).cloned().collect();
    let fs = all.as_slice();
    let mut dummies = BTreeSet::new();
    for f in fs {
        collect_dummies(f, &mut dummies);
    }
    let dummies: Vec<Node> = dummies.into_iter().collect();
    if dummies.len() > MAX_DUMMIES {
        return Err(input(format!(
            "model comparison: a term with {} dummy labels (more than {MAX_DUMMIES}) is not brought to its canonical form: {}",
            dummies.len(),
            fs.iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join("*")
        )));
    }
    let mut best: Option<(String, BTreeSet<i32>)> = None;
    for perm in permutations(dummies.len()) {
        let map: BTreeMap<Node, Node> = dummies
            .iter()
            .zip(&perm)
            .map(|(d, &k)| {
                let new = if is_dummy(d) {
                    Node::Call("dummy".into(), vec![Node::Leaf(format!("{}", 100 + k))])
                } else {
                    Node::Leaf(format!("-{}", 100 + k))
                };
                (d.clone(), new)
            })
            .collect();
        let mut sign = 1;
        let mut out: Vec<String> = Vec::with_capacity(fs.len());
        for f in fs {
            let (s, g) = normal_factor(rename(f, &map));
            sign *= s;
            out.push(g.to_string());
        }
        if sign == 0 {
            return Ok((String::new(), 0));
        }
        out.sort();
        let key = out.join("*");
        match &mut best {
            Some((k, signs)) if *k == key => {
                signs.insert(sign);
            }
            Some((k, _)) if *k < key => {}
            _ => best = Some((key, BTreeSet::from([sign]))),
        }
    }
    let (key, signs) = best.expect("one permutation at least");
    if signs.len() > 1 {
        return Ok((key, 0));
    }
    Ok((key, *signs.iter().next().expect("a sign")))
}

/// A coupling expression for Symbolica: the imaginary unit `𝑖` as the formal symbol
/// [`crate::closed_list::RESERVED_UNIT`] (a formal identity implies the identity with `unit^2 = -1`). The unit lives
/// in the readers' reserved namespace; its old plain spelling `I_` coincided with a declared parameter `I_` (a false
/// zero), and a declared name is now refused `ReservedSpelling` for either spelling.
pub(crate) fn coupling_text(expr: &str) -> String {
    let unit = crate::closed_list::RESERVED_UNIT;
    let mut out = String::with_capacity(expr.len() + 8);
    let mut prev: Option<char> = None;
    for c in expr.chars() {
        if c == '𝑖' {
            if prev.is_some_and(|p| p.is_ascii_digit()) {
                out.push('*');
            }
            out.push_str(unit);
        } else {
            out.push(c);
        }
        prev = Some(c);
    }
    out
}

// ---------------------------------------------------------------- a model file

type GroupKey = (String, Vec<String>);

struct Group {
    rules: Vec<String>,
    meta: BTreeSet<String>,
    terms: BTreeMap<String, Vec<String>>,
}

struct ModelValue {
    rules: usize,
    rules_by_op: BTreeMap<String, usize>,
    particles: BTreeMap<String, String>,
    parameters: BTreeMap<String, String>,
    groups: BTreeMap<GroupKey, Group>,
    /// Rule name -> (group, position in `vertex_rules`).
    rule_group: BTreeMap<String, (GroupKey, usize)>,
    /// Rule name -> the couplings it uses.
    rule_couplings: BTreeMap<String, BTreeSet<String>>,
    /// Particle -> its antiparticle.
    anti: BTreeMap<String, String>,
    /// The coupling names of the file.
    couplings: BTreeSet<String>,
    /// The file's admission under the closed list.
    admission: crate::closed_list::Admission,
}

fn table<'a>(
    doc: &'a serde_json::Value,
    key: &str,
    what: &str,
) -> Result<&'a Vec<serde_json::Value>> {
    doc[key]
        .as_array()
        .ok_or_else(|| input(format!("{what}: no {key}")))
}

fn read_model(text: &str, what: &str) -> Result<ModelValue> {
    let doc: serde_json::Value =
        serde_json::from_str(text).map_err(|e| input(format!("{what}: {e}")))?;
    // THE CLOSED LIST (crate::closed_list), on the original syntax, before any substitution or reading; the
    // file's epsilon read from the file
    let admission =
        crate::closed_list::admit_model(&doc).map_err(|e| BstarError::Refused(e.context(what)))?;
    let epsilon = crate::closed_list::declared(&doc)
        .map_err(|e| BstarError::Refused(e.context(what)))?
        .epsilon;
    // internal parameters given by expressions (the renormalisation parameters of the model file of
    // the renormalised theory): substituted into every coupling text, so that couplings are
    // compared by value in the input parameters; they are not compared as table entries
    let internals = internal_definitions(&doc, what)?;
    // A structure missing, null, not a string or "" is refused by name (it read as "", the identity "1")
    let lor: BTreeMap<String, String> = table(&doc, "lorentz_structures", what)?
        .iter()
        .map(|l| {
            // A name missing, not a string or "" is refused by name, never read as ""
            let name = required_member(l, "name", &format!("{what}: a Lorentz structure"))?;
            let place = format!("{what}: Lorentz structure {name}");
            Ok((
                name.to_owned(),
                required_member(l, "structure", &place)?.to_owned(),
            ))
        })
        .collect::<std::result::Result<_, ReaderRefusal>>()
        .map_err(BstarError::Refused)?;
    let mut coup: BTreeMap<String, String> = BTreeMap::new();
    let mut bad_coupling: BTreeMap<String, String> = BTreeMap::new();
    for c in table(&doc, "couplings", what)? {
        let name = required_member(c, "name", &format!("{what}: a coupling"))
            .map_err(BstarError::Refused)?;
        let expr = c["expression"]
            .as_str()
            .ok_or_else(|| input(format!("{what}: coupling {name} without an expression")))?;
        let expr_owned = substitute_internals(expr, &internals, what)?;
        let expr = expr_owned.as_str();
        if !c["value"].is_null() {
            return Err(input(format!(
                "{what}: coupling {name} carries a numeric value besides its expression (not compared)"
            )));
        }
        // What the record reader substitutes is the coupling's Laurent block when it has one
        // (`forest_keys::ForestCouplings`): the block is the value compared, term by term (each
        // term times `eps^k`), and a block that disagrees with the expression by value is refused.
        let block_owned = match c.get("laurent").filter(|l| !l.is_null()) {
            None => None,
            Some(b) => {
                let mut b = b.clone();
                if let Some(terms) = b["terms"].as_object_mut() {
                    for (_, t) in terms.iter_mut() {
                        if let Some(s) = t.as_str() {
                            *t = serde_json::Value::String(substitute_internals(
                                s, &internals, what,
                            )?);
                        }
                    }
                }
                Some(b)
            }
        };
        let read = match block_owned.as_ref() {
            None => format!("({})", coupling_text(expr)),
            Some(block) => match laurent_value(block, expr, epsilon.as_deref()) {
                Ok(v) => v,
                Err(why) => {
                    bad_coupling.insert(name.to_owned(), why);
                    continue;
                }
            },
        };
        // What Symbolica reads names no symbol the reader makes up in a plain spelling: `pi` and the file's epsilon
        // (by its role) in their reserved spellings, the unit already ([`coupling_text`]), and the order markers
        // `ord_<order>` in the reserved namespace too
        let mut s = format!(
            "({})",
            crate::closed_list::reserve_names(&read, epsilon.as_deref())
        );
        // `orders` is REQUIRED, a list (the loader's `CouplingDefinition::orders`, feynkit-model model.rs:174,
        // no default): absent, null or of another type is refused by name (it read as no orders)
        let orders = c
            .get("orders")
            .and_then(serde_json::Value::as_array)
            .ok_or_else(|| {
                BstarError::Refused(missing_field(
                    &format!("{what}: coupling {name}"),
                    "orders",
                    "missing or not a list",
                ))
            })?;
        for o in orders {
            let (Some(n), Some(k)) = (o[0].as_str(), o[1].as_i64()) else {
                return Err(input(format!(
                    "{what}: coupling {name}: unreadable orders {o}"
                )));
            };
            if !n.chars().all(|x| x.is_ascii_alphanumeric() || x == '_') {
                return Err(refused(
                    ReaderRefusalKind::ReservedSpelling,
                    n,
                    format!(
                        "{what}: coupling {name}: the order name {n:?} is not a name (the order markers are reserved symbols)"
                    ),
                ));
            }
            let _ = write!(
                s,
                "*{}::ord_{n}^({k})",
                crate::closed_list::RESERVED_NAMESPACE
            );
        }
        coup.insert(name.to_owned(), s);
    }
    let mut anti: BTreeMap<String, String> = BTreeMap::new();
    for p in table(&doc, "particles", what)? {
        let (Some(n), Some(a)) = (p["name"].as_str(), p["antiname"].as_str()) else {
            return Err(input(format!(
                "{what}: a particle without its name or antiname: {p:.200}"
            )));
        };
        anti.insert(n.to_owned(), a.to_owned());
    }
    // Names read with the closed list's refusal (repeated_names refused a missing one first)
    let particles = table(&doc, "particles", what)?
        .iter()
        .map(|p| {
            Ok((
                required_member(p, "name", &format!("{what}: a particle"))?.to_owned(),
                p.to_string(),
            ))
        })
        .collect::<std::result::Result<_, ReaderRefusal>>()
        .map_err(BstarError::Refused)?;
    let mut parameters = BTreeMap::new();
    for p in table(&doc, "parameters", what)? {
        let n = required_member(p, "name", &format!("{what}: a parameter"))
            .map_err(BstarError::Refused)?;
        if !internals.contains_key(n) {
            parameters.insert(n.to_owned(), p.to_string());
        }
    }
    let rules = table(&doc, "vertex_rules", what)?;
    let mut groups: BTreeMap<GroupKey, Group> = BTreeMap::new();
    let mut rules_by_op: BTreeMap<String, usize> = BTreeMap::new();
    let mut rule_group: BTreeMap<String, (GroupKey, usize)> = BTreeMap::new();
    let mut bad_rules: Vec<String> = Vec::new();
    let mut rule_couplings: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for (pos, r) in rules.iter().enumerate() {
        let name = required_member(r, "name", &format!("{what}: a vertex rule"))
            .map_err(BstarError::Refused)?
            .to_owned();
        let op = r["operator"]
            .as_str()
            .ok_or_else(|| input(format!("{what}: vertex rule {name}: no operator")))?
            .to_owned();
        // `particles` is REQUIRED, a list of names (the loader's `VertexRuleDefinition::particles`, feynkit-model
        // model.rs:245): missing, not a list or a non-text is refused by name (it read as no particles, or a particle
        // "")
        let place = format!("{what}: vertex rule {name}");
        let parts: Vec<String> = r
            .get("particles")
            .and_then(serde_json::Value::as_array)
            .ok_or_else(|| missing_field(&place, "particles", "missing or not a list"))
            .and_then(|ps| {
                ps.iter()
                    .map(|p| required_text(p, "particles", &place).map(str::to_owned))
                    .collect()
            })
            .map_err(BstarError::Refused)?;
        *rules_by_op.entry(op.clone()).or_default() += 1;
        if rule_group
            .insert(name.clone(), ((op.clone(), parts.clone()), pos))
            .is_some()
        {
            return Err(refused(
                ReaderRefusalKind::RepeatedName(RecordKind::VertexRules),
                name.as_str(),
                format!("{what}: vertex rule {name} twice"),
            ));
        }
        let n = parts.len();
        let g = groups.entry((op, parts)).or_insert_with(|| Group {
            rules: Vec::new(),
            meta: BTreeSet::new(),
            terms: BTreeMap::new(),
        });
        g.rules.push(name.clone());
        g.meta.insert(format!(
            "loop order {}, role {}, Grassmann order {}",
            r["loop_order"], r["role"], r["grassmann_order"]
        ));
        // A colour structure or Lorentz structure name that is null, not a string or "" is refused by name
        let colours = rule_texts(
            r,
            "color_structures",
            &format!("{what}: vertex rule {name}"),
        )?;
        let lorentz = rule_texts(
            r,
            "lorentz_structures",
            &format!("{what}: vertex rule {name}"),
        )?;
        // `couplings` is REQUIRED, a list of rows, each a list (the loader's `VertexRuleDefinition::couplings`,
        // feynkit-model model.rs:248): of another type it is refused by name (it read as no cells)
        let rows = r
            .get("couplings")
            .and_then(serde_json::Value::as_array)
            .ok_or_else(|| {
                BstarError::Refused(missing_field(&place, "couplings", "missing or not a list"))
            })?;
        for (i, row) in rows.iter().enumerate() {
            let row = row.as_array().ok_or_else(|| {
                BstarError::Refused(missing_field(
                    &format!("{place} row {i}"),
                    "couplings",
                    "not a list",
                ))
            })?;
            let colour = colours.get(i).ok_or_else(|| {
                input(format!(
                    "{what}: vertex rule {name}: no colour structure {i}"
                ))
            })?;
            let cf = parse_product(colour)?;
            for (j, c) in row.iter().enumerate() {
                // A null cell is the declared absence of a coupling; "" or a cell of another type is refused by
                // name (it read coup[""] here, and was skipped by model values)
                if c.is_null() {
                    continue;
                }
                let c = required_text(
                    c,
                    "couplings",
                    &format!("{what}: vertex rule {name} cell ({i}, {j})"),
                )
                .map_err(BstarError::Refused)?;
                rule_couplings
                    .entry(name.clone())
                    .or_default()
                    .insert(c.to_owned());
                if let Some(why) = bad_coupling.get(c) {
                    bad_rules.push(format!("vertex rule {name} uses coupling {c}: {why}"));
                    continue;
                }
                let cv = coup.get(c).ok_or_else(|| {
                    input(format!("{what}: vertex rule {name}: unknown coupling {c}"))
                })?;
                let ln = lorentz.get(j).ok_or_else(|| {
                    input(format!(
                        "{what}: vertex rule {name}: no Lorentz structure {j}"
                    ))
                })?;
                let ls = lor.get(*ln).ok_or_else(|| {
                    input(format!(
                        "{what}: vertex rule {name}: unknown Lorentz structure {ln}"
                    ))
                })?;
                for (num, factors) in structure_terms(ls)? {
                    let mut mult = vec![cv.clone()];
                    mult.extend(num);
                    let t = Term { mult, factors };
                    for t in momentum_conservation(t, n) {
                        for t in expand_projectors(t) {
                            let Some(t) = contract(t)? else { continue };
                            for t in split_full(t) {
                                let (key, sign) = canonical(&cf, &t.factors)?;
                                if sign == 0 {
                                    continue;
                                }
                                let mut m = t.mult;
                                m.push(format!("({sign})"));
                                g.terms.entry(key).or_default().push(m.join("*"));
                            }
                        }
                    }
                }
            }
        }
    }
    if !bad_coupling.is_empty() {
        let unused: Vec<String> = bad_coupling
            .iter()
            .filter(|(c, _)| {
                !bad_rules
                    .iter()
                    .any(|r| r.contains(&format!(" coupling {c}:")))
            })
            .map(|(c, why)| format!("coupling {c} (used by no rule): {why}"))
            .collect();
        bad_rules.extend(unused);
        return Err(refused(
            ReaderRefusalKind::LaurentBlockDisagrees,
            bad_coupling.keys().cloned().collect::<Vec<_>>().join(", "),
            format!(
                "{what}: {} coupling(s) whose expression and Laurent block disagree by value (the reader \
                 substitutes the block): refused -- {}",
                bad_coupling.len(),
                bad_rules.join("; ")
            ),
        ));
    }
    Ok(ModelValue {
        rules: rules.len(),
        rules_by_op,
        particles,
        parameters,
        groups,
        rule_group,
        rule_couplings,
        anti,
        couplings: coup
            .keys()
            .cloned()
            .chain(bad_coupling.keys().cloned())
            .collect(),
        admission,
    })
}

/// A coupling's Laurent block (`{"variable": <the file's epsilon>, "terms": {"k": text}}`) as the value `sum_k
/// term_k * eps^k`, checked against the coupling's `expression` by value (Symbolica, expanded; the imaginary unit
/// formal). `epsilon`: the file's epsilon, READ FROM THE FILE ([`crate::closed_list::declared`]), never assumed.
/// `Err`: why the block is refused (another variable, no terms, a term that cannot be read, a power that is no
/// integer, a disagreement with the expression, with both values).
pub(crate) fn laurent_value(
    block: &serde_json::Value,
    expr: &str,
    epsilon: Option<&str>,
) -> std::result::Result<String, String> {
    let Some(epsilon) = epsilon.filter(|e| block["variable"].as_str() == Some(*e)) else {
        return Err(format!(
            "a Laurent block in the variable {}, not the file's epsilon {epsilon:?} (read from the file)",
            block["variable"]
        ));
    };
    let terms = block["terms"]
        .as_object()
        .filter(|t| !t.is_empty())
        .ok_or_else(|| "a Laurent block without terms".to_owned())?;
    let mut pieces = Vec::new();
    for (k, t) in terms {
        let k: i64 = k
            .trim()
            .parse()
            .map_err(|_| format!("a Laurent term at the power {k:?}"))?;
        let t = t
            .as_str()
            .ok_or_else(|| format!("a Laurent term at eps^{k} that is no text"))?;
        pieces.push(format!("({})*{epsilon}^({k})", coupling_text(t)));
    }
    let text = pieces.join("+");
    let parse = |x: &str| {
        Atom::parse(x, "feynkit_renorm_model_eq", Default::default())
            .map(|a| a.expand())
            .map_err(|e| format!("cannot read {x:.200}: {e}"))
    };
    // Symbolica reads `pi` and the epsilon in their reserved spellings (the returned text keeps the file's names:
    // rigid_su2 and second_contraction read it as before)
    let b = parse(&crate::closed_list::reserve_names(&text, Some(epsilon)))?;
    let e = parse(&crate::closed_list::reserve_names(
        &coupling_text(expr),
        Some(epsilon),
    ))?;
    if !(&b - &e).expand().is_zero() {
        return Err(format!("the Laurent block is {b}, the expression is {e}"));
    }
    Ok(text)
}

fn value(pieces: Option<&Vec<String>>) -> Result<Atom> {
    let Some(p) = pieces else {
        return Ok(Atom::num(0));
    };
    let text = p.join("+");
    Atom::parse(&text, "feynkit_renorm_model_eq", Default::default())
        .map(|a| a.expand())
        .map_err(|e| {
            input(format!(
                "model comparison: cannot read the coupling sum {text:.200}: {e}"
            ))
        })
}

/// Per (operator, particles) group: its rules' names.
fn group_rules(d: &serde_json::Value) -> BTreeMap<GroupKey, Vec<String>> {
    let mut out: BTreeMap<GroupKey, Vec<String>> = BTreeMap::new();
    for r in d["vertex_rules"].as_array().into_iter().flatten() {
        let key: GroupKey = (
            r["operator"].as_str().unwrap_or_default().to_owned(),
            r["particles"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(|p| p.as_str().map(str::to_owned))
                .collect(),
        );
        out.entry(key)
            .or_default()
            .push(r["name"].as_str().unwrap_or_default().to_owned());
    }
    out
}

/// The coupling-order names used by the couplings of both files.
fn shared_orders(a: &serde_json::Value, b: &serde_json::Value) -> BTreeSet<String> {
    let names = |d: &serde_json::Value| -> BTreeSet<String> {
        d["couplings"]
            .as_array()
            .into_iter()
            .flatten()
            .flat_map(|c| c["orders"].as_array().cloned().unwrap_or_default())
            .filter_map(|o| o[0].as_str().map(str::to_owned))
            .collect()
    };
    names(a).intersection(&names(b)).cloned().collect()
}

/// Per (operator, particles) group: the SET of the coupling-order assignments of its couplings,
/// restricted to the orders in `shared` (a coupling split by marker orders gives one assignment).
fn group_orders(
    d: &serde_json::Value,
    shared: &BTreeSet<String>,
) -> BTreeMap<GroupKey, BTreeSet<Vec<(String, i64)>>> {
    let orders: BTreeMap<&str, Vec<(String, i64)>> = d["couplings"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|c| {
            let mut o: Vec<(String, i64)> = c["orders"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(|x| Some((x[0].as_str()?.to_owned(), x[1].as_i64()?)))
                .filter(|(n, _)| shared.contains(n))
                .collect();
            o.sort();
            Some((c["name"].as_str()?, o))
        })
        .collect();
    let mut out: BTreeMap<GroupKey, BTreeSet<Vec<(String, i64)>>> = BTreeMap::new();
    for r in d["vertex_rules"].as_array().into_iter().flatten() {
        let key: GroupKey = (
            r["operator"].as_str().unwrap_or_default().to_owned(),
            r["particles"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(|p| p.as_str().map(str::to_owned))
                .collect(),
        );
        let e = out.entry(key).or_default();
        for row in r["couplings"].as_array().into_iter().flatten() {
            for c in row.as_array().into_iter().flatten() {
                if let Some(o) = c.as_str().and_then(|n| orders.get(n)) {
                    e.insert(o.clone());
                }
            }
        }
    }
    out
}

fn group_text(k: &GroupKey) -> String {
    format!("{} [{}]", k.0, k.1.join(" "))
}

/// The comparison of two model files before any decision: the groups equal
/// by value, the groups only in the records' model (by operator), every other
/// difference, and the records' rules (name -> group, index).
struct Compared {
    /// Groups whose canonical texts differ and whose vertex values are equal.
    equal_by_value: usize,
    /// Of those, the groups whose coupling orders (used in both files) differ.
    orders_differ: Vec<String>,
    /// The records' model's rules of those groups.
    orders_differ_rules: BTreeSet<String>,
    own_sha: String,
    rec_sha: String,
    rules_own: usize,
    rules_records: usize,
    groups: usize,
    terms: usize,
    by_operator: BTreeMap<String, (usize, usize, usize)>,
    /// Groups only in the records' model, with their rules.
    extra: BTreeMap<GroupKey, Vec<String>>,
    /// The operators only in the records' model's operators that no rule or group of the loop's model carries, named
    /// with their bookkeeping: part of the superset's extra in [`admit_records_model`], a difference in
    /// [`compare_models`].
    extra_operators: Vec<String>,
    /// Every other difference (a group only in the loop's model, a group that
    /// differs, the particle and parameter tables).
    diffs: Vec<String>,
    /// The records' rules: name -> (group, position in `vertex_rules`).
    rule_group: BTreeMap<String, (GroupKey, usize)>,
    /// The records' rules: name -> the couplings it uses.
    rule_couplings: BTreeMap<String, BTreeSet<String>>,
    /// The records' model: particle -> antiparticle.
    anti: BTreeMap<String, String>,
    /// The records' model: its coupling names.
    couplings: BTreeSet<String>,
    /// The statement, when either file reads a named indeterminate.
    statement: Option<&'static str>,
}

/// A model file's operators (`extensions.hepkit_renorm.operators`) with their `bookkeeping`: `None` when absent or
/// `"ordinary"`, which mean the same, else `"A"` or `"B"`, the closed set of the generation's reader
/// (`crate::group_graphs`); any other present
/// value (a non-string, `null`, `"plain"`, any other string) is refused by name
/// ([`ReaderRefusalKind::UnknownBookkeeping`], naming `"operator <op>: bookkeeping"`), a name that an annotation cannot
/// have by [`ReaderRefusalKind::UnknownName`], naming `"operator <op>: <name>"`, and an `operators` member or
/// an operator that is not an object by [`ReaderRefusalKind::MissingField`]. A file without `operators` has none.
fn bookkeeping<'a>(
    doc: &'a serde_json::Value,
    what: &str,
) -> Result<BTreeMap<&'a str, Option<&'a str>>> {
    let mut out = BTreeMap::new();
    let Some(ops) = doc.pointer("/extensions/hepkit_renorm/operators") else {
        return Ok(out);
    };
    let ops = ops.as_object().ok_or_else(|| {
        refused(
            ReaderRefusalKind::MissingField,
            "extensions.hepkit_renorm.operators",
            format!(
                "{}: {what}: extensions.hepkit_renorm.operators is not an object",
                crate::closed_list::MISSING_FIELD
            ),
        )
    })?;
    for (op, o) in ops {
        let o = o.as_object().ok_or_else(|| {
            refused(
                ReaderRefusalKind::MissingField,
                format!("operator {op}"),
                format!(
                    "{}: {what}: the operator {op} is not an object",
                    crate::closed_list::MISSING_FIELD
                ),
            )
        })?;
        if let Some(name) = o.keys().find(|k| !crate::group_graphs::ANNOTATION_NAMES.contains(&k.as_str())) {
            return Err(refused(
                ReaderRefusalKind::UnknownName,
                format!("operator {op}: {name}"),
                format!(
                    "{}: {what}: operator {op}: {name:?} is no name of an annotation (known: {}; the generation's reader refuses it by the same name)",
                    crate::closed_list::UNKNOWN_NAME,
                    crate::group_graphs::ANNOTATION_NAMES.join(", ")
                ),
            ));
        }
        let b = match o.get("bookkeeping") {
            None => None,
            Some(serde_json::Value::String(s)) if s == "ordinary" => None,
            Some(serde_json::Value::String(s)) if s == "A" || s == "B" => Some(s.as_str()),
            Some(other) => {
                return Err(refused(
                    ReaderRefusalKind::UnknownBookkeeping,
                    format!("operator {op}: bookkeeping"),
                    format!(
                        "{}: {what}: operator {op}: bookkeeping {other} (known: absent, \"ordinary\", \"A\", \"B\"; the generation's reader refuses it by the same name)",
                        crate::closed_list::UNKNOWN_BOOKKEEPING
                    ),
                ));
            }
        };
        out.insert(op.as_str(), b);
    }
    Ok(out)
}

fn compare(own_json: &str, records_json: &str) -> Result<Compared> {
    let own_sha = sha256_hex(own_json.as_bytes());
    let rec_sha = sha256_hex(records_json.as_bytes());
    let a = read_model(own_json, "the loop's model")?;
    let b = read_model(records_json, "the records' model")?;
    let mut diff: Vec<String> = Vec::new();
    for (what, x, y) in [
        ("particle", &a.particles, &b.particles),
        ("parameter", &a.parameters, &b.parameters),
    ] {
        for k in x.keys().chain(y.keys()).collect::<BTreeSet<_>>() {
            match (x.get(k), y.get(k)) {
                (Some(p), Some(q)) if p != q => diff.push(format!(
                    "{what} {k}: differs ({p:.200} in the loop's model, {q:.200} in the records' model)"
                )),
                (Some(_), None) => diff.push(format!("{what} {k}: only in the loop's model")),
                (None, Some(_)) => diff.push(format!("{what} {k}: only in the records' model")),
                _ => {}
            }
        }
    }
    let mut by_operator: BTreeMap<String, (usize, usize, usize)> = BTreeMap::new();
    for (op, n) in &a.rules_by_op {
        by_operator.entry(op.clone()).or_default().0 = *n;
    }
    for (op, n) in &b.rules_by_op {
        by_operator.entry(op.clone()).or_default().1 = *n;
    }
    let mut groups = 0;
    let mut terms = 0;
    let mut extra: BTreeMap<GroupKey, Vec<String>> = BTreeMap::new();
    let keys: BTreeSet<&GroupKey> = a.groups.keys().chain(b.groups.keys()).collect();
    let mut text_differs: Vec<(GroupKey, String, usize)> = Vec::new();
    // groups in one file only: equal to the other file's absence when their vertex value is zero
    let mut only_own: Vec<(GroupKey, Vec<String>)> = Vec::new();
    let mut only_records: Vec<(GroupKey, Vec<String>)> = Vec::new();
    for k in keys {
        match (a.groups.get(k), b.groups.get(k)) {
            (Some(g), None) => only_own.push(((*k).clone(), g.rules.clone())),
            (None, Some(g)) => only_records.push(((*k).clone(), g.rules.clone())),
            (Some(g), Some(h)) => {
                if g.meta != h.meta {
                    diff.push(format!(
                        "{}: {:?} in the loop's model, {:?} in the records' model",
                        group_text(k),
                        g.meta,
                        h.meta
                    ));
                    continue;
                }
                let mut first: Option<String> = None;
                let tk: BTreeSet<&String> = g.terms.keys().chain(h.terms.keys()).collect();
                for t in &tk {
                    let x = value(g.terms.get(*t))?;
                    let y = value(h.terms.get(*t))?;
                    if !(&x - &y).expand().is_zero() {
                        first = Some(format!(
                            "term {t}: {x} in the loop's model, {y} in the records' model"
                        ));
                        break;
                    }
                }
                if let Some(f) = first {
                    // the texts differ: decided by vertex value (crate::model_values) below
                    text_differs.push((
                        (*k).clone(),
                        format!(
                            "{}: differs by value (exact vertex values, crate::model_values; rules {:?} against {:?}); the texts differ at {f}",
                            group_text(k),
                            g.rules,
                            h.rules
                        ),
                        tk.len(),
                    ));
                } else {
                    groups += 1;
                    terms += tk.len();
                    by_operator.entry(k.0.clone()).or_default().2 += 1;
                }
            }
            (None, None) => unreachable!(),
        }
    }
    // What the generation's selection reads of an operator, its `bookkeeping` (crate::group_graphs: absent is plain,
    // "A", "B"; any other value refused there), compared AS WRITTEN, UNCONDITIONALLY (before: only when a group's text
    // differed, a missing one read as "plain") and over the UNION of the operators: absent against absent is equal;
    // any other difference, and an operator in one file only, is a difference; a value outside the closed set is
    // refused by name (`bookkeeping`)
    let da: serde_json::Value =
        serde_json::from_str(own_json).map_err(|e| input(format!("the loop's model: {e}")))?;
    let db: serde_json::Value = serde_json::from_str(records_json)
        .map_err(|e| input(format!("the records' model: {e}")))?;
    let (bka, bkb) = (
        bookkeeping(&da, "the loop's model")?,
        bookkeeping(&db, "the records' model")?,
    );
    let shown = |b: &Option<&str>| b.map_or_else(|| "absent".to_owned(), |s| format!("{s:?}"));
    let mut extra_operators: Vec<String> = Vec::new();
    for op in bka.keys().chain(bkb.keys()).collect::<BTreeSet<_>>() {
        let (x, y) = (bka.get(op), bkb.get(op));
        if x == y {
            continue;
        }
        match (x, y) {
            (Some(x), Some(y)) => diff.push(format!(
                "operator {op}: bookkeeping {} in the loop's model, {} in the records' model (read by the generation's selection)",
                shown(x),
                shown(y)
            )),
            (Some(x), None) => diff.push(format!(
                "operator {op}: only in the loop's model's operators (bookkeeping {}; read by the generation's selection)",
                shown(x)
            )),
            // An operator only in the records' model joins the superset's extra (admit_records_model;
            // compare_models reads it as a difference) only if no rule or group of the loop's model carries it; if
            // the loop's model uses it without annotating it, that is absent against a value
            (None, Some(y)) => {
                if a.groups.keys().any(|k| k.0 == **op) {
                    diff.push(format!(
                        "operator {op}: bookkeeping absent in the loop's model, whose rules carry the operator, {} in the records' model (read by the generation's selection)",
                        shown(y)
                    ));
                } else {
                    extra_operators.push(format!(
                        "operator {op}: only in the records' model's operators (bookkeeping {}; read by the generation's selection)",
                        shown(y)
                    ));
                }
            }
            (None, None) => unreachable!("an operator of the union"),
        }
    }
    // groups whose canonical texts differ, and groups in one file only: decided by their vertex VALUES
    // (crate::model_values: marker orders and colour terms related by the Lie algebra are equal by
    // value; a group in one file only is equal to an absence when its value is zero). Coupling orders
    // are not values: a group equal by value whose coupling orders differ is admitted, the difference
    // recorded (`ModelEquivalence::orders_differ`; the parameter form groups monomials into couplings
    // with other order assignments and adds marker orders)
    let mut equal_by_value = 0usize;
    let mut orders_differ: Vec<String> = Vec::new();
    let mut orders_differ_rules: BTreeSet<String> = BTreeSet::new();
    if !text_differs.is_empty() || !only_own.is_empty() || !only_records.is_empty() {
        let ks: BTreeSet<GroupKey> = text_differs
            .iter()
            .map(|(k, _, _)| k.clone())
            .chain(only_own.iter().map(|(k, _)| k.clone()))
            .chain(only_records.iter().map(|(k, _)| k.clone()))
            .collect();
        let c = crate::model_values::compare_keys(&da, &db, &ks).map_err(|e| {
            BstarError::Refused(fallback_refusal(
                e,
                &ks.iter().map(group_text).collect::<Vec<_>>().join("; "),
            ))
        })?;
        // (ii) what the generation's selection reads, rule by rule: loop order, role and Grassmann order are the
        // groups' meta (compared above); the operators' bookkeeping is compared above, unconditionally
        let rules_b = group_rules(&db);
        let shared = shared_orders(&da, &db);
        let oa = group_orders(&da, &shared);
        let ob = group_orders(&db, &shared);
        for (k, why, n) in text_differs {
            if c.failed_keys.contains(&k) {
                diff.push(why);
            } else {
                if oa.get(&k) != ob.get(&k) {
                    let empty = BTreeSet::new();
                    let (sa, sb) = (oa.get(&k).unwrap_or(&empty), ob.get(&k).unwrap_or(&empty));
                    let names: BTreeSet<&String> = sa
                        .symmetric_difference(sb)
                        .flat_map(|a| a.iter().map(|(n, _)| n))
                        .collect();
                    orders_differ.push(format!(
                        "{}: the assignments of the orders {:?} differ",
                        group_text(&k),
                        names
                    ));
                    orders_differ_rules.extend(rules_b.get(&k).cloned().unwrap_or_default());
                }
                groups += 1;
                terms += n;
                equal_by_value += 1;
                by_operator.entry(k.0.clone()).or_default().2 += 1;
            }
        }
        for (k, rules) in only_own {
            if c.failed_keys.contains(&k) {
                diff.push(format!(
                    "{}: only in the loop's model (rules {:?}; not zero by vertex value)",
                    group_text(&k),
                    rules
                ));
            } else {
                equal_by_value += 1;
            }
        }
        for (k, rules) in only_records {
            if c.failed_keys.contains(&k) {
                extra.insert(k, rules);
            } else {
                equal_by_value += 1;
            }
        }
    }
    Ok(Compared {
        equal_by_value,
        orders_differ,
        orders_differ_rules,
        own_sha,
        rec_sha,
        rules_own: a.rules,
        rules_records: b.rules,
        groups,
        terms,
        by_operator,
        extra,
        extra_operators,
        diffs: diff,
        rule_group: b.rule_group,
        rule_couplings: b.rule_couplings,
        anti: b.anti,
        couplings: b.couplings,
        statement: {
            let mut s = a.admission.clone();
            s.join(&b.admission);
            s.statement()
        },
    })
}

fn extra_text(k: &GroupKey, rules: &[String]) -> String {
    format!(
        "{}: only in the records' model (rules {rules:?})",
        group_text(k)
    )
}

fn per_operator(diff: &[String]) -> BTreeMap<String, usize> {
    let mut per_op: BTreeMap<String, usize> = BTreeMap::new();
    for d in diff {
        let op = d.split(' ').next().unwrap_or_default().to_owned();
        *per_op.entry(op).or_default() += 1;
    }
    per_op
}

impl Compared {
    fn equivalence(&self) -> ModelEquivalence {
        ModelEquivalence {
            own_sha256: self.own_sha.clone(),
            records_sha256: self.rec_sha.clone(),
            identical: self.own_sha == self.rec_sha,
            rules_own: self.rules_own,
            rules_records: self.rules_records,
            groups: self.groups,
            terms: self.terms,
            by_operator: self.by_operator.clone(),
            equal_by_vertex_value: self.equal_by_value,
            orders_differ: self.orders_differ.clone(),
            orders_differ_rules: self.orders_differ_rules.iter().cloned().collect(),
            statement: self.statement.map(str::to_owned),
        }
    }

    fn refusal_head(&self) -> String {
        format!(
            "records made with the model file sha256 {}, not the same model by value as the loop's own insertion model of the order (sha256 {})",
            self.rec_sha, self.own_sha
        )
    }
}

/// The verdict of [`compare_models`], a RESULT. Every other outcome is a typed refusal
/// ([`ReaderRefusal`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ModelVerdict {
    /// The two files are the same model by value.
    Equal(ModelEquivalence),
    /// DECIDED: the two models differ, every difference named.
    Differ(ModelDifferences),
}

impl ModelVerdict {
    /// The record of the equality, when the verdict is [`ModelVerdict::Equal`].
    #[must_use]
    pub fn equal(&self) -> Option<&ModelEquivalence> {
        match self {
            ModelVerdict::Equal(e) => Some(e),
            ModelVerdict::Differ(_) => None,
        }
    }

    /// The named differences, when the verdict is [`ModelVerdict::Differ`].
    #[must_use]
    pub fn differ(&self) -> Option<&ModelDifferences> {
        match self {
            ModelVerdict::Equal(_) => None,
            ModelVerdict::Differ(d) => Some(d),
        }
    }
}

/// The named differences of [`ModelVerdict::Differ`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ModelDifferences {
    /// sha256 of the loop's own model file.
    pub own_sha256: String,
    /// sha256 of the model file of the records.
    pub records_sha256: String,
    /// Every difference, named, in the order the comparison found them: the particle and parameter tables, a group
    /// only in one file (with its rules), a group whose loop order, role, Grassmann order or value differs (with the
    /// first differing canonical term and both values), an operator's bookkeeping.
    pub differences: Vec<String>,
    /// Per operator: the number of differences.
    pub per_operator: BTreeMap<String, usize>,
    /// The text a caller that refuses a difference writes (the text of the refusal).
    pub text: String,
}

/// The loop's own model (`own_json`) and the model of a record set
/// (`records_json`) compared rule by rule and by value (module doc). This is
/// the strict rule: a group that only the records' model has is a
/// difference too ([`admit_records_model`] admits such a superset model under
/// the superset rule's three conditions).
///
/// The verdict is [`ModelVerdict::Equal`] or, DECIDED, [`ModelVerdict::Differ`] with every difference named (a group
/// only in one file, with its rules; a group whose loop order, role, Grassmann order or value differs, with the first
/// differing canonical term and both values; the particle or parameter tables). A caller that admits only the same
/// model refuses a difference itself ([`crate::order_loop::records_of_own_model`]).
///
/// # Errors
///
/// [`ReaderRefusal`], typed: a file this module cannot read ([`ReaderRefusalKind::Unreadable`]), every refusal of the
/// closed list and of the declarations ([`crate::closed_list`]), a repeated name, a Laurent block that disagrees with
/// its expression, and a group the vertex-value fallback could not compare (its inner kind, or
/// [`ReaderRefusalKind::NotComparedByValue`]).
pub fn compare_models(
    own_json: &str,
    records_json: &str,
) -> std::result::Result<ModelVerdict, ReaderRefusal> {
    let c = compare(own_json, records_json).map_err(reader_refusal)?;
    let mut diff = c.diffs.clone();
    diff.extend(c.extra.iter().map(|(k, r)| extra_text(k, r)));
    // An operator in one file only is a difference of the strict comparison
    diff.extend(c.extra_operators.iter().cloned());
    if !diff.is_empty() {
        let per_op = per_operator(&diff);
        let text = format!(
            "{}: refused; {} differences (per operator {:?}) -- {}",
            c.refusal_head(),
            diff.len(),
            per_op,
            diff.join("; ")
        );
        return Ok(ModelVerdict::Differ(ModelDifferences {
            own_sha256: c.own_sha.clone(),
            records_sha256: c.rec_sha.clone(),
            differences: diff,
            per_operator: per_op,
            text,
        }));
    }
    Ok(ModelVerdict::Equal(c.equivalence()))
}

/// One vertex of a record's graph and the vertex rule it was built from (the
/// generated graph's `interaction` and `interaction_id`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct VertexRule {
    /// The vertex (its name in the graph).
    pub vertex: String,
    /// The name of the vertex rule.
    pub rule: String,
    /// The rule's position in the model file's `vertex_rules`, if written.
    pub index: Option<usize>,
    /// The vertex's legs as its graph shows them, one per line end at the
    /// vertex: (slot, particle of the line, whether the line ENDS at the
    /// vertex). The particle entering the vertex at the slot is the line's
    /// particle where the line ends there and its antiparticle where the line
    /// starts there (the dot's `source_slot`, `target_slot`).
    pub legs: Vec<VertexLeg>,
}

/// One line end at a vertex of a record's graph ([`VertexRule::legs`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct VertexLeg {
    /// The slot: the leg position in the rule's particle list.
    pub slot: usize,
    /// The line's particle.
    pub particle: String,
    /// The line ends at the vertex (`true`) or starts there (`false`).
    pub ends_here: bool,
}

/// The rules a record's graph was built from, one per vertex, or why the
/// record cannot show them.
pub type RecordRules = std::result::Result<Vec<VertexRule>, String>;

/// How a record set's model was admitted.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AdmissionMode {
    /// The same file, or the same model by value ([`compare_models`]).
    SameModel,
    /// A superset model: every rule of the loop's model present and equal by
    /// value, extra groups unused by every record (checked record by record).
    Superset,
}

/// The admission record of a record set's model ([`admit_records_model`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ModelAdmission {
    /// How it was admitted.
    pub mode: AdmissionMode,
    /// The comparison on the groups of the loop's model (condition (i)).
    pub equivalence: ModelEquivalence,
    /// The extra groups of the records' model, named (operator [particles]:
    /// rules) (condition (iii)).
    pub extra_groups: Vec<String>,
    /// Per operator: (extra groups, extra rules) (condition (iii)).
    pub extra_by_operator: BTreeMap<String, (usize, usize)>,
    /// Records whose rules were checked (condition (ii)).
    pub records_checked: usize,
    /// Vertices checked over those records.
    pub vertices_checked: usize,
    /// Per operator of the loop's model: vertices of the checked records.
    pub vertices_by_operator: BTreeMap<String, usize>,
}

impl ModelAdmission {
    /// The record as JSON (for run reports).
    pub fn to_json(&self) -> serde_json::Value {
        serde_json::json!({
            "mode": match self.mode {
                AdmissionMode::SameModel => "same model (identical or by value)",
                AdmissionMode::Superset => "superset model (the superset rule: (i) every rule of the loop's model present and equal by value, (ii) no record uses an extra rule, checked record by record from its graph's vertices, (iii) the extra groups named)",
            },
            "own_sha256": self.equivalence.own_sha256,
            "records_sha256": self.equivalence.records_sha256,
            "equivalence_on_the_loops_groups": self.equivalence.to_json(),
            "extra_groups_by_operator": self.extra_by_operator,
            "extra_groups_total": self.extra_groups.len(),
            "extra_groups": self.extra_groups,
            "records_checked": self.records_checked,
            "vertices_checked": self.vertices_checked,
            "vertices_by_operator": self.vertices_by_operator,
        })
    }
}

/// A record set's model admitted against the loop's own model of the order.
///
/// * The same model ([`compare_models`] holds): admitted; the records' rule
///   lists are then not needed, but every rule a record names must exist in
///   the records' model at its position.
/// * A SUPERSET model (the superset rule): admitted if, and
///   only if, ALL of (i) every group of the loop's model is present in the
///   records' model and equal by value (no group only in the loop's model,
///   none differing, equal particle and parameter tables); (ii) NO record
///   uses a rule outside the loop's model: checked from the records
///   themselves, record by record (`records`: record id -> the rule of every
///   vertex of its graph); a record that cannot show its rules, a rule the
///   records' model does not have, a rule whose position disagrees with the
///   graph's `interaction_id`, a vertex whose legs (slot by slot, from the
///   graph's lines) are not the named rule's particles, a record whose value
///   (`value_couplings`: record id -> the couplings its value names) uses a
///   coupling of the records' model that no rule its graph names uses, a
///   record whose value couplings were not read, or a set without records is
///   refused; the legs and the value couplings are checked in both modes
///   wherever a record shows them; (iii) the
///   extra groups are named, with their counts and both sha256, in the
///   admission record.
///
/// # Errors
///
/// Every violated condition, by name (groups, records, vertices and rules),
/// in one error that starts as [`compare_models`]'s refusal.
pub fn admit_records_model(
    own_json: &str,
    records_json: &str,
    records: &BTreeMap<String, RecordRules>,
    value_couplings: &BTreeMap<String, BTreeSet<String>>,
) -> Result<ModelAdmission> {
    let c = compare(own_json, records_json)?;
    let mut extra_list: Vec<String> = c.extra.iter().map(|(k, r)| extra_text(k, r)).collect();
    // The operators only in the records' model that no rule or group of the loop's model carries are part of the
    // superset's extra, named with their bookkeeping beside the extra groups
    extra_list.extend(c.extra_operators.iter().cloned());
    if !c.diffs.is_empty() {
        let mut all = c.diffs.clone();
        all.extend(extra_list.iter().cloned());
        return Err(BstarError::Input(format!(
            "{}: refused (condition (i): a rule of the loop's model is missing from the records' model or differs by value); {} differences (per operator {:?}) -- {}",
            c.refusal_head(),
            all.len(),
            per_operator(&all),
            all.join("; ")
        )));
    }
    let superset = !c.extra.is_empty() || !c.extra_operators.is_empty();
    let mut refused: Vec<String> = Vec::new();
    let mut records_checked = 0;
    let mut vertices_checked = 0;
    let mut vertices_by_operator: BTreeMap<String, usize> = BTreeMap::new();
    if superset && records.is_empty() {
        refused.push("the set has no record whose rules could be checked".into());
    }
    for (id, rules) in records {
        let list = match rules {
            Ok(l) if !l.is_empty() => l,
            Ok(_) => {
                if superset {
                    refused.push(format!("record {id}: its graph shows no vertex"));
                }
                continue;
            }
            Err(why) => {
                if superset {
                    refused.push(format!(
                        "record {id}: does not say which rules it was built from ({why})"
                    ));
                }
                continue;
            }
        };
        let mut bad = false;
        // the couplings of the record's value: all of them couplings of the rules it names
        match value_couplings.get(id) {
            None => {
                if superset {
                    bad = true;
                    refused.push(format!(
                        "record {id}: the couplings of its value were not read (condition (ii) needs them)"
                    ));
                }
            }
            Some(used) => {
                let named: BTreeSet<&String> = list
                    .iter()
                    .filter_map(|v| c.rule_couplings.get(&v.rule))
                    .flatten()
                    .collect();
                for u in used.iter().filter(|u| c.couplings.contains(*u)) {
                    if !named.contains(u) {
                        bad = true;
                        let owners: Vec<&String> = c
                            .rule_couplings
                            .iter()
                            .filter(|(_, cs)| cs.contains(u))
                            .map(|(r, _)| r)
                            .collect();
                        refused.push(format!(
                            "record {id}: its value uses the coupling {u}, which no rule its graph names uses (it is a coupling of {owners:?}; condition (ii))"
                        ));
                    }
                }
            }
        }
        for v in list {
            match c.rule_group.get(&v.rule) {
                None => {
                    bad = true;
                    refused.push(format!(
                        "record {id}: vertex {} uses the rule {}, which the records' model does not have",
                        v.vertex, v.rule
                    ));
                }
                Some((k, pos)) => {
                    if v.index.is_some_and(|i| i != *pos) {
                        bad = true;
                        refused.push(format!(
                            "record {id}: vertex {} names the rule {} with interaction_id {:?}, the records' model has it at position {pos}",
                            v.vertex, v.rule, v.index
                        ));
                    } else if c.extra.contains_key(k) {
                        bad = true;
                        refused.push(format!(
                            "record {id}: vertex {} uses the rule {} of {}, which is not in the loop's model (condition (ii))",
                            v.vertex,
                            v.rule,
                            group_text(k)
                        ));
                    } else if let Err(why) = legs_match(v, &k.1, &c.anti) {
                        // the vertex's legs against the named rule's particles, slot by slot
                        bad = true;
                        refused.push(format!(
                            "record {id}: vertex {} is labelled with the rule {} [{}], but its legs {why} (condition (ii))",
                            v.vertex,
                            v.rule,
                            k.1.join(" ")
                        ));
                    } else {
                        vertices_checked += 1;
                        *vertices_by_operator.entry(k.0.clone()).or_default() += 1;
                    }
                }
            }
        }
        if !bad {
            records_checked += 1;
        }
    }
    if !refused.is_empty() {
        let mut extra_ops: BTreeMap<&str, usize> = BTreeMap::new();
        for k in c.extra.keys() {
            *extra_ops.entry(k.0.as_str()).or_default() += 1;
        }
        return Err(BstarError::Input(format!(
            "{}: refused as a superset model ({} groups only in the records' model, per operator {extra_ops:?}); {} records or vertices refused -- {}; extra groups: {}",
            c.refusal_head(),
            c.extra.len(),
            refused.len(),
            refused.join("; "),
            extra_list.join("; ")
        )));
    }
    let mut extra_by_operator: BTreeMap<String, (usize, usize)> = BTreeMap::new();
    for (k, r) in &c.extra {
        let e = extra_by_operator.entry(k.0.clone()).or_default();
        e.0 += 1;
        e.1 += r.len();
    }
    Ok(ModelAdmission {
        mode: if superset {
            AdmissionMode::Superset
        } else {
            AdmissionMode::SameModel
        },
        equivalence: c.equivalence(),
        extra_groups: extra_list,
        extra_by_operator,
        records_checked,
        vertices_checked,
        vertices_by_operator,
    })
}

/// The legs of a record's vertex against its rule's particles: every slot
/// of the rule exactly once, each with the particle entering the vertex
/// there (the line's particle where it ends at the vertex, the antiparticle
/// where it starts there).
fn legs_match(
    v: &VertexRule,
    parts: &[String],
    anti: &BTreeMap<String, String>,
) -> std::result::Result<(), String> {
    let mut seen = vec![false; parts.len()];
    for l in &v.legs {
        let entering = if l.ends_here {
            l.particle.clone()
        } else {
            anti.get(&l.particle)
                .cloned()
                .ok_or_else(|| format!("carry the particle {}, not in the model", l.particle))?
        };
        let Some(want) = parts.get(l.slot) else {
            return Err(format!(
                "use the slot {}, the rule has {}",
                l.slot,
                parts.len()
            ));
        };
        if seen[l.slot] {
            return Err(format!("use the slot {} twice", l.slot));
        }
        seen[l.slot] = true;
        if *want != entering {
            return Err(format!(
                "carry {entering} at the slot {} where the rule has {want}",
                l.slot
            ));
        }
    }
    if let Some(k) = seen.iter().position(|s| !s) {
        return Err(format!("leave the slot {k} ({}) empty", parts[k]));
    }
    Ok(())
}

// ------------------------------------------------- one rule with its legs relabelled

fn relabel_node(n: &Node, map: &[usize]) -> Result<Node> {
    Ok(match n {
        Node::Leaf(s) => match s.parse::<usize>() {
            Ok(k) if k >= 1 => {
                let to = map.get(k - 1).ok_or_else(|| {
                    input(format!(
                        "relabelled rule: leg label {k} of a rule with {} legs",
                        map.len()
                    ))
                })?;
                Node::Leaf(to.to_string())
            }
            _ => n.clone(),
        },
        Node::Call(h, _) if h == "dummy" => n.clone(),
        Node::Call(h, a) if h == "idx" && a.len() == 2 => {
            Node::Call(h.clone(), vec![a[0].clone(), relabel_node(&a[1], map)?])
        }
        Node::Call(h, a) => Node::Call(
            h.clone(),
            a.iter()
                .map(|x| relabel_node(x, map))
                .collect::<Result<_>>()?,
        ),
    })
}

/// One canonical term of a vertex rule: the canonical text of its colour and
/// Lorentz product, its numeric multiplier (text: sign, `1/2` of a projector,
/// `dim` of a trace), the coupling's name.
pub(crate) type RuleTerm = (String, String, String);

/// The canonical terms of the vertex rule `rule` (a `vertex_rules` entry of a
/// model file) after its legs are relabelled: leg `k` (1-based, in the rule's
/// particle order) becomes leg `relabel[k - 1]` (1-based). The pipeline is
/// the one of the model comparison (momentum conservation on the last label,
/// projectors, contraction, the barred and hatted split, the canonical
/// form), so that two rules whose legs are brought to one common order give
/// comparable terms. `lorentz`: the model's Lorentz structures by name.
pub(crate) fn relabelled_rule_terms(
    rule: &serde_json::Value,
    lorentz: &BTreeMap<String, String>,
    relabel: &[usize],
) -> Result<Vec<RuleTerm>> {
    let name = required_member(rule, "name", "a relabelled rule").map_err(BstarError::Refused)?;
    let n = rule["particles"].as_array().map_or(0, Vec::len);
    if relabel.len() != n {
        return Err(input(format!(
            "relabelled rule {name}: {} labels for {n} legs",
            relabel.len()
        )));
    }
    // As in the records' reader, a colour structure or Lorentz structure name that is null, not a string or "" is
    // refused by name
    let colours = rule_texts(rule, "color_structures", &format!("relabelled rule {name}"))?;
    let lor = rule_texts(
        rule,
        "lorentz_structures",
        &format!("relabelled rule {name}"),
    )?;
    let mut out = Vec::new();
    for (i, row) in rule["couplings"]
        .as_array()
        .into_iter()
        .flatten()
        .enumerate()
    {
        let colour = colours
            .get(i)
            .ok_or_else(|| input(format!("rule {name}: no colour structure {i}")))?;
        let cf: Vec<Node> = parse_product(colour)?
            .iter()
            .map(|f| relabel_node(f, relabel))
            .collect::<Result<_>>()?;
        for (j, c) in row.as_array().into_iter().flatten().enumerate() {
            let Some(c) = c.as_str() else { continue };
            let ln = lor
                .get(j)
                .ok_or_else(|| input(format!("rule {name}: no Lorentz structure {j}")))?;
            let ls = lorentz
                .get(*ln)
                .ok_or_else(|| input(format!("rule {name}: unknown Lorentz structure {ln}")))?;
            for (num, factors) in structure_terms(ls)? {
                let factors: Vec<Node> = factors
                    .iter()
                    .map(|f| relabel_node(f, relabel))
                    .collect::<Result<_>>()?;
                let t = Term { mult: num, factors };
                for t in momentum_conservation(t, n) {
                    for t in expand_projectors(t) {
                        let Some(t) = contract(t)? else { continue };
                        for t in split_full(t) {
                            let (key, sign) = canonical(&cf, &t.factors)?;
                            if sign == 0 {
                                continue;
                            }
                            let mut m = t.mult;
                            m.push(format!("({sign})"));
                            out.push((key, m.join("*"), c.to_owned()));
                        }
                    }
                }
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The canonical keys of one Lorentz structure of a rule with `n` legs: `read_model`'s pipeline, called DIRECTLY
    /// (no closed list before it).
    fn keys(text: &str, n: usize) -> Result<Vec<(String, i32)>> {
        let mut out = Vec::new();
        for (_, factors) in structure_terms(text)? {
            let t = Term {
                mult: Vec::new(),
                factors,
            };
            for t in momentum_conservation(t, n) {
                for t in expand_projectors(t) {
                    let Some(t) = contract(t)? else { continue };
                    for t in split_full(t) {
                        out.push(canonical(&[], &t.factors)?);
                    }
                }
            }
        }
        out.sort();
        Ok(out)
    }

    const TWO_LEGS: &str =
        "Metric(idx(1,1),dummy(1))*P(dummy(1),2)*Metric(idx(1,2),dummy(2))*P(dummy(2),1)";

    /// The typed refusal of `kind` (the stated intent) in model equivalence's error; another kind, or an error that
    /// is not a typed refusal, fails the test by name.
    fn refusal_of(e: BstarError, kind: ReaderRefusalKind, what: &str) -> ReaderRefusal {
        match e {
            BstarError::Refused(r) if r.kind == kind => r,
            BstarError::Refused(r) => {
                panic!(
                    "{what}: the refusal {:?}, not {kind:?}: {:.400}",
                    r.kind, r.text
                )
            }
            other => panic!(
                "{what}: not a typed refusal ({kind:?}): {:.400}",
                other.to_string()
            ),
        }
    }

    /// Model equivalence called DIRECTLY refuses a label wrapping a head (`dummy(bmhv::bar(1))`,
    /// `dummy(bmhv::hat(1))`) by name; without the fix both read as `dummy(1)` (the same canonical keys).
    #[test]
    fn a_label_wrapping_a_head_is_refused_by_model_equivalence_directly() {
        let honest = keys("Metric(idx(1,1),dummy(1))*P(dummy(1),2)", 2).expect("dummy(1) read");
        for x in ["bmhv::bar(1)", "bmhv::hat(1)"] {
            let t = format!("Metric(idx(1,1),dummy({x}))*P(dummy({x}),2)");
            match keys(&t, 2) {
                Ok(k) => panic!(
                    "{t}: READ by model equivalence{}",
                    if k == honest {
                        ", EQUAL to dummy(1)"
                    } else {
                        ""
                    }
                ),
                Err(e) => {
                    let e = refusal_of(e, ReaderRefusalKind::NotInClosedList, &t);
                    assert!(e.text.contains("the label dummy"), "{t}: {e:.400}");
                    println!("PLANT\tP2 model equivalence directly\t{t}\t{e:.200}");
                }
            }
        }
    }

    /// The metric contraction carries the label into the opaque head's argument; the bar on the other contracted index
    /// keeps another key (without the fix: both `bmhv::bar(dummy(100))`, the same keys).
    #[test]
    fn the_contraction_carries_the_label_into_the_bar_directly() {
        let a = keys(&format!("{TWO_LEGS}*bmhv::bar(dummy(1))"), 2).expect("P1's A read");
        let b = keys(&format!("{TWO_LEGS}*bmhv::bar(dummy(2))"), 2).expect("P1's B read");
        assert_ne!(a, b, "P1: the bar on the other contracted index read EQUAL");
        assert!(
            a.iter().all(|(k, _)| k.contains("bmhv::bar(idx(1,1))")),
            "P1's A: the label not carried into the bar: {a:?}"
        );
        assert!(
            b.iter().all(|(k, _)| k.contains("bmhv::bar(idx(1,2))")),
            "P1's B: the label not carried into the bar: {b:?}"
        );
        println!("PLANT\tP1 model equivalence directly\t{a:?}\t{b:?}");
    }

    /// A dummy that occurs once after the contraction, and a traced dummy an opaque head carries, are refused
    /// `DanglingDummy`, never renamed.
    #[test]
    fn a_dangling_dummy_is_refused_directly() {
        for (t, name) in [
            (
                format!("{TWO_LEGS}*bmhv::bar(dummy(1))*bmhv::bar(dummy(3))"),
                "dummy(3)",
            ),
            (
                "Metric(dummy(1),dummy(1))*bmhv::bar(dummy(1))".to_owned(),
                "dummy(1)",
            ),
        ] {
            match keys(&t, 2) {
                Ok(k) => {
                    panic!("{t}: READ by model equivalence, {k:?} (the dummy renamed)")
                }
                Err(e) => {
                    let e = refusal_of(e, ReaderRefusalKind::DanglingDummy, &t);
                    assert_eq!(e.name, name, "{t}: {e:.400}");
                    println!("PLANT\tP4 model equivalence directly\t{t}\t{e:.200}");
                }
            }
        }
    }

    /// An opaque head's argument that is not a label (`-3`, a positive integer, another head) and a label with a
    /// negative or zero integer are refused `NotInClosedList` by name, never renamed.
    #[test]
    fn an_opaque_argument_not_a_label_is_refused_directly() {
        for (t, named) in [
            (
                format!("{TWO_LEGS}*bmhv::bar(-3)*bmhv::hat(-4)"),
                "the opaque head bmhv::bar",
            ),
            (
                format!("{TWO_LEGS}*bmhv::bar(idx(-3,1))*bmhv::hat(idx(-4,1))"),
                "the label idx",
            ),
            (
                format!("{TWO_LEGS}*bmhv::bar(dummy(1))*bmhv::bar(-3)"),
                "the opaque head bmhv::bar",
            ),
            (
                format!("{TWO_LEGS}*bmhv::hat(1)"),
                "the opaque head bmhv::hat",
            ),
            (
                format!("{TWO_LEGS}*bmhv::bar(P(1,2))"),
                "the opaque head bmhv::bar",
            ),
            (
                "Metric(idx(1,1),dummy(0))*P(dummy(0),2)".to_owned(),
                "the label dummy",
            ),
        ] {
            match keys(&t, 2) {
                Ok(k) => panic!("{t}: READ by model equivalence, {k:?}"),
                Err(e) => {
                    let e = refusal_of(e, ReaderRefusalKind::NotInClosedList, &t);
                    assert!(e.text.contains(named), "{t}: {e:.400}");
                    println!("PLANT\tN1 model equivalence directly\t{t}\t{e:.200}");
                }
            }
        }
    }

    /// The bare negative integer, the SECOND renamed kind, occurring once in the Lorentz factors is refused
    /// `DanglingDummy` (without the fix `P(-3,1)*P(-4,2)` and `P(-4,1)*P(-3,2)` shared a key).
    #[test]
    fn a_bare_negative_label_once_is_refused_directly() {
        for t in ["P(-3,1)*P(-4,2)", "P(-4,1)*P(-3,2)"] {
            let t = format!("{TWO_LEGS}*{t}");
            match keys(&t, 2) {
                Ok(k) => panic!("{t}: READ by model equivalence, {k:?}"),
                Err(e) => {
                    let e = refusal_of(e, ReaderRefusalKind::DanglingDummy, &t);
                    assert!(
                        (e.name == "-3" || e.name == "-4")
                            && e.text.contains(&format!("dummy {}", e.name)),
                        "{t}: {} {e:.400}",
                        e.name
                    );
                    println!("PLANT\tN1d model equivalence directly\t{t}\t{e:.200}");
                }
            }
        }
    }

    /// Each kind of text counted alone: a bare `-3` once in the Lorentz factors and once in the colour factors is
    /// refused `DanglingDummy` (counted over the whole product it occurs twice and would be renamed as a pair); a
    /// colour dummy paired in the colour factors (the honest shape) is read.
    #[test]
    fn a_lorentz_bare_label_never_pairs_with_a_colour_one_directly() {
        let colour = parse_product("T(-3,2,1)").expect("the colour read");
        let lorentz = parse_product("P(-3,1)").expect("the Lorentz read");
        let mut union = BTreeMap::new();
        for f in colour.iter().chain(&lorentz) {
            count_dummies(f, &mut union);
        }
        assert_eq!(
            union.values().copied().collect::<Vec<_>>(),
            vec![2],
            "the union counts -3 twice"
        );
        let e = refusal_of(
            canonical(&colour, &lorentz)
                .expect_err("a Lorentz -3 paired with a colour -3"),
            ReaderRefusalKind::DanglingDummy,
            "T(-3,2,1) with P(-3,1)",
        );
        assert!(
            e.name == "-3" && e.text.contains("dummy -3"),
            "{} {e:.400}",
            e.name
        );
        println!("PLANT\tN1 cross-kind directly\tT(-3,2,1) with P(-3,1)\t{e:.200}");
        let honest = parse_product("f(-1,2,1)*T(-1,3,4)").expect("the honest colour read");
        canonical(&honest, &[]).expect("a colour dummy paired in the colour factors read");
    }

    /// A refusal raised inside the vertex-value fallback: an inner refusal that only says the groups could not
    /// be read or sampled comes out `NotComparedByValue` naming the groups; a named kind keeps its kind and name
    /// (the BMHV bar through `compare_models`: `tests/closed_list.rs`, the tests by kind).
    #[test]
    fn a_refusal_inside_the_fallback_comes_out_typed() {
        for k in [
            ReaderRefusalKind::Unreadable,
            ReaderRefusalKind::EmptyDomain,
            ReaderRefusalKind::UnvisitedGroup,
            ReaderRefusalKind::NotComparedByValue,
        ] {
            let r = fallback_refusal(ReaderRefusal::new(k, "x", "inner"), "op_0 [phi, phi]");
            assert_eq!(
                (r.kind, r.name.as_str()),
                (ReaderRefusalKind::NotComparedByValue, "op_0 [phi, phi]"),
                "{k:?}"
            );
            assert!(
                r.text.ends_with(": inner")
                    && r.text.contains("could not be compared by vertex value")
            );
            println!("KIND\tfallback\t{k:?} -> {:?}\t{}", r.kind, r.text);
        }
        for k in [
            ReaderRefusalKind::NoResultInThisReader,
            ReaderRefusalKind::NotInClosedList,
            ReaderRefusalKind::ReservedSpelling,
            ReaderRefusalKind::DeclaredIndeterminate,
            ReaderRefusalKind::EpsilonDeclaration,
            ReaderRefusalKind::RepeatedName(RecordKind::Parameters),
            ReaderRefusalKind::LaurentBlockDisagrees,
            ReaderRefusalKind::DanglingDummy,
        ] {
            let r = fallback_refusal(
                ReaderRefusal::new(k, "bmhv::bar", "inner"),
                "op_0 [phi, phi]",
            );
            assert_eq!((r.kind, r.name.as_str()), (k, "bmhv::bar"), "{k:?}");
            println!("KIND\tfallback\t{k:?} kept\t{}", r.text);
        }
    }

    #[test]
    fn parse_and_print() {
        let f = parse_product("P(Bar(dummy(1)),1)*Metric(Bar(dummy(1)),Bar(idx(1,1)))*1").unwrap();
        assert_eq!(f.len(), 2);
        assert_eq!(f[0].to_string(), "P(Bar(dummy(1)),1)");
        assert!(parse_product("P(x,1)+Q").is_err());
    }

    #[test]
    fn f_with_a_repeated_index_vanishes_and_signs_are_kept() {
        assert_eq!(
            normal_factor(parse_product("f(1,1,2)").unwrap()[0].clone()).0,
            0
        );
        assert_eq!(
            normal_factor(parse_product("f(2,1,3)").unwrap()[0].clone()).0,
            -1
        );
        assert_eq!(
            normal_factor(parse_product("f(2,3,1)").unwrap()[0].clone()).0,
            1
        );
    }
}

/// The internal parameters of a file that are given by an expression, each
/// resolved into the external parameters (an internal parameter may refer to
/// other internal parameters; a cycle is refused).
fn internal_definitions(doc: &serde_json::Value, what: &str) -> Result<BTreeMap<String, String>> {
    let mut defs: BTreeMap<String, String> = table(doc, "parameters", what)?
        .iter()
        .filter(|p| p["nature"].as_str() == Some("internal"))
        .filter_map(|p| {
            Some((
                p["name"].as_str()?.to_owned(),
                p["expression"].as_str()?.to_owned(),
            ))
        })
        .collect();
    for _ in 0..=defs.len() {
        let snapshot = defs.clone();
        let mut changed = false;
        for v in defs.values_mut() {
            let w = substitute_internals(v, &snapshot, what)?;
            if w != *v {
                *v = w;
                changed = true;
            }
        }
        if !changed {
            return Ok(defs);
        }
    }
    Err(input(format!(
        "{what}: the internal parameters refer to each other in a cycle (refused)"
    )))
}

/// Every identifier of `text` that names an internal parameter replaced by its definition in
/// parentheses (identifiers: letters, digits and `_`, not after a letter, digit, `_` or `:`). An
/// identifier followed by `(` is a HEAD and is never substituted.
///
/// # Errors
///
/// `ReservedSpelling`: an internal parameter named like a head `text` uses (`sqrt` in `sqrt(x)`).
fn substitute_internals(text: &str, defs: &BTreeMap<String, String>, what: &str) -> Result<String> {
    if defs.is_empty() {
        return Ok(text.to_owned());
    }
    let mut out = String::with_capacity(text.len());
    let chars: Vec<char> = text.chars().collect();
    let mut i = 0;
    while i < chars.len() {
        let c = chars[i];
        let starts = (c.is_ascii_alphabetic() || c == '_')
            && (i == 0
                || !(chars[i - 1].is_ascii_alphanumeric()
                    || chars[i - 1] == '_'
                    || chars[i - 1] == ':'));
        if starts {
            let mut j = i;
            while j < chars.len() && (chars[j].is_ascii_alphanumeric() || chars[j] == '_') {
                j += 1;
            }
            let word: String = chars[i..j].iter().collect();
            // An identifier followed by `(` is a head, never an internal parameter
            let head = chars[j..].iter().find(|c| !c.is_whitespace()) == Some(&'(');
            match defs.get(&word) {
                Some(_) if head => {
                    return Err(refused(
                        ReaderRefusalKind::ReservedSpelling,
                        word.as_str(),
                        format!(
                            "{what}: the internal parameter {word:?} is named like the head {word}( used in {text:?} (refused, never substituted into a head)"
                        ),
                    ));
                }
                Some(d) => {
                    out.push('(');
                    out.push_str(d);
                    out.push(')');
                }
                None => out.push_str(&word),
            }
            i = j;
            continue;
        }
        out.push(c);
        i += 1;
    }
    Ok(out)
}

#[cfg(test)]
mod internal_tests {
    use super::*;

    #[test]
    fn internal_parameters_are_substituted_through_chains() {
        let doc = serde_json::json!({"parameters": [
            {"name": "gp", "nature": "external", "expression": null},
            {"name": "P__a", "nature": "internal", "expression": "-43/18*gp^2"},
            {"name": "P", "nature": "internal", "expression": "P__a+P__a"},
            {"name": "ZERO", "nature": "internal", "expression": null}
        ]});
        let d = internal_definitions(&doc, "t").unwrap();
        assert_eq!(d["P"], "(-43/18*gp^2)+(-43/18*gp^2)");
        assert_eq!(
            substitute_internals("1𝑖*P/(16*pi^2)", &d, "t").unwrap(),
            "1𝑖*((-43/18*gp^2)+(-43/18*gp^2))/(16*pi^2)"
        );
        assert_eq!(substitute_internals("gpP+xP", &d, "t").unwrap(), "gpP+xP");
        let cyc = serde_json::json!({"parameters": [
            {"name": "A", "nature": "internal", "expression": "B"},
            {"name": "B", "nature": "internal", "expression": "A"}
        ]});
        assert!(internal_definitions(&cyc, "t").is_err());
    }

    /// An internal parameter `sqrt` used as the head `sqrt(x)`. Without the fix the head is substituted (`(2)(x)`);
    /// with it the text is refused `ReservedSpelling` naming `sqrt`, never substituted. A parameter of another name
    /// next to a head is substituted as before, and so is `sqrt` where no `sqrt(` is used.
    #[test]
    fn an_internal_parameter_named_like_a_head_is_refused_not_substituted() {
        let d: BTreeMap<String, String> = [("sqrt".to_owned(), "2".to_owned())].into();
        let e = match substitute_internals("sqrt(x) + 1", &d, "t") {
            Ok(s) => panic!("the head sqrt( was substituted: {s:?}"),
            Err(BstarError::Refused(r)) => r,
            Err(e) => panic!("not a typed refusal: {e}"),
        };
        assert_eq!(
            (e.kind, e.name.as_str()),
            (ReaderRefusalKind::ReservedSpelling, "sqrt"),
            "{e}"
        );
        assert!(e.text.contains("named like the head sqrt("), "{e}");
        println!("R9D\tsubstitute_internals\tsqrt(x) + 1\t{}", e.text);
        let e = substitute_internals("2*sqrt + sqrt (y)", &d, "t").unwrap_err();
        assert!(
            e.to_string().contains("ReservedSpelling") || e.to_string().contains("sqrt("),
            "{e}"
        );
        assert_eq!(substitute_internals("x*sqrt", &d, "t").unwrap(), "x*(2)");
        let p: BTreeMap<String, String> = [("P".to_owned(), "3".to_owned())].into();
        assert_eq!(substitute_internals("f(P)", &p, "t").unwrap(), "f((3))");
    }
}
