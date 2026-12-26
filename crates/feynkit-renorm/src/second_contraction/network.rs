//! RUNG N (network identity): production's network text against the network the second contraction builds itself,
//! as networks of OPAQUE tensors, equal up to a renaming of summed labels and the DECLARED slot symmetries of the
//! block's tensors (with their signs) and the built-in deltas, and by nothing else (no value, no group identity).
//!
//! My network of a decoration: the block's row texts (`index_model.rules`, read with this module's own parser grammar),
//! bound by MY leg join (`contract::bind_class`): `leg(k)` of a row at a vertex is the half-edge at slot `k - 1`; an
//! external half-edge gives the OPEN label of its class leg and slot, an internal edge ONE summed label per slot shared
//! by its two ends (the propagator delta already eliminated), `sum(n)` a label of its own per vertex. The rows are
//! expanded into products. In every product (mine and production's) the deltas are eliminated by union-find: an
//! open-open delta is kept as a factor, a delta that closes on itself is a LOOP of its space and multiplies the term's
//! dimension number by the declared dimension.
//!
//! Equality: both sides are grouped into ISOMORPHISM classes (a factor bijection by head, slot permutations only
//! inside the declared `symmetric` / `antisymmetric` subsets with their sign, a bijection of summed labels, open labels
//! fixed); a term with an automorphism of sign -1 is zero; per class the coefficients are summed, the class key also
//! holding the parameter monomial and the dimension number. Two networks are EQUAL iff they have the same classes with
//! equal sums: every "equal" is an explicit map, so two different networks are never called equal. `conjugate` is not
//! imposed (antilinear: it relates a network to its conjugate, it is no identity of the network).

use std::collections::{BTreeMap, BTreeSet};

use serde_json::Value;

use super::contract::BoundGraph;
use super::num::K;
use super::vertex::ModelData;
use super::{Result, SecondError};

fn bad(why: impl Into<String>) -> SecondError {
    SecondError::Model(why.into())
}

/// A label: open (class leg 1-based, slot 0-based) or summed.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum L {
    Open(usize, usize),
    Sum(u64),
}

/// A factor: a declared tensor or a normalised built-in delta (`delta[<space>]`, the space the first argument lies in;
/// for a dual pair the lexicographically smaller space comes first).
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Fac {
    pub head: String,
    pub args: Vec<L>,
}

/// A product with its coefficient, parameter monomial and dimension number.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Term {
    pub coef: K,
    pub params: BTreeMap<String, i64>,
    pub dims: Dims,
    pub factors: Vec<Fac>,
}

/// The block's declarations rung N reads: spaces (dimension, dual), tensors (slot spaces, symmetries), particles.
pub struct Block {
    pub spaces: BTreeMap<String, (Dim, String)>,
    pub tensors: BTreeMap<String, (Vec<String>, Vec<(Vec<usize>, i32)>)>,
    pub particles: BTreeMap<String, Vec<String>>,
    pub rules: BTreeMap<String, Vec<(Option<i64>, String)>>,
}

impl Block {
    /// Reads `extensions.hepkit_renorm.index_model` (spaces, tensors' slots and symmetric / antisymmetric subsets,
    /// particles' slots, rules' rows).
    ///
    /// # Errors
    ///
    /// A missing or unreadable field, by name.
    pub fn read(mm: &ModelData) -> Result<Block> {
        let b = mm
            .doc
            .pointer("/extensions/hepkit_renorm/index_model")
            .ok_or_else(|| bad("the model has no index_model block"))?;
        let mut spaces = BTreeMap::new();
        for s in b["index_spaces"].as_array().into_iter().flatten() {
            let name = s["name"]
                .as_str()
                .ok_or_else(|| bad("a space without name"))?
                .to_owned();
            let dim = match &s["dim"] {
                Value::Number(n) => Dim::Num(i128::from(
                    n.as_i64()
                        .ok_or_else(|| bad(format!("space {name}: dimension")))?,
                )),
                Value::String(sym) => Dim::Sym(sym.clone()),
                other => return Err(bad(format!("space {name}: dimension {other}"))),
            };
            let dual = match s["dual"].as_str() {
                Some("self") => name.clone(),
                Some(d) => d.to_owned(),
                None => return Err(bad(format!("space {name}: no dual"))),
            };
            spaces.insert(name, (dim, dual));
        }
        let mut tensors = BTreeMap::new();
        for t in b["tensors"].as_array().into_iter().flatten() {
            let name = t["name"]
                .as_str()
                .ok_or_else(|| bad("a tensor without name"))?
                .to_owned();
            let slots: Vec<String> = t["slots"]
                .as_array()
                .into_iter()
                .flatten()
                .map(|s| s.as_str().unwrap_or_default().to_owned())
                .collect();
            let mut subsets = Vec::new();
            for (key, sign) in [("symmetric", 1), ("antisymmetric", -1)] {
                for g in t[key].as_array().into_iter().flatten() {
                    let idx: Vec<usize> = g
                        .as_array()
                        .into_iter()
                        .flatten()
                        .filter_map(|x| x.as_u64().map(|x| x as usize))
                        .collect();
                    if idx.iter().any(|i| *i >= slots.len()) {
                        return Err(bad(format!(
                            "tensor {name}: {key} subset {idx:?} beyond its slots"
                        )));
                    }
                    subsets.push((idx, sign));
                }
            }
            tensors.insert(name, (slots, subsets));
        }
        let mut particles = BTreeMap::new();
        for (p, v) in b["particles"].as_object().into_iter().flatten() {
            let slots: Vec<String> = v["slots"]
                .as_array()
                .into_iter()
                .flatten()
                .map(|s| s.as_str().unwrap_or_default().to_owned())
                .collect();
            particles.insert(p.clone(), slots);
        }
        let mut rules = BTreeMap::new();
        for (r, v) in b["rules"].as_object().into_iter().flatten() {
            let rows: Vec<(Option<i64>, String)> = v["rows"]
                .as_array()
                .into_iter()
                .flatten()
                .map(|row| {
                    (
                        row["label"].as_i64(),
                        row["network"].as_str().unwrap_or_default().to_owned(),
                    )
                })
                .collect();
            rules.insert(r.clone(), rows);
        }
        Ok(Block {
            spaces,
            tensors,
            particles,
            rules,
        })
    }

    /// The slots of a particle's entry: its own, or for an antiparticle the duals of its particle's, in order.
    ///
    /// # Errors
    ///
    /// A particle without an entry, by name.
    pub fn entry(&self, mm: &ModelData, particle: &str) -> Result<Vec<String>> {
        if let Some(s) = self.particles.get(particle) {
            return Ok(s.clone());
        }
        let anti = &mm.particle(particle)?.antiname;
        let s = self.particles.get(anti).ok_or_else(|| {
            bad(format!(
                "particle {particle} (and its antiparticle {anti}) has no entry in the block"
            ))
        })?;
        s.iter().map(|x| self.dual(x)).collect()
    }

    pub fn dual(&self, space: &str) -> Result<String> {
        self.spaces
            .get(space)
            .map(|x| x.1.clone())
            .ok_or_else(|| bad(format!("undeclared space {space}")))
    }

    fn dim_of(&self, space: &str) -> Result<Dim> {
        self.spaces
            .get(space)
            .map(|x| x.0.clone())
            .ok_or_else(|| bad(format!("undeclared space {space}")))
    }

    /// A NUMERIC dimension (the value controls only).
    fn dim(&self, space: &str) -> Result<i128> {
        match self.dim_of(space)? {
            Dim::Num(n) => Ok(n),
            Dim::Sym(s) => Err(bad(format!("space {space} has the symbolic dimension {s}"))),
        }
    }

    /// The allowed slot permutations of a head with their signs (the product of its declared subsets' permutations).
    fn perms(&self, head: &str, arity: usize) -> Vec<(Vec<usize>, i32)> {
        let subsets: Vec<(Vec<usize>, i32)> = if let Some((_, s)) = self.tensors.get(head) {
            s.clone()
        } else if let Some(sp) = head
            .strip_prefix("delta[")
            .and_then(|h| h.strip_suffix(']'))
        {
            // the built-in delta: symmetric on a self-dual space, oriented on a dual pair
            if self.spaces.get(sp).is_some_and(|x| x.1 == sp) {
                vec![(vec![0, 1], 1)]
            } else {
                Vec::new()
            }
        } else {
            Vec::new()
        };
        let mut out: Vec<(Vec<usize>, i32)> = vec![((0..arity).collect(), 1)];
        for (idx, sign) in subsets {
            let mut next = Vec::new();
            for (p, s) in &out {
                for (q, qs) in permutations(idx.len()) {
                    let mut np = p.clone();
                    for (a, b) in idx.iter().zip(&q) {
                        np[*a] = p[idx[*b]];
                    }
                    next.push((np, s * if sign < 0 { qs } else { 1 }));
                }
            }
            out = next;
        }
        out
    }
}

/// All permutations of `0..n` with their parity signs.
fn permutations(n: usize) -> Vec<(Vec<usize>, i32)> {
    fn rec(cur: &mut Vec<usize>, used: &mut Vec<bool>, n: usize, out: &mut Vec<(Vec<usize>, i32)>) {
        if cur.len() == n {
            let mut inv = 0;
            for i in 0..n {
                for j in i + 1..n {
                    if cur[i] > cur[j] {
                        inv += 1;
                    }
                }
            }
            out.push((cur.clone(), if inv % 2 == 0 { 1 } else { -1 }));
            return;
        }
        for k in 0..n {
            if !used[k] {
                used[k] = true;
                cur.push(k);
                rec(cur, used, n, out);
                cur.pop();
                used[k] = false;
            }
        }
    }
    let mut out = Vec::new();
    rec(&mut Vec::new(), &mut vec![false; n], n, &mut out);
    out
}

// ------------------------------------------------------------------------------------------ the row grammar

/// A raw argument of a row: `leg(k)`, `leg(k, n)` or `sum(n)`.
#[derive(Clone, Debug, PartialEq, Eq)]
enum RowArg {
    Leg(usize, usize),
    Sum(u64),
}

#[derive(Clone, Debug)]
struct RowFactor {
    head: String,
    /// for a delta: its declared space
    space: Option<String>,
    args: Vec<RowArg>,
}

#[derive(Clone, Debug)]
struct RowProduct {
    coef: K,
    factors: Vec<RowFactor>,
}

fn split_depth(s: &str, sep: &[char]) -> Vec<(char, String)> {
    let mut out = Vec::new();
    let mut depth = 0i32;
    let mut cur = String::new();
    let mut lead = '+';
    for (i, c) in s.chars().enumerate() {
        match c {
            '(' | '[' => depth += 1,
            ')' | ']' => depth -= 1,
            _ => {}
        }
        if depth == 0 && sep.contains(&c) {
            if i == 0 || cur.is_empty() {
                if c == '-' {
                    lead = if lead == '-' { '+' } else { '-' };
                }
                continue;
            }
            out.push((lead, std::mem::take(&mut cur)));
            lead = c;
            continue;
        }
        cur.push(c);
    }
    if !cur.is_empty() {
        out.push((lead, cur));
    }
    out
}

fn parse_row(text: &str) -> Result<Vec<RowProduct>> {
    let t: String = text.chars().filter(|c| !c.is_whitespace()).collect();
    let err = |why: String| bad(format!("row {text:?}: {why}"));
    let mut out = Vec::new();
    for (sign, term) in split_depth(&t, &['+', '-']) {
        let mut coef = if sign == '-' { K::int(-1) } else { K::ONE };
        let mut factors = Vec::new();
        for (_, f) in split_depth(&term, &['*']) {
            let first = f.chars().next().unwrap_or(' ');
            if first.is_ascii_digit() || first == '(' || f == "i" {
                let num = f
                    .strip_prefix('(')
                    .and_then(|x| x.strip_suffix(')'))
                    .unwrap_or(&f);
                coef = coef.mul(&K::parse(num).map_err(|e| err(e.to_string()))?)?;
                continue;
            }
            let open = f.find('(').ok_or_else(|| err(format!("factor {f}")))?;
            let (head, space) = match f[..open]
                .strip_prefix("delta[")
                .and_then(|h| h.strip_suffix(']'))
            {
                Some(sp) => ("delta".to_owned(), Some(sp.to_owned())),
                None => (f[..open].to_owned(), None),
            };
            let inner = f[open + 1..]
                .strip_suffix(')')
                .ok_or_else(|| err(format!("factor {f} not closed")))?;
            let mut args = Vec::new();
            for (_, a) in split_depth(inner, &[',']) {
                if let Some(r) = a.strip_prefix("leg(").and_then(|r| r.strip_suffix(')')) {
                    let mut it = r.split(',');
                    let k: usize = it
                        .next()
                        .and_then(|x| x.parse().ok())
                        .ok_or_else(|| err(format!("argument {a}")))?;
                    let n: usize = match it.next() {
                        Some(x) => x.parse().map_err(|_| err(format!("argument {a}")))?,
                        None => 1,
                    };
                    args.push(RowArg::Leg(k, n));
                } else if let Some(r) = a.strip_prefix("sum(").and_then(|r| r.strip_suffix(')')) {
                    args.push(RowArg::Sum(
                        r.parse().map_err(|_| err(format!("argument {a}")))?,
                    ));
                } else {
                    return Err(err(format!("argument {a:?}")));
                }
            }
            factors.push(RowFactor { head, space, args });
        }
        out.push(RowProduct { coef, factors });
    }
    Ok(out)
}

/// Per factor kind: the slot spaces (a delta: its space and the dual).
fn factor_spaces(block: &Block, f: &RowFactor) -> Result<Vec<String>> {
    match &f.space {
        Some(sp) => Ok(vec![sp.clone(), block.dual(sp)?]),
        None => block
            .tensors
            .get(&f.head)
            .map(|x| x.0.clone())
            .ok_or_else(|| bad(format!("undeclared tensor {}", f.head))),
    }
}

// ------------------------------------------------------------------------------------------ normalising a product

/// A raw product before delta elimination: factors with a space per argument for deltas.
struct RawProduct {
    coef: K,
    params: BTreeMap<String, i64>,
    /// tensors (head, args)
    tensors: Vec<(String, Vec<L>)>,
    /// deltas (space of the first argument, a, b)
    deltas: Vec<(String, L, L)>,
}

/// The canonical delta head and argument order: the lexicographically smaller of a dual pair first.
fn delta_factor(block: &Block, space: &str, a: L, b: L) -> Result<Fac> {
    let dual = block.dual(space)?;
    if dual == space {
        return Ok(Fac {
            head: format!("delta[{space}]"),
            args: vec![a, b],
        });
    }
    Ok(if space <= dual.as_str() {
        Fac {
            head: format!("delta[{space}]"),
            args: vec![a, b],
        }
    } else {
        Fac {
            head: format!("delta[{dual}]"),
            args: vec![b, a],
        }
    })
}

/// Eliminates the deltas of a product (module documentation).
fn normalise(block: &Block, p: RawProduct) -> Result<Term> {
    let mut parent: BTreeMap<L, L> = BTreeMap::new();
    fn find(parent: &mut BTreeMap<L, L>, x: L) -> L {
        let mut r = x;
        while let Some(&q) = parent.get(&r) {
            if q == r {
                break;
            }
            r = q;
        }
        let mut y = x;
        while let Some(&q) = parent.get(&y) {
            if q == y {
                break;
            }
            parent.insert(y, r);
            y = q;
        }
        r
    }
    let mut dims = Dims::one();
    let mut kept: Vec<Fac> = Vec::new();
    // open-open deltas are kept; a delta between labels already joined is a loop
    for (space, a, b) in &p.deltas {
        let (ra, rb) = (find(&mut parent, *a), find(&mut parent, *b));
        if ra == rb {
            match block.dim_of(space)? {
                Dim::Num(n) => dims.number = dims.number.mul(&K::int(n))?,
                Dim::Sym(s) => *dims.symbols.entry(s).or_default() += 1,
            }
            continue;
        }
        match (ra, rb) {
            (L::Open(..), L::Open(..)) => {
                kept.push(delta_factor(block, space, ra, rb)?);
                // both ends are now used; join them so that a later delta to either closes nothing wrongly
                parent.insert(rb, ra);
            }
            (L::Open(..), _) => {
                parent.insert(rb, ra);
            }
            (_, L::Open(..)) => {
                parent.insert(ra, rb);
            }
            _ => {
                parent.insert(rb, ra);
            }
        }
    }
    let mut factors: Vec<Fac> = Vec::new();
    for (h, args) in &p.tensors {
        factors.push(Fac {
            head: h.clone(),
            args: args.iter().map(|x| find(&mut parent, *x)).collect(),
        });
    }
    factors.extend(kept);
    Ok(Term {
        coef: p.coef,
        params: p.params,
        dims,
        factors,
    })
}

// ------------------------------------------------------------------------------------------ this module's network

/// My network of a decoration (module documentation): the expanded, delta-eliminated terms.
///
/// # Errors
///
/// A rule without rows in the block, a row argument that binds no leg or a slot of another space, by name.
pub fn my_network(
    block: &Block,
    mm: &ModelData,
    graph: &BoundGraph,
    rows_chosen: &BTreeMap<i64, usize>,
) -> Result<Vec<Term>> {
    // edge variable -> open label (class leg, slot) when external
    let mut external: BTreeMap<usize, usize> = BTreeMap::new();
    for (k, (e, _, _)) in graph.externals.iter().enumerate() {
        external.insert(*e, k + 1);
    }
    let mut products: Vec<RawProduct> = vec![RawProduct {
        coef: K::ONE,
        params: BTreeMap::new(),
        tensors: Vec::new(),
        deltas: Vec::new(),
    }];
    for v in &graph.vertices {
        let parts = mm.rule_particles(mm.rule(&v.rule)?);
        let parsed = match block.rules.get(&v.rule) {
            Some(rows) => {
                let row = rows_chosen.get(&v.id).copied().unwrap_or(0);
                let (_, text) = rows
                    .get(row)
                    .ok_or_else(|| bad(format!("rule {} has no row {row}", v.rule)))?;
                parse_row(text)?
            }
            // the block has an entry only for a rule with declared slots: a rule none of whose legs has a slot
            // is the unit network; one with a slot and no entry is refused
            None => {
                for p in &parts {
                    if !block.entry(mm, p)?.is_empty() {
                        return Err(bad(format!(
                            "rule {} has no rows in the block but its leg {p} has slots",
                            v.rule
                        )));
                    }
                }
                vec![RowProduct {
                    coef: K::ONE,
                    factors: Vec::new(),
                }]
            }
        };
        let label = |arg: &RowArg, space: &str| -> Result<L> {
            match arg {
                RowArg::Sum(n) => Ok(L::Sum(1_000_000 + (v.id as u64) * 1000 + n)),
                RowArg::Leg(k, n) => {
                    let leg = k
                        .checked_sub(1)
                        .ok_or_else(|| bad(format!("rule {}: leg(0)", v.rule)))?;
                    let p = parts
                        .get(leg)
                        .ok_or_else(|| bad(format!("rule {}: leg({k}) beyond its legs", v.rule)))?;
                    let entry = block.entry(mm, p)?;
                    let slot = entry
                        .iter()
                        .enumerate()
                        .filter(|(_, s)| s.as_str() == space)
                        .map(|(i, _)| i)
                        .nth(n - 1)
                        .ok_or_else(|| {
                            bad(format!(
                                "rule {}: leg({k}, {n}) of particle {p} has no slot in {space} (entry {entry:?})",
                                v.rule
                            ))
                        })?;
                    let e = v.legs[leg];
                    Ok(match external.get(&e) {
                        Some(c) => L::Open(*c, slot),
                        None => L::Sum((e as u64) * 100 + slot as u64),
                    })
                }
            }
        };
        let mut next = Vec::new();
        for base in &products {
            for rp in &parsed {
                let mut np = RawProduct {
                    coef: base.coef.mul(&rp.coef)?,
                    params: base.params.clone(),
                    tensors: base.tensors.clone(),
                    deltas: base.deltas.clone(),
                };
                for f in &rp.factors {
                    let spaces = factor_spaces(block, f)?;
                    if spaces.len() != f.args.len() {
                        return Err(bad(format!(
                            "rule {}: {} with {} arguments",
                            v.rule,
                            f.head,
                            f.args.len()
                        )));
                    }
                    let args: Vec<L> = f
                        .args
                        .iter()
                        .zip(&spaces)
                        .map(|(a, s)| label(a, s))
                        .collect::<Result<_>>()?;
                    match &f.space {
                        Some(sp) => np.deltas.push((sp.clone(), args[0], args[1])),
                        None => np.tensors.push((f.head.clone(), args)),
                    }
                }
                next.push(np);
            }
        }
        products = next;
    }
    products.into_iter().map(|p| normalise(block, p)).collect()
}

/// Production's network terms (a `networks.jsonl` line's `network.terms`), delta-eliminated the same way.
///
/// # Errors
///
/// An unreadable term, a symbolic dimension (none in the SM), by name.
pub fn production_network(block: &Block, line: &Value) -> Result<Vec<Term>> {
    let mut out = Vec::new();
    for t in line["network"]["terms"].as_array().into_iter().flatten() {
        let coef = K::parse(
            t["coef"]
                .as_str()
                .ok_or_else(|| bad("a term without coef"))?,
        )?;
        let mut params = BTreeMap::new();
        for (k, v) in t["params"].as_object().into_iter().flatten() {
            params.insert(
                k.clone(),
                v.as_i64().ok_or_else(|| bad(format!("param {k}")))?,
            );
        }
        let mut symbols = BTreeMap::new();
        for (k, v) in t["dims"]["symbols"].as_object().into_iter().flatten() {
            symbols.insert(
                k.clone(),
                v.as_i64().ok_or_else(|| bad(format!("dims symbol {k}")))?,
            );
        }
        let number = match &t["dims"]["number"] {
            Value::Number(n) => K::int(i128::from(n.as_i64().ok_or_else(|| bad("dims.number"))?)),
            Value::String(s) => K::parse(s)?,
            other => return Err(bad(format!("dims.number {other}"))),
        };
        let mut tensors = Vec::new();
        let mut deltas = Vec::new();
        for f in t["factors"].as_array().into_iter().flatten() {
            let args: Vec<L> = f["args"]
                .as_array()
                .into_iter()
                .flatten()
                .map(|a| {
                    if let Some(n) = a.get("sum") {
                        n.as_u64()
                            .map(L::Sum)
                            .ok_or_else(|| bad(format!("label {a}")))
                    } else {
                        match (a["leg"].as_u64(), a["slot"].as_u64()) {
                            (Some(l), Some(s)) => Ok(L::Open(l as usize, s as usize)),
                            _ => Err(bad(format!("label {a}"))),
                        }
                    }
                })
                .collect::<Result<_>>()?;
            let head = f["head"].as_str().unwrap_or_default();
            if head == "delta" {
                let sp = f["space"]
                    .as_str()
                    .ok_or_else(|| bad("a delta without space"))?;
                if args.len() != 2 {
                    return Err(bad("a delta without two arguments"));
                }
                deltas.push((sp.to_owned(), args[0], args[1]));
            } else {
                if !block.tensors.contains_key(head) {
                    return Err(bad(format!(
                        "production writes the undeclared head {head:?}"
                    )));
                }
                tensors.push((head.to_owned(), args));
            }
        }
        let mut term = normalise(
            block,
            RawProduct {
                coef,
                params,
                tensors,
                deltas,
            },
        )?;
        term.dims = term.dims.times(&Dims { number, symbols })?;
        out.push(term);
    }
    Ok(out)
}

// ------------------------------------------------------------------------------------------ isomorphism

/// Searches a map of `a` onto `b` (module documentation); with `want_negative` only maps of sign -1 count. Returns
/// the sign of the first map found.
fn iso(block: &Block, a: &[Fac], b: &[Fac], want_negative: bool) -> Option<i32> {
    if a.len() != b.len() {
        return None;
    }
    // quick invariant: the multiset of heads and of open labels per head
    let sig = |x: &[Fac]| -> Vec<(String, Vec<L>)> {
        let mut v: Vec<(String, Vec<L>)> = x
            .iter()
            .map(|f| {
                let mut o: Vec<L> = f
                    .args
                    .iter()
                    .filter(|l| matches!(l, L::Open(..)))
                    .copied()
                    .collect();
                o.sort();
                (f.head.clone(), o)
            })
            .collect();
        v.sort();
        v
    };
    if sig(a) != sig(b) {
        return None;
    }
    // order a's factors: those with open labels first, then by connection to placed ones
    let n = a.len();
    let perms: Vec<Vec<(Vec<usize>, i32)>> = a
        .iter()
        .map(|f| block.perms(&f.head, f.args.len()))
        .collect();
    struct St<'s> {
        used: Vec<bool>,
        fwd: BTreeMap<u64, u64>,
        bwd: BTreeMap<u64, u64>,
        a: &'s [Fac],
        b: &'s [Fac],
        perms: &'s [Vec<(Vec<usize>, i32)>],
        want_negative: bool,
    }
    fn rec(st: &mut St, i: usize, sign: i32) -> Option<i32> {
        if i == st.a.len() {
            return if st.want_negative && sign > 0 {
                None
            } else {
                Some(sign)
            };
        }
        let fa = &st.a[i];
        for j in 0..st.b.len() {
            if st.used[j] || st.b[j].head != fa.head {
                continue;
            }
            for (perm, ps) in &st.perms[i] {
                // a.args[t] -> b.args[perm[t]]
                let mut added: Vec<u64> = Vec::new();
                let mut ok = true;
                for (t, la) in fa.args.iter().enumerate() {
                    let lb = st.b[j].args[perm[t]];
                    match (la, lb) {
                        (L::Open(..), _) | (_, L::Open(..)) => {
                            if *la != lb {
                                ok = false;
                            }
                        }
                        (L::Sum(x), L::Sum(y)) => match (st.fwd.get(x), st.bwd.get(&y)) {
                            (Some(fx), _) if *fx != y => ok = false,
                            (_, Some(by)) if by != x => ok = false,
                            (None, None) => {
                                st.fwd.insert(*x, y);
                                st.bwd.insert(y, *x);
                                added.push(*x);
                            }
                            _ => {}
                        },
                    }
                    if !ok {
                        break;
                    }
                }
                if ok {
                    st.used[j] = true;
                    if let Some(s) = rec(st, i + 1, sign * ps) {
                        return Some(s);
                    }
                    st.used[j] = false;
                }
                for x in added {
                    if let Some(y) = st.fwd.remove(&x) {
                        st.bwd.remove(&y);
                    }
                }
            }
        }
        None
    }
    let mut st = St {
        used: vec![false; n],
        fwd: BTreeMap::new(),
        bwd: BTreeMap::new(),
        a,
        b,
        perms: &perms,
        want_negative,
    };
    rec(&mut st, 0, 1)
}

/// A network grouped into classes: (representative factors, params, dims, summed coefficient).
pub type Classes = Vec<(Vec<Fac>, BTreeMap<String, i64>, Dims, K)>;

/// Groups terms into isomorphism classes (zero terms dropped, zero sums dropped).
///
/// # Errors
///
/// An overflow.
pub fn classes(block: &Block, terms: &[Term]) -> Result<Classes> {
    let mut out: Classes = Vec::new();
    for t in terms {
        if t.coef.is_zero() || t.dims.number.is_zero() {
            continue;
        }
        // a term with an automorphism of sign -1 is zero
        if iso(block, &t.factors, &t.factors, true).is_some() {
            continue;
        }
        let mut placed = false;
        for c in out.iter_mut() {
            if c.1 != t.params || c.2 != t.dims {
                continue;
            }
            if let Some(s) = iso(block, &t.factors, &c.0, false) {
                c.3 = c.3.add(&t.coef.mul(&K::int(i128::from(s)))?)?;
                placed = true;
                break;
            }
        }
        if !placed {
            out.push((t.factors.clone(), t.params.clone(), t.dims.clone(), t.coef));
        }
    }
    out.retain(|c| !c.3.is_zero());
    Ok(out)
}

/// Whether two networks are equal (module documentation); `None` when equal, else the first difference.
///
/// # Errors
///
/// An overflow.
pub fn compare_networks(block: &Block, mine: &[Term], theirs: &[Term]) -> Result<Option<String>> {
    let a = classes(block, mine)?;
    let b = classes(block, theirs)?;
    let mut matched = vec![false; b.len()];
    for (fa, pa, da, ca) in &a {
        let mut found = false;
        for (j, (fb, pb, db, cb)) in b.iter().enumerate() {
            if matched[j] || pa != pb || da != db {
                continue;
            }
            if let Some(s) = iso(block, fa, fb, false) {
                if ca.mul(&K::int(i128::from(s)))? != *cb {
                    return Ok(Some(format!(
                        "the class of {} has coefficient {} in mine and {} in production's (sign of the map {s})",
                        text(fa),
                        ca,
                        cb
                    )));
                }
                matched[j] = true;
                found = true;
                break;
            }
        }
        if !found {
            return Ok(Some(format!(
                "my term {} (dims {da}, coefficient {ca}) has no isomorphic term in production's network",
                text(fa)
            )));
        }
    }
    if let Some(j) = matched.iter().position(|m| !m) {
        return Ok(Some(format!(
            "production's term {} (dims {}, coefficient {}) has no isomorphic term in mine",
            text(&b[j].0),
            b[j].2,
            b[j].3
        )));
    }
    Ok(None)
}

/// A print of a product.
pub fn text(f: &[Fac]) -> String {
    f.iter()
        .map(|x| {
            format!(
                "{}({})",
                x.head,
                x.args
                    .iter()
                    .map(|l| match l {
                        L::Open(a, b) => format!("o({a},{b})"),
                        L::Sum(n) => format!("s({n})"),
                    })
                    .collect::<Vec<_>>()
                    .join(",")
            )
        })
        .collect::<Vec<_>>()
        .join("*")
}

/// The set of open labels a network uses (a cheap consistency check of a join).
pub fn open_labels(terms: &[Term]) -> BTreeSet<L> {
    terms
        .iter()
        .flat_map(|t| t.factors.iter().flat_map(|f| f.args.iter().copied()))
        .filter(|l| matches!(l, L::Open(..)))
        .collect()
}

/// Anomalies of a canonical text (production's): terms that are zero by an automorphism of sign -1 (a structural
/// zero its canonical form should have dropped), and pairs of terms in ONE isomorphism class (with equal params and
/// dims) that it did not merge. Each as the printed term(s).
pub fn canonical_anomalies(block: &Block, terms: &[Term]) -> (Vec<String>, Vec<String>) {
    let mut zeros = Vec::new();
    let mut unmerged = Vec::new();
    for (i, t) in terms.iter().enumerate() {
        if iso(block, &t.factors, &t.factors, true).is_some() {
            zeros.push(text(&t.factors));
        }
        for u in &terms[i + 1..] {
            if t.params == u.params
                && t.dims == u.dims
                && iso(block, &t.factors, &u.factors, false).is_some()
            {
                unmerged.push(format!("{} ~ {}", text(&t.factors), text(&u.factors)));
            }
        }
    }
    (zeros, unmerged)
}

/// The difference of two networks located to a side: the classes only in mine, only in production's, and those in
/// both with different sums (each printed with its dims and coefficient). Empty when equal.
///
/// # Errors
///
/// An overflow.
pub fn located_difference(block: &Block, mine: &[Term], theirs: &[Term]) -> Result<Value> {
    let a = classes(block, mine)?;
    let b = classes(block, theirs)?;
    let mut matched = vec![false; b.len()];
    let mut only_mine = Vec::new();
    let mut different = Vec::new();
    for (fa, pa, da, ca) in &a {
        let mut found = false;
        for (j, (fb, pb, db, cb)) in b.iter().enumerate() {
            if matched[j] || pa != pb || da != db {
                continue;
            }
            if let Some(s) = iso(block, fa, fb, false) {
                matched[j] = true;
                found = true;
                let ca_s = ca.mul(&K::int(i128::from(s)))?;
                if ca_s != *cb {
                    different.push(serde_json::json!({"term": text(fa), "dims": da.text(), "mine": ca_s.text(), "production": cb.text()}));
                }
                break;
            }
        }
        if !found {
            only_mine
                .push(serde_json::json!({"term": text(fa), "dims": da.text(), "coef": ca.text()}));
        }
    }
    let only_theirs: Vec<Value> = b
        .iter()
        .zip(&matched)
        .filter(|(_, m)| !**m)
        .map(|((f, _, d, c), _)| serde_json::json!({"term": text(f), "dims": d.text(), "coef": c.text()}))
        .collect();
    if only_mine.is_empty() && only_theirs.is_empty() && different.is_empty() {
        return Ok(Value::Null);
    }
    Ok(
        serde_json::json!({"only_mine": only_mine, "only_production": only_theirs, "both_different_sums": different}),
    )
}

// ------------------------------------------------------------------------------------------ values (controls only)

/// The role of a declared tensor at the SM's values (from the class line's `heads.groups`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Role {
    Generator,
    Structure,
    Dsym,
    Epsilon,
}

/// Roles of the declared tensors and the representation of each declared space, read from `heads.groups`.
pub fn roles_of(
    line: &Value,
) -> (
    BTreeMap<String, (super::tables::Group, Role)>,
    BTreeMap<String, (super::tables::Group, super::tables::Rep)>,
) {
    use super::tables::{Group, Rep};
    let mut roles = BTreeMap::new();
    let mut spaces = BTreeMap::new();
    for g in line["heads"]["groups"].as_array().into_iter().flatten() {
        let group = match (g["kind"].as_str(), g["n"].as_u64()) {
            (Some("SU"), Some(2)) => Group::Su2,
            (Some("SU"), Some(3)) => Group::Su3,
            _ => continue,
        };
        for (r, rep) in [
            ("A", Rep::Adjoint),
            ("F", Rep::Fundamental),
            ("Fbar", Rep::Antifundamental),
        ] {
            if let Some(s) = g["spaces"][r].as_str() {
                spaces.insert(s.to_owned(), (group, rep));
            }
        }
        if let Some(t) = g["T"]["tensor"].as_str() {
            roles.insert(t.to_owned(), (group, Role::Generator));
        }
        if let Some(t) = g["structure"].as_str() {
            roles.insert(t.to_owned(), (group, Role::Structure));
        }
        if let Some(t) = g["dsym"].as_str() {
            roles.insert(t.to_owned(), (group, Role::Dsym));
        }
        for e in g["epsf"].as_array().into_iter().flatten() {
            if let Some(t) = e["tensor"].as_str() {
                roles.insert(t.to_owned(), (group, Role::Epsilon));
            }
        }
    }
    (roles, spaces)
}

/// The dense value of a network over the class legs with the second contraction's tables (CONTROLS ONLY: rung N
/// itself never evaluates). Closed loops enter through `dims`.
///
/// # Errors
///
/// A head without a role, a slot of an undeclared space, an overflow.
pub fn values(
    block: &Block,
    terms: &[Term],
    tables: &super::tables::Tables,
    line: &Value,
    legs: &[super::invariance::LegSpace],
    slots: &[Vec<super::basis::Slot>],
) -> Result<Vec<K>> {
    use super::tables::{Group, Rep};
    let (roles, space_rep) = roles_of(line);
    let dims: Vec<usize> = legs.iter().map(super::invariance::LegSpace::dim).collect();
    let total: usize = dims.iter().product();
    let mut out = vec![K::ZERO; total];
    for t in terms {
        // slot spaces of each factor
        let fspaces: Vec<Vec<String>> = t
            .factors
            .iter()
            .map(|f| {
                match f
                    .head
                    .strip_prefix("delta[")
                    .and_then(|h| h.strip_suffix(']'))
                {
                    Some(sp) => Ok(vec![sp.to_owned(), block.dual(sp)?]),
                    None => block
                        .tensors
                        .get(&f.head)
                        .map(|x| x.0.clone())
                        .ok_or_else(|| bad(format!("head {}", f.head))),
                }
            })
            .collect::<Result<_>>()?;
        let mut summed: Vec<(u64, usize)> = Vec::new();
        for (f, sp) in t.factors.iter().zip(&fspaces) {
            for (l, s) in f.args.iter().zip(sp) {
                if let L::Sum(n) = l
                    && !summed.iter().any(|x| x.0 == *n)
                {
                    summed.push((*n, block.dim(s)? as usize));
                }
            }
        }
        if !t.dims.symbols.is_empty() {
            return Err(bad("values of a network with symbolic dimensions"));
        }
        let coef = t.coef.mul(&t.dims.number)?;
        for (flat, o) in out.iter_mut().enumerate() {
            let tuple = super::invariance::decode(flat, &dims);
            let mut idx = vec![0usize; summed.len()];
            loop {
                let comp = |l: &L| -> usize {
                    match l {
                        L::Open(leg, slot) => {
                            let (s, c) = legs[leg - 1].split(tuple[leg - 1]);
                            if slots[leg - 1][*slot].group == Group::Su2 {
                                s
                            } else {
                                c
                            }
                        }
                        L::Sum(n) => idx[summed.iter().position(|x| x.0 == *n).expect("summed")],
                    }
                };
                let mut v = coef;
                for (f, sp) in t.factors.iter().zip(&fspaces) {
                    let x: Vec<usize> = f.args.iter().map(comp).collect();
                    let val = if f.head.starts_with("delta[") {
                        if x[0] == x[1] { K::ONE } else { K::ZERO }
                    } else {
                        let (g, role) = *roles
                            .get(&f.head)
                            .ok_or_else(|| bad(format!("no role for {}", f.head)))?;
                        let gt = tables.group(g);
                        match role {
                            Role::Generator => {
                                let pos = |r: Rep| {
                                    sp.iter()
                                        .position(|s| space_rep.get(s).map(|x| x.1) == Some(r))
                                        .expect("slot")
                                };
                                gt.fund[x[pos(Rep::Adjoint)]][x[pos(Rep::Antifundamental)]]
                                    [x[pos(Rep::Fundamental)]]
                            }
                            Role::Structure => gt.f[x[0]][x[1]][x[2]],
                            Role::Dsym => gt.d[x[0]][x[1]][x[2]],
                            Role::Epsilon => {
                                let mut sign = 1i128;
                                let mut zero = false;
                                for i in 0..x.len() {
                                    for j in i + 1..x.len() {
                                        if x[i] == x[j] {
                                            zero = true;
                                        } else if x[i] > x[j] {
                                            sign = -sign;
                                        }
                                    }
                                }
                                if zero { K::ZERO } else { K::int(sign) }
                            }
                        }
                    };
                    if val.is_zero() {
                        v = K::ZERO;
                        break;
                    }
                    v = v.mul(&val)?;
                }
                if !v.is_zero() {
                    *o = o.add(&v)?;
                }
                let mut p = 0;
                loop {
                    if p == summed.len() {
                        break;
                    }
                    idx[p] += 1;
                    if idx[p] < summed[p].1 {
                        break;
                    }
                    idx[p] = 0;
                    p += 1;
                }
                if p == summed.len() {
                    break;
                }
            }
        }
    }
    Ok(out)
}

/// A declared dimension: a number or a symbol.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Dim {
    Num(i128),
    Sym(String),
}

/// The dimension factor of a term: a number times a monomial of dimension symbols.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Dims {
    pub number: K,
    pub symbols: BTreeMap<String, i64>,
}

impl Dims {
    pub fn one() -> Dims {
        Dims {
            number: K::ONE,
            symbols: BTreeMap::new(),
        }
    }

    /// The product of two dimension factors.
    ///
    /// # Errors
    ///
    /// An overflow.
    pub fn times(&self, o: &Dims) -> Result<Dims> {
        let mut symbols = self.symbols.clone();
        for (k, v) in &o.symbols {
            *symbols.entry(k.clone()).or_default() += v;
        }
        symbols.retain(|_, v| *v != 0);
        Ok(Dims {
            number: self.number.mul(&o.number)?,
            symbols,
        })
    }

    /// The symbols set to numbers (`values`), every symbol bound.
    ///
    /// # Errors
    ///
    /// An unbound symbol, an overflow.
    pub fn bound(&self, values: &BTreeMap<String, i128>) -> Result<Dims> {
        let mut number = self.number;
        for (s, p) in &self.symbols {
            let v = values
                .get(s)
                .ok_or_else(|| bad(format!("the dimension symbol {s} is not bound")))?;
            for _ in 0..*p {
                number = number.mul(&K::int(*v))?;
            }
        }
        Ok(Dims {
            number,
            symbols: BTreeMap::new(),
        })
    }

    pub fn text(&self) -> String {
        let mut t = self.number.text();
        for (s, p) in &self.symbols {
            t.push_str(&format!("*{s}^{p}"));
        }
        t
    }
}

impl std::fmt::Display for Dims {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.text())
    }
}

/// Terms with their dimension symbols bound to numbers (the tie of a symbolic-dimension run to the numeric one).
///
/// # Errors
///
/// An unbound symbol, an overflow.
pub fn bind_dims(terms: &[Term], values: &BTreeMap<String, i128>) -> Result<Vec<Term>> {
    terms
        .iter()
        .map(|t| {
            Ok(Term {
                dims: t.dims.bound(values)?,
                ..t.clone()
            })
        })
        .collect()
}
