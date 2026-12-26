//! The structure sets: enumeration of barred candidates, the barred-only
//! evaluator of channel expressions, rank selection, Gram matrices.

use std::collections::{BTreeMap, HashMap};

use symbolica::atom::{Atom, AtomCore, AtomView};

use super::{ClassShape, MONOMIAL_BASE, ProjectorError, SlotKind, multiplicity_weight};
use crate::{
    exact::{FieldArray, PrimeField},
    fields::Chirality,
    fingerprint::{Representation, number_image},
    functional::{factors, heads, small_integer, terms},
    matching::linalg,
    spec::Model,
};

/// The first number of the dummy spinor labels of the chains.
const DUMMY_BASE: u64 = 950_000;

/// One channel: a barred structure on the legs' slots and on the slots of a
/// momentum monomial of degree `k`.
#[derive(Clone, Debug)]
pub struct Channel {
    /// A readable name (`e<j>`: leg `j`, `p<l>`: momentum `p_l`).
    pub name: String,
    /// The degree of the momentum monomial.
    pub k: usize,
    /// The projector (free labels: the legs' Lorentz-Dirac labels and the
    /// monomial labels).
    pub expression: Atom,
    /// The same structure as a vertex-function tensor (chains with the chiral
    /// projectors exchanged), for the Gram matrix.
    pub mirror: Atom,
    /// Whether it carries `eps`.
    pub parity_odd: bool,
    /// Whether it carries a gamma chain.
    pub chiral: bool,
}

/// A slot of a structure.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Idx {
    Leg(usize),
    Mon(usize, usize),
}

/// `(Psi-type leg, Psibar-type leg, gamma indices)`.
type Chain = (usize, usize, Vec<Idx>);

#[derive(Clone, Debug)]
struct Desc {
    k: usize,
    metrics: Vec<(Idx, Idx)>,
    eps: Option<[Idx; 4]>,
    chains: Vec<Chain>,
}

/// A label of the vocabulary.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) enum Lab {
    Lor(u64),
    Spin(u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Head {
    Gbar,
    Eps,
    Gammabar,
    Gamma5,
    Pl,
    Pr,
}

/// A parsed term: a number and factors.
#[derive(Clone, Debug)]
pub(crate) struct Term {
    pub(crate) coef: Atom,
    pub(crate) factors: Vec<(Head, Vec<Lab>)>,
}

pub(crate) fn lab_of(view: AtomView) -> Option<Lab> {
    let AtomView::Fun(fun) = view else {
        return None;
    };
    let h = heads();
    let args: Vec<AtomView> = fun.iter().collect();
    if args.len() != 1 {
        return None;
    }
    let n = u64::try_from(small_integer(args[0])?).ok()?;
    if fun.get_symbol() == h.lor {
        Some(Lab::Lor(n))
    } else if fun.get_symbol() == h.spin {
        Some(Lab::Spin(n))
    } else {
        None
    }
}

pub(crate) fn lab_atom(l: Lab) -> Atom {
    let h = heads();
    match l {
        Lab::Lor(n) => h.lor.call((n,)),
        Lab::Spin(n) => h.spin.call((n,)),
    }
}

/// Parse a projector expression into terms; every head that is not barred is
/// refused by name.
pub(crate) fn parse(expr: &Atom, channel: &str) -> Result<Vec<Term>, ProjectorError> {
    let h = heads();
    let expanded = expr.expand();
    let mut out = Vec::new();
    for term in terms(&expanded) {
        let mut coef = Atom::num(1);
        let mut fs = Vec::new();
        for f in factors(term) {
            match f {
                AtomView::Num(_) => coef *= f.to_owned(),
                AtomView::Fun(fun) => {
                    let s = fun.get_symbol();
                    let head = if s == h.gbar {
                        Head::Gbar
                    } else if s == h.eps {
                        Head::Eps
                    } else if s == h.gammabar {
                        Head::Gammabar
                    } else if s == h.gamma5 {
                        Head::Gamma5
                    } else if s == h.pl {
                        Head::Pl
                    } else if s == h.pr {
                        Head::Pr
                    } else {
                        return Err(ProjectorError::NotBarred {
                            head: s.get_stripped_name().to_owned(),
                            channel: channel.to_owned(),
                        });
                    };
                    let mut labs = Vec::new();
                    for a in fun.iter() {
                        labs.push(lab_of(a).ok_or_else(|| ProjectorError::Unsupported {
                            channel: channel.to_owned(),
                            what: format!("argument {a} of {}", s.get_stripped_name()),
                        })?);
                    }
                    let kinds_ok = match head {
                        Head::Gbar => {
                            labs.len() == 2 && labs.iter().all(|l| matches!(l, Lab::Lor(_)))
                        }
                        Head::Eps => {
                            labs.len() == 4 && labs.iter().all(|l| matches!(l, Lab::Lor(_)))
                        }
                        Head::Gammabar => {
                            labs.len() == 3
                                && matches!(labs[0], Lab::Lor(_))
                                && matches!(labs[1], Lab::Spin(_))
                                && matches!(labs[2], Lab::Spin(_))
                        }
                        _ => labs.len() == 2 && labs.iter().all(|l| matches!(l, Lab::Spin(_))),
                    };
                    if !kinds_ok {
                        return Err(ProjectorError::Unsupported {
                            channel: channel.to_owned(),
                            what: format!("the labels of {f}"),
                        });
                    }
                    fs.push((head, labs));
                }
                AtomView::Var(v) => {
                    return Err(ProjectorError::NotBarred {
                        head: v.get_symbol().get_stripped_name().to_owned(),
                        channel: channel.to_owned(),
                    });
                }
                other => {
                    // a power, a sum inside a product, ...: name the first object that is not barred
                    if let Some(head) = unbarred(other) {
                        return Err(ProjectorError::NotBarred {
                            head,
                            channel: channel.to_owned(),
                        });
                    }
                    return Err(ProjectorError::Unsupported {
                        channel: channel.to_owned(),
                        what: format!("factor {other}"),
                    });
                }
            }
        }
        out.push(Term { coef, factors: fs });
    }
    Ok(out)
}

/// The first variable or function inside `view` that is not a barred head or a
/// label (depth first).
fn unbarred(view: AtomView) -> Option<String> {
    let h = heads();
    match view {
        AtomView::Var(v) => Some(v.get_symbol().get_stripped_name().to_owned()),
        AtomView::Fun(fun) => {
            let s = fun.get_symbol();
            let ok = [
                h.gbar, h.eps, h.gammabar, h.gamma5, h.pl, h.pr, h.lor, h.spin,
            ]
            .contains(&s);
            if !ok {
                return Some(s.get_stripped_name().to_owned());
            }
            fun.iter().find_map(unbarred)
        }
        AtomView::Mul(m) => m.iter().find_map(unbarred),
        AtomView::Add(a) => a.iter().find_map(unbarred),
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            unbarred(b).or_else(|| unbarred(e))
        }
        AtomView::Num(_) => None,
    }
}

/// Rebuild an expression from terms.
pub(crate) fn rebuild(terms: &[Term]) -> Atom {
    let h = heads();
    let mut total = Atom::num(0);
    for t in terms {
        let mut a = t.coef.clone();
        for (head, labs) in &t.factors {
            let args: Vec<Atom> = labs.iter().map(|l| lab_atom(*l)).collect();
            let sym = match head {
                Head::Gbar => h.gbar,
                Head::Eps => h.eps,
                Head::Gammabar => h.gammabar,
                Head::Gamma5 => h.gamma5,
                Head::Pl => h.pl,
                Head::Pr => h.pr,
            };
            let mut fb = symbolica::atom::FunctionBuilder::new(sym);
            for x in &args {
                fb = fb.add_arg(x);
            }
            a *= fb.finish();
        }
        total += a;
    }
    total
}

/// The role of a label in a term.
#[derive(Clone, Copy, Debug)]
enum Role {
    Leg(usize),
    Mon(usize),
    DummyLor,
    DummySpin,
}

/// The tables of `D = 4`.
pub(crate) struct Tables {
    pub(crate) field: PrimeField,
    pub(crate) eta: Vec<u64>,
    eps: FieldArray,
    gamma: FieldArray,
    gamma5: FieldArray,
    pl: FieldArray,
    pr: FieldArray,
    i: u64,
}

impl Tables {
    pub(crate) fn new(field: &PrimeField) -> Result<Self, ProjectorError> {
        let rep = Representation::new(field.clone(), 4)?;
        let (pl, pr) = rep.projectors();
        Ok(Tables {
            field: field.clone(),
            eta: rep.metric().to_vec(),
            eps: rep.eps().clone(),
            gamma: rep.gamma().clone(),
            gamma5: rep.gamma5().clone(),
            pl: pl.clone(),
            pr: pr.clone(),
            i: rep.i(),
        })
    }

    fn value(&self, head: Head, v: &[usize]) -> u64 {
        match head {
            Head::Gbar => {
                if v[0] == v[1] {
                    self.eta[v[0]]
                } else {
                    0
                }
            }
            Head::Eps => self.eps.get(v),
            Head::Gammabar => self.gamma.get(v),
            Head::Gamma5 => self.gamma5.get(v),
            Head::Pl => self.pl.get(v),
            Head::Pr => self.pr.get(v),
        }
    }

    /// The projector `P_chi` as a matrix.
    pub(crate) fn chiral(&self, c: Chirality) -> &FieldArray {
        match c {
            Chirality::Left => &self.pl,
            Chirality::Right => &self.pr,
        }
    }

    /// `(gamma^mu)_{st}` (contravariant).
    pub(crate) fn gamma(&self, mu: usize, s: usize, t: usize) -> u64 {
        self.gamma.get(&[mu, s, t])
    }
}

/// The monomials of degree `k` of a class and their index.
#[derive(Clone, Debug)]
pub(crate) struct Block {
    pub(crate) monos: Vec<Vec<usize>>,
    pub(crate) index: HashMap<Vec<usize>, usize>,
}

impl Block {
    pub(crate) fn new(shape: &ClassShape, k: usize) -> Self {
        let monos = shape.monomials(k);
        let index = monos
            .iter()
            .enumerate()
            .map(|(i, m)| (m.clone(), i))
            .collect();
        Block { monos, index }
    }

    pub(crate) fn dim(&self, shape: &ClassShape) -> usize {
        shape.ld_size() * self.monos.len()
    }
}

/// The unsymmetrised sums `S[c, m]` of an expression (`k` monomial slots).
fn sums(
    shape: &ClassShape,
    tables: &Tables,
    block: &Block,
    expr: &Atom,
    k: usize,
    channel: &str,
) -> Result<Vec<u64>, ProjectorError> {
    let f = &tables.field;
    let m = shape.m();
    let leg_labs: Vec<Option<Lab>> = (0..shape.legs.len())
        .map(|j| shape.ld_label(j).and_then(|a| lab_of(a.as_view())))
        .collect();
    let nm = block.monos.len();
    let mut out = vec![0u64; shape.ld_size() * nm];
    for term in parse(expr, channel)? {
        let coef = number_image(f, tables.i, term.coef.as_view())?;
        // labels in order of first appearance, with their roles
        let mut labels: Vec<Lab> = Vec::new();
        let mut count: BTreeMap<Lab, usize> = BTreeMap::new();
        for (_, labs) in &term.factors {
            for l in labs {
                if !labels.contains(l) {
                    labels.push(*l);
                }
                *count.entry(*l).or_default() += 1;
            }
        }
        let mut roles = Vec::new();
        let mut slots_seen = vec![false; k];
        let mut legs_seen = vec![false; shape.legs.len()];
        for l in &labels {
            let n = count[l];
            let role = if let Some(j) = leg_labs.iter().position(|x| x.as_ref() == Some(l)) {
                legs_seen[j] = true;
                Role::Leg(j)
            } else if let Lab::Lor(x) = l
                && *x >= MONOMIAL_BASE
                && *x < MONOMIAL_BASE + 64 * 64
            {
                let i = ((x - MONOMIAL_BASE) / 64) as usize;
                let lab = ((x - MONOMIAL_BASE) % 64) as usize;
                if i >= k || lab == 0 || lab > m || slots_seen[i] {
                    return Err(ProjectorError::Unsupported {
                        channel: channel.to_owned(),
                        what: format!("monomial label {x} (k = {k}, m = {m})"),
                    });
                }
                slots_seen[i] = true;
                Role::Mon(lab)
            } else if matches!(l, Lab::Lor(_)) {
                Role::DummyLor
            } else {
                Role::DummySpin
            };
            let want = if matches!(role, Role::DummyLor | Role::DummySpin) {
                2
            } else {
                1
            };
            if n != want {
                return Err(ProjectorError::Unsupported {
                    channel: channel.to_owned(),
                    what: format!("label {l:?} occurs {n} times"),
                });
            }
            roles.push(role);
        }
        if slots_seen.iter().any(|s| !s) {
            return Err(ProjectorError::Unsupported {
                channel: channel.to_owned(),
                what: format!("a term without every monomial slot 0..{k}"),
            });
        }
        for (j, kind) in shape.kinds.iter().enumerate() {
            if *kind != SlotKind::Scalar && !legs_seen[j] {
                return Err(ProjectorError::Unsupported {
                    channel: channel.to_owned(),
                    what: format!("a term without the slot of leg {}", j + 1),
                });
            }
        }
        // factors evaluated when their last label is assigned
        let pos: HashMap<Lab, usize> = labels.iter().enumerate().map(|(i, l)| (*l, i)).collect();
        let mut ready: Vec<Vec<(Head, Vec<usize>)>> = vec![Vec::new(); labels.len()];
        let mut constant = coef;
        for (head, labs) in &term.factors {
            let idx: Vec<usize> = labs.iter().map(|l| pos[l]).collect();
            match idx.iter().max() {
                Some(&last) => ready[last].push((*head, idx)),
                None => constant = f.mul(constant, 1),
            }
        }
        if constant == 0 {
            continue;
        }
        let mut assign = vec![0usize; labels.len()];
        // depth-first search over the label values
        #[allow(clippy::too_many_arguments)]
        fn dfs(
            level: usize,
            acc: u64,
            assign: &mut Vec<usize>,
            roles: &[Role],
            ready: &[Vec<(Head, Vec<usize>)>],
            tables: &Tables,
            shape: &ClassShape,
            block: &Block,
            out: &mut [u64],
        ) {
            let f = &tables.field;
            if level == roles.len() {
                let mut comps = vec![0usize; shape.legs.len()];
                let mut mono = Vec::new();
                for (r, v) in roles.iter().zip(assign.iter()) {
                    match r {
                        Role::Leg(j) => comps[*j] = *v,
                        Role::Mon(lab) => mono.push(4 * (lab - 1) + v),
                        _ => {}
                    }
                }
                mono.sort_unstable();
                let c = shape.ld_index(&comps) * block.monos.len() + block.index[&mono];
                out[c] = f.add(out[c], acc);
                return;
            }
            for v in 0..4 {
                assign[level] = v;
                let mut val = acc;
                if matches!(roles[level], Role::DummyLor) {
                    val = f.mul(val, tables.eta[v]);
                }
                for (head, idx) in &ready[level] {
                    if val == 0 {
                        break;
                    }
                    let vals: Vec<usize> = idx.iter().map(|i| assign[*i]).collect();
                    val = f.mul(val, tables.value(*head, &vals));
                }
                if val != 0 {
                    dfs(
                        level + 1,
                        val,
                        assign,
                        roles,
                        ready,
                        tables,
                        shape,
                        block,
                        out,
                    );
                }
            }
        }
        dfs(
            0,
            constant,
            &mut assign,
            &roles,
            &ready,
            tables,
            shape,
            block,
            &mut out,
        );
    }
    Ok(out)
}

/// `eta` products of the Lorentz components of a coordinate `(c, m)`.
pub(crate) fn eta_weight(
    shape: &ClassShape,
    tables: &Tables,
    comps: &[usize],
    mono: &[usize],
) -> u64 {
    let f = &tables.field;
    let mut w = 1;
    for (j, kind) in shape.kinds.iter().enumerate() {
        if *kind == SlotKind::Vector {
            w = f.mul(w, tables.eta[comps[j]]);
        }
    }
    for x in mono {
        w = f.mul(w, tables.eta[x % 4]);
    }
    w
}

/// Projector components `P[c, m]` (symmetrised) and mirror components
/// `X[c, m]` (vertex-function coefficients) of a channel.
pub(crate) fn components(
    shape: &ClassShape,
    tables: &Tables,
    block: &Block,
    ch: &Channel,
) -> Result<(Vec<u64>, Vec<u64>), ProjectorError> {
    let f = &tables.field;
    let sp = sums(shape, tables, block, &ch.expression, ch.k, &ch.name)?;
    let sx = sums(shape, tables, block, &ch.mirror, ch.k, &ch.name)?;
    let nm = block.monos.len();
    let weights: Vec<u64> = block
        .monos
        .iter()
        .map(|m| multiplicity_weight(f, m))
        .collect::<Result<_, _>>()?;
    let mut p = vec![0; sp.len()];
    let mut x = vec![0; sx.len()];
    for c in 0..shape.ld_size() {
        let comps = shape.ld_components(c);
        for (mi, mono) in block.monos.iter().enumerate() {
            let at = c * nm + mi;
            p[at] = f.mul(sp[at], weights[mi]);
            x[at] = f.mul(sx[at], eta_weight(shape, tables, &comps, mono));
        }
    }
    Ok((p, x))
}

// ------------------------------------------------------------------------------------- enumeration

fn idx_atom(shape: &ClassShape, i: Idx) -> Atom {
    match i {
        Idx::Leg(j) => shape.ld_label(j).expect("a Lorentz slot").clone(),
        Idx::Mon(s, l) => heads()
            .lor
            .call((MONOMIAL_BASE + 64 * s as u64 + l as u64,)),
    }
}

fn idx_name(i: Idx) -> String {
    match i {
        Idx::Leg(j) => format!("e{}", j + 1),
        Idx::Mon(_, l) => format!("p{l}"),
    }
}

fn chirality_head(c: Chirality) -> symbolica::atom::Symbol {
    match c {
        Chirality::Left => heads().pl,
        Chirality::Right => heads().pr,
    }
}

fn chirality_of(shape: &ClassShape, j: usize) -> Chirality {
    match shape.kinds[j] {
        SlotKind::Spinor { chirality, .. } => chirality,
        _ => unreachable!("a spinor leg"),
    }
}

impl Desc {
    fn channel(&self, shape: &ClassShape, number: usize) -> Channel {
        let h = heads();
        let mut proj = Atom::num(1);
        let mut mirror = Atom::num(1);
        let mut name = Vec::new();
        for (a, b) in &self.metrics {
            let g = h.gbar.call((&idx_atom(shape, *a), &idx_atom(shape, *b)));
            proj *= &g;
            mirror *= &g;
            name.push(format!("g({},{})", idx_name(*a), idx_name(*b)));
        }
        if let Some(e) = &self.eps {
            let atoms: Vec<Atom> = e.iter().map(|i| idx_atom(shape, *i)).collect();
            let g = h.eps.call((&atoms[0], &atoms[1], &atoms[2], &atoms[3]));
            proj *= &g;
            mirror *= &g;
            name.push(format!(
                "eps({})",
                e.iter().map(|i| idx_name(*i)).collect::<Vec<_>>().join(",")
            ));
        }
        for (q, (col, row, gammas)) in self.chains.iter().enumerate() {
            let sc = shape.ld_label(*col).expect("a spinor").clone();
            let sr = shape.ld_label(*row).expect("a spinor").clone();
            let (cc, cr) = (chirality_of(shape, *col), chirality_of(shape, *row));
            let d: Vec<Atom> = (0..=gammas.len())
                .map(|t| h.spin.call((DUMMY_BASE + 64 * q as u64 + t as u64,)))
                .collect();
            let mut mid = Atom::num(1);
            for (t, g) in gammas.iter().enumerate() {
                mid *= h.gammabar.call((&idx_atom(shape, *g), &d[t], &d[t + 1]));
            }
            let last = &d[gammas.len()];
            proj = proj
                * chirality_head(cc).call((&sc, &d[0]))
                * &mid
                * chirality_head(cr).call((last, &sr));
            mirror = mirror
                * chirality_head(cr).call((&sr, &d[0]))
                * &mid
                * chirality_head(cc).call((last, &sc));
            let pn = |c: Chirality| if c == Chirality::Left { "PL" } else { "PR" };
            name.push(format!(
                "[{} {} {}](e{},e{})",
                pn(cc),
                gammas
                    .iter()
                    .map(|g| format!("gb({})", idx_name(*g)))
                    .collect::<Vec<_>>()
                    .join(" "),
                pn(cr),
                col + 1,
                row + 1
            ));
        }
        Channel {
            name: format!(
                "k{}#{number}:{}",
                self.k,
                if name.is_empty() {
                    "1".into()
                } else {
                    name.join(" ")
                }
            ),
            k: self.k,
            expression: proj,
            mirror,
            parity_odd: self.eps.is_some(),
            chiral: !self.chains.is_empty(),
        }
    }
}

/// All perfect matchings of `idx` (empty for an odd count).
fn matchings(idx: &[Idx]) -> Vec<Vec<(Idx, Idx)>> {
    if idx.is_empty() {
        return vec![Vec::new()];
    }
    if idx.len() % 2 == 1 {
        return Vec::new();
    }
    let first = idx[0];
    let mut out = Vec::new();
    for j in 1..idx.len() {
        let rest: Vec<Idx> = idx[1..]
            .iter()
            .enumerate()
            .filter(|(t, _)| *t + 1 != j)
            .map(|(_, x)| *x)
            .collect();
        for mut m in matchings(&rest) {
            m.insert(0, (first, idx[j]));
            out.push(m);
        }
    }
    out
}

/// Metric pairs and an optional `eps` on the remaining indices.
type Completion = (Vec<(Idx, Idx)>, Option<[Idx; 4]>);

/// Metric-and-eps completions of the remaining indices.
fn completions(rest: &[Idx]) -> Vec<Completion> {
    let mut out: Vec<Completion> = matchings(rest).into_iter().map(|m| (m, None)).collect();
    let n = rest.len();
    if n >= 4 {
        for a in 0..n {
            for b in a + 1..n {
                for c in b + 1..n {
                    for d in c + 1..n {
                        let e = [rest[a], rest[b], rest[c], rest[d]];
                        let others: Vec<Idx> = rest
                            .iter()
                            .enumerate()
                            .filter(|(t, _)| ![a, b, c, d].contains(t))
                            .map(|(_, x)| *x)
                            .collect();
                        for m in matchings(&others) {
                            out.push((m, Some(e)));
                        }
                    }
                }
            }
        }
    }
    out
}

/// Ordered sequences of distinct elements of `pool` of length `len`.
fn sequences(pool: &[Idx], len: usize) -> Vec<Vec<Idx>> {
    if len == 0 {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    for (t, x) in pool.iter().enumerate() {
        let rest: Vec<Idx> = pool
            .iter()
            .enumerate()
            .filter(|(u, _)| *u != t)
            .map(|(_, y)| *y)
            .collect();
        for mut s in sequences(&rest, len - 1) {
            s.insert(0, *x);
            out.push(s);
        }
    }
    out
}

fn permutations(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    for p in permutations(n - 1) {
        for pos in 0..=p.len() {
            let mut q = p.clone();
            q.insert(pos, n - 1);
            out.push(q);
        }
    }
    out
}

/// The candidate structures of a class at momentum degree `k`, in the order
/// of preference (no `eps` first, short chains first).
fn candidates(shape: &ClassShape, k: usize) -> Result<Vec<Desc>, ProjectorError> {
    let m = shape.m();
    let vectors: Vec<usize> = (0..shape.kinds.len())
        .filter(|j| shape.kinds[*j] == SlotKind::Vector)
        .collect();
    let cols: Vec<usize> = (0..shape.kinds.len())
        .filter(|j| matches!(shape.kinds[*j], SlotKind::Spinor { row: false, .. }))
        .collect();
    let rows: Vec<usize> = (0..shape.kinds.len())
        .filter(|j| matches!(shape.kinds[*j], SlotKind::Spinor { row: true, .. }))
        .collect();
    if cols.len() != rows.len() {
        return Err(ProjectorError::Class {
            class: shape.class.clone(),
            what: format!(
                "{} Psi-type and {} Psibar-type legs",
                cols.len(),
                rows.len()
            ),
        });
    }
    if k > 0 && m == 0 {
        return Ok(Vec::new());
    }
    // label multisets of the monomial
    let mut label_sets: Vec<Vec<usize>> = Vec::new();
    fn rec(start: usize, left: usize, m: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if left == 0 {
            out.push(cur.clone());
            return;
        }
        for l in start..=m {
            cur.push(l);
            rec(l, left - 1, m, cur, out);
            cur.pop();
        }
    }
    rec(1, k, m, &mut Vec::new(), &mut label_sets);
    let mut out: Vec<(usize, usize, usize, Desc)> = Vec::new();
    for labels in &label_sets {
        let mut idx: Vec<Idx> = vectors.iter().map(|j| Idx::Leg(*j)).collect();
        idx.extend(labels.iter().enumerate().map(|(i, l)| Idx::Mon(i, *l)));
        for perm in permutations(rows.len()) {
            let pairs: Vec<(usize, usize)> = cols
                .iter()
                .zip(&perm)
                .map(|(c, p)| (*c, rows[*p]))
                .collect();
            // chains: lengths by chirality, indices disjoint
            let mut partial: Vec<(Vec<Chain>, Vec<Idx>)> = vec![(Vec::new(), idx.clone())];
            for (c, r) in &pairs {
                let same = chirality_of(shape, *c) == chirality_of(shape, *r);
                let lens: &[usize] = if same { &[0, 2] } else { &[1, 3] };
                let mut next = Vec::new();
                for (chains, pool) in &partial {
                    for &len in lens {
                        if len > pool.len() {
                            continue;
                        }
                        for seq in sequences(pool, len) {
                            let rest: Vec<Idx> =
                                pool.iter().filter(|x| !seq.contains(x)).copied().collect();
                            let mut ch = chains.clone();
                            ch.push((*c, *r, seq));
                            next.push((ch, rest));
                        }
                    }
                }
                partial = next;
            }
            for (chains, rest) in partial {
                let glen: usize = chains.iter().map(|c| c.2.len()).sum();
                for (metrics, eps) in completions(&rest) {
                    let n = out.len();
                    out.push((
                        usize::from(eps.is_some()),
                        glen,
                        n,
                        Desc {
                            k,
                            metrics,
                            eps,
                            chains: chains.clone(),
                        },
                    ));
                }
            }
        }
    }
    out.sort_by_key(|(e, g, n, _)| (*e, *g, *n));
    Ok(out.into_iter().map(|x| x.3).collect())
}

// ------------------------------------------------------------------------------------- the set

/// The channels of a class with their components over one prime.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{exact::PrimeField, projectors::StructureSet};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let set = StructureSet::build(&model, &["W", "W"], &PrimeField::standard())?;
/// // g p^2 and p p at k = 2, g m2 at k = 0
/// assert_eq!(set.channels().iter().map(|c| c.k).collect::<Vec<_>>(), vec![2, 2, 0]);
/// assert!(set.gram_nonsingular()?);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug)]
pub struct StructureSet {
    /// The class.
    pub shape: ClassShape,
    /// The prime of the components.
    pub field: PrimeField,
    /// The channels (by `k` descending, in the order of selection); private,
    /// so that an expression cannot drift from its components
    /// ([`StructureSet::channels`], [`StructureSet::from_channels`]).
    pub(crate) channels: Vec<Channel>,
    pub(crate) blocks: BTreeMap<usize, Block>,
    pub(crate) p: Vec<Vec<u64>>,
    pub(crate) x: Vec<Vec<u64>>,
    /// `Some(reason)` for a set made as a negative control
    /// ([`StructureSet::without`], [`StructureSet::control_from_channels`]):
    /// not checked complete; a [`super::Projector`] refuses it.
    pub(crate) control: Option<String>,
}

impl StructureSet {
    /// The complete set of a class (refused by name when the candidates do not
    /// span every invariant counted by characters,
    /// [`ProjectorError::Incomplete`]): every candidate (metric matchings, `eps`
    /// times matchings, chains of one or three barred gammas between
    /// `Psi`-type and `Psibar`-type legs, or of none or two) at every `k`,
    /// kept when its projector components are independent of those kept
    /// before (exact rank over `field`).
    ///
    /// # Errors
    ///
    /// The shape; unpaired spinor legs; the evaluator; an incomplete set
    /// ([`ProjectorError::Incomplete`]).
    pub fn build<S: AsRef<str>>(
        model: &Model,
        class: &[S],
        field: &PrimeField,
    ) -> Result<Self, ProjectorError> {
        let shape = ClassShape::new(model, class)?;
        Self::build_shape(shape, field)
    }

    /// As [`StructureSet::build`] on a given shape.
    ///
    /// # Errors
    ///
    /// As [`StructureSet::build`].
    pub fn build_shape(shape: ClassShape, field: &PrimeField) -> Result<Self, ProjectorError> {
        refuse_empty(&shape)?;
        let tables = Tables::new(field)?;
        let mut channels = Vec::new();
        let mut blocks = BTreeMap::new();
        let mut p = Vec::new();
        let mut x = Vec::new();
        for k in shape.ks() {
            let block = Block::new(&shape, k);
            let dim = block.dim(&shape);
            let mut echelon: Vec<(usize, Vec<u64>)> = Vec::new();
            for (n, desc) in candidates(&shape, k)?.into_iter().enumerate() {
                let ch = desc.channel(&shape, n);
                let (pc, xc) = components(&shape, &tables, &block, &ch)?;
                if reduce_into(field, &mut echelon, pc.clone(), dim) {
                    channels.push(ch);
                    p.push(pc);
                    x.push(xc);
                }
            }
            // refuse a set that does not span every invariant (independent count: characters)
            let expected = super::counting::character_count(&shape, k);
            if echelon.len() as u64 != expected {
                return Err(ProjectorError::Incomplete {
                    class: shape.class.clone(),
                    k,
                    found: echelon.len(),
                    expected,
                });
            }
            blocks.insert(k, block);
        }
        Ok(StructureSet {
            shape,
            field: field.clone(),
            channels,
            blocks,
            p,
            x,
            control: None,
        })
    }

    /// A set from given channels (their expressions read by the barred
    /// evaluator: a full or hatted object is refused by name), checked as
    /// [`StructureSet::build`] checks its own: at every momentum degree the
    /// channels must be independent and as many as the invariants counted by
    /// characters.
    ///
    /// # Errors
    ///
    /// [`ProjectorError::NotBarred`], [`ProjectorError::Unsupported`];
    /// [`ProjectorError::Incomplete`] (too few independent channels at a
    /// degree); [`ProjectorError::Class`] (dependent channels, an empty class).
    pub fn from_channels(
        shape: ClassShape,
        field: &PrimeField,
        channels: Vec<Channel>,
    ) -> Result<Self, ProjectorError> {
        let set = Self::unchecked(shape, field, channels)?;
        for k in set.shape.ks() {
            let dim = set.blocks[&k].dim(&set.shape);
            let mut echelon: Vec<(usize, Vec<u64>)> = Vec::new();
            let mut dependent = Vec::new();
            for i in set.of_degree(k) {
                if !reduce_into(field, &mut echelon, set.p[i].clone(), dim) {
                    dependent.push(set.channels[i].name.clone());
                }
            }
            if !dependent.is_empty() {
                return Err(ProjectorError::Class {
                    class: set.shape.class.clone(),
                    what: format!(
                        "channels {dependent:?} at momentum degree {k} depend on the channels before them (a set has independent channels; the Gram block would be singular)"
                    ),
                });
            }
            let expected = super::counting::character_count(&set.shape, k);
            if echelon.len() as u64 != expected {
                return Err(ProjectorError::Incomplete {
                    class: set.shape.class.clone(),
                    k,
                    found: echelon.len(),
                    expected,
                });
            }
        }
        Ok(set)
    }

    /// A set from given channels WITHOUT the completeness and independence
    /// checks, for negative controls only: the set carries the reason, and a
    /// [`super::Projector`] refuses it.
    ///
    /// # Errors
    ///
    /// A blank reason; as [`StructureSet::from_channels`] for the expressions.
    pub fn control_from_channels(
        shape: ClassShape,
        field: &PrimeField,
        channels: Vec<Channel>,
        reason: &str,
    ) -> Result<Self, ProjectorError> {
        if reason.trim().is_empty() {
            return Err(ProjectorError::Class {
                class: shape.class.clone(),
                what: "a control set needs the reason it is made for".into(),
            });
        }
        let mut set = Self::unchecked(shape, field, channels)?;
        set.control = Some(reason.to_owned());
        Ok(set)
    }

    /// The reason of a control set (`None` for a checked set).
    pub fn control(&self) -> Option<&str> {
        self.control.as_deref()
    }

    fn unchecked(
        shape: ClassShape,
        field: &PrimeField,
        channels: Vec<Channel>,
    ) -> Result<Self, ProjectorError> {
        refuse_empty(&shape)?;
        let tables = Tables::new(field)?;
        let mut blocks = BTreeMap::new();
        for k in shape.ks() {
            blocks.insert(k, Block::new(&shape, k));
        }
        let mut p = Vec::new();
        let mut x = Vec::new();
        for ch in &channels {
            let block = blocks
                .get(&ch.k)
                .ok_or_else(|| ProjectorError::Unsupported {
                    channel: ch.name.clone(),
                    what: format!("k = {} is not a degree of the class", ch.k),
                })?;
            let (pc, xc) = components(&shape, &tables, block, ch)?;
            p.push(pc);
            x.push(xc);
        }
        Ok(StructureSet {
            shape,
            field: field.clone(),
            channels,
            blocks,
            p,
            x,
            control: None,
        })
    }

    /// The same set over another prime (components recomputed from the
    /// expressions).
    ///
    /// # Errors
    ///
    /// The evaluator.
    pub fn over(&self, field: &PrimeField) -> Result<Self, ProjectorError> {
        match &self.control {
            None => Self::from_channels(self.shape.clone(), field, self.channels.clone()),
            Some(r) => {
                Self::control_from_channels(self.shape.clone(), field, self.channels.clone(), r)
            }
        }
    }

    /// The channels (read only: a changed channel is a new set,
    /// [`StructureSet::from_channels`]).
    pub fn channels(&self) -> &[Channel] {
        &self.channels
    }

    /// The set without channel `i` (a negative control: the result is marked
    /// as a control set and a [`super::Projector`] refuses it).
    pub fn without(&self, i: usize) -> Self {
        let mut out = self.clone();
        out.control = Some(format!(
            "channel {} removed (a negative control)",
            self.channels[i].name
        ));
        out.channels.remove(i);
        out.p.remove(i);
        out.x.remove(i);
        out
    }

    /// The channels of momentum degree `k`.
    pub fn of_degree(&self, k: usize) -> Vec<usize> {
        (0..self.channels.len())
            .filter(|i| self.channels[*i].k == k)
            .collect()
    }

    /// The projector components of channel `i` (coordinates `(c, m)` of its
    /// degree: `c * n_monomials + m`).
    pub fn projector(&self, i: usize) -> &[u64] {
        &self.p[i]
    }

    /// The mirror (vertex-function) components of channel `i`.
    pub fn mirror(&self, i: usize) -> &[u64] {
        &self.x[i]
    }

    /// The monomials of degree `k`.
    pub fn monomials(&self, k: usize) -> &[Vec<usize>] {
        &self.blocks[&k].monos
    }

    /// The Gram matrix `G_ij = <P_i, X_j>` of the channels of degree `k`.
    pub fn gram(&self, k: usize) -> Vec<Vec<u64>> {
        let f = &self.field;
        let idx = self.of_degree(k);
        idx.iter()
            .map(|i| {
                idx.iter()
                    .map(|j| dot(f, &self.p[*i], &self.x[*j]))
                    .collect()
            })
            .collect()
    }

    /// Whether every Gram block is non-singular over the prime.
    ///
    /// # Errors
    ///
    /// None at present (kept for the signature of a prime-dependent check).
    pub fn gram_nonsingular(&self) -> Result<bool, ProjectorError> {
        for k in self.blocks.keys() {
            let g = self.gram(*k);
            if !g.is_empty() && linalg::rank(&self.field, &g) != g.len() {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The rank of the projector components of the channels of degree `k`
    /// (restricted to `parity_odd == odd` when given).
    pub fn rank(&self, k: usize, odd: Option<bool>) -> usize {
        let rows: Vec<Vec<u64>> = self
            .of_degree(k)
            .into_iter()
            .filter(|i| odd.is_none_or(|o| self.channels[*i].parity_odd == o))
            .map(|i| self.p[i].clone())
            .collect();
        if rows.is_empty() {
            0
        } else {
            linalg::rank(&self.field, &rows)
        }
    }
}

pub(crate) fn dot(f: &PrimeField, a: &[u64], b: &[u64]) -> u64 {
    a.iter().zip(b).fold(0, |acc, (x, y)| {
        if *x == 0 || *y == 0 {
            acc
        } else {
            f.add(acc, f.mul(*x, *y))
        }
    })
}

/// Reduce `v` against an echelon (pivot, normalised row) list; add it and
/// return true if it is independent.
pub(crate) fn reduce_into(
    f: &PrimeField,
    echelon: &mut Vec<(usize, Vec<u64>)>,
    mut v: Vec<u64>,
    dim: usize,
) -> bool {
    for (piv, row) in echelon.iter() {
        let c = v[*piv];
        if c != 0 {
            for (a, b) in v.iter_mut().zip(row) {
                if *b != 0 {
                    *a = f.sub(*a, f.mul(c, *b));
                }
            }
        }
    }
    let Some(piv) = (0..dim).find(|i| v[*i] != 0) else {
        return false;
    };
    let inv = f.inv(v[piv]).expect("non-zero");
    for a in v.iter_mut() {
        *a = f.mul(*a, inv);
    }
    // keep the echelon reduced at the new pivot
    for (_, row) in echelon.iter_mut() {
        let c = row[piv];
        if c != 0 {
            for (a, b) in row.iter_mut().zip(&v) {
                if *b != 0 {
                    *a = f.sub(*a, f.mul(c, *b));
                }
            }
        }
    }
    echelon.push((piv, v));
    true
}

/// A class without legs is no vertex function: refused by name.
fn refuse_empty(shape: &ClassShape) -> Result<(), ProjectorError> {
    if shape.class.is_empty() {
        return Err(ProjectorError::Class {
            class: Vec::new(),
            what: "a class without legs has no structure set".into(),
        });
    }
    Ok(())
}
