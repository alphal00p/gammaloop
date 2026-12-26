//! Lorentz structures of the model file: parsing, the FULL SPLIT into a
//! canonical form, and writing a minimal form back as text.
//!
//! Canonical form of one term after the split: every index (open or summed)
//! is in the barred or the hatted subspace (a full object is the sum of
//! both, a mixed metric is zero), metrics carrying a summed index are
//! contracted, the summed pairs left are scalar products, slashes and
//! momentum slots of the Levi-Civita tensor, and the Dirac line is
//! `gamma ... gamma gamma5^e` (`ProjM, ProjP = (1 -+ gamma5)/2`, `gamma5`
//! moved to the right: it anticommutes with barred and commutes with hatted
//! gammas). The Levi-Civita tensor is held as `eps` with `eps^{0123} = +1`;
//! the file's head `Epsilon` is `-eps` ([`FILE_EPSILON_SIGN`], the value of the
//! one function of the convention, `feynkit_model::levi_civita::file_sign`).

use std::collections::BTreeMap;

use super::num::{Q, q_text};

/// The sign between the file's `Epsilon` (UFO: `epsilon_{0123} = +1`, so
/// `epsilon^{0123} = -1`) and the minimiser's `eps` with `eps^{0123} = +1`:
/// `Epsilon = FILE_EPSILON_SIGN * eps`. Not a second definition: the value of THE
/// function of the convention ([`feynkit_model::levi_civita::file_sign`]), held as a
/// constant for the minimiser's arithmetic.
pub const FILE_EPSILON_SIGN: i64 = feynkit_model::levi_civita::file_sign();

/// Subspace of an index.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub enum Sp {
    /// Barred (four-dimensional).
    B,
    /// Hatted (`d - 4` dimensional).
    H,
}

/// An index name.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub enum Name {
    /// The index of leg `k` (`idx(1,k)`).
    E(usize),
    /// A summed index (`dummy(n)`).
    D(usize),
}

/// An index with its explicit wrapper (`Bar`, `Hat` or none: full).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Ix {
    /// The wrapper.
    pub mark: Option<Sp>,
    /// The name.
    pub name: Name,
}

/// A spinor matrix without Lorentz index.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum MatKind {
    /// `(1 - gamma5)/2`.
    ProjM,
    /// `(1 + gamma5)/2`.
    ProjP,
    /// `gamma5`.
    G5,
    /// The unit matrix.
    Id,
}

/// A factor of a product.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Factor {
    /// `P(mu, k)`.
    P(Ix, usize),
    /// `Metric(mu, nu)`.
    Metric(Ix, Ix),
    /// `Epsilon(mu, nu, rho, sigma)` (file convention).
    Epsilon([Ix; 4]),
    /// `Gamma(mu, row, col)`.
    Gamma(Ix, Name, Name),
    /// `ProjM`, `ProjP`, `Gamma5`, `Identity` `(row, col)`.
    Mat(MatKind, Name, Name),
}

/// Splits at top-level separators.
pub fn split_top(s: &str, sep: char) -> Vec<String> {
    let mut out = Vec::new();
    let mut d = 0i32;
    let mut cur = String::new();
    for ch in s.chars() {
        match ch {
            '(' => d += 1,
            ')' => d -= 1,
            _ => {}
        }
        if ch == sep && d == 0 {
            out.push(std::mem::take(&mut cur));
        } else {
            cur.push(ch);
        }
    }
    out.push(cur);
    out
}

fn call(s: &str) -> Result<(String, Vec<String>), String> {
    let s = s.trim();
    let i = s.find('(').ok_or_else(|| format!("not a call: {s:?}"))?;
    if !s.ends_with(')') {
        return Err(format!("not a call: {s:?}"));
    }
    Ok((
        s[..i].to_owned(),
        split_top(&s[i + 1..s.len() - 1], ',')
            .iter()
            .map(|a| a.trim().to_owned())
            .collect(),
    ))
}

fn name_of(a: &str) -> Result<Name, String> {
    let (h, args) = call(a)?;
    let num = |t: &str| t.parse::<usize>().map_err(|e| format!("{a:?}: {e}"));
    match (h.as_str(), args.len()) {
        ("idx", 2) if args[0] == "1" => Ok(Name::E(num(&args[1])?)),
        ("dummy", 1) => Ok(Name::D(num(&args[0])?)),
        _ => Err(format!("unknown index {a:?}")),
    }
}

fn index(a: &str) -> Result<Ix, String> {
    let (mark, inner) = if let Some(x) = a.strip_prefix("Bar(") {
        (Some(Sp::B), &x[..x.len() - 1])
    } else if let Some(x) = a.strip_prefix("Hat(") {
        (Some(Sp::H), &x[..x.len() - 1])
    } else {
        (None, a)
    };
    Ok(Ix {
        mark,
        name: name_of(inner)?,
    })
}

/// Parses one product (no top-level `+`): its numeric coefficient and factors.
pub fn parse_product(s: &str) -> Result<(Q, Vec<Factor>), String> {
    let mut coef = Q::one();
    let mut fs = Vec::new();
    let s = s.trim();
    if s == "1" {
        return Ok((coef, fs));
    }
    for f in split_top(s, '*') {
        let f = f.trim();
        if f == "1" {
            continue;
        }
        if f.starts_with('(')
            || f.chars()
                .next()
                .is_some_and(|c| c.is_ascii_digit() || c == '\u{1d456}')
        {
            // a number, possibly the next factor is `1𝑖`
            let p = super::poly::parse(f)?;
            match p.len() {
                0 => coef = Q::zero(),
                1 if p.keys().next().unwrap().is_empty() => coef = coef.mul(&p[&Vec::new()]),
                _ => return Err(format!("not a number: {f:?}")),
            }
            continue;
        }
        let (h, a) = call(f)?;
        let arity = |n: usize| {
            if a.len() == n {
                Ok(())
            } else {
                Err(format!("{h} needs {n} arguments: {f:?}"))
            }
        };
        fs.push(match h.as_str() {
            "P" => {
                arity(2)?;
                Factor::P(
                    index(&a[0])?,
                    a[1].parse::<usize>().map_err(|e| format!("{f:?}: {e}"))?,
                )
            }
            "Metric" => {
                arity(2)?;
                Factor::Metric(index(&a[0])?, index(&a[1])?)
            }
            "Epsilon" => {
                arity(4)?;
                Factor::Epsilon([index(&a[0])?, index(&a[1])?, index(&a[2])?, index(&a[3])?])
            }
            "Gamma" => {
                arity(3)?;
                Factor::Gamma(index(&a[0])?, name_of(&a[1])?, name_of(&a[2])?)
            }
            "ProjM" | "ProjP" | "Gamma5" | "Identity" => {
                arity(2)?;
                let k = match h.as_str() {
                    "ProjM" => MatKind::ProjM,
                    "ProjP" => MatKind::ProjP,
                    "Gamma5" => MatKind::G5,
                    _ => MatKind::Id,
                };
                Factor::Mat(k, name_of(&a[0])?, name_of(&a[1])?)
            }
            _ => return Err(format!("unknown head {h:?} in {f:?}")),
        });
    }
    Ok((coef, fs))
}

/// A slot: an open index of a leg or a momentum.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub enum Slot {
    /// The open index of leg `k`.
    Leg(usize),
    /// Momentum `k` (a summed index paired with `P(., k)`).
    Mom(usize),
}

/// The tensor shape of a bosonic atom (its subspace removed).
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub enum Shape {
    /// `g^{mu_i mu_j}`, `i <= j`.
    G(usize, usize),
    /// `p_k^{mu_i}`: (momentum, leg).
    P(usize, usize),
    /// `p_k . p_l`, `k <= l`.
    Dot(usize, usize),
    /// `g^mu_mu` (4 or `dh`).
    Dim,
    /// `eps(slots)`, slots sorted (barred only).
    Eps([Slot; 4]),
}

/// A bosonic atom.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub struct LAtom {
    /// The shape.
    pub shape: Shape,
    /// The subspace (barred for `eps`).
    pub sp: Sp,
}

/// The Dirac line from the spinor index of leg `row` to that of leg `col`.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub struct Chain {
    /// Row leg.
    pub row: usize,
    /// Column leg.
    pub col: usize,
    /// The gammas in order, each contracted with a slot.
    pub gammas: Vec<(Sp, Slot)>,
    /// A trailing `gamma5`.
    pub g5: bool,
}

/// A canonical term.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub struct Mono {
    /// Bosonic atoms, sorted.
    pub atoms: Vec<LAtom>,
    /// The Dirac line.
    pub chain: Option<Chain>,
}

/// A structure (or a rule's Lorentz part) in canonical form.
pub type Split = BTreeMap<Mono, Q>;

/// The full split of a structure text (a sum of products).
pub fn split_structure(text: &str) -> Result<Split, String> {
    let mut out = Split::new();
    for term in split_top(text.trim(), '+') {
        let (coef, fs) = parse_product(&term)?;
        for (m, c) in split_product(&fs)? {
            let e = out.entry(m).or_insert_with(Q::zero);
            *e = e.add(&c.mul(&coef));
        }
    }
    out.retain(|_, c| !c.is_zero());
    Ok(out)
}

fn lorentz_ix(f: &Factor) -> Vec<Ix> {
    match f {
        Factor::P(i, _) => vec![*i],
        Factor::Metric(a, b) => vec![*a, *b],
        Factor::Epsilon(a) => a.to_vec(),
        Factor::Gamma(i, _, _) => vec![*i],
        Factor::Mat(..) => vec![],
    }
}

/// The split of one product.
pub fn split_product(fs: &[Factor]) -> Result<Split, String> {
    let mut names: BTreeMap<Name, Vec<Option<Sp>>> = BTreeMap::new();
    for f in fs {
        for i in lorentz_ix(f) {
            names.entry(i.name).or_default().push(i.mark);
        }
    }
    for (n, marks) in &names {
        if matches!(n, Name::D(_)) && marks.len() != 2 {
            return Err(format!("summed index {n:?} occurs {} times", marks.len()));
        }
    }
    let order: Vec<Name> = names.keys().copied().collect();
    if order.len() > 20 {
        return Err("too many indices".into());
    }
    let mut out = Split::new();
    for bits in 0u32..(1u32 << order.len()) {
        let assign: BTreeMap<Name, Sp> = order
            .iter()
            .enumerate()
            .map(|(j, n)| (*n, if bits >> j & 1 == 0 { Sp::B } else { Sp::H }))
            .collect();
        if names
            .iter()
            .any(|(n, ms)| ms.iter().any(|m| m.is_some_and(|m| m != assign[n])))
        {
            continue;
        }
        if let Some(terms) = canonical(fs, &assign)? {
            for (m, c) in terms {
                let e = out.entry(m).or_insert_with(Q::zero);
                *e = e.add(&c);
            }
        }
    }
    out.retain(|_, c| !c.is_zero());
    Ok(out)
}

#[derive(Clone, Debug)]
enum Bos {
    P(Sp, Name, usize),
    G(Sp, Name, Name),
    Dim(Sp),
    Eps([Name; 4]),
}

fn perm_sign(p: &[usize]) -> i64 {
    let mut p = p.to_vec();
    let mut s = 1;
    for i in 0..p.len() {
        while p[i] != i {
            let j = p[i];
            p.swap(i, j);
            s = -s;
        }
    }
    s
}

/// One subspace assignment: the canonical terms (a Dirac line with projectors
/// gives several), or `None` when the assignment vanishes.
fn canonical(fs: &[Factor], a: &BTreeMap<Name, Sp>) -> Result<Option<Vec<(Mono, Q)>>, String> {
    let mut sign = Q::one();
    let mut bos: Vec<Bos> = Vec::new();
    let mut gam: Vec<(Sp, Name, Name, Name)> = Vec::new();
    let mut mats: Vec<(MatKind, Name, Name)> = Vec::new();
    for f in fs {
        match *f {
            Factor::P(i, k) => bos.push(Bos::P(a[&i.name], i.name, k)),
            Factor::Metric(x, y) => {
                if a[&x.name] != a[&y.name] {
                    return Ok(None);
                }
                bos.push(Bos::G(a[&x.name], x.name, y.name));
            }
            Factor::Epsilon(ix) => {
                if ix.iter().any(|i| a[&i.name] != Sp::B) {
                    return Ok(None);
                }
                sign = sign.mul(&Q::int(FILE_EPSILON_SIGN));
                bos.push(Bos::Eps([ix[0].name, ix[1].name, ix[2].name, ix[3].name]));
            }
            Factor::Gamma(i, r, c) => gam.push((a[&i.name], i.name, r, c)),
            Factor::Mat(k, r, c) => mats.push((k, r, c)),
        }
    }
    // contract metrics carrying a summed index
    loop {
        let pos = bos.iter().position(
            |b| matches!(b, Bos::G(_, x, y) if matches!(x, Name::D(_)) || matches!(y, Name::D(_))),
        );
        let Some(i) = pos else { break };
        let Bos::G(s, x, y) = bos[i].clone() else {
            unreachable!()
        };
        if x == y {
            bos[i] = Bos::Dim(s);
            continue;
        }
        let (d, o) = if matches!(x, Name::D(_)) {
            (x, y)
        } else {
            (y, x)
        };
        bos.remove(i);
        let mut found = 0;
        for b in bos.iter_mut() {
            match b {
                Bos::P(_, n, _) if *n == d => {
                    *n = o;
                    found += 1;
                }
                Bos::G(_, n1, n2) => {
                    if *n1 == d {
                        *n1 = o;
                        found += 1;
                    }
                    if *n2 == d {
                        *n2 = o;
                        found += 1;
                    }
                }
                Bos::Eps(ns) => {
                    for n in ns.iter_mut() {
                        if *n == d {
                            *n = o;
                            found += 1;
                        }
                    }
                }
                _ => {}
            }
        }
        for g in gam.iter_mut() {
            if g.1 == d {
                g.1 = o;
                found += 1;
            }
        }
        if found != 1 {
            return Err(format!("summed index {d:?} of a metric not paired once"));
        }
    }
    // pair the summed indices left
    let mut ps: Vec<Option<(Sp, Name, usize)>> = bos
        .iter()
        .filter_map(|b| {
            if let Bos::P(s, n, k) = b {
                Some(Some((*s, *n, *k)))
            } else {
                None
            }
        })
        .collect();
    let take = |ps: &mut Vec<Option<(Sp, Name, usize)>>, d: Name| -> Option<(Sp, usize)> {
        for p in ps.iter_mut() {
            if let Some((s, n, k)) = *p
                && n == d
            {
                *p = None;
                return Some((s, k));
            }
        }
        None
    };
    let mut gammas = Vec::new();
    for (s, n, r, c) in &gam {
        let slot = match n {
            Name::D(_) => {
                let (s2, k) = take(&mut ps, *n).ok_or("a slashed index without its momentum")?;
                if s2 != *s {
                    return Err("subspace mismatch".into());
                }
                Slot::Mom(k)
            }
            Name::E(l) => Slot::Leg(*l),
        };
        gammas.push((*s, slot, *r, *c));
    }
    let mut atoms = Vec::new();
    for b in &bos {
        match b {
            Bos::G(s, x, y) => {
                let (Name::E(i), Name::E(j)) = (x, y) else {
                    return Err("uncontracted metric".into());
                };
                atoms.push(LAtom {
                    shape: Shape::G(*i.min(j), *i.max(j)),
                    sp: *s,
                });
            }
            Bos::Dim(s) => atoms.push(LAtom {
                shape: Shape::Dim,
                sp: *s,
            }),
            Bos::Eps(ns) => {
                let mut slots = Vec::new();
                for n in ns {
                    slots.push(match n {
                        Name::E(l) => Slot::Leg(*l),
                        Name::D(_) => {
                            Slot::Mom(take(&mut ps, *n).ok_or("eps index without momentum")?.1)
                        }
                    });
                }
                let mut perm: Vec<usize> = (0..4).collect();
                perm.sort_by_key(|&j| slots[j]);
                let sorted: Vec<Slot> = perm.iter().map(|&j| slots[j]).collect();
                if sorted.windows(2).any(|w| w[0] == w[1]) {
                    return Ok(None);
                }
                sign = sign.mul(&Q::int(perm_sign(&perm)));
                atoms.push(LAtom {
                    shape: Shape::Eps([sorted[0], sorted[1], sorted[2], sorted[3]]),
                    sp: Sp::B,
                });
            }
            Bos::P(..) => {}
        }
    }
    for i in 0..ps.len() {
        let Some((s, n, k)) = ps[i] else { continue };
        ps[i] = None;
        match n {
            Name::E(l) => atoms.push(LAtom {
                shape: Shape::P(k, l),
                sp: s,
            }),
            Name::D(_) => {
                let (s2, k2) = take(&mut ps, n).ok_or("unpaired summed index")?;
                if s2 != s {
                    return Err("subspace mismatch".into());
                }
                atoms.push(LAtom {
                    shape: Shape::Dot(k.min(k2), k.max(k2)),
                    sp: s,
                });
            }
        }
    }
    atoms.sort();
    if gammas.is_empty() && mats.is_empty() {
        return Ok(Some(vec![(Mono { atoms, chain: None }, sign)]));
    }
    // the Dirac line
    #[derive(Clone)]
    enum M {
        G(Sp, Slot),
        K(MatKind),
    }
    let mut items: Vec<(M, Name, Name)> = gammas
        .iter()
        .map(|(s, sl, r, c)| (M::G(*s, *sl), *r, *c))
        .collect();
    items.extend(mats.iter().map(|(k, r, c)| (M::K(*k), *r, *c)));
    let start: Vec<usize> = (0..items.len())
        .filter(|&i| !items.iter().any(|x| x.2 == items[i].1))
        .collect();
    if start.len() != 1 {
        return Err("not a single open Dirac line".into());
    }
    let mut seq = vec![start[0]];
    while seq.len() < items.len() {
        let last = items[*seq.last().unwrap()].2;
        let nxt: Vec<usize> = (0..items.len())
            .filter(|&i| items[i].1 == last && !seq.contains(&i))
            .collect();
        if nxt.len() != 1 {
            return Err("broken Dirac line".into());
        }
        seq.push(nxt[0]);
    }
    let (Name::E(row), Name::E(col)) = (items[seq[0]].1, items[*seq.last().unwrap()].2) else {
        return Err("Dirac line without open ends".into());
    };
    let mut st: BTreeMap<(Vec<(Sp, Slot)>, bool), Q> =
        BTreeMap::from([((Vec::new(), false), Q::one())]);
    for &i in &seq {
        type Fac = (Option<(Sp, Slot)>, bool, Q);
        let facs: Vec<Fac> = match &items[i].0 {
            M::G(s, sl) => vec![(Some((*s, *sl)), false, Q::one())],
            M::K(MatKind::ProjM) => {
                vec![(None, false, Q::frac(1, 2)), (None, true, Q::frac(-1, 2))]
            }
            M::K(MatKind::ProjP) => vec![(None, false, Q::frac(1, 2)), (None, true, Q::frac(1, 2))],
            M::K(MatKind::G5) => vec![(None, true, Q::one())],
            M::K(MatKind::Id) => vec![(None, false, Q::one())],
        };
        let mut new: BTreeMap<(Vec<(Sp, Slot)>, bool), Q> = BTreeMap::new();
        for ((g, e), c) in &st {
            for (g2, e2, c2) in &facs {
                let mut sg = Q::one();
                let mut gs = g.clone();
                if let Some(x) = g2 {
                    if *e && x.0 == Sp::B {
                        sg = Q::int(-1);
                    }
                    gs.push(*x);
                }
                let v = new.entry((gs, *e ^ *e2)).or_insert_with(Q::zero);
                *v = v.add(&c.mul(c2).mul(&sg));
            }
        }
        new.retain(|_, c| !c.is_zero());
        st = new;
    }
    Ok(Some(
        st.into_iter()
            .map(|((gammas, g5), c)| {
                (
                    Mono {
                        atoms: atoms.clone(),
                        chain: Some(Chain {
                            row,
                            col,
                            gammas,
                            g5,
                        }),
                    },
                    c.mul(&sign),
                )
            })
            .collect(),
    ))
}

// ------------------------------------------------------------------------------------------ writing

/// A written label of a Lorentz object.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub enum WL {
    /// Barred.
    B,
    /// Hatted.
    H,
    /// Full.
    F,
}

/// A written Dirac-line end.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub enum WS {
    /// Nothing (`Identity` when the line has no gamma).
    One,
    /// `gamma5`.
    G5,
    /// `ProjM`.
    L,
    /// `ProjP`.
    R,
}

/// The shape of a term: atoms and line without subspaces and `gamma5`.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub struct ShapeKey {
    /// Atom shapes in the order of the sorted atoms.
    pub atoms: Vec<Shape>,
    /// `(row, col, gamma slots)`.
    pub chain: Option<(usize, usize, Vec<Slot>)>,
}

/// A written term.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub struct WTerm {
    /// The shape.
    pub key: ShapeKey,
    /// Labels of the Lorentz slots (atoms other than `eps`, then the gammas).
    pub labs: Vec<WL>,
    /// The end of the Dirac line.
    pub spin: Option<WS>,
}

/// Shape, labels and `gamma5` of a canonical term.
pub fn shape_of(m: &Mono) -> (ShapeKey, Vec<Sp>, bool) {
    let mut labs = Vec::new();
    for a in &m.atoms {
        if !matches!(a.shape, Shape::Eps(_)) {
            labs.push(a.sp);
        }
    }
    let (chain, g5) = match &m.chain {
        Some(c) => {
            labs.extend(c.gammas.iter().map(|g| g.0));
            (
                Some((c.row, c.col, c.gammas.iter().map(|g| g.1).collect())),
                c.g5,
            )
        }
        None => (None, false),
    };
    (
        ShapeKey {
            atoms: m.atoms.iter().map(|a| a.shape.clone()).collect(),
            chain,
        },
        labs,
        g5,
    )
}

fn wrap(l: WL, inner: &str) -> String {
    match l {
        WL::B => format!("Bar({inner})"),
        WL::H => format!("Hat({inner})"),
        WL::F => inner.to_owned(),
    }
}

/// The text of a written term (factors only) and the sign it carries (the
/// Levi-Civita convention).
pub fn term_text(t: &WTerm) -> (String, i64) {
    let mut parts = Vec::new();
    let mut dn = 0usize;
    let mut dummy = || {
        dn += 1;
        format!("dummy({dn})")
    };
    let mut sign = 1;
    let mut li = 0;
    for sh in &t.key.atoms {
        match sh {
            Shape::Eps(slots) => {
                let mut args = Vec::new();
                for sl in slots {
                    match sl {
                        Slot::Leg(l) => args.push(format!("Bar(idx(1,{l}))")),
                        Slot::Mom(k) => {
                            let d = dummy();
                            parts.push(format!("P(Bar({d}),{k})"));
                            args.push(format!("Bar({d})"));
                        }
                    }
                }
                parts.push(format!("Epsilon({})", args.join(",")));
                sign *= FILE_EPSILON_SIGN;
            }
            _ => {
                let w = t.labs[li];
                li += 1;
                match sh {
                    Shape::G(i, j) => parts.push(format!(
                        "Metric({},{})",
                        wrap(w, &format!("idx(1,{i})")),
                        wrap(w, &format!("idx(1,{j})"))
                    )),
                    Shape::P(k, l) => {
                        parts.push(format!("P({},{k})", wrap(w, &format!("idx(1,{l})"))))
                    }
                    Shape::Dot(k, l) => {
                        let d = dummy();
                        parts.push(format!("P({},{k})*P({},{l})", wrap(w, &d), wrap(w, &d)));
                    }
                    Shape::Dim => {
                        let d = dummy();
                        parts.push(format!("Metric({},{})", wrap(w, &d), wrap(w, &d)));
                    }
                    Shape::Eps(_) => unreachable!(),
                }
            }
        }
    }
    if let Some((row, col, slots)) = &t.key.chain {
        enum Item {
            G(WL, Slot),
            E(WS),
        }
        let mut items: Vec<Item> = slots
            .iter()
            .map(|s| {
                let w = t.labs[li];
                li += 1;
                Item::G(w, *s)
            })
            .collect();
        match t.spin {
            Some(WS::One) | None => {
                if items.is_empty() {
                    items.push(Item::E(WS::One));
                }
            }
            Some(s) => items.push(Item::E(s)),
        }
        let mut cur = format!("idx(1,{row})");
        let n = items.len();
        for (j, it) in items.iter().enumerate() {
            let nxt = if j + 1 == n {
                format!("idx(1,{col})")
            } else {
                dummy()
            };
            match it {
                Item::G(w, Slot::Leg(l)) => parts.push(format!(
                    "Gamma({},{cur},{nxt})",
                    wrap(*w, &format!("idx(1,{l})"))
                )),
                Item::G(w, Slot::Mom(k)) => {
                    let d = dummy();
                    parts.push(format!(
                        "Gamma({},{cur},{nxt})*P({},{k})",
                        wrap(*w, &d),
                        wrap(*w, &d)
                    ));
                }
                Item::E(WS::L) => parts.push(format!("ProjM({cur},{nxt})")),
                Item::E(WS::R) => parts.push(format!("ProjP({cur},{nxt})")),
                Item::E(WS::G5) => parts.push(format!("Gamma5({cur},{nxt})")),
                Item::E(WS::One) => parts.push(format!("Identity({cur},{nxt})")),
            }
            cur = nxt;
        }
    }
    (
        if parts.is_empty() {
            "1".into()
        } else {
            parts.join("*")
        },
        sign,
    )
}

/// The text of a structure: `sum_t c_t term_t`.
pub fn structure_text(terms: &[(Q, WTerm)]) -> String {
    let mut out = Vec::new();
    for (c, t) in terms {
        let (txt, s) = term_text(t);
        let c = c.mul(&Q::int(s));
        let one = Q::one();
        if c == one {
            out.push(txt);
        } else {
            let cs = if c == one.neg() {
                "(-1)".to_owned()
            } else {
                q_text(&c)
            };
            out.push(if txt == "1" {
                cs
            } else {
                format!("{cs}*{txt}")
            });
        }
    }
    out.join("+")
}
